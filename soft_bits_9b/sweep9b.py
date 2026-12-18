"""Phase 9b: the phase 9 part B simulation with the readout error as a free parameter.

Everything is imported from phase 9 (soft_bits/partB.py, quantizers.py) and earlier phases (src/), unchanged.
What is new here:
  * the readout error q replaces 5p = 0.5%: every readout is misread with probability q
    (GaussQ: the phase 9 GaussianFHardReadout with pm = q), and the hard matching graph is built from the
    same SI1000 circuit with its measurement flip arguments set to q (circuit_with_readout_error);
  * the three f_hard parameters at one (d, q) are decoded on the same shots in one pass. In the phase 9
    readout model the uniform draws that decide which readouts are misread do not depend on f, so replaying
    the same draws through the phase 9 draw() gives, for each f, exactly what a separate phase 9 run with
    the same seed would give (gate G1a checks this shot for shot against soft_bits/partB.worker);
  * decoders: hard MWPM, soft MWPM full precision, soft MWPM with the phase 9 1-bit MI quantizer ('q1'),
    and 1 bit with both thresholds fixed 0.7 widths from the cut ('fix', sensitivity only);
  * upstream Pinball (coverage and which windows are forwarded) at d = 7 only; no stage R;
  * points run in ordered batches until hard decoding has >= target errors or a wall-clock deadline.
Variant A (--qdata): final data readouts keep their own error (0.5%) while ancilla readouts get q.

Usage: sweep9b.py -d 5 -q 0.03 [--fs 0 0.5 0.85] [--target 3000] [--deadline 720] [--workers 48] [--qdata 0.005]
One JSON per (d, q) in artifacts/phase9b/points/; checkpoints in cache/phase9b/ (gitignored)."""
import argparse, os, sys, time, json, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "soft_bits"))
import partB as B                                   # noqa: E402  (phase 9, unchanged)
import quantizers as Q                              # noqa: E402
from sb_common import atomic_json, atomic_npz, log  # noqa: E402
import stim                                         # noqa: E402

ART = os.path.join(ROOT, "artifacts", "phase9b"); CACHE = os.path.join(ROOT, "cache", "phase9b")
P_ERR = B.P_ERR
VARS = ("full", "q1", "fix")
FIX_WIDTHS = 0.7
CHUNK = {5: 5000, 7: 2500}
_G = {}


class GaussQ(B.GaussianFHardReadout):
    """Phase 9 Gaussian readout with misread probability q given directly (phase 9: q = 5p)."""
    def __init__(self, q, f_hard):
        from scipy.special import ndtri
        self.pm = float(q); self.mu = float(-ndtri(self.pm)); self.f = float(f_hard)


class Replay:
    """Stands in for the random generator inside GaussianFHardReadout.draw: returns stored uniform arrays."""
    def __init__(self, arrs): self.arrs = list(arrs); self.i = 0
    def random(self, sh):
        a = self.arrs[self.i]; self.i += 1; assert a.shape == tuple(sh); return a


def circuit_with_readout_error(circ, q_anc, q_data):
    """Copy of `circ` with the flip argument of every noisy MR set to q_anc and of every noisy MX to q_data."""
    def rec(c):
        out = stim.Circuit()
        for ins in c:
            if isinstance(ins, stim.CircuitRepeatBlock): out.append(stim.CircuitRepeatBlock(ins.repeat_count, rec(ins.body_copy())))
            elif ins.name in ("MR", "MX") and ins.gate_args_copy():
                out.append(stim.CircuitInstruction(ins.name, ins.targets_copy(), [q_anc if ins.name == "MR" else q_data]))
            else:
                assert not (ins.name.startswith("M") and ins.gate_args_copy()), ins.name
                out.append(ins)
        return out
    return rec(circ)


def setup(d, q, fs, q_data=None):
    """Built in the parent before the pool forks."""
    from src.measurement_pipeline import MeasurementPipeline
    q_data = q if q_data is None else q_data
    P = MeasurementPipeline(d, P_ERR, frame="random")
    circ = circuit_with_readout_error(P.noisy, q, q_data)
    if q == 5 * P_ERR and q_data == 5 * P_ERR: assert circ == P.noisy
    dem = circ.detector_error_model(decompose_errors=True)
    L = P.layout; contains = {}
    for k, ms in enumerate(L.det_meas):
        for m in ms: contains.setdefault(m, []).append(k)
    T, ns = L.xcols.shape; edges = []
    for r in range(T):
        for a in range(ns):
            ds = sorted(contains[int(L.xcols[r, a])]); assert len(ds) == 2, ds
            edges.append((ds[0], ds[1]))
    ros, qs, infos = [], [], []
    for f in fs:
        ro = GaussQ(q, f); q9, info = B.build_quantizers(ro, "mi")          # phase 9 calibration sample and MI quantizer
        u, p, mis = B.calibration_sample(ro)
        qfix = Q.build("udist", 1, u, p, sep=4 * FIX_WIDTHS)                 # both edges at 0.7 widths
        assert np.allclose(qfix["edges"][0], FIX_WIDTHS) and np.allclose(qfix["edges"][1], FIX_WIDTHS)
        info["quantizers"]["fix"] = {"kind": "fixed", "k": 1, "edges": [e.tolist() for e in qfix["edges"]], "level_p": [x.tolist() for x in qfix["p"]]}
        info.pop("model_info", None)
        ros.append(ro); qs.append({"q1": q9["q1"], "fix": qfix}); infos.append(info)
    _G.clear()
    _G.update(d=d, q=q, q_data=q_data, fs=list(fs), P=P, dem=dem, circ=circ, edges=edges, T=T, ns=ns, ros=ros, qs=qs, infos=infos,
              ro_data=None if q_data == q else GaussQ(q_data, 0.0), pinball=(d == 7))
    return infos


def _matchers():
    """Per process: the hard matcher (full circuit DEM at readout error q) and, per f and variant, a soft
    matcher on the X-detector component (same construction as soft_bits/partB._matchers)."""
    if _G.get("m_pid") == os.getpid(): return _G["m"]
    import pymatching
    hard = pymatching.Matching.from_detector_error_model(_G["dem"])
    xdet = np.array(sorted(int(k) for k in _G["P"].layout.det_cols)); remap = {int(k): i for i, k in enumerate(xdet)}
    sub = []; n_cross = 0
    for (u, v, at) in hard.edges():
        iu, iv = u in remap, (v in remap if v is not None else None)
        if iv is None:
            if iu: sub.append((remap[u], None, at))
        elif iu and iv: sub.append((remap[u], remap[v], at))
        elif iu != iv: n_cross += 1
    assert n_cross == 0, f"{n_cross} edges join X and Z detectors"
    def mk():
        m = pymatching.Matching()
        for (u, v, at) in sub:
            if v is None: m.add_boundary_edge(u, fault_ids=at["fault_ids"], weight=at["weight"], error_probability=at["error_probability"])
            else: m.add_edge(u, v, fault_ids=at["fault_ids"], weight=at["weight"], error_probability=at["error_probability"])
        m.ensure_num_fault_ids(1); return m
    e0 = [hard.get_edge_data(u, v) for (u, v) in _G["edges"]]
    base = np.array([e["error_probability"] for e in e0]); w0 = np.array([e["weight"] for e in e0])
    _G["xdet"] = xdet; _G["E"] = [(remap[u], remap[v]) for (u, v) in _G["edges"]]; _G["fid"] = [e["fault_ids"] for e in e0]
    _G["base_time_edge_prob"] = base
    st = {}
    for i, info in enumerate(_G["infos"]):
        pbar = info["pbar"]; rest = np.clip((base - pbar) / (1 - 2 * pbar), 1e-7, 0.45)
        for v in VARS + ("const",): st[(i, v)] = {"m": mk(), "cur": w0.copy(), "rest": rest}
    _G["m"] = (hard, st); _G["m_pid"] = os.getpid()
    return _G["m"]


def soft_decode(st, dets, Pm, rows):
    """As soft_bits/partB.soft_decode, with the matcher state passed in."""
    m, cur, rest = st["m"], st["cur"], st["rest"]; E = _G["E"]; fid = _G["fid"]
    Pm = np.clip(Pm, 1e-7, 0.4999); pe = rest * (1 - Pm) + Pm * (1 - rest); W = np.log((1 - pe) / pe)
    out = np.zeros(len(rows), bool)
    for i, s in enumerate(rows):
        w = W[i]
        for j in np.flatnonzero(w != cur):
            m.add_edge(E[j][0], E[j][1], fault_ids=fid[j], weight=w[j], merge_strategy="replace")
        cur[:] = w
        out[i] = m.decode(dets[s])[0]
    return out


def cols_for(fs):
    return ["H", "fwd", "covwrong"] + [f"S_{v}|{f:g}" for f in fs for v in VARS]


def worker(a):
    n, seed = a["n"], a["seed"]
    d, P, T, ns, fs = _G["d"], _G["P"], _G["T"], _G["ns"], _G["fs"]; L = P.layout; xc = L.xcols
    hardm, st = _matchers()
    # --- sampling: the same steps as MeasurementPipeline.sample, with the uniform draws shared by all f
    rng = np.random.default_rng([seed, 0x9E37])
    true = P.sample_true(n, seed); fb = P.frame_bits(n, rng); phys = true ^ fb
    U = [rng.random(phys.shape) for _ in range(3)]
    zs = [ro.draw(phys, Replay(U))[0] for ro in _G["ros"]]
    if _G["ro_data"] is not None:                                   # variant A: data readouts drawn at their own error
        dc = L.data_cols; zd = _G["ro_data"].draw(phys[:, dc], rng)[0]
        for z in zs: z[:, dc] = zd
    hard = _G["ros"][0].hard("G", phys, zs[0]); mis = hard != phys
    if a.get("control"):
        for ro, z in zip(_G["ros"], zs): assert (ro.hard("G", phys, z) == hard).all(), "hard bits differ between f values"
    dets, obs = P.detectors(hard ^ fb); obs = obs[:, 0].astype(bool)
    errH = hardm.decode_batch(dets)[:, 0].astype(bool) != obs
    c = {"n": n, "x_readouts": n * T * ns, "x_misreads": int(mis[:, xc].sum()), "data_readouts": n * len(L.data_cols), "data_misreads": int(mis[:, L.data_cols].sum())}
    # --- Pinball (upstream only), d = 7
    fwd = np.zeros(n, bool); cw = np.zeros(n, bool)
    if _G["pinball"]:
        from src.predecoders import Pinball
        from src.predecoders_trace import observable_logical_error
        syn = P.syndromes(dets); up = Pinball(d, d + 1)
        zero_syn = ~syn.reshape(n, -1).any(1); cw[zero_syn] = obs[zero_syn]
        for s in np.flatnonzero(~zero_syn):
            resid = syn[s].copy(); corr, _ = up.decode_batch(resid)
            if not resid.any(): cw[s] = observable_logical_error(d, corr, bool(obs[s]))
            else: fwd[s] = True
        c["n_zero_syn"] = int(zero_syn.sum()); c["n_fwd"] = int(fwd.sum())
    # --- soft decoding of every shot with a non-empty X syndrome (empty ones are predicted 0 by every decoder)
    dx = dets[:, _G["xdet"]]; rows = np.flatnonzero(dx.any(1)); c["n_soft_decoded"] = n
    cols = {"H": errH, "fwd": fwd, "covwrong": cw}
    for i, f in enumerate(fs):
        ro, info = _G["ros"][i], _G["infos"][i]
        conf_raw, _ = ro.soft("G", phys[:, xc], zs[i][:, xc]); conf = np.clip(conf_raw, 1e-7, 0.4999)
        ux = ro.signed(phys[:, xc], zs[i][:, xc])
        flags = conf_raw > info["flag_threshold_conf"]
        c[f"x_flagged|{f:g}"] = int(flags.sum()); c[f"x_flag_and_misread|{f:g}"] = int((flags & mis[:, xc]).sum())
        ps = {"full": conf}
        for v in ("q1", "fix"):
            pq, side, lev = Q.apply(_G["qs"][i][v], ux); ps[v] = pq
            key = (side * 2 + lev).reshape(n, -1)
            c[f"cells|{v}|{f:g}|all"] = np.bincount(key.ravel(), minlength=4)
            if _G["pinball"]: c[f"cells|{v}|{f:g}|fwd"] = np.bincount(key[fwd].ravel(), minlength=4)
        for v in VARS:
            pred = np.zeros(n, bool); pred[rows] = soft_decode(st[(i, v)], dx, ps[v].reshape(n, T * ns)[rows], rows)
            cols[f"S_{v}|{f:g}"] = pred != obs
        if a.get("control"):                                        # matched control: constant confidence must equal hard decoding
            pred = np.zeros(n, bool); pred[rows] = soft_decode(st[(i, "const")], dx, np.full((len(rows), T * ns), info["pbar"]), rows)
            assert ((pred != obs) == errH).all(), "matched control failed: constant-confidence soft != hard"
    names = cols_for(fs); anyerr = np.zeros(n, bool); mask = np.zeros(n, np.uint16)
    for k, name in enumerate(names):
        mask |= cols[name].astype(np.uint16) << k
        if name != "fwd": anyerr |= cols[name]
    c["rows"] = mask[anyerr]; c["nH"] = int(errH.sum())
    if a.get("return_cols"): c["_cols"] = cols
    return a["i"], c


def seed_for(d, i, ns="phase9b"): return zlib.crc32(f"{ns}|{d}|{i}".encode()) & 0x7FFFFFFF


def merge(tot, c):
    for k, v in c.items():
        if k == "rows": tot.setdefault("rows", []).append(v)
        elif not k.startswith("_"): tot[k] = tot.get(k, 0) + v
    return tot


def point_name(d, q, q_data=None, tag=""):
    return f"d={d}_q={q:g}" + ("" if q_data is None else f"_qdata={q_data:g}") + tag


def run_point(d, q, fs, target, deadline, workers, q_data=None, tag="", max_chunks=20000):
    from multiprocessing import get_context
    name = point_name(d, q, q_data, tag)
    fn = os.path.join(ART, "points", name + ".json"); ck = os.path.join(CACHE, name + ".npz")
    if os.path.exists(fn): log("skip", name, "(exists)"); return json.load(open(fn))
    t0 = time.time(); infos = setup(d, q, fs, q_data); chunk = CHUNK[d]; tot = {}; n_done = 0; prev_rt = 0.0
    if os.path.exists(ck):
        z = np.load(ck, allow_pickle=False); meta = json.loads(str(z["meta"]))
        if meta["chunk"] == chunk and meta["fs"] == list(fs):
            n_done = meta["n_done"]; prev_rt = meta["runtime_s"]
            tot = {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files if k not in ("meta", "rows")}; tot["rows"] = [z["rows"]]
            log(f"resume {name}: {n_done} chunks done")
    def save():
        arrs = {k: v for k, v in tot.items() if k != "rows"}
        atomic_npz(ck, meta=json.dumps({"chunk": chunk, "fs": list(fs), "n_done": n_done, "runtime_s": prev_rt + time.time() - t0}),
                   rows=np.concatenate(tot["rows"]) if tot.get("rows") else np.zeros(0, np.uint16), **arrs)
    stopped = "target" if tot.get("nH", 0) >= target else False
    ctx = get_context("fork")
    with ctx.Pool(workers) as pool:
        # ordered batches of `workers` chunks: chunks 0, 1, 2, ... are always used in order, so a point that
        # stops on its error target is reproducible exactly
        while not stopped and n_done < max_chunks:
            todo = [{"i": i, "n": chunk, "seed": seed_for(d, i), "control": i % 20 == 0} for i in range(n_done, n_done + workers)]
            res = pool.map_async(worker, todo, chunksize=1)
            while not res.ready():
                res.wait(2.0)
                if prev_rt + time.time() - t0 > deadline: break
            if not res.ready(): stopped = "deadline"; pool.terminate(); break
            for i, c in res.get(): merge(tot, c)
            n_done += workers; save()
            log(f"  {name}: {tot['n']} shots, {tot['nH']} hard errors, {prev_rt + time.time() - t0:.0f}s")
            if tot["nH"] >= target: stopped = "target"
    rows = np.concatenate(tot["rows"]) if tot.get("rows") else np.zeros(0, np.uint16)
    rt = prev_rt + time.time() - t0
    out = {"d": d, "p": P_ERR, "q": q, "q_data": q if q_data is None else q_data, "fs": list(fs), "n_shots": int(tot.get("n", 0)), "chunk": chunk, "chunks_done": n_done,
           "target_hard_errors": target, "deadline_s": deadline, "stopped": stopped, "cols": cols_for(fs), "readout": {f"{f:g}": info for f, info in zip(fs, infos)},
           "counts": {k: v for k, v in tot.items() if k != "rows"}, "rows_hist": {str(int(k)): int(v) for k, v in zip(*np.unique(rows, return_counts=True))},
           "seed_namespace": "phase9b", "runtime_s": round(rt, 1), "workers": workers, "core_hours": round(rt * workers / 3600, 2)}
    atomic_json(fn, out)
    log(f"{name}: {out['n_shots']} shots, {tot.get('nH', 0)} hard errors, stopped: {stopped}, {rt:.0f}s")
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", nargs="*", type=int, default=[5, 7]); ap.add_argument("-q", nargs="*", type=float, default=[0.005, 0.01, 0.02, 0.03, 0.04, 0.05])
    ap.add_argument("--fs", nargs="*", type=float, default=[0.0, 0.5, 0.85]); ap.add_argument("--target", type=int, default=3000)
    ap.add_argument("--deadline", type=float, default=720.0); ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--qdata", type=float, default=None); ap.add_argument("--tag", default="")
    a = ap.parse_args(); assert a.workers <= 48
    for d in a.d:
        for q in a.q: run_point(d, q, a.fs, a.target, a.deadline, a.workers, a.qdata, a.tag)
    log("sweep9b done")
