"""Phase 9 part B: soft MWPM with quantized confidence, with and without a predecoder in front (simulation).

Setup: rotated surface code memory (X basis), SI1000 at p, d rounds per window, measurement-level pipeline of
phases 4/4b (src/measurement_pipeline.py, unchanged, random Pauli frame) so that every readout has an analog
value. Readout models:
  gauss_f<f>  synthetic Gaussian readout at the measurement level (GaussianFHardReadout below): misread
              probability 5p; a share f_hard of misreads looks like a confident correct readout, the rest lie
              just across the threshold. Same model as src/soft_readout.py (phases 1-3), applied per measurement.
  trace_T1_50 phase 4b trace library, T1 = 50 us, boxcar discriminator D0; analog value = boxcar sum.
Every decoder sees the same shots. Decoders:
  hard MWPM on every window (PyMatching on the SI1000 circuit DEM, as in all earlier phases)
  soft MWPM on every window: per-shot re-weighting of the X-ancilla time-like edges (phase 8 method),
      p_edge = p_soft (1 - p_other) + p_other (1 - p_soft), p_other = (p_DEM - pbar) / (1 - 2 pbar),
      with p_soft from: full precision (calibrated posterior), or a quantizer (hard bit + level)
  upstream Pinball in front (src/predecoders.Pinball, unchanged): covered windows use Pinball's correction;
      forwarded windows go to hard MWPM, or to soft MWPM (confidence used for forwarded windows only)
  Pinball + stage R in front (src/predecoders_rescue via PinballHeraldRescue, heralds off; a readout may be
      hypothesised as misread iff it is flagged at a 1% false-alarm rate on correct readouts): same two.
Only X-ancilla readouts get soft weights; final data readouts are decoded hard by every decoder.

Per chunk the worker returns counts and, for every shot in which any decoder made a logical error, a bit mask
(sparse), so all paired comparisons are exact. One JSON per point in artifacts/phase9/B/, written atomically;
checkpoints in cache/phase9/B/ make every point resumable.
Usage: partB.py [-d 5 7 9] [--models ...] [--shots N] [--deadline S] [--workers N]"""
import argparse, os, sys, time, json, traceback, zlib
import numpy as np
from sb_common import ROOT, ART, CACHE, atomic_json, atomic_npz, log
import quantizers as Q

P_ERR = 1e-3
VARIANTS = ("full", "q1", "q2", "one1")          # soft weight sources
COLS = ("H", "S_full", "S_q1", "S_q2", "S_one1", "fwd_up", "fwd_R", "covwrong_up", "covwrong_R", "obs_zero_syn", "sampled")
SCOPES = ("all", "fwd_up", "fwd_R")
FPR_R = 0.01
_G = {}

# ---------------------------------------------------------------- readout models
class GaussianFHardReadout:
    """Measurement-level synthetic Gaussian readout. Signed value z, correct side positive, unit width,
    cluster centre mu with Phi(-mu) = 5p. Misread with probability 5p; a misread is 'hard' (mirrored confident
    draw) with probability f_hard, else drawn from the wrong-side tail. `idx` returned by draw() is z."""
    discs = ("G",)
    def __init__(self, p, f_hard):
        from scipy.special import ndtri
        self.pm = 5.0 * p; self.mu = float(-ndtri(self.pm)); self.f = float(f_hard)
    def draw(self, phys, rng):
        from scipy.special import ndtri
        pm, mu = self.pm, self.mu; sh = phys.shape
        mis = rng.random(sh) < pm; hardm = mis & (rng.random(sh) < self.f); u = rng.random(sh)
        z = mu + ndtri(pm + u * (1 - pm))                       # correct-side truncated Gaussian
        z = np.where(hardm, -z, z)
        near = mis & ~hardm
        z = np.where(near, mu + ndtri(np.clip(u, 1e-12, 1) * pm), z)
        return z.astype(np.float32), np.zeros(sh, bool)
    def hard(self, disc, phys, idx): return phys ^ (idx < 0).astype(np.uint8)
    def p_mis(self, a):
        """Calibrated P(misread | |z| = a) under the generating model."""
        from scipy.stats import norm
        num = (1 - self.f) * norm.pdf(a + self.mu) + self.f * self.pm / (1 - self.pm) * norm.pdf(a - self.mu)
        return num / (norm.pdf(a - self.mu) + num)
    def soft(self, disc, phys, idx):
        return self.p_mis(np.abs(idx.astype(np.float64))), np.zeros(idx.shape, bool)
    def signed(self, phys, idx):
        """Observed analog value, positive = hard 1."""
        h = phys ^ (idx < 0).astype(np.uint8); return np.where(h == 1, 1.0, -1.0) * np.abs(idx)

class TraceD0Readout:
    """Phase 4b library readout, boxcar discriminator D0. Loads only the arrays it needs."""
    discs = ("D0",)
    def __init__(self, p, T1):
        from src.trace_readout_b import lib_filename, N_LIB_DEFAULT, N_CAL_DEFAULT, DISCS_B, get_library_b
        key = ("si1000", p, T1, 0.0); fn = lib_filename(key, N_LIB_DEFAULT, N_CAL_DEFAULT, DISCS_B, True)
        if not os.path.exists(fn): get_library_b(key)            # builds and caches (slow; normally present)
        z = np.load(fn, allow_pickle=False)
        self.trans, self.stat = z["trans"], z["d0_stat"]
        self.h, self.conf, self.file = z["D0.hard"], z["D0.conf"].astype(np.float32), os.path.basename(fn)
        self.L = self.trans.shape[1]; self.unit = float(self.stat[0].std())
        assert ((self.stat > 0) == (self.h == 1)).mean() > 0.999999, "D0 hard bit is not sign(boxcar sum)"
    def draw(self, phys, rng):
        idx = rng.integers(0, self.L, size=phys.shape, dtype=np.int64); return idx, self.trans[phys, idx]
    def hard(self, disc, phys, idx): return self.h[phys, idx]
    def soft(self, disc, phys, idx): return self.conf[phys, idx].astype(np.float64), np.zeros(phys.shape, bool)
    def signed(self, phys, idx): return self.stat[phys, idx].astype(np.float64) / self.unit

def make_readout(model):
    if model.startswith("gauss_f"): return GaussianFHardReadout(P_ERR, float(model[7:]))
    if model.startswith("trace_T1_"): return TraceD0Readout(P_ERR, int(model[9:]))
    raise ValueError(model)

def calibration_sample(ro, n=2_000_000, seed=1234):
    """(u signed, p_mis, misread) for n readouts, both states equally likely."""
    rng = np.random.default_rng(seed); phys = rng.integers(0, 2, n).astype(np.uint8)
    idx, _ = ro.draw(phys, rng); p, _ = ro.soft(ro.discs[0], phys, idx)
    return ro.signed(phys, idx), np.clip(p, 1e-7, 0.4999), ro.hard(ro.discs[0], phys, idx) != phys

def build_quantizers(ro, kind):
    u, p, mis = calibration_sample(ro)
    qs = {"q1": Q.build(kind, 1, u, p), "q2": Q.build(kind, 2, u, p), "one1": Q.build("oneside", 1, u, p)} if kind in ("mi", "oneside") else None
    if qs is None:
        sep = 2 * np.median(np.abs(u)); qs = {"q1": Q.build(kind, 1, u, p, sep=sep), "q2": Q.build(kind, 2, u, p, sep=sep), "one1": Q.build("oneside", 1, u, p)}
    cor = ~mis; t = float(np.quantile(p[cor], 1 - FPR_R))
    fl = p > t
    info = {"pbar": float(p.mean()), "misread_rate": float(mis.mean()), "flag_threshold_conf": t, "flag_fpr": float(fl[cor].mean()),
            "flag_tpr": float(fl[mis].mean()), "f_hard_at_fpr_1pct": float(1 - fl[mis].mean()),
            "f_hard_at_fpr_3pct": float(1 - (p > np.quantile(p[cor], 0.97))[mis].mean()),
            "model_info": {k: Q.model_info(q, u, p) for k, q in qs.items()},
            "quantizers": {k: {"kind": q["kind"], "k": q["k"], "edges": [e.tolist() for e in q["edges"]], "level_p": [x.tolist() for x in q["p"]]} for k, q in qs.items()}}
    return qs, info

# ---------------------------------------------------------------- per-process state
def setup(d, model, qkind):
    """Built in the parent before the pool forks."""
    from src.measurement_pipeline import MeasurementPipeline
    P = MeasurementPipeline(d, P_ERR, frame="random")
    dem = P.noisy.detector_error_model(decompose_errors=True)
    ro = make_readout(model); qs, info = build_quantizers(ro, qkind)
    L = P.layout; contains = {}
    for k, ms in enumerate(L.det_meas):
        for m in ms: contains.setdefault(m, []).append(k)
    T, ns = L.xcols.shape; edges = []
    for r in range(T):
        for a in range(ns):
            ds = sorted(contains[int(L.xcols[r, a])]); assert len(ds) == 2, ds
            edges.append((ds[0], ds[1], r, a))
    _G.clear(); _G.update(d=d, model=model, P=P, dem=dem, ro=ro, qs=qs, info=info, edges=edges, T=T, ns=ns)
    return info

def _matchers():
    """Per-process mutable matchers: the hard one (full circuit DEM, as in earlier phases) and one per soft
    variant. Soft matchers hold only the X-detector component of the same graph (the Z-detector component
    is disconnected from it and from the observable; the matched control checks the predictions agree)."""
    if "m" in _G and _G.get("m_pid") == os.getpid(): return _G["m"]
    import pymatching
    hard = pymatching.Matching.from_detector_error_model(_G["dem"]); ms = {"hard": hard}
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
    _G["xdet"] = xdet; _G["E"] = [(remap[u], remap[v]) for (u, v, _, _) in _G["edges"]]
    e0 = [hard.get_edge_data(u, v) for (u, v, _, _) in _G["edges"]]
    base = np.array([e["error_probability"] for e in e0]); pbar = _G["info"]["pbar"]
    _G["rest"] = np.clip((base - pbar) / (1 - 2 * pbar), 1e-7, 0.45); _G["fid"] = [e["fault_ids"] for e in e0]
    _G["w0"] = np.array([e["weight"] for e in e0])
    for v in VARIANTS + ("const",):
        ms[v] = mk(); _G["cur_" + v] = _G["w0"].copy()
    _G["m"] = ms; _G["m_pid"] = os.getpid()
    return ms

def soft_decode(v, dets, Pm, rows):
    """Decode shots `rows` of dets (X-detector columns) with per-shot edge probabilities Pm (len(rows), n_edges). Only edges whose weight
    differs from the matcher's current weight are rewritten."""
    ms = _matchers(); m = ms[v]; cur = _G["cur_" + v]; rest = _G["rest"]; E = _G["E"]; fid = _G["fid"]
    Pm = np.clip(Pm, 1e-7, 0.4999); pe = rest * (1 - Pm) + Pm * (1 - rest); W = np.log((1 - pe) / pe)
    out = np.zeros(len(rows), bool)
    for i, s in enumerate(rows):
        w = W[i]
        for j in np.flatnonzero(w != cur):
            m.add_edge(E[j][0], E[j][1], fault_ids=fid[j], weight=w[j], merge_strategy="replace")
        cur[:] = w
        out[i] = m.decode(dets[s])[0]
    return out

def worker(a):
    n, seed = a["n"], a["seed"]
    from src.predecoders import Pinball
    from src.predecoders_trace import PinballHeraldRescue, observable_logical_error
    d, P, ro, qs, info = _G["d"], _G["P"], _G["ro"], _G["qs"], _G["info"]; disc = ro.discs[0]
    T, ns = _G["T"], _G["ns"]; R = d + 1
    out = P.sample(n, seed, ro, (disc,)); pd = out["per"][disc]
    dets, syn, obs = pd["dets"], pd["syn"], pd["obs"].astype(bool); conf = np.clip(pd["conf_x"], 1e-7, 0.4999)
    xc = P.layout.xcols; ux = ro.signed(out["phys"][:, xc], out["idx"][:, xc])          # (n, T, ns)
    ms = _matchers()
    err = {"H": ms["hard"].decode_batch(dets)[:, 0].astype(bool) != obs}
    # predecoders
    up = Pinball(d, R); dec = PinballHeraldRescue(d, R, rescue_threshold=0.25, use_herald=False)
    flags = pd["conf_x"] > info["flag_threshold_conf"]; anyflag = flags.reshape(n, -1).any(1)
    fwd_up = np.zeros(n, bool); fwd_R = np.zeros(n, bool); cw_up = np.zeros(n, bool); cw_R = np.zeros(n, bool)
    zero_syn = ~syn.reshape(n, -1).any(1)
    cw_up[zero_syn] = obs[zero_syn]; cw_R[zero_syn] = obs[zero_syn]
    for s in np.flatnonzero(~zero_syn):
        resid = syn[s].copy(); corr, _ = up.decode_batch(resid)
        if not resid.any():
            cw_up[s] = cw_R[s] = observable_logical_error(d, corr, bool(obs[s])); continue
        fwd_up[s] = True
        if anyflag[s]:
            r2, c2 = resid.copy(), corr.copy(); dec.set_confidences(flags[s]); dec.reset_log(); dec.run_stage(r2, c2)
            if not r2.any(): cw_R[s] = observable_logical_error(d, c2, bool(obs[s])); continue
        fwd_R[s] = True
    # soft decoding: every forwarded window, every window hard MWPM gets wrong, and a random share phi of the rest
    phi = a.get("phi", 1.0); rs = np.random.default_rng([seed, 77])
    sampled = ~fwd_up & ~err["H"] & (rs.random(n) < phi) if phi < 1 else ~fwd_up & ~err["H"]
    sel = fwd_up | err["H"] | sampled
    dx = dets[:, _G["xdet"]]; rows = np.flatnonzero(sel & dx.any(1))
    ps = {"full": conf}; cells = {}
    for v in ("q1", "q2", "one1"):
        pq, side, lev = Q.apply(qs[v], ux); ps[v] = pq; cells[v] = (side, lev)
    for v in VARIANTS:
        pred = np.zeros(n, bool); pred[rows] = soft_decode(v, dx, ps[v].reshape(n, T * ns)[rows], rows)
        err["S_" + v] = np.where(sel, pred != obs, False)
    if a.get("control"):                                           # constant p_soft = pbar must equal hard decoding
        pred = np.zeros(n, bool); pred[rows] = soft_decode("const", dx, np.full((len(rows), T * ns), info["pbar"]), rows)
        assert ((pred != obs)[sel] == err["H"][sel]).all(), "matched control failed: constant-confidence soft != hard"
    c = {"n": n, "n_zero_syn": int(zero_syn.sum()), "n_fwd_up": int(fwd_up.sum()), "n_fwd_R": int(fwd_R.sum()),
         "x_readouts": n * T * ns, "x_misreads": int(pd["misread_x"].sum()), "x_flagged": int(flags.sum()),
         "x_flag_and_misread": int((flags & pd["misread_x"]).sum()), "x_hard1": int((ux > 0).sum()),
         "n_soft_decoded": int(sel.sum()), "n_sampled": int(sampled.sum())}
    scope = {"all": np.ones(n, bool), "fwd_up": fwd_up, "fwd_R": fwd_R}
    for v, (side, lev) in cells.items():
        nl = max(len(qs[v]["p"][0]), len(qs[v]["p"][1])); key = (side * nl + lev).reshape(n, -1)
        for sc, m in scope.items(): c[f"cells|{v}|{sc}"] = np.bincount(key[m].ravel(), minlength=2 * nl)
    cols = dict(err); cols.update(fwd_up=fwd_up, fwd_R=fwd_R, covwrong_up=cw_up, covwrong_R=cw_R, obs_zero_syn=zero_syn & obs, sampled=sampled)
    anyerr = err["H"] | cw_up | cw_R
    for v in VARIANTS: anyerr |= err["S_" + v]
    mask = np.zeros(n, np.uint16)
    for i, k in enumerate(COLS): mask |= cols[k].astype(np.uint16) << i
    c["rows"] = mask[anyerr]
    return a["i"], c

def merge(tot, c):
    for k, v in c.items():
        if k == "rows": tot.setdefault("rows", []).append(v)
        else: tot[k] = tot.get(k, 0) + v
    return tot

def seed_for(d, i): return zlib.crc32(f"phase9B|{d}|{i}".encode()) & 0x7FFFFFFF   # same true records across models

CHUNK = {5: 5000, 7: 2500, 9: 1000}
PHI = {5: 1.0, 7: 1.0, 9: 0.1}      # share of covered, hard-correct windows that are soft-decoded (weight 1 / phi)

def run_point(d, model, qkind, shots, deadline, workers, target_errors=None, tag=""):
    from multiprocessing import get_context
    fn = os.path.join(ART, "B", f"{model}_d={d}{tag}.json"); ck = os.path.join(CACHE, "B", f"{model}_d={d}{tag}.npz")
    if os.path.exists(fn): log("skip", os.path.basename(fn), "(exists)"); return json.load(open(fn))
    t0 = time.time(); info = setup(d, model, qkind)
    chunk = CHUNK[d]; n_chunks = -(-shots // chunk); tot = {}; done = set(); prev_rt = 0.0
    if os.path.exists(ck):
        z = np.load(ck, allow_pickle=False); meta = json.loads(str(z["meta"]))
        if meta["chunk"] == chunk and meta["qkind"] == qkind:
            done = set(z["done"].tolist()); prev_rt = meta["runtime_s"]
            tot = {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files if k not in ("meta", "done", "rows")}; tot["rows"] = [z["rows"]]
            log(f"resume {model} d={d}: {len(done)} chunks done")
    def save():
        arrs = {k: v for k, v in tot.items() if k != "rows"}
        atomic_npz(ck, meta=json.dumps({"chunk": chunk, "qkind": qkind, "runtime_s": prev_rt + time.time() - t0}), done=np.array(sorted(done)),
                   rows=np.concatenate(tot["rows"]) if tot.get("rows") else np.zeros(0, np.uint16), **arrs)
    todo = [{"i": i, "n": chunk, "seed": seed_for(d, i), "control": i % 50 == 0, "phi": PHI[d]} for i in range(n_chunks) if i not in done]
    stopped = False; last = time.time()
    if todo:
        ctx = get_context("fork")
        with ctx.Pool(workers) as pool:
            for i, c in pool.imap_unordered(worker, todo, chunksize=1):
                merge(tot, c); done.add(i)
                if time.time() - last > 120:
                    save(); last = time.time()
                    rows = np.concatenate(tot["rows"]); nH = int((rows & 1).astype(bool).sum())
                    log(f"  {model} d={d}: {tot['n']} shots, {nH} hard-MWPM errors, {time.time() - t0:.0f}s")
                    if target_errors and nH >= target_errors: stopped = "target"; pool.terminate(); break
                if time.time() - t0 > deadline: stopped = "deadline"; pool.terminate(); break
        save()
    rows = np.concatenate(tot["rows"]) if tot.get("rows") else np.zeros(0, np.uint16)
    res = {"d": d, "p": P_ERR, "model": model, "quantizer_kind": qkind, "n_shots": int(tot["n"]), "shots_requested": shots, "stopped_early": stopped,
           "chunk": chunk, "chunks_done": len(done), "phi": PHI[d], "readout": info, "cols": COLS,
           "counts": {k: v for k, v in tot.items() if k != "rows"}, "rows_hist": {str(int(k)): int(v) for k, v in zip(*np.unique(rows, return_counts=True))},
           "runtime_s": round(prev_rt + time.time() - t0, 1), "workers": workers, "core_hours": round((prev_rt + time.time() - t0) * workers / 3600, 2)}
    atomic_json(fn, res)
    h = res["rows_hist"]; cnt = lambda bit: sum(v for k, v in h.items() if int(k) >> bit & 1)
    log(f"{model} d={d}: {res['n_shots']} shots, errors H={cnt(0)} S_full={cnt(1)} S_q1={cnt(2)} S_q2={cnt(3)} S_one1={cnt(4)}; fwd_up={tot['n_fwd_up'] / tot['n']:.4f} fwd_R={tot['n_fwd_R'] / tot['n']:.4f}; {res['runtime_s']:.0f}s {stopped or ''}")
    return res

SHOTS = {5: 12_000_000, 7: 6_000_000, 9: 12_000_000}
MODELS = ("gauss_f0", "gauss_f0.5", "gauss_f0.85", "trace_T1_50")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", nargs="*", type=int, default=[5, 7, 9]); ap.add_argument("--models", nargs="*", default=list(MODELS))
    ap.add_argument("--shots", type=int, default=None); ap.add_argument("--deadline", type=float, default=900.0)
    ap.add_argument("--workers", type=int, default=44); ap.add_argument("--qkind", default="mi"); ap.add_argument("--tag", default="")
    ap.add_argument("--target-errors", type=int, default=None)
    a = ap.parse_args()
    for d in a.d:
        for model in a.models:
            try: run_point(d, model, a.qkind, a.shots or SHOTS[d], a.deadline, a.workers, a.target_errors, a.tag)
            except Exception:
                traceback.print_exc(); atomic_json(os.path.join(ART, "B", f"{model}_d={d}{a.tag}.error.json"), {"error": traceback.format_exc()})
    log("partB done")
