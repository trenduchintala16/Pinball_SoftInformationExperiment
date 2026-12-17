"""Phase 9 part A (A2-A6): quantized readout confidence in the full decoder, real Ankaa-2 data.

For one data group: split the shots in half by file order; fit everything on one half (readout cluster models,
decision threshold, pairwise-correlation graph weights, quantizer thresholds, level weights) and decode the
other. Decoding is the phase 8 method: PyMatching 2, measurement-error edges re-weighted per shot on the
graph whose weights come from flag correlations (real_soft/partC6_decode.py, reused unchanged).

Edge rule per data group, as validated in phase 8 (not re-chosen here):
  s8  (no resets)   'replace': p_edge = p_soft                     (the paper's rule; reproduced its numbers)
  s8r (with resets) 'combine': p_edge = p_soft (1 - p_other) + p_other (1 - p_soft),
                               p_other = (p_pairwise - mean p_soft) / (1 - 2 mean p_soft)
The other rule is also run for the reference variants.

Signal models for p_soft (misassignment probability of one readout given its analog value):
  plain  two equal-width Gaussians whose midpoint is the stored threshold: 1 / (1 + exp(sep |u|))   [phase 8]
  g2     fitted two-Gaussian mixture along the discriminating axis (own centres, widths, weights)
  tail   fitted mixture with a decay shoulder between the clusters (real_soft/model.py)
  leak   plain, plus the off-axis (second-voltage) cluster as its own level with p = 0.5

Configurations (fit half, evaluated half): 01 = fit on first, evaluate on second (the reported one);
00 and 11 = in-sample, for the train-test difference.

Outputs: artifacts/phase9/A/<key>_<group>.json (summary), cache/phase9/A/<key>_<group>.npz (per-shot
errors, gitignored), artifacts/phase9/A/fits/<key>_<group>_half<h>.json. Resumable: variants already in the
npz are not decoded again.
Usage: partA.py KEY [GROUP ...] [--procs N] [--stage 1|2] [--best SPEC]"""
import os, sys, json, time, traceback
import numpy as np
from sb_common import ROOT, ART, CACHE, atomic_json, atomic_npz, log
import quantizers as Q
from qec import (Group, groups, fit_qubit, stored_threshold, leak_posterior, is_leak_cluster)
from model import resp
import partC6_decode as C6
from multiprocessing import Pool

RULE = {"s8": "replace", "s8r": "combine", "ff": "replace"}
KS = (1, 2, 3, 4)
COMP_POS = (0.15, 0.3, 0.5, 0.75, 1.0, 1.5)       # cluster widths above the threshold
CLIP = (1e-6, 0.4999)

# ---------------------------------------------------------------- fits
def fit_g2(x, h, nmax=300_000, seed=0):
    from sklearn.mixture import GaussianMixture
    rng = np.random.default_rng(seed); x = x.ravel(); h = h.ravel()
    if len(x) > nmax: i = rng.choice(len(x), nmax, replace=False); x, h = x[i], h[i]
    init = np.array([[np.median(x[h == 0])], [np.median(x[h == 1])]])
    g = GaussianMixture(2, covariance_type="full", means_init=init, max_iter=300, tol=1e-6, random_state=0).fit(x[:, None])
    return {"mu": g.means_[:, 0].tolist(), "sd": np.sqrt(g.covariances_[:, 0, 0]).tolist(), "w": g.weights_.tolist()}

def _fit_job(a):
    z, h, anc = a
    f = fit_qubit(z, h, gmm=anc)
    f["g2"] = fit_g2(z.real.astype(float), h)
    return f

def get_half_fits(key, name, half, soft, hard, ancillas, pool):
    fn = os.path.join(ART, "A", "fits", f"{key}_{name}_half{half}.json")
    if os.path.exists(fn): return {int(k): v for k, v in json.load(open(fn)).items()}
    res = pool.map(_fit_job, [(soft[q], hard[q], True) for q in ancillas])
    out = dict(zip(ancillas, res)); atomic_json(fn, {str(q): v for q, v in out.items()})
    return out

# ---------------------------------------------------------------- signal models
def p_models(z, fq):
    """dict model -> p_soft array (same shape as z), plus u (signed distance in widths) and the leak mask."""
    x = z.real.astype(np.float64); u = (x - fq["threshold"]) / fq["width"]; h = u > 0
    out = {"plain": 1 / (1 + np.exp(np.abs(u) * fq["separation_widths"]))}
    g = fq["g2"]
    from scipy.stats import norm
    a0 = g["w"][0] * norm.pdf(x, g["mu"][0], g["sd"][0]); a1 = g["w"][1] * norm.pdf(x, g["mu"][1], g["sd"][1])
    p0 = a0 / np.maximum(a0 + a1, 1e-300); out["g2"] = np.where(h, p0, 1 - p0)
    r = resp(x.ravel(), fq["theta"], fq["w"]).reshape((3,) + x.shape)
    out["tail"] = np.where(h, r[0], r[1] + r[2])          # shoulder = started in 1 and decayed during the readout
    leak = (leak_posterior(z, fq) > 0.5) if is_leak_cluster(fq) else np.zeros(x.shape, bool)
    out["leak"] = np.where(leak, 0.4999, out["plain"])
    return {k: np.clip(v, *CLIP) for k, v in out.items()}, u, leak

# ---------------------------------------------------------------- decoding workers
_S = {}
def _init(E, pw, me, nd):
    _S["me"] = me; _S["m"] = C6.build(E, nd, pw)
    _S["base"] = np.array([e[4] for e in me])

def _work(a):
    det, P, pbar, mode = a                    # det (n, nd) bool; P (n, n_medges) float32
    m = _S["m"]; me = _S["me"]; n = len(det); out = np.zeros(n, np.uint8)
    P = np.clip(P.astype(np.float64), *CLIP)
    if mode == "combine":
        rest = np.clip((_S["base"] - pbar) / (1 - 2 * pbar), 1e-5, 0.45)
        P = rest * (1 - P) + P * (1 - rest)
    W = np.log((1 - P) / P)
    for s in range(n):
        w = W[s]
        for j, (u, v, o, _, _, _) in enumerate(me):
            if v < 0: m.add_boundary_edge(u, fault_ids=o, weight=w[j], merge_strategy="replace")
            else: m.add_edge(u, v, fault_ids=o, weight=w[j], merge_strategy="replace")
        out[s] = m.decode(det[s])[0]
    return out

# ---------------------------------------------------------------- one group
class GroupData:
    def __init__(self, key, name, pool):
        G = Group(key, name); self.G = G; self.key, self.name, self.R = key, name, G.rounds
        n0 = G.shots; half0 = n0 // 2; anc = G.ancillas
        # stored threshold from the first half; drop shots whose hard bits are not the thresholded soft values
        thr = {q: stored_threshold(G.soft[q][:half0].real, G.hard[q][:half0])[0] for q in G.soft}
        bad = np.zeros(n0, bool)
        for q in G.soft: bad |= ((G.soft[q].real > thr[q]) != G.hard[q]).any(1)
        self.n_raw, self.n_mismatched = n0, int(bad.sum())
        self.half = np.where(np.arange(n0) < half0, 0, 1)[~bad]
        keep = ~bad
        self.soft = {q: G.soft[q][keep] for q in anc}; self.hardb = {q: G.hard[q][keep] for q in anc}
        G.soft = {q: v[keep] for q, v in G.soft.items()}; G.hard = {q: v[keep] for q, v in G.hard.items()}; G.shots = int(keep.sum())
        det, obs = G.detectors(); self.det, self.obs = det, obs[:, 0]; self.nd = det.shape[1]
        self.anc = anc
        self.fits = {}
        for h in (0, 1):
            m = self.half == h
            self.fits[h] = get_half_fits(key, name, h, {q: self.soft[q][m] for q in anc}, {q: self.hardb[q][m] for q in anc}, anc, pool)
            for q in anc: self.fits[h][q]["threshold"] = thr[q] if h == 0 else stored_threshold(self.soft[q][m].real, self.hardb[q][m])[0]
        # graph
        nc = C6.noisy(G.circuit); dem = nc.detector_error_model(decompose_errors=True)
        self.E = C6.graph_edges(dem); self.keys = list(self.E)
        src = G.detector_sources(); contains = {}
        for k, s in enumerate(src):
            for qc in s: contains.setdefault(qc, []).append(k)
        obs_rec = set(); n = 0
        for ins in G.circuit.flattened():
            if ins.name == "M": n += len(ins.targets_copy())
            elif ins.name == "OBSERVABLE_INCLUDE": obs_rec |= {G.rec_col[n + t.value] for t in ins.targets_copy()}
        self.me_proto = []; self.missing = 0
        for (q, t), ds in contains.items():
            ds = sorted(ds); k = (ds[0], ds[1] if len(ds) == 2 else -1)
            if k not in self.E: self.missing += 1; continue
            o = {0} if (q, t) in obs_rec else set()
            if bool(o) != self.E[k][1]: self.missing += 1; continue
            self.me_proto.append((k[0], k[1], o, (q, t), self.keys.index(k)))
        self.models = {}

    def fit_side(self, fit_half):
        """Everything fitted on one half: graph weights, per-readout model probabilities for all shots."""
        if fit_half in self.models: return self.models[fit_half]
        m = self.half == fit_half
        pw = C6.pairwise_probs(self.E, self.det[m])
        me = [(u, v, o, qt, float(pw[i]), float(self.E[(u, v)][0])) for (u, v, o, qt, i) in self.me_proto]
        pm, U, LK = {}, {}, {}
        for q in self.anc: pm[q], U[q], LK[q] = p_models(self.soft[q], self.fits[fit_half][q])
        self.models[fit_half] = {"pw": pw, "me": me, "p": pm, "u": U, "leak": LK}
        return self.models[fit_half]

def edge_matrix(M, per_q):
    """per_q: dict q -> (shots, rounds) array -> (shots, n_medges) float32 in measurement-edge order."""
    return np.stack([per_q[q][:, t] for (_, _, _, (q, t), _, _) in M["me"]], 1).astype(np.float32)

def variant_list(key, stage, best):
    """(name, spec). spec: dict(kind, k, model, rule, pos, only_q)."""
    rule = RULE[key]; other = "combine" if rule == "replace" else "replace"
    V = []
    if stage == 1:
        V += [("full", dict(kind="full", model="plain", rule=rule)), ("full_otherrule", dict(kind="full", model="plain", rule=other)),
              ("k0", dict(kind="k0", k=0, model="plain", rule=rule)), ("k0_otherrule", dict(kind="k0", k=0, model="plain", rule=other))]
        for kind in ("udist", "upost", "mi", "oneside"):
            for k in KS: V.append((f"{kind}_k{k}", dict(kind=kind, k=k, model="plain", rule=rule)))
        for pos in COMP_POS: V.append((f"comp_{pos:g}", dict(kind="comp", k=1, pos=pos, model="plain", rule=rule)))
    else:
        for mdl in ("g2", "tail", "leak"):
            V.append((f"full_{mdl}", dict(kind="full", model=mdl, rule=rule)))
            V.append((f"k0_{mdl}", dict(kind="k0", k=0, model=mdl, rule=rule)))   # zero extra bits: one weight per hard-bit value
            for b in best:                                   # e.g. "mi:1", "comp:0.5", "oneside:1"
                kind, arg = b.split(":")
                sp = dict(kind=kind, model=mdl, rule=rule, k=1 if kind == "comp" else int(arg))
                if kind == "comp": sp["pos"] = float(arg)
                V.append((f"{kind}_{arg}_{mdl}", sp))
        for q in (36, 38, 50, 52):
            V.append((f"full_only{q}", dict(kind="full", model="plain", rule=rule, only_q=q)))
            for b in best[:1]:
                kind, arg = b.split(":"); sp = dict(kind=kind, model="plain", rule=rule, k=1 if kind == "comp" else int(arg), only_q=q)
                if kind == "comp": sp["pos"] = float(arg)
                V.append((f"{kind}_{arg}_only{q}", sp))
    return V

INSAMPLE = ("full", "k0", "mi_k1", "mi_k2", "oneside_k1", "udist_k1", "upost_k1") + tuple(f"comp_{p:g}" for p in COMP_POS)

def run_group(key, name, procs, stage, best):
    t0 = time.time()
    fn = os.path.join(ART, "A", f"{key}_{name}.json"); npz = os.path.join(CACHE, "A", f"{key}_{name}.npz")
    res = json.load(open(fn)) if os.path.exists(fn) else {"variants": {}, "quantizers": {}}
    errs = dict(np.load(npz)) if os.path.exists(npz) else {}
    V = variant_list(key, stage, best)
    todo = [(c, vn) for c in ("01", "00", "11") for vn, _ in V if (c == "01" or (stage == 1 and vn in INSAMPLE)) and f"{c}|{vn}" not in errs]
    if not todo and res.get("stage_done", 0) >= stage: log("skip", key, name, "(done)"); return res
    with Pool(procs) as fitpool:
        D = GroupData(key, name, fitpool)
    res.update({"key": key, "group": name, "rounds": D.R, "rule": RULE[key], "shots_raw": D.n_raw, "shots_mismatched_dropped": D.n_mismatched,
                "shots_half0": int((D.half == 0).sum()), "shots_half1": int((D.half == 1).sum()),
                "n_measurement_edges": len(D.me_proto), "n_readouts_without_matching_edge": D.missing})
    lep = lambda e: [float(e.mean()), float(np.sqrt(e.mean() * (1 - e.mean()) / len(e)))]
    vspec = dict(V)
    for cfg in ("01", "00", "11"):
        fh, eh = int(cfg[0]), int(cfg[1]); names = [vn for c, vn in todo if c == cfg]
        need_base = f"{cfg}|hard_circuit" not in errs
        if not names and not need_base: continue
        M = D.fit_side(fh); ev = D.half == eh; ft = D.half == fh
        det_e = D.det[ev]; obs_e = D.obs[ev]
        if need_base:
            errs[f"{cfg}|hard_circuit"] = (C6.build(D.E, D.nd).decode_batch(det_e)[:, 0].astype(bool) != obs_e)
            errs[f"{cfg}|hard_pairwise"] = (C6.build(D.E, D.nd, M["pw"]).decode_batch(det_e)[:, 0].astype(bool) != obs_e)
            errs[f"{cfg}|no_correction"] = obs_e.astype(bool)
        k0q = {q: Q.build("k0", 0, M["u"][q][ft], M["p"][q]["plain"][ft]) for q in D.anc}
        k0p = {q: Q.apply(k0q[q], M["u"][q])[0] for q in D.anc}
        tasks = []; meta = []
        for vn in names:
            sp = vspec[vn]; mdl = sp["model"]; per_q = {}; qinfo = {}
            for q in D.anc:
                fq = D.fits[fh][q]; p = M["p"][q][mdl]; u = M["u"][q]
                lk = M["leak"][q] if mdl == "leak" else None
                if sp.get("only_q") not in (None, q): per_q[q] = k0p[q]; continue
                if sp["kind"] == "full": per_q[q] = p; continue
                qz = Q.build(sp["kind"], sp["k"], u[ft], p[ft], sep=fq["separation_widths"], pos=sp.get("pos"), extra=None if lk is None else lk[ft])
                pq, side, lev = Q.apply(qz, u, lk); per_q[q] = pq
                if cfg == "01":
                    qinfo[str(q)] = {"edges_widths": [e.tolist() for e in qz["edges"]], "level_p": [x.tolist() for x in qz["p"]],
                                     "bits": Q.bit_costs(qz, side[ev], lev[ev]), "model_info_bits": Q.model_info(qz, u[ev], p[ev], None if lk is None else lk[ev])}
            if cfg == "01" and qinfo: res["quantizers"][vn] = qinfo
            P = edge_matrix(M, per_q); pbar = np.clip(P[ft].astype(np.float64), *CLIP).mean(0); Pe = P[ev]
            for i in range(0, len(det_e), 1000): tasks.append((det_e[i:i + 1000], Pe[i:i + 1000], pbar, sp["rule"])); meta.append(vn)
        if tasks:
            with Pool(procs, initializer=_init, initargs=(D.E, M["pw"], M["me"], D.nd)) as pool:
                outs = pool.map(_work, tasks, chunksize=1)
            for vn in names:
                pred = np.concatenate([o for o, mm in zip(outs, meta) if mm == vn]).astype(bool)
                errs[f"{cfg}|{vn}"] = pred != obs_e
        log(key, name, cfg, f"{len(names)} variants decoded", f"{time.time() - t0:.0f}s")
        atomic_npz(npz, **errs)
    for kk, e in errs.items():
        cfg, vn = kk.split("|"); res["variants"].setdefault(vn, {})[cfg] = lep(e)
    res["fits_half0"] = {str(q): {k: D.fits[0][q][k] for k in ("threshold", "width", "separation_widths", "threshold_minus_midpoint_widths", "theta", "w", "g2")} | {"leak_cluster": is_leak_cluster(D.fits[0][q]), "leak_fraction_half1": float(D.fit_side(0)["leak"][q][D.half == 1].mean())} for q in D.anc}
    res["stage_done"] = max(stage, res.get("stage_done", 0)); res.setdefault("runtime_s", {})[str(stage)] = round(time.time() - t0, 1); res["procs"] = procs
    atomic_json(fn, res)
    g = lambda v: res["variants"].get(v, {}).get("01", [float("nan")])[0]
    log(key, name, D.R, "hard", round(g("hard_circuit"), 4), "k0", round(g("k0"), 4), "full", round(g("full"), 4), "mi1", round(g("mi_k1"), 4), "mi2", round(g("mi_k2"), 4),
        "one1", round(g("oneside_k1"), 4), f"{time.time() - t0:.0f}s")
    return res

if __name__ == "__main__":
    a = sys.argv[1:]; procs = 40; stage = 1; best = []
    if "--procs" in a: i = a.index("--procs"); procs = int(a[i + 1]); del a[i:i + 2]
    if "--stage" in a: i = a.index("--stage"); stage = int(a[i + 1]); del a[i:i + 2]
    if "--best" in a: i = a.index("--best"); best = a[i + 1].split(","); del a[i:i + 2]
    key = a[0]; names = a[1:] or [n for n, r in groups(key)]
    for name in names:
        try: run_group(key, name, procs, stage, best)
        except Exception:
            traceback.print_exc(); atomic_json(os.path.join(ART, "A", f"{key}_{name}.error.json"), {"error": traceback.format_exc(), "stage": stage})
    log("partA done", key, "stage", stage)
