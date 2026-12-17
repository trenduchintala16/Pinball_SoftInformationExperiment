"""Phase 8 C1 (logical error probability) and C6 (soft decoding check).
Decoders (all minimum-weight perfect matching, PyMatching 2):
  hard_circuit    : graph from the stim circuit with the paper's noise model (p = 0.03), hard flags
  hard_pairwise   : same graph, edge probabilities re-estimated from flag correlations in the data
  soft_replace    : hard_pairwise graph, measurement-error edges re-weighted per shot (paper's Eq. C1: replace)
  soft_combine    : as above, but the per-shot classification probability is combined with the rest of the edge
  soft_circuit    : per-shot replacement on the circuit-noise graph
Usage: partC6_decode.py [key ...] [--max-shots N] [--procs N]"""
import os, sys, numpy as np, stim, pymatching
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
from multiprocessing import Pool
P_NOISE = 0.03

def noisy(circ, p=P_NOISE):
    out = stim.Circuit(); nq = circ.num_qubits; used = set(); gates = False
    for ins in circ.flattened():
        n = ins.name; tg = ins.targets_copy()
        if n == "TICK":
            if gates:
                idle = [q for q in range(nq) if q not in used]
                if idle: out.append("DEPOLARIZE1", idle, p / 10)
            used, gates = set(), False; out.append(ins); continue
        if n == "CZ":
            out.append(ins); out.append("DEPOLARIZE2", tg, p)
        elif n == "M":
            out.append("M", tg, p); out.append("DEPOLARIZE1", tg, p / 10)
        elif n in ("R", "SQRT_X", "SQRT_X_DAG", "S", "H", "X"):
            out.append(ins); out.append("DEPOLARIZE1", tg, p / 10)
        else:
            out.append(ins); continue
        used |= {t.value for t in tg}; gates = True
    return out

def graph_edges(dem):
    """Decomposed DEM -> dict (u, v) -> [prob, obs_flip]; v = -1 for boundary."""
    E = {}
    for ins in dem.flattened():
        if ins.type != "error": continue
        p = ins.args_copy()[0]; parts, cur = [], []
        for t in ins.targets_copy():
            if t.is_separator(): parts.append(cur); cur = []
            else: cur.append(t)
        parts.append(cur)
        for part in parts:
            d = sorted(t.val for t in part if t.is_relative_detector_id()); o = any(t.is_logical_observable_id() for t in part)
            if len(d) == 0: continue
            k = (d[0], d[1] if len(d) == 2 else -1)
            if k in E:
                if E[k][1] != o: E[k][2] = True      # conflicting observable assignment (kept: first seen)
                E[k][0] = E[k][0] * (1 - p) + p * (1 - E[k][0])
            else: E[k] = [p, o, False]
    return E

def w_of(p): p = np.clip(p, 1e-6, 0.4999); return np.log((1 - p) / p)

def build(E, nd, probs=None):
    m = pymatching.Matching()
    for i, ((u, v), (p, o, _)) in enumerate(E.items()):
        pp = p if probs is None else probs[i]
        if v < 0: m.add_boundary_edge(u, fault_ids={0} if o else set(), weight=float(w_of(pp)), merge_strategy="replace")
        else: m.add_edge(u, v, fault_ids={0} if o else set(), weight=float(w_of(pp)), merge_strategy="replace")
    m.ensure_num_fault_ids(1) if hasattr(m, "ensure_num_fault_ids") else None
    return m

def pairwise_probs(E, det):
    """Pairwise-correlation estimate of each edge probability (p_ij from the covariance of flags i and j,
    boundary edges from the leftover marginal). Estimates are floored at one fifth of the circuit-model
    probability of the same edge: with a floor near zero, sampling noise on weak edges makes some of them
    effectively forbidden and the hard decoder becomes erratic (seen in a first pass)."""
    x = det.astype(np.float64); mean = x.mean(0); n = x.shape[1]
    xx = (x.T @ x) / len(x)
    probs = np.zeros(len(E)); keys = list(E); adj = {i: [] for i in range(n)}
    for i, (u, v) in enumerate(keys):
        if v < 0: continue
        num = 4 * (xx[u, v] - mean[u] * mean[v]); den = 1 - 2 * mean[u] - 2 * mean[v] + 4 * xx[u, v]
        r = 1 - num / den if den > 0 else 1.0
        p = 0.5 - 0.5 * np.sqrt(max(r, 0.0)); p = float(np.clip(p, 0.2 * E[(u, v)][0], 0.45)); probs[i] = p; adj[u].append(p); adj[v].append(p)
    for i, (u, v) in enumerate(keys):
        if v >= 0: continue
        prod = np.prod([1 - 2 * p for p in adj[u]]); probs[i] = float(np.clip(0.5 - 0.5 * (1 - 2 * mean[u]) / prod, 0.2 * E[(u, v)][0], 0.45))
    return probs

_S = {}
def _init(E, probs_pw, medges, nd):
    _S["E"], _S["pw"], _S["me"], _S["nd"] = E, probs_pw, medges, nd
    _S["m_pw"] = build(E, nd, probs_pw); _S["m_c"] = build(E, nd)

def _work(args):
    det, pw_soft, pbar = args            # det (n, nd) bool; pw_soft (n, n_medges) per-shot P(wrong)
    me = _S["me"]; n = len(det); out = np.zeros((3, n), np.uint8)
    for vi, (mk, mode) in enumerate((("m_pw", "replace"), ("m_pw", "combine"), ("m_c", "replace"))):
        m = _S[mk]
        base = np.array([e[4] if mk == "m_pw" else e[5] for e in me])
        rest = np.clip((base - pbar) / (1 - 2 * pbar), 1e-5, 0.45)
        for s in range(n):
            ps = pw_soft[s]
            pe = ps if mode == "replace" else rest * (1 - ps) + ps * (1 - rest)
            w = np.log((1 - pe) / pe)
            for j, (u, v, o, _, _, _) in enumerate(me):
                if v < 0: m.add_boundary_edge(u, fault_ids=o, weight=w[j], merge_strategy="replace")
                else: m.add_edge(u, v, fault_ids=o, weight=w[j], merge_strategy="replace")
            out[vi, s] = m.decode(det[s])[0]
        # restore nothing: every measurement edge is overwritten on the next shot
    return out

def run_group(key, name, max_shots, procs):
    F = Feat(key, name, max_shots); G = F.G; nd = F.det.shape[1]
    nc = noisy(G.circuit); dem = nc.detector_error_model(decompose_errors=True)
    E = graph_edges(dem); keys = list(E)
    res = {"rounds": F.R, "label_in_paper_files_(rounds-1)": F.R - 1, "shots": G.shots, "n_detectors": nd, "n_graph_edges": len(E),
           "n_edges_with_conflicting_observable": int(sum(e[2] for e in E.values())), "observable_mean": float(F.obs.mean())}
    lep = lambda pred: [float((pred != F.obs).mean()), float(np.sqrt((pred != F.obs).mean() * (1 - (pred != F.obs).mean()) / len(pred)))]
    res["no_correction"] = lep(np.zeros(G.shots, bool))
    m_c = build(E, nd); res["hard_circuit"] = lep(m_c.decode_batch(F.det)[:, 0].astype(bool))
    res["hard_circuit_stim_dem_direct"] = lep(pymatching.Matching.from_detector_error_model(dem).decode_batch(F.det)[:, 0].astype(bool))
    pw = pairwise_probs(E, F.det); m_pw = build(E, nd, pw); res["hard_pairwise"] = lep(m_pw.decode_batch(F.det)[:, 0].astype(bool))
    if G.decoder is not None:
        d0 = G.decoder[:, 0]; res["fpga_register_values"] = {str(k): int(v) for k, v in zip(*np.unique(d0, return_counts=True))}
        res["fpga"] = lep(d0 == 1)
    # measurement-error edges: readout (q, t) -> the detectors that contain it
    obs_rec = set()
    n = 0
    for ins in G.circuit.flattened():
        if ins.name == "M": n += len(ins.targets_copy())
        elif ins.name == "OBSERVABLE_INCLUDE": obs_rec |= {G.rec_col[n + t.value] for t in ins.targets_copy()}
    me, cols, missing = [], [], 0
    for (q, t), ds in F.contains.items():
        ds = sorted(ds); k = (ds[0], ds[1] if len(ds) == 2 else -1)
        if k not in E: missing += 1; continue
        o = {0} if (q, t) in obs_rec else set()
        if bool(o) != E[k][1]: missing += 1; continue
        me.append((k[0], k[1], o, (q, t), float(pw[keys.index(k)]), float(E[k][0]))); cols.append(np.clip(F.pw[q][:, t], 1e-6, 0.4999))
    S = np.stack(cols, 1); pbar = S.mean(0)
    res["n_measurement_edges"] = len(me); res["n_readouts_without_matching_edge"] = missing
    res["mean_soft_P(wrong)"] = float(S.mean()); res["mean_pairwise_prob_on_measurement_edges"] = float(np.mean([e[4] for e in me]))
    chunks = [(F.det[i:i + 500], S[i:i + 500], pbar) for i in range(0, G.shots, 500)]
    with Pool(procs, initializer=_init, initargs=(E, pw, me, nd)) as pool:
        outs = pool.map(_work, chunks)
    pred = np.concatenate(outs, 1).astype(bool)
    for i, k in enumerate(("soft_replace", "soft_combine", "soft_circuit")): res[k] = lep(pred[i])
    # paired comparison soft vs hard on the same shots
    a = m_pw.decode_batch(F.det)[:, 0].astype(bool) != F.obs; b = pred[0] != F.obs
    res["paired_hard_pairwise_vs_soft_replace"] = {"hard_wrong_soft_right": int((a & ~b).sum()), "hard_right_soft_wrong": int((~a & b).sum())}
    a = m_c.decode_batch(F.det)[:, 0].astype(bool) != F.obs; b = pred[2] != F.obs
    res["paired_hard_circuit_vs_soft_circuit"] = {"hard_wrong_soft_right": int((a & ~b).sum()), "hard_right_soft_wrong": int((~a & b).sum())}
    return res

if __name__ == "__main__":
    args = sys.argv[1:]; ms = None; procs = 12
    if "--max-shots" in args: i = args.index("--max-shots"); ms = int(args[i + 1]); del args[i:i + 2]
    if "--procs" in args: i = args.index("--procs"); procs = int(args[i + 1]); del args[i:i + 2]
    pub = {}
    def rd(fn):
        try: return {int(l.split()[0]): float(l.split()[1]) for l in open(os.path.join(DATA, fn)).read().strip().split("\n")[1:]}
        except Exception: return {}
    pubs = {"s8": {"hard_circuit": rd("lep_mwpm.txt"), "fpga": rd("lep_fpga.txt"), "soft_replace": rd("lep_mwpm_soft_info_pairwise_correlation_graph.txt"), "belief": rd("lep_belief_matching.txt")},
            "s8r": {"soft_replace": rd("lep_mwpm_soft_info_pairwise_correlation_graph_with_resets.txt")}, "s9": {"hard_circuit": rd("lep_mwpm_stability_9.txt")}, "ff": {}}
    for key in (args or ["s8", "s8r", "ff"]):
        res = {}
        for name, R in groups(key):
            if key == "ff" and R < 4: continue
            try:
                r = run_group(key, name, ms, procs); r["published"] = {k: v.get(R - 1) for k, v in pubs[key].items()}; res[name] = r
                print(key, name, R, {k: r[k][0] for k in ("hard_circuit", "hard_pairwise", "soft_replace", "soft_combine", "soft_circuit") if k in r}, "fpga", r.get("fpga", [None])[0], "pub", r["published"], flush=True)
            except Exception:
                import traceback; traceback.print_exc(); res[name] = {"error": traceback.format_exc()}
            save_json("C", f"C6_decode_{key}" + ("" if ms is None else f"_first{ms}"), res)
