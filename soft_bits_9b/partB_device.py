"""Phase 9b part B: one simulated point matched to the phase 8 experiment as closely as existing code allows.

Same code, size and rounds as the device runs: the device's own stability-8 circuits (2x2 patch, 4 check qubits,
no resets, the 12 run lengths 4..26 of the `s8` family), read from the phase 8 data files. Noise: the paper's
circuit noise model as used by the phase 8 hard decoder (real_soft/partC6_decode.noisy, p = 0.03), except that
the readout flips are produced by the phase 9 Gaussian readout model, with each qubit's own readout error
(phase 8 fit, mean of the two misread directions) and one f parameter chosen so that, at the device's median
readout error, the share of misreads not flagged at a 1% false-alarm rate equals the device's 0.855.
Decoders on the same shots: hard MWPM on the graph of the true simulated noise (each qubit's own readout
error); hard MWPM on the paper's graph (uniform 3% readout flip, the device's hard baseline); soft MWPM, full
precision and 1 symmetric MI bit, by per-shot re-weighting of every readout edge (rule 'combine', as in the
phase 9 simulation). Writes artifacts/phase9b/partB/device_matched.json.
Usage: partB_device.py [--shots 100000] [--workers 12]"""
import argparse, os, sys, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "real_soft")); sys.path.insert(0, HERE)
import stim
from scipy.stats import norm
import sweep9b as S
B, Q = S.B, S.Q
PRED = json.load(open(os.path.join(S.ART, "predictions.json")))["design_fixed_before_running"]["device_numbers_used"]
QERR = {int(k): v for k, v in PRED["readout_error_per_qubit_s8"].items() if k != "source"}
Q_MED = PRED["median_readout_error"]["all_8_qubits"]; FHARD_DEV = PRED["f_hard_at_1pct_false_alarms"]["qubit_50_known_states"]
P_NOISE = 0.03

def measured_f_hard(q, f, fpr=0.01):
    """Share of misreads not flagged when a share fpr of correct readouts is flagged (flag = closest to the cut)."""
    mu = -norm.ppf(q); t = mu + norm.ppf(q + fpr * (1 - q)); A = (q - norm.cdf(-t - mu)) / q
    return 1 - ((1 - f) * A + f * fpr)

def solve_f(q, target):
    mu = -norm.ppf(q); t = mu + norm.ppf(q + 0.01 * (1 - q)); A = (q - norm.cdf(-t - mu)) / q
    return float(np.clip((A - (1 - target)) / (A - 0.01), 0, 1))

def rewrite_m(circ, arg_of):
    """Copy of a flattened circuit with every M replaced by one M per target with flip argument arg_of(index) (None = no argument)."""
    out = stim.Circuit()
    for ins in circ.flattened():
        if ins.name == "M":
            for t in ins.targets_copy():
                a = arg_of(t.value)
                if a is None: out.append("M", [t])
                else: out.append("M", [t], a)
        else: out.append(ins)
    return out

def run_group(a):
    name, R, n, f, seed = a
    import pymatching
    from common import Group
    import partC6_decode as C6
    G = Group("s8", name, max_shots=2); nc = C6.noisy(G.circuit, P_NOISE)
    clean = rewrite_m(nc, lambda i: None); true_circ = rewrite_m(nc, lambda i: QERR[G.idx2q[i]])
    assert clean.num_measurements == len(G.order)
    rng = np.random.default_rng(seed)
    true = clean.compile_sampler(seed=seed).sample(n).astype(np.uint8); M = true.shape[1]
    ros = {q: S.GaussQ(QERR[q], f) for q in QERR}; cal = {q: B.build_quantizers(ros[q], "mi") for q in QERR}
    z = np.zeros(true.shape, np.float32)
    for q in QERR:
        cols = [j for j, qq in enumerate(G.order) if qq == q]; z[:, cols] = ros[q].draw(true[:, cols], rng)[0]
    hard = true ^ (z < 0).astype(np.uint8)
    dets, obs = clean.compile_m2d_converter().convert(measurements=hard.astype(bool), separate_observables=True); obs = obs[:, 0].astype(bool)
    dem = true_circ.detector_error_model(decompose_errors=True); E = C6.graph_edges(dem); nd = dets.shape[1]
    errH = C6.build(E, nd).decode_batch(dets)[:, 0].astype(bool) != obs
    E3 = C6.graph_edges(nc.detector_error_model(decompose_errors=True)); errH3 = C6.build(E3, nd).decode_batch(dets)[:, 0].astype(bool) != obs
    # readout -> edge
    contains = {}; obs_rec = set(); m = 0; k = 0
    for ins in clean.flattened():
        if ins.name == "M": m += len(ins.targets_copy())
        elif ins.name == "DETECTOR":
            for t in ins.targets_copy():
                if t.is_measurement_record_target: contains.setdefault(m + t.value, []).append(k)
            k += 1
        elif ins.name == "OBSERVABLE_INCLUDE": obs_rec |= {m + t.value for t in ins.targets_copy()}
    me = []; missing = 0
    for j in range(M):
        ds = sorted(contains.get(j, []))
        if len(ds) not in (1, 2): missing += 1; continue
        key = (ds[0], ds[1] if len(ds) == 2 else -1)
        if key not in E or bool(j in obs_rec) != E[key][1]: missing += 1; continue
        me.append((j, key[0], key[1], {0} if j in obs_rec else set(), E[key][0]))
    J = np.array([e[0] for e in me]); base = np.array([e[4] for e in me]); qj = [G.order[j] for j in J]
    pbar = np.array([cal[q][1]["pbar"] for q in qj]); rest = np.clip((base - pbar) / (1 - 2 * pbar), 1e-5, 0.45)
    pfull = np.zeros((n, len(J))); pq1 = np.zeros((n, len(J))); border = np.zeros((n, len(J)), bool)
    for c, (j, q) in enumerate(zip(J, qj)):
        az = np.abs(z[:, j].astype(np.float64)); pfull[:, c] = ros[q].p_mis(az)
        u = np.where(hard[:, j] == 1, 1.0, -1.0) * az; pq1[:, c], _, lev = Q.apply(cal[q][0]["q1"], u); border[:, c] = lev == 0
    def soft(Pm, rows):
        mt = C6.build(E, nd); cur = np.full(len(J), np.nan); out = np.zeros(len(rows), bool)
        Pm = np.clip(Pm, 1e-7, 0.4999); pe = rest * (1 - Pm) + Pm * (1 - rest); W = np.log((1 - pe) / pe)
        for i, s in enumerate(rows):
            w = W[i]
            for c in np.flatnonzero(w != cur):
                _, u_, v_, o, _ = me[c]
                if v_ < 0: mt.add_boundary_edge(u_, fault_ids=o, weight=w[c], merge_strategy="replace")
                else: mt.add_edge(u_, v_, fault_ids=o, weight=w[c], merge_strategy="replace")
            cur[:] = w; out[i] = mt.decode(dets[s])[0]
        return out
    allr = np.arange(n); nc_ = min(n, 3000)
    ctrl = soft(np.tile(pbar, (nc_, 1)), allr[:nc_]) != obs[:nc_]
    control_mismatch = int((ctrl != errH[:nc_]).sum())
    errF = soft(pfull, allr) != obs; errQ = soft(pq1, allr) != obs
    anc = np.array([q in (36, 38, 50, 52) for q in qj])
    t22 = lambda a_, b_: [int((a_ & ~b_).sum()), int((~a_ & b_).sum())]
    return {"group": name, "rounds": R, "shots": n, "n_readouts": M, "n_readout_edges": len(me), "readouts_without_edge": missing, "control_mismatch_shots_of_3000": control_mismatch,
            "hard_true_graph": int(errH.sum()), "hard_paper_graph_3pct": int(errH3.sum()), "soft_full": int(errF.sum()), "soft_q1": int(errQ.sum()),
            "hardtrue_vs_full": t22(errH, errF), "hardtrue_vs_q1": t22(errH, errQ), "hard3_vs_full": t22(errH3, errF), "hard3_vs_q1": t22(errH3, errQ), "hard3_vs_hardtrue": t22(errH3, errH),
            "misread_rate": float((hard != true).mean()), "borderline_share_check_qubits": float(border[:, anc].mean()), "detection_rate": float(dets.mean())}

def pooled(res, a, b, key, nb=10000, seed=3):
    """Relative gain (errors a - errors b) / errors a pooled over groups, with a paired Poisson bootstrap over shots."""
    A = np.array([r[a] for r in res], float); n10 = np.array([r[key][0] for r in res], float); n01 = np.array([r[key][1] for r in res], float)
    both = A - n10; rng = np.random.default_rng(seed)
    b10 = rng.poisson(n10, (nb, len(res))).sum(1); b01 = rng.poisson(n01, (nb, len(res))).sum(1); bb = rng.poisson(both, (nb, len(res))).sum(1)
    rel = (b10 - b01) / (bb + b10); g = (n10.sum() - n01.sum()) / A.sum()
    return {"gain": float(g), "ci": [float(np.percentile(rel, 2.5)), float(np.percentile(rel, 97.5))], "a_wrong_b_right": float(n10.sum()), "a_right_b_wrong": float(n01.sum())}

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--shots", type=int, default=100_000); ap.add_argument("--workers", type=int, default=12); a = ap.parse_args()
    fn = os.path.join(S.ART, "partB", "device_matched.json")
    if os.path.exists(fn): print("skip", fn); sys.exit(0)
    from common import groups
    f = solve_f(Q_MED, FHARD_DEV); t0 = time.time()
    from multiprocessing import get_context
    jobs = [(name, R, a.shots, f, 91000 + R) for name, R in groups("s8")]
    with get_context("fork").Pool(min(a.workers, len(jobs))) as p: res = p.map(run_group, jobs, chunksize=1)
    tot = sum(r["shots"] for r in res)
    out = {"what": __doc__.split("\n\n")[1], "family": "s8 (no resets)", "rounds": [r["rounds"] for r in res], "shots_per_run_length": a.shots, "noise_p": P_NOISE,
           "readout_error_per_qubit": QERR, "f_parameter": f, "f_solved_for": {"readout_error": Q_MED, "measured_f_hard_at_1pct": FHARD_DEV},
           "measured_f_hard_at_1pct_per_qubit": {q: measured_f_hard(QERR[q], f) for q in QERR}, "measured_f_hard_at_3pct_per_qubit": {q: measured_f_hard(QERR[q], f, 0.03) for q in QERR},
           "per_group": res,
           "pooled": {"hard_lep": sum(r["hard_true_graph"] for r in res) / tot, "hard_paper_graph_lep": sum(r["hard_paper_graph_3pct"] for r in res) / tot,
                      "soft_full_lep": sum(r["soft_full"] for r in res) / tot, "soft_q1_lep": sum(r["soft_q1"] for r in res) / tot,
                      **pooled(res, "hard_true_graph", "soft_full", "hardtrue_vs_full"),
                      "one_bit": pooled(res, "hard_true_graph", "soft_q1", "hardtrue_vs_q1"),
                      "vs_paper_graph_hard": pooled(res, "hard_paper_graph_3pct", "soft_full", "hard3_vs_full"),
                      "one_bit_vs_paper_graph_hard": pooled(res, "hard_paper_graph_3pct", "soft_q1", "hard3_vs_q1"),
                      "borderline_share_check_qubits": float(np.mean([r["borderline_share_check_qubits"] for r in res])), "misread_rate": float(np.mean([r["misread_rate"] for r in res]))},
           "device": {"hard_lep": 0.2435, "soft_lep": 0.2221, "gain": PRED["real_soft_gain_s8"]["value"], "ci": PRED["real_soft_gain_s8"]["ci95"], "borderline_share": PRED["borderline_share_1bit"]},
           "runtime_s": round(time.time() - t0, 1)}
    S.atomic_json(fn, out)
    print(json.dumps({k: v for k, v in out.items() if k != "per_group"}, indent=1, default=float))
    for r in res: print({k: r[k] for k in ("rounds", "hard_true_graph", "hard_paper_graph_3pct", "soft_full", "soft_q1", "control_mismatch_shots_of_3000", "readouts_without_edge", "n_readout_edges", "n_readouts")})
