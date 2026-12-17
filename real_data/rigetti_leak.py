"""Phase 7, part D: where does the leakage on the Rigetti Ankaa-2 device come from?

Uses the phase 8 loader, readout fits and leakage classifier (real_soft/qec.py): a readout is called
"leaked" when the posterior of the off-axis third cluster of the qubit's 2-D three-component mixture
exceeds 0.5. One JSON per group in artifacts/phase7/D/<key>_<group>.json, written atomically; resumable.

D2  measurement counts per qubit (stim circuit and HDF5 layout).
D3  leaked share at every round (check qubits) and at the final readout (all qubits) versus run length;
    per-round leakage and return rates from a three-state hidden Markov model (states 0, 1, leaked) whose
    emissions are the three fitted clusters, so that classifier noise does not masquerade as transitions.
D4  conditional onset (after outcome 1 versus 0), lifetime, neighbour effect; reset versus no reset is the
    comparison of the s8 and s8r files in the summary script.

Usage: python rigetti_leak.py            (all groups of s8, s8r, s9)
"""
import json, os, sys, time
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# real_soft/ has its own module named `common`; it must come first on the path, and real_data/common.py is
# deliberately NOT imported here.
sys.path.insert(0, os.path.join(ROOT, "real_soft"))
import numpy as np
import qec
from qec import Feat, fit_qubit, is_leak_cluster, leak_posterior
from common import groups, wilson
assert os.path.dirname(os.path.abspath(sys.modules["common"].__file__)).endswith("real_soft")
ART = os.path.join(ROOT, "artifacts", "phase7")


def log(msg): print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def _jsonable(x):
    if isinstance(x, np.integer): return int(x)
    if isinstance(x, np.floating): return float(x)
    if isinstance(x, np.bool_): return bool(x)
    if isinstance(x, np.ndarray): return x.tolist()
    raise TypeError(type(x))


def atomic_write_json(fn, obj):
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp.{os.getpid()}"
    with open(tmp, "w") as f: json.dump(obj, f, indent=1, default=_jsonable)
    os.replace(tmp, fn)


OUT = os.path.join(ART, "D")
NBLOCK = 10


def comp_dens(z, g):
    """Densities (n, 3) of a readout under the three fitted Gaussian components, ordered (state 0, state 1,
    off-axis). The off-axis component is gmm3['third']; of the other two, the one with the smaller mean
    along the discriminating axis is state 0."""
    X = np.stack([np.real(z).ravel(), np.imag(z).ravel()], 1).astype(np.float64)
    k = g["third"]; others = sorted([i for i in range(3) if i != k], key=lambda i: g["means"][i][0])
    out = []
    for i in others + [k]:
        c = np.array(g["covs"][i]); d = X - np.array(g["means"][i]); ic = np.linalg.inv(c)
        out.append(np.exp(-0.5 * np.einsum("ni,ij,nj->n", d, ic, d)) / (2 * np.pi * np.sqrt(np.linalg.det(c))))
    return np.stack(out, 1)


def hmm_fit(B, n_iter=60, init=None):
    """Baum-Welch with FIXED emissions. B: (shots, R, 3) emission densities. Returns transition matrix T
    (row = from state), initial distribution, and posterior state marginals by round (R, 3)."""
    S, R, K = B.shape
    B = B / B.sum(2, keepdims=True).clip(1e-300)
    T = np.array([[0.69, 0.30, 0.01], [0.30, 0.69, 0.01], [0.1, 0.1, 0.8]]); pi = np.array([0.6, 0.39, 0.01])
    if init is not None: T, pi = init[0].copy(), init[1].copy()
    for _ in range(n_iter):
        al = np.empty((S, R, K)); c = np.empty((S, R))
        a = pi * B[:, 0]; c[:, 0] = a.sum(1); al[:, 0] = a / c[:, :1]
        for t in range(1, R):
            a = (al[:, t - 1] @ T) * B[:, t]; c[:, t] = a.sum(1); al[:, t] = a / c[:, t:t + 1]
        be = np.empty((S, R, K)); be[:, -1] = 1
        for t in range(R - 2, -1, -1):
            be[:, t] = ((be[:, t + 1] * B[:, t + 1]) @ T.T) / c[:, t + 1:t + 2]
        gam = al * be
        xi = np.zeros((K, K))
        for t in range(R - 1):
            xi += np.einsum("si,sj->ij", al[:, t], be[:, t + 1] * B[:, t + 1] / c[:, t + 1:t + 2]) * T
        Tn = xi / xi.sum(1, keepdims=True); pin = gam[:, 0].mean(0)
        done = np.abs(Tn - T).max() < 2e-6
        T, pi = Tn, pin
        if done: break
    return T, pi, gam.mean(0)


def hmm_with_se(B):
    T, pi, marg = hmm_fit(B)
    Ts = np.array([hmm_fit(B[b], n_iter=25, init=(T, pi))[0] for b in np.array_split(np.arange(B.shape[0]), NBLOCK)])
    se = Ts.std(0) / np.sqrt(NBLOCK)
    ratio = Ts[:, 1, 2] / np.maximum(Ts[:, 0, 2], 1e-12)
    return {"T": T, "T_se": se, "pi": pi, "leaked_by_round": marg[:, 2],
            "onset_after_1": [T[1, 2], se[1, 2]], "onset_after_0": [T[0, 2], se[0, 2]],
            "onset_ratio_1_over_0": [T[1, 2] / max(T[0, 2], 1e-12), ratio.std() / np.sqrt(NBLOCK)],
            "onset_ratio_blocks": ratio,
            "stay_leaked": [T[2, 2], se[2, 2]], "return_per_round": [1 - T[2, 2], se[2, 2]],
            "return_to_0": T[2, 0], "return_to_1": T[2, 1]}


def run_lengths_hist(lk, cap=30):
    a = lk.astype(np.int8); pad = np.zeros((a.shape[0], 1), np.int8)
    d = np.diff(np.concatenate([pad, a, pad], 1), axis=1)
    st = np.nonzero(d == 1); en = np.nonzero(d == -1); ln = en[1] - st[1]
    censored = (st[1] == 0) | (en[1] == a.shape[1])            # touches the first or last round
    return {"all": np.bincount(np.minimum(ln, cap), minlength=cap + 1), "uncensored": np.bincount(np.minimum(ln[~censored], cap), minlength=cap + 1)}


def run(key, name):
    F = Feat(key, name); G = F.G; R = F.R
    reset = bool(G.attrs.get("use_resets"))
    out = {"key": key, "group": name, "rounds": R, "reset": reset, "shots": G.shots, "shots_dropped_mismatched": F.n_mismatched_shots,
           "ancillas": G.ancillas, "data_qubits": G.data_qubits}
    # ---- D2
    out["D2"] = {"stim_measurements_per_qubit": {q: G.order.count(q) for q in sorted(G.hard)},
                 "hdf5_hard_columns": {q: int(G.hard[q].shape[1]) for q in sorted(G.hard)},
                 "hdf5_soft_columns": {q: int(G.soft[q].shape[1]) for q in sorted(G.soft)},
                 "soft_dtype": {q: str(G.soft[q].dtype) for q in sorted(G.soft)},
                 "order_matches_measured_qubits_attr": bool(G.order_matches_attr)}
    # two-qubit gates per qubit per round, from the stim circuit
    cz = {q: 0 for q in G.hard}; nm = 0; per_round = None
    for inst in G.circuit.flattened():
        if inst.name == "CZ":
            for t in inst.targets_copy(): cz[G.idx2q[t.value]] += 1
        elif inst.name in ("M", "MR", "MZ"):
            nm += 1
            if nm == 2: per_round = dict(cz)
            if nm == 1: first = dict(cz)
    out["D2"]["cz_total_per_qubit"] = cz
    out["D2"]["cz_per_round_per_qubit"] = {q: per_round[q] - first[q] for q in cz} if per_round else None
    nbrs = {}
    for inst in G.circuit.flattened():
        if inst.name == "CZ":
            t = [G.idx2q[x.value] for x in inst.targets_copy()]
            for a, b in zip(t[::2], t[1::2]): nbrs.setdefault(a, set()).add(b); nbrs.setdefault(b, set()).add(a)
    out["D2"]["cz_partners"] = {q: sorted(v) for q, v in nbrs.items()}
    # ---- D3 / D4 on check qubits
    chk = {}
    for q in G.ancillas:
        fq = F.fits[q]; g = fq.get("gmm3"); e = {"has_cluster": is_leak_cluster(fq)}
        if g: e["cluster"] = {"weight": g["weights"][g["third"]], "across_widths": g["third_across_from_axis_widths"], "along_from_c1_widths": g["third_along_from_c1_widths"],
                              "bic3_minus_bic2": g["bic3"] - g["bic2"]}
        if not e["has_cluster"]: chk[q] = e; continue
        post = F.leak[q]; lk = post > 0.5; h = G.hard[q].astype(bool)
        e["leaked_by_round_thresholded"] = lk.mean(0); e["leaked_by_round_mean_posterior"] = post.mean(0)
        e["final_readout_leaked"] = wilson(int(lk[:, -1].sum()), G.shots)
        e["hard_bit_of_leaked"] = float(h[lk].mean()) if lk.any() else None
        # raw conditional onset: clearly not leaked at r (posterior < 0.1), leaked at r+1 (posterior > 0.5), split by hard outcome at r
        nl = post[:, :-1] < 0.1; on = lk[:, 1:]; on2 = on.copy(); on2[:, :-1] &= lk[:, 2:]; on2[:, -1] = False     # sustained: leaked at r+1 and r+2
        raw = {}
        for nm_, o, sl in (("onset", on, slice(None)), ("sustained_onset", on2, slice(0, R - 2))):
            a1 = (nl & h[:, :-1])[:, sl]; a0 = (nl & ~h[:, :-1])[:, sl]; oo = o[:, sl]
            k1, n1, k0, n0 = int((oo & a1).sum()), int(a1.sum()), int((oo & a0).sum()), int(a0.sum())
            r = (k1 / n1) / max(k0 / n0, 1e-12); se_log = np.sqrt(1 / max(k1, 1) + 1 / max(k0, 1))
            raw[nm_] = {"after_1": wilson(k1, n1), "after_0": wilson(k0, n0), "k1_n1_k0_n0": [k1, n1, k0, n0],
                        "ratio": r, "ratio_ci95": [r * np.exp(-1.96 * se_log), r * np.exp(1.96 * se_log)]}
        e["onset_raw"] = raw
        # raw persistence and lifetime
        e["persistence_raw"] = {"P(leak next | leak now)": float((lk[:, :-1] & lk[:, 1:]).sum() / max(lk[:, :-1].sum(), 1)),
                                "P(leak next | not leak now)": float((~lk[:, :-1] & lk[:, 1:]).sum() / max((~lk[:, :-1]).sum(), 1))}
        e["lifetime_hist_raw"] = run_lengths_hist(lk)
        # three-state hidden Markov model with fixed cluster emissions
        B = comp_dens(G.soft[q], g).reshape(G.shots, R, 3)
        e["hmm"] = hmm_with_se(B)
        # neighbour effect: detection events on every check while q is leaked versus clearly not, matched by round
        nb = {}
        for q2 in F.det_anc:
            D = F.D[q2]
            for lagk in (0, 1, 2):
                num = 0.0; wsum = 0; a_k = a_n = c_k = c_n = 0; var = 0.0
                for t in range(R - lagk):
                    if F.didx[q2][t + lagk] < 0: continue
                    L = lk[:, t]; C = post[:, t] < 0.1
                    if L.sum() < 5 or C.sum() < 5: continue
                    d = D[:, t + lagk].astype(bool)
                    pl, pc = d[L].mean(), d[C].mean(); w = int(L.sum())
                    num += w * (pl - pc); wsum += w; var += w * w * (pl * (1 - pl) / L.sum() + pc * (1 - pc) / C.sum())
                    a_k += int(d[L].sum()); a_n += int(L.sum()); c_k += int(d[C].sum()); c_n += int(C.sum())
                if wsum:
                    nb[f"check{q2}_lag{lagk}"] = {"flag_rate_leaked": a_k / a_n, "flag_rate_not_leaked": c_k / c_n, "n_leaked": a_n,
                                                  "round_matched_difference": num / wsum, "se": float(np.sqrt(var) / wsum)}
        e["neighbour_flags"] = nb
        chk[q] = e
    out["checks"] = chk
    # ---- data qubits: final readout only
    dq = {}
    for q in G.data_qubits:
        fq = fit_qubit(G.soft[q], G.hard[q], gmm=True); g = fq["gmm3"]
        e = {"has_cluster": is_leak_cluster(fq), "cluster": {"weight": g["weights"][g["third"]], "across_widths": g["third_across_from_axis_widths"],
             "along_from_c1_widths": g["third_along_from_c1_widths"], "bic3_minus_bic2": g["bic3"] - g["bic2"], "third_sd": g["third_sd"]},
             "separation_widths": fq["separation_widths"], "across_width": fq["across_width"]}
        if e["has_cluster"]:
            post = leak_posterior(G.soft[q], fq)[:, 0]; lk = post > 0.5
            e["final_readout_leaked"] = wilson(int(lk.sum()), G.shots); e["final_readout_mean_posterior"] = float(post.mean())
            e["hard_bit_of_leaked"] = float(G.hard[q][lk].mean()) if lk.any() else None
            # neighbour effect on the adjacent checks' last detectors
            nb = {}
            for q2 in F.det_anc:
                for back in (0, 1, 2):
                    t = R - 1 - back
                    if F.didx[q2][t] < 0: continue
                    d = F.D[q2][:, t].astype(bool); C = post < 0.1
                    pl, pc = d[lk].mean(), d[C].mean()
                    nb[f"check{q2}_round_last-{back}"] = {"flag_rate_leaked": float(pl), "flag_rate_not_leaked": float(pc), "difference": float(pl - pc),
                                                          "se": float(np.sqrt(pl * (1 - pl) / lk.sum() + pc * (1 - pc) / C.sum())), "adjacent": q2 in out["D2"]["cz_partners"].get(q, [])}
            e["neighbour_flags"] = nb
        # classifier-free check: share of readouts more than 3 across-widths off the axis on either side
        v = F.v[q][:, 0]; e["offaxis_tail_share"] = {"below_-3": float((v < -3).mean()), "above_+3": float((v > 3).mean()), "gaussian_expectation_each": 0.00135}
        dq[q] = e
    out["data"] = dq
    # the same classifier-free tail for check qubits' final readout (matched definition)
    for q in G.ancillas:
        v = F.v[q][:, -1]; out["checks"][q]["offaxis_tail_share_final"] = {"below_-3": float((v < -3).mean()), "above_+3": float((v > 3).mean())}
        v = F.v[q][:, 0]; out["checks"][q]["offaxis_tail_share_first"] = {"below_-3": float((v < -3).mean()), "above_+3": float((v > 3).mean())}
    return out


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    todo = [(k, n) for k in ("s8", "s8r", "s9") for n, _ in groups(k)]
    if len(sys.argv) > 2: todo = [(sys.argv[1], sys.argv[2])]
    for key, name in todo:
        fn = os.path.join(OUT, f"{key}_{name}.json")
        if os.path.exists(fn): continue
        try:
            atomic_write_json(fn, run(key, name)); log(f"wrote {fn}")
        except Exception:
            import traceback
            with open(os.path.join(ROOT, "logs", "phase7", "rigetti_errors.txt"), "a") as f: f.write(f"{key} {name}\n{traceback.format_exc()}\n")
            log(f"FAILED {key} {name}: {traceback.format_exc().splitlines()[-1]}")
