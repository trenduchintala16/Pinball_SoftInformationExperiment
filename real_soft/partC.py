"""Phase 8 C1-C5: flags (detection events) in the real error-correction runs vs readout confidence.
Usage: partC.py [file-key ...]   (default: s8 s8r ff s9).  One JSON per file in artifacts/phase8/C/."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
rng = np.random.default_rng(88)
CONF_BINS = [0, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 99]

def rate(k, n): return [float(k / n) if n else None, int(n)]

def per_group(key, name):
    F = Feat(key, name); G = F.G; R = F.R; anc = G.ancillas; out = {"rounds": R, "shots": G.shots, "utc": G.attrs.get("utc_time_taken")}
    lag = 1 if G.attrs.get("use_resets") else 2        # a readout enters detectors t and t+lag
    out["detector_lag"] = lag
    # ---- C1: detection fraction per round and ancilla
    out["detection_fraction_per_round"] = {q: [float(F.D[q][:, t].mean()) if F.didx[q][t] >= 0 else None for t in range(R)] for q in anc}
    out["detection_fraction_mean"] = float(F.det.mean()); out["observable_mean"] = float(F.obs.mean())
    out["fits"] = {q: {k: F.fits[q][k] for k in ("separation_widths", "threshold_minus_midpoint_widths", "w", "band", "n_hard_soft_disagree", "width")} for q in F.fits}
    out["flag_rate_all_readouts"] = {str(f): {q: float(F.flag[f][q].mean()) for q in anc} for f in FPRS}
    # ---- C2: P(flag) vs lowest confidence among the readouts a detector is built from
    c2 = {}; pooled = {"bins": np.zeros((len(CONF_BINS) - 1, 2)), **{str(f): np.zeros((2, 2)) for f in FPRS}}
    for q in anc:
        ts = [t for t in range(R) if F.didx[q][t] >= 0 and len(F.src[F.didx[q][t]]) == 2]
        d = np.stack([F.D[q][:, t] for t in ts], 1).astype(bool)
        mc = np.stack([np.minimum(F.conf[q][:, t], F.conf[q][:, t - lag]) for t in ts], 1)
        e = {"bins": []}
        b = np.digitize(mc, CONF_BINS) - 1
        for i in range(len(CONF_BINS) - 1):
            m = b == i; e["bins"].append({"min_conf_widths": [CONF_BINS[i], CONF_BINS[i + 1]], "P_flag": rate(d[m].sum(), m.sum())}); pooled["bins"][i] += [d[m].sum(), m.sum()]
        for f in FPRS:
            fl = np.stack([F.flag[f][q][:, t] | F.flag[f][q][:, t - lag] for t in ts], 1)
            a, bb = rate(d[fl].sum(), fl.sum()), rate(d[~fl].sum(), (~fl).sum())
            se = a[0] / bb[0] * np.sqrt((1 - a[0]) / (a[0] * a[1]) + (1 - bb[0]) / (bb[0] * bb[1]))
            e[f"fpr_{f}"] = {"P_flag_given_flagged_readout": a, "P_flag_given_none": bb, "enrichment": a[0] / bb[0], "enrichment_se": float(se), "share_of_detectors_with_flagged_readout": float(fl.mean())}
            pooled[str(f)] += [[d[fl].sum(), fl.sum()], [d[~fl].sum(), (~fl).sum()]]
        c2[q] = e
    e = {"bins": [{"min_conf_widths": [CONF_BINS[i], CONF_BINS[i + 1]], "P_flag": rate(*pooled["bins"][i])} for i in range(len(CONF_BINS) - 1)]}
    for f in FPRS:
        (k1, n1), (k0, n0) = pooled[str(f)]; a, b = k1 / n1, k0 / n0
        e[f"fpr_{f}"] = {"P_flag_given_flagged_readout": [a, int(n1)], "P_flag_given_none": [b, int(n0)], "enrichment": a / b,
                         "enrichment_se": float(a / b * np.sqrt((1 - a) / k1 + (1 - b) / k0)), "share_of_detectors_with_flagged_readout": float(n1 / (n1 + n0))}
    c2["pooled"] = e; out["C2"] = c2
    # ---- C3: pairs of flags sharing one readout (detectors t and t+lag of one ancilla share readout t)
    c3 = {}
    tot = {k: 0.0 for k in ("pairs", "pairs_iso", "ctrl")}; acc = {str(f): {"pair": 0.0, "iso": 0.0, "ctrl": 0.0, "base_k": 0.0, "base_n": 0.0} for f in FPRS}; exc = {"p_pair": [], "p_ind": []}
    for q in anc:
        D = F.D[q]; e = {}
        ts = [t for t in range(R - lag) if F.didx[q][t] >= 0 and F.didx[q][t + lag] >= 0]
        pair = np.stack([(D[:, t] == 1) & (D[:, t + lag] == 1) for t in ts], 1)
        pa = np.stack([D[:, t] == 1 for t in ts], 1); pb = np.stack([D[:, t + lag] == 1 for t in ts], 1)
        p_ind = float((pa.mean(0) * pb.mean(0)).mean()); p_pair = float(pair.mean())
        # isolated: no other flag on this ancilla within the window t-lag .. t+2*lag
        iso = pair.copy()
        for j, t in enumerate(ts):
            for tt in range(max(0, t - lag), min(R, t + 2 * lag + 1)):
                if tt not in (t, t + lag) and F.didx[q][tt] >= 0: iso[:, j] &= D[:, tt] != 1
        # control pairs: same ancilla, detectors t and t+ctrl_lag share no readout; "middle" readout taken at t
        cl = 1 if lag == 2 else 3
        tc = [t for t in range(R - cl) if F.didx[q][t] >= 0 and F.didx[q][t + cl] >= 0]
        ctrl = np.stack([(D[:, t] == 1) & (D[:, t + cl] == 1) for t in tc], 1) if tc else np.array([np.nan])
        e.update({"P_pair": p_pair, "P_pair_if_independent": p_ind, "excess_share_of_pairs": (p_pair - p_ind) / p_pair, "n_pairs": int(pair.sum()), "n_isolated_pairs": int(iso.sum()),
                  "P_control_pair_(no_shared_readout,lag_%d)" % cl: float(ctrl.mean())})
        for f in FPRS:
            fl = np.stack([F.flag[f][q][:, t] for t in ts], 1); base = float(fl.mean())
            s_pair = float(fl[pair].mean()); s_iso = float(fl[iso].mean())
            pi = (p_pair - p_ind) / p_pair
            # shared-readout flagged share among the pairs in excess of coincidence; coincidental pairs assumed to carry
            # the flagged share seen in non-pairs with exactly-one or zero flags (base rate among non-pair detectors)
            s_bg = float(fl[~pair].mean())
            caught = (s_pair - (1 - pi) * s_bg) / pi
            e[f"fpr_{f}"] = {"shared_readout_flagged_share_all_pairs": s_pair, "among_isolated_pairs": s_iso, "base_flag_rate_non_pairs": s_bg,
                             "caught_share_coincidence_corrected": caught, "f_hard_estimate_raw": 1 - s_pair, "f_hard_estimate_isolated": 1 - s_iso, "f_hard_estimate_corrected": 1 - caught}
            a = acc[str(f)]; a["pair"] += fl[pair].sum(); a["iso"] += fl[iso].sum(); a["base_k"] += fl[~pair].sum(); a["base_n"] += (~pair).sum()
        tot["pairs"] += pair.sum(); tot["pairs_iso"] += iso.sum(); exc["p_pair"].append(p_pair); exc["p_ind"].append(p_ind)
        c3[q] = e
    pi = (np.mean(exc["p_pair"]) - np.mean(exc["p_ind"])) / np.mean(exc["p_pair"]); e = {"n_pairs": int(tot["pairs"]), "n_isolated_pairs": int(tot["pairs_iso"]), "excess_share_of_pairs": float(pi)}
    for f in FPRS:
        a = acc[str(f)]; s_pair = a["pair"] / tot["pairs"]; s_iso = a["iso"] / tot["pairs_iso"]; s_bg = a["base_k"] / a["base_n"]; caught = (s_pair - (1 - pi) * s_bg) / pi
        e[f"fpr_{f}"] = {"f_hard_estimate_raw": float(1 - s_pair), "f_hard_estimate_isolated": float(1 - s_iso), "f_hard_estimate_corrected": float(1 - caught), "base_flag_rate_non_pairs": float(s_bg)}
    c3["pooled"] = e; out["C3"] = c3
    # ---- C4: inferred type of each flag from the readouts it is built from
    c4 = {}; pool = np.zeros((2, 4))
    for q in anc:
        ts = [t for t in range(R) if F.didx[q][t] >= 0 and len(F.src[F.didx[q][t]]) == 2]
        d = np.stack([F.D[q][:, t] for t in ts], 1).astype(bool)
        lk = np.stack([(F.leak[q][:, t] > 0.5) | (F.leak[q][:, t - lag] > 0.5) | (F.leak[q][:, t - 1] > 0.5) for t in ts], 1)
        bd = np.stack([F.flag[0.03][q][:, t] | F.flag[0.03][q][:, t - lag] for t in ts], 1) & ~lk
        ru = np.stack([np.maximum(F.rU[q][:, t], F.rU[q][:, t - lag]) for t in ts], 1)
        # "decay-like": outside the borderline band, but a readout sits on the between-cluster shoulder
        # (shoulder responsibility above 0.2). The shoulder never reaches responsibility 0.5 on these qubits.
        dc = (ru > 0.2) & ~lk & ~bd
        cf = ~(lk | dc | bd)
        cats = {"leakage_like": lk, "decay_like_(shoulder_outside_band)": dc, "borderline_(FPR3%_band)": bd, "confident_on_all_readouts": cf}
        e = {}
        for i, (k, m) in enumerate(cats.items()):
            e[k] = {"share_of_flags": float(m[d].mean()), "share_of_non_flags": float(m[~d].mean()), "P_flag_in_category": float(d[m].mean()) if m.sum() else None, "n_flags": int(m[d].sum())}
            pool[0, i] += m[d].sum(); pool[1, i] += m[~d].sum()
        e["has_leak_cluster"] = is_leak_cluster(F.fits[q])
        e["borderline_flags_expected_shoulder_share"] = float(ru[bd & d].mean()) if (bd & d).sum() else None
        e["max_shoulder_responsibility_seen"] = float(ru.max())
        c4[q] = e
    c4["pooled"] = {k: {"share_of_flags": float(pool[0, i] / pool[0].sum()), "share_of_non_flags": float(pool[1, i] / pool[1].sum()),
                        "P_flag_in_category": float(pool[0, i] / (pool[0, i] + pool[1, i])) if pool[0, i] + pool[1, i] else None} for i, k in enumerate(cats)}
    out["C4"] = c4
    # ---- C5: time structure
    c5 = {}
    nb = 20 if G.shots >= 20000 else 4; blocks = np.array_split(np.arange(G.shots), nb)
    for q in anc + G.data_qubits:
        fq = F.fits[q]; mu0, s0, mu1, s1 = fq["theta"]; x = G.soft[q].real; y = G.soft[q].imag; sb = fq["width"]
        c0 = [float(np.mean(x[b][np.abs(x[b] - mu0) < 1.5 * s0])) for b in blocks]; c1 = [float(np.mean(x[b][np.abs(x[b] - mu1) < 1.5 * s1])) for b in blocks]
        ya = [float(np.median(y[b])) for b in blocks]
        e = {"centre0_by_shot_block": c0, "centre1_by_shot_block": c1, "drift_range_widths_centre0": float(np.ptp(c0) / sb), "drift_range_widths_centre1": float(np.ptp(c1) / sb),
             "across_median_drift_range_widths": float(np.ptp(ya) / np.mean(fq["across_width"])),
             "block_se_widths": float(1 / np.sqrt(0.4 * len(blocks[0]) * x.shape[1]))}
        if q in anc:
            e["centre0_by_round_widths_from_fit"] = [float((np.mean(x[:, t][np.abs(x[:, t] - mu0) < 1.5 * s0]) - mu0) / sb) for t in range(R)]
            e["centre1_by_round_widths_from_fit"] = [float((np.mean(x[:, t][np.abs(x[:, t] - mu1) < 1.5 * s1]) - mu1) / sb) for t in range(R)]
            e["across_median_by_round_widths"] = [float(np.median(F.v[q][:, t])) for t in range(R)]
            e["leak_like_population_by_round"] = [float((F.leak[q][:, t] > 0.5).mean()) for t in range(R)]
            e["flag_band_population_by_round_fpr0.03"] = [float(F.flag[0.03][q][:, t].mean()) for t in range(R)]
            # runs: consecutive rounds low-confidence (same parity class and adjacent), vs shuffling shots independently per round
            fl = F.flag[0.03][q]; lk = F.leak[q] > 0.5
            def runs(a, l): return float((a[:, :-l] & a[:, l:]).mean())
            def null(a, l, n=20):
                v = []
                for _ in range(n):
                    b = np.stack([a[rng.permutation(a.shape[0]), t] for t in range(a.shape[1])], 1); v.append(runs(b, l))
                return float(np.mean(v)), float(np.std(v))
            e["consecutive_low_conf"] = {f"lag{l}": {"observed": runs(fl, l), "shuffled_mean_sd": null(fl, l)} for l in (1, 2)}
            e["consecutive_leak_like"] = {f"lag{l}": {"observed": runs(lk, l), "shuffled_mean_sd": null(lk, l, 10), "P(leak_next|leak_now)": float((lk[:, :-l] & lk[:, l:]).sum() / max(lk[:, :-l].sum(), 1)), "P(leak)": float(lk.mean())} for l in (1, 2)}
        c5[q] = e
    # several qubits degrading together: count of low-confidence ancilla readouts per shot-round vs independent shuffle
    fl = np.stack([F.flag[0.03][q] for q in anc], 2); cnt = fl.sum(2)
    obs = np.bincount(cnt.ravel(), minlength=len(anc) + 1) / cnt.size
    sh = np.stack([F.flag[0.03][q][rng.permutation(G.shots)] for q in anc], 2).sum(2); nul = np.bincount(sh.ravel(), minlength=len(anc) + 1) / sh.size
    pershot = fl.sum((1, 2)); ps = np.stack([F.flag[0.03][q][rng.permutation(G.shots)] for q in anc], 2).sum((1, 2))
    c5["multi_qubit"] = {"share_of_rounds_with_k_low_conf_ancillas": obs.tolist(), "shuffled": nul.tolist(),
                         "per_shot_low_conf_count_mean_var": [float(pershot.mean()), float(pershot.var())], "per_shot_shuffled_mean_var": [float(ps.mean()), float(ps.var())],
                         "shots_above_shuffled_99.99pct": int((pershot > np.quantile(ps, 0.9999)).sum()), "expected": float(G.shots * 1e-4)}
    # hard/soft disagreement blocks
    dis = {}
    for q in anc + G.data_qubits:
        bad = ((G.soft[q].real > F.fits[q]["threshold"]) != G.hard[q]).any(1)
        if bad.sum(): dis[q] = {"n_shots": int(bad.sum()), "first_shot": int(np.where(bad)[0].min()), "last_shot": int(np.where(bad)[0].max())}
    c5["hard_soft_disagreement"] = dis
    out["C5"] = c5
    return out

if __name__ == "__main__":
    keys = sys.argv[1:] or ["s8", "s8r", "ff", "s9"]
    for key in keys:
        res = {}
        for name, R in groups(key):
            if key == "ff" and R < 4: continue
            try:
                res[name] = per_group(key, name); print(key, name, R, "det frac %.4f" % res[name]["detection_fraction_mean"], "enrich1%% %.3f" % res[name]["C2"]["pooled"]["fpr_0.01"]["enrichment"], flush=True)
            except Exception:
                import traceback; traceback.print_exc(); res[name] = {"error": traceback.format_exc()}
        save_json("C", f"C1_C5_{key}", res)
