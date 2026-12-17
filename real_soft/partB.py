"""Phase 8 B: qubit-50 calibration with known prepared states (the only labelled data in the record).
B1 clusters + confusion matrix, B2 f_hard at matched FPR, B3 error types, T1, double measurement.
Outputs artifacts/phase8/B/*.json and plots."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from model import *
from scipy.optimize import curve_fit
from scipy.stats import ks_2samp, norm, kurtosis
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C0, C1, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
os.makedirs(PLOTS, exist_ok=True)
rng = np.random.default_rng(8)
Q = 50
with open_file("ff") as f:
    r = f["reference_data"]
    ld = lambda p: (r[p + "/result/soft_measurements/50"][:], r[p + "/result/hard_measurements/50"][:])
    z0, h0 = ld("measurement_fidelity/zeros"); z1, h1 = ld("measurement_fidelity/ones")
    dz0, dh0 = ld("double_measurement/zeros"); dz1, dh1 = ld("double_measurement/ones")
    delays = sorted([(float(r[f"delays/{k}/result"].attrs["delay"]), *ld(f"delays/{k}")) for k in r["delays"]], key=lambda t: t[0])
z0, h0, z1, h1 = z0[:, 0], h0[:, 0], z1[:, 0], h1[:, 0]

# ---------- stored threshold ----------
allz = np.r_[z0, z1, dz0.ravel(), dz1.ravel()]; allh = np.r_[h0, h1, dh0.ravel(), dh1.ravel()]
c_thr = float((allz.real[allh == 0].max() + allz.real[allh == 1].min()) / 2)
assert ((allz.real > c_thr) == allh).all()

# ---------- B1: clusters ----------
# Pooled calibration set for the fit: measurement_fidelity plus the first reading of double_measurement
# (same preparation), 20,000 shots per prepared state. Headline numbers use measurement_fidelity only
# and the pooled set is reported next to them.
P0 = np.r_[z0, dz0[:, 0]]; P1 = np.r_[z1, dz1[:, 0]]; H0 = np.r_[h0, dh0[:, 0]]; H1 = np.r_[h1, dh1[:, 0]]
fit = fit_labeled(P0.real.astype(float), P1.real.astype(float))
mu0, s0, mu1, s1 = fit["theta"]; sbar = (s0 + s1) / 2
def core(z, mu, s):   # trimmed 2-D core statistics within 1.5 widths along the axis
    m = np.abs(z.real - mu) < 1.5 * s; X = xy(z[m]); return X.mean(0), np.cov(X.T), int(m.sum())
m0c, cov0, n0c = core(P0, mu0, s0); m1c, cov1, n1c = core(P1, mu1, s1)
im0, im1 = float(np.median(P0.imag[np.abs(P0.real - mu0) < 1.5 * s0])), float(np.median(P1.imag[np.abs(P1.real - mu1) < 1.5 * s1]))
def robust_sd(v): return float(1.4826 * np.median(np.abs(v - np.median(v))))
sy0 = robust_sd(P0.imag[np.abs(P0.real - mu0) < 1.5 * s0]); sy1 = robust_sd(P1.imag[np.abs(P1.real - mu1) < 1.5 * s1])
B1 = {"qubit": Q, "data": "ff reference_data (2024-07-17)", "stored_threshold_real": c_thr,
      "cluster0": {"centre_along": mu0, "width_along": s0, "centre_across": im0, "width_across": sy0},
      "cluster1": {"centre_along": mu1, "width_along": s1, "centre_across": im1, "width_across": sy1},
      "separation": mu1 - mu0, "separation_in_widths": (mu1 - mu0) / sbar,
      "midpoint": (mu0 + mu1) / 2, "threshold_minus_midpoint_in_widths": (c_thr - (mu0 + mu1) / 2) / sbar,
      "gaussian_overlap_error_at_stored_threshold": {"prep0_read1": float(norm.sf((c_thr - mu0) / s0)), "prep1_read0": float(norm.cdf((c_thr - mu1) / s1))},
      "mixture_weights_prepared0_(G0,G1,between)": fit["w_prep0"], "mixture_weights_prepared1_(G0,G1,between)": fit["w_prep1"]}
def cm(ha, hb): return {"P(M=0|S=0)": float(1 - ha.mean()), "P(M=1|S=0)": float(ha.mean()), "P(M=0|S=1)": float(1 - hb.mean()), "P(M=1|S=1)": float(hb.mean())}
B1["confusion_measurement_fidelity_10k"] = cm(h0, h1)
B1["confusion_pooled_with_double_first_reading_20k"] = cm(H0, H1)
B1["confusion_double_measurement_first_reading_10k"] = cm(dh0[:, 0], dh1[:, 0])
B1["assignment_error"] = {"prep0_read1": wilson(int(h0.sum()), len(h0)), "prep1_read0": wilson(int((1 - h1).sum()), len(h1)),
                          "assignment_fidelity_1-(e0+e1)/2": float(1 - (h0.mean() + 1 - h1.mean()) / 2)}
import csv
try:
    rows = list(csv.reader(open(os.path.join(DATA, "figS4d_t1_time_fitting.csv"))))[1:]
    pub = [(float(a[1]), float(a[2].split("+/-")[0])) for a in rows]
except Exception as e: pub = []
mine = [(d * 1e6, float(h.mean())) for d, z, h in delays]
B1["figS4d_check_excited_population_vs_delay"] = {"published_csv": pub, "recomputed_from_hard_bits": mine,
      "max_abs_difference": float(max(abs(a[1] - b[1]) for a, b in zip(pub, mine))) if pub else None}
B1["figS4e_note"] = ("The paper gives Fig. S4e only as a plot; no numeric values in the text or in the Zenodo text files. "
                     "The matrix above is recomputed from the same shots. Indirect check: the published Fig. S4d point at zero delay "
                     "(0.9491) equals P(M=1|S=1) from delays/delay_0, and measurement_fidelity gives %.4f." % h1.mean())
# T1 fit
t = np.array([d for d, _, _ in delays]) * 1e6; p1 = np.array([h.mean() for _, _, h in delays]); e1 = np.sqrt(p1 * (1 - p1) / 1e4)
(pA, pT, pB), pc = curve_fit(lambda t, A, T, B: A * np.exp(-t / T) + B, t, p1, p0=[0.87, 13, 0.08], sigma=e1, absolute_sigma=True)
(qA, qT), qc = curve_fit(lambda t, A, T: A * np.exp(-t / T) + h0.mean(), t, p1, p0=[0.9, 13], sigma=e1, absolute_sigma=True)
B1["T1_fit_us"] = {"free_offset": {"A": pA, "T1": pT, "B": pB, "T1_err": float(np.sqrt(pc[1, 1]))},
                   "offset_fixed_to_P(read1|prep0)": {"A": qA, "T1": qT, "T1_err": float(np.sqrt(qc[1, 1]))},
                   "paper": "A=0.87+-0.05, T1=13+-1 us, B=0.08+-0.05", "note": "delays span only 0 to 9.6 us, so T1 and the offset are strongly correlated"}
save_json("B", "B1_clusters_q50", B1)

# ---------- B2: f_hard at matched FPR ----------
def analyse(za, ha, zb, hb, tag):
    """za/ha prepared 0, zb/hb prepared 1."""
    x = np.r_[za.real, zb.real].astype(float); y = np.r_[za.imag, zb.imag].astype(float)
    prep = np.r_[np.zeros(len(za), int), np.ones(len(zb), int)]; hard = np.r_[ha, hb].astype(int)
    wrong = hard != prep
    # score 1 (primary): posterior of the other state, two Gaussians of common width, equal priors (LDA as in the paper)
    llr = (x - (mu0 + mu1) / 2) * (mu1 - mu0) / sbar ** 2
    p1 = 1 / (1 + np.exp(-llr)); score_lda = np.where(hard == 1, 1 - p1, p1)
    # score 2: distance to the stored threshold (what a comparator pair would implement); same ranking up to the offset
    score_thr = -np.abs(x - c_thr)
    # score 3: posterior of the other prepared state under the full mixture (includes the between shoulder)
    d0 = fit["w_prep0"] @ comps(x, fit["theta"]); d1 = fit["w_prep1"] @ comps(x, fit["theta"])
    pm1 = d1 / (d0 + d1); score_mix = np.where(hard == 1, 1 - pm1, pm1)
    # preparation-like responsibility: prepared-s shot sitting in the Gaussian of the other state
    R0 = resp(x, fit["theta"], fit["w_prep0"]); R1 = resp(x, fit["theta"], fit["w_prep1"])
    r_prep = np.where(prep == 0, R0[1], R1[0]); r_between = np.where(prep == 0, R0[2], R1[2]); r_own = np.where(prep == 0, R0[0], R1[1])
    out = {"n_shots_per_state": len(za), "n_misreads": {"prep1_read0": int((wrong & (prep == 1)).sum()), "prep0_read1": int((wrong & (prep == 0)).sum())}}
    for sname, sc in (("lda_posterior", score_lda), ("distance_to_stored_threshold", score_thr), ("mixture_posterior", score_mix)):
        o = {}
        for fpr in (0.01, 0.03):
            thr = thr_at_fpr(sc[~wrong], fpr); fl = sc >= thr
            e = {"threshold": thr, "fpr_realised": float(fl[~wrong].mean()), "flag_rate_all_readouts": float(fl.mean()),
                 "half_width_of_flag_band_in_widths": float(np.abs(x[fl] - c_thr).max() / sbar) if sname != "mixture_posterior" else None}
            for name, m in (("prep1_read0", wrong & (prep == 1)), ("prep0_read1", wrong & (prep == 0)), ("pooled", wrong)):
                k = int((m & ~fl).sum()); n = int(m.sum()); wgt = (1 - r_prep)[m]; hardw = (1 - r_prep)[m & ~fl].sum()
                # bootstrap for the corrected value
                idx = np.where(m)[0]; bs = []
                for _ in range(400):
                    j = rng.choice(idx, len(idx)); bs.append(((1 - r_prep[j]) * (~fl[j])).sum() / (1 - r_prep[j]).sum())
                e[name] = {"n_misreads": n, "caught": float(1 - k / n), "f_hard": wilson(k, n),
                           "f_hard_prep_corrected": [float(hardw / wgt.sum()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
                           "expected_prep_like_misreads": float(r_prep[m].sum())}
            o[f"fpr_{fpr}"] = e
        # full curve
        grid = np.r_[0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5]
        cur = []
        for fpr in grid:
            fl = sc >= thr_at_fpr(sc[~wrong], fpr)
            cur.append({"fpr": float(fpr), "caught_prep1_read0": float(fl[wrong & (prep == 1)].mean()),
                        "caught_prep0_read1": float(fl[wrong & (prep == 0)].mean()), "caught_pooled": float(fl[wrong].mean())})
        o["curve"] = cur; out[sname] = o
    # pure-Gaussian expectation at this separation, same procedure, by Monte Carlo
    n = 2_000_000; xs = np.r_[rng.normal(mu0, s0, n), rng.normal(mu1, s1, n)]; ps = np.r_[np.zeros(n, int), np.ones(n, int)]
    hs = (xs > c_thr).astype(int); ws = hs != ps; l2 = (xs - (mu0 + mu1) / 2) * (mu1 - mu0) / sbar ** 2; pp = 1 / (1 + np.exp(-l2)); ss = np.where(hs == 1, 1 - pp, pp)
    out["gaussian_only_expectation"] = {f"fpr_{f}": {"f_hard_pooled": float((ss[ws] < thr_at_fpr(ss[~ws], f)).mean()),
        "f_hard_prep1_read0": float((ss[ws & (ps == 1)] < thr_at_fpr(ss[~ws], f)).mean()), "f_hard_prep0_read1": float((ss[ws & (ps == 0)] < thr_at_fpr(ss[~ws], f)).mean())} for f in (0.01, 0.03)}
    # ---------- B3: types of misread ----------
    typ = {}
    # off-segment outliers: more than 4 widths across from the common centre line
    yc = (im0 + im1) / 2; sy = (sy0 + sy1) / 2; off = np.abs(y - yc) > 4 * sy; beyond = (x > mu1 + 4 * s1) | (x < mu0 - 4 * s0)
    for name, m in (("prep1_read0", wrong & (prep == 1)), ("prep0_read1", wrong & (prep == 0)), ("pooled", wrong)):
        n_m = m.sum(); leak = (off | beyond)[m]
        ro, rb, rp = r_own[m] * ~leak, r_between[m] * ~leak, r_prep[m] * ~leak
        typ[name] = {"n": int(n_m), "rate_per_readout": float(n_m / (len(prep) if name == "pooled" else len(za))),
                     "noise_like": float(ro.sum() / n_m), "decay_like_between_clusters": float(rb.sum() / n_m),
                     "wrong_cluster_(early_state_change_or_preparation)": float(rp.sum() / n_m), "leakage_like_off_axis": float(leak.sum() / n_m)}
    # unexplained: positive residual of the misread histogram over the fitted model
    for s, xa, w in ((0, x[prep == 0], fit["w_prep0"]), (1, x[prep == 1], fit["w_prep1"])):
        edges = np.linspace(mu0 - 5 * s0, mu1 + 5 * s1, 61); hist = np.histogram(xa, edges)[0]
        cen = (edges[1:] + edges[:-1]) / 2; mod = (w @ comps(cen, fit["theta"])) * len(xa) * np.diff(edges)
        side = cen > c_thr if s == 0 else cen < c_thr
        resid = hist[side] - mod[side]; sig = np.sqrt(np.maximum(mod[side], 1))
        typ["prep0_read1" if s == 0 else "prep1_read0"]["unexplained_(excess_over_fit_beyond_2sigma_per_bin)"] = float(np.maximum(resid - 2 * sig, 0).sum() / max(hist[side].sum(), 1))
        typ["prep0_read1" if s == 0 else "prep1_read0"]["fit_chi2_per_bin_on_misread_side"] = float(((resid / sig) ** 2).mean())
    typ["off_axis_outliers_all_shots"] = {"count_beyond_4_widths_across": int(off.sum()), "expected_gaussian": float(len(y) * 2 * norm.sf(4)),
        "by_prepared_state": [int(off[prep == 0].sum()), int(off[prep == 1].sum())], "count_beyond_4_widths_along_outside": int(beyond.sum()),
        "across_excess_kurtosis_prep0_prep1": [float(kurtosis(y[prep == 0])), float(kurtosis(y[prep == 1]))]}
    out["types"] = typ
    out["_arrays"] = (x, y, prep, hard, wrong, score_lda)
    return out

res = {"qubit": Q, "definition": "misread = stored hard bit differs from prepared state; correct readouts = the rest; FPR = share of correct readouts flagged (both prepared states pooled, equal numbers); f_hard = share of misreads not flagged. Intervals: Wilson 95% (raw), bootstrap 95% (corrected).",
       "prep_correction": "each misread is down-weighted by its probability of belonging to the Gaussian cluster of the non-prepared state (fitted weights: prepared 0 in cluster 1 = %.4f, prepared 1 in cluster 0 = %.4f). For prepared 1 this component cannot be told apart from a decay before or at the very start of integration, so the corrected f_hard is a lower bound on the f_hard a predecoder would face." % (fit["w_prep0"][1], fit["w_prep1"][0])}
A = analyse(z0, h0, z1, h1, "mf"); arr = A.pop("_arrays"); res["measurement_fidelity_10k_per_state"] = A
A2 = analyse(P0, H0, P1, H1, "pooled"); arr2 = A2.pop("_arrays"); res["pooled_with_double_first_reading_20k_per_state"] = A2
A3 = analyse(dz0[:, 0], dh0[:, 0], dz1[:, 0], dh1[:, 0], "dm"); A3.pop("_arrays"); res["double_measurement_first_reading_10k_per_state"] = A3
save_json("B", "B2_fhard_q50", res)

# ---------- B3: T1 prediction, geometry, double measurement ----------
T_ro = 0.964; T1 = B1["T1_fit_us"]["offset_fixed_to_P(read1|prep0)"]["T1"]
wb1 = fit["w_prep1"]; wb0 = fit["w_prep0"]
B3 = {"qubit": Q, "T1_us_used": T1, "readout_pulse_us": T_ro,
      "predicted_P(decay_during_readout_pulse)": float(1 - np.exp(-T_ro / T1)),
      "predicted_decay_induced_misread_(decay_in_first_half)": float(1 - np.exp(-T_ro / 2 / T1)),
      "observed_asymmetry_points": float((1 - H1.mean()) - H0.mean()),
      "observed_ratio_1to0_over_0to1": float((1 - H1.mean()) / H0.mean()),
      "fitted_between_shoulder_weight_prepared1": float(wb1[2]), "fitted_between_shoulder_weight_prepared0": float(wb0[2]),
      "fitted_wrong_cluster_weight_prepared1": float(wb1[0]), "fitted_wrong_cluster_weight_prepared0": float(wb0[1]),
      "implied_effective_integration_window_us_from_shoulder": float(-T1 * np.log(1 - wb1[2])),
      "fitted_state_change_misreads_prepared1_(shoulder_part_below_threshold+wrong_cluster)": None}
x, y, prep, hard, wrong, sc = arr2
R1 = resp(x[prep == 1], fit["theta"], fit["w_prep1"])
B3["fitted_state_change_misreads_prepared1_(shoulder_part_below_threshold+wrong_cluster)"] = float((R1[2] + R1[0])[hard[prep == 1] == 0].sum() / (prep == 1).sum())
R0 = resp(x[prep == 0], fit["theta"], fit["w_prep0"])
B3["fitted_state_change_misreads_prepared0"] = float((R0[2] + R0[1])[hard[prep == 0] == 1].sum() / (prep == 0).sum())
B3["fitted_noise_misreads"] = {"prepared1": float(R1[1][hard[prep == 1] == 0].sum() / (prep == 1).sum()), "prepared0": float(R0[0][hard[prep == 0] == 1].sum() / (prep == 0).sum())}
# geometry: across-coordinate of between-cluster points vs cluster points (prepared 1)
mid = (x > mu0 + 1.0 * s0) & (x < mu1 - 2.0 * s1) & (prep == 1); cl = (np.abs(x - mu1) < s1) & (prep == 1); cl0 = (np.abs(x - mu0) < s0) & (prep == 0)
ks = ks_2samp(y[mid], y[cl]); ks0 = ks_2samp(y[mid], y[cl0])
B3["geometry_between_points_prepared1"] = {"n_between": int(mid.sum()), "across_mean_between": float(y[mid].mean()), "across_sd_between": float(y[mid].std()),
     "across_mean_cluster1": float(y[cl].mean()), "across_sd_cluster1": float(y[cl].std()), "across_mean_cluster0": float(y[cl0].mean()),
     "KS_vs_cluster1": [float(ks.statistic), float(ks.pvalue)], "KS_vs_cluster0": [float(ks0.statistic), float(ks0.pvalue)],
     "mean_shift_in_across_widths_vs_cluster1": float((y[mid].mean() - y[cl].mean()) / y[cl].std()), "se": float(y[mid].std() / np.sqrt(mid.sum()) / y[cl].std())}
# double measurement
dm = {}
for s, dz, dh in ((0, dz0, dh0), (1, dz1, dh1)):
    a, b = dh[:, 0], dh[:, 1]; xa = dz[:, 0].real.astype(float)
    e = {"P(second=1|first=0)": wilson(int(((a == 0) & (b == 1)).sum()), int((a == 0).sum())), "P(second=0|first=1)": wilson(int(((a == 1) & (b == 0)).sum()), int((a == 1).sum())),
         "P(first=1)": float(a.mean()), "P(second=1)": float(b.mean())}
    # by along-position of the first reading (in widths from the stored threshold)
    u = (xa - c_thr) / sbar; edges = [-9, -3, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, 9]; rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (u >= lo) & (u < hi)
        if m.sum() >= 20: rows.append({"first_along_from_threshold_widths": [lo, hi], "n": int(m.sum()), "first_hard": int(lo >= 0), "P(second=1)": wilson(int(b[m].sum()), int(m.sum()))})
    e["by_first_position"] = rows
    dm[f"prepared_{s}"] = e
# pooled over prepared states: by confidence of first reading
a = np.r_[dh0[:, 0], dh1[:, 0]]; b = np.r_[dh0[:, 1], dh1[:, 1]]; xa = np.r_[dz0[:, 0].real, dz1[:, 0].real].astype(float); xb = np.r_[dz0[:, 1].real, dz1[:, 1].real].astype(float)
conf = np.abs(xa - c_thr) / sbar; rows = []
for lo, hi in ((0, 0.25), (0.25, 0.5), (0.5, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 9)):
    for fh in (0, 1):
        m = (conf >= lo) & (conf < hi) & (a == fh)
        rows.append({"first_distance_from_threshold_widths": [lo, hi], "first_hard": fh, "n": int(m.sum()), "P(second_differs)": wilson(int((b[m] != fh).sum()), int(m.sum()))})
dm["pooled_equal_mix_by_first_confidence"] = rows
confident = conf > 1.5; confident2 = np.abs(xb - c_thr) / sbar > 1.5
dm["confident_first_then_confident_different_second"] = {
    "definition": "both readings more than 1.5 widths from the threshold, on opposite sides: a real state change, not noise",
    "1_then_0": wilson(int((confident & confident2 & (a == 1) & (b == 0)).sum()), int((confident & (a == 1)).sum())),
    "0_then_1": wilson(int((confident & confident2 & (a == 0) & (b == 1)).sum()), int((confident & (a == 0)).sum())),
    "T1_prediction_1_then_0_over_gap_(half readout + 0.5 us + half readout = 1.46 us)": float(1 - np.exp(-1.464 / T1))}
# second-reading cluster centres split by first reading (memory, H3a)
mem = {}
for s2 in (0, 1):
    cen = {}
    for s1_ in (0, 1):
        m = (a == s1_) & (b == s2) & (np.abs(xb - (mu1 if s2 else mu0)) < 1.5 * sbar)
        cen[s1_] = (float(xb[m].mean()), float(xb[m].std() / np.sqrt(m.sum())), int(m.sum()))
    mem[f"second={s2}"] = {"centre_given_first0": cen[0], "centre_given_first1": cen[1], "shift_in_widths": float((cen[1][0] - cen[0][0]) / sbar),
                            "se_in_widths": float(np.hypot(cen[0][1], cen[1][1]) / sbar)}
m1 = (np.abs(xb - mu1) < 1.5 * sbar); m0_ = (np.abs(xb - mu0) < 1.5 * sbar)
mem["second_vs_first_reading_centres"] = {"first_c0": float(xa[np.abs(xa - mu0) < 1.5 * sbar].mean()), "second_c0": float(xb[m0_].mean()),
                                         "first_c1": float(xa[np.abs(xa - mu1) < 1.5 * sbar].mean()), "second_c1": float(xb[m1].mean())}
dm["second_reading_centre_by_first_reading"] = mem
B3["double_measurement"] = dm
B3["types_table_q50"] = res["pooled_with_double_first_reading_20k_per_state"]["types"]
# 2-D mixture with 3 components on calibration (leakage check)
from sklearn.mixture import GaussianMixture
X = xy(np.r_[P0, P1]); g2 = GaussianMixture(2, random_state=0).fit(X); g3 = GaussianMixture(3, random_state=0, n_init=3).fit(X)
B3["gmm_calibration_2d"] = {"bic_2": float(g2.bic(X)), "bic_3": float(g3.bic(X)), "weights_3": g3.weights_, "means_3": g3.means_,
                            "covariance_sd_3": [np.sqrt(np.diag(c)) for c in g3.covariances_]}
save_json("B", "B3_error_types_q50", B3)

# ---------- plots ----------
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
for z, c, lab in ((z0, C0, "prepared 0"), (z1, C1, "prepared 1")):
    ax[0].scatter(z.real[:4000], z.imag[:4000], s=3, c=c, alpha=0.35, lw=0, label=lab)
ax[0].axvline(c_thr, color=INK, lw=1); ax[0].text(c_thr + 0.03, ax[0].get_ylim()[1] * 0.9, "stored threshold", color=INK2, fontsize=8)
ax[0].set_xlabel("Re z (discriminating axis)"); ax[0].set_ylabel("Im z"); ax[0].set_title("Qubit 50 calibration, soft values (4,000 shots per state)", loc="left", fontsize=9, color=INK); ax[0].legend(frameon=False, markerscale=3)
edges = np.linspace(mu0 - 5 * s0, mu1 + 5 * s1, 81); cen = (edges[1:] + edges[:-1]) / 2
for P, w, c, lab in ((P0, fit["w_prep0"], C0, "prepared 0"), (P1, fit["w_prep1"], C1, "prepared 1")):
    hh = np.histogram(P.real, edges)[0]; ax[1].step(cen, hh, where="mid", color=c, lw=1.5, label=lab)
    ax[1].plot(cen, (w @ comps(cen, fit["theta"])) * len(P) * np.diff(edges), color=c, lw=1, ls="--")
ax[1].plot([], [], color=INK2, lw=1, ls="--", label="fit: two Gaussians + between-cluster shoulder")
ax[1].set_yscale("log"); ax[1].set_ylim(0.5, None); ax[1].axvline(c_thr, color=INK, lw=1); ax[1].set_xlabel("Re z"); ax[1].set_ylabel("shots per bin (20,000 per state)")
ax[1].set_title("Along the axis: prepared 1 has a shoulder toward 0", loc="left", fontsize=9, color=INK); ax[1].legend(frameon=False, fontsize=7)
cur = res["pooled_with_double_first_reading_20k_per_state"]["lda_posterior"]["curve"]; fp = [c["fpr"] for c in cur]
ax[2].plot(fp, [c["caught_prep1_read0"] for c in cur], color=C1, lw=2, marker="o", ms=4, label="prepared 1 read 0")
ax[2].plot(fp, [c["caught_prep0_read1"] for c in cur], color=C0, lw=2, marker="o", ms=4, label="prepared 0 read 1")
ax[2].plot(fp, fp, color=INK2, lw=1, ls=":", label="chance")
ax[2].set_xscale("log"); ax[2].set_xlabel("false-alarm rate (share of correct readouts flagged)"); ax[2].set_ylabel("share of misreads flagged"); ax[2].set_ylim(0, 1)
ax[2].set_title("Misreads caught vs false-alarm rate (qubit 50)", loc="left", fontsize=9, color=INK); ax[2].legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "B_q50_calibration.png"), dpi=140); plt.close(fig)
print("done")
