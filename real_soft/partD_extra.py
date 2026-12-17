"""Phase 8 D2 extras and figures.
(1) One-sided flag band. Borderline readouts read as 1 are wrong far more often than borderline readouts
    read as 0 (stored threshold sits below the equal-posterior point; state 0 is also the more common state).
    Compare the symmetric band with a band on the 1 side only, at the same share of readouts flagged.
(2) Session comparison of fitted readout parameters (drift between days, reset vs no reset).
(3) Figures."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
C1_, C2_, C3_, INK, INK2 = "#257de0", "#f47230", "#00b894", "#191919", "#666666"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6})
out = {}
# ---------- (1) one-sided band ----------
res = {}
for key, name in (("s8", "circuit_8"), ("s8", "circuit_14"), ("s8", "circuit_24"), ("s8r", "circuit_22")):
    F = Feat(key, name); G = F.G; R = F.R; lag = 1 if G.attrs.get("use_resets") else 2; e = {}
    pool = {}
    for q in F.det_anc:
        ts = [t for t in range(lag, R - lag) if F.didx[q][t] >= 0 and F.didx[q][t + lag] >= 0]
        u = np.concatenate([F.u[q][:, t] for t in ts]); d0 = np.concatenate([F.D[q][:, t] for t in ts]) == 1; d1 = np.concatenate([F.D[q][:, t + lag] for t in ts]) == 1
        both = d0 & d1; eq = {}
        for f in FPRS:
            b = F.fits[q]["band"][str(f)] / F.fits[q]["width"]; sym = np.abs(u) < b; share = sym.mean()
            b1 = np.quantile(u[u > 0], share / (u > 0).mean()); one = (u > 0) & (u < b1)          # same share of readouts flagged
            b0 = np.quantile(-u[u <= 0], share / (u <= 0).mean()); zero = (u <= 0) & (-u < b0)
            row = {"share_flagged": float(share), "one_sided_band_widths": float(b1)}
            for nm, m in (("symmetric", sym), ("one_side_only", one), ("zero_side_only", zero)):
                row[nm] = {"P(both own flags|flagged)": float(both[m].mean()), "P(both own flags|not flagged)": float(both[~m].mean()),
                           "enrichment_both": float(both[m].mean() / both[~m].mean()), "P(D[t]|flagged)": float(d0[m].mean()), "enrichment_D[t]": float(d0[m].mean() / d0[~m].mean()),
                           "share_of_flag_pairs_caught": float(m[both].mean())}
                pool.setdefault((f, nm), []).append([both[m].sum(), m.sum(), both[~m].sum(), (~m).sum(), d0[m].sum(), d0[~m].sum()])
            eq[f"fpr_{f}"] = row
        e[q] = eq
    e["pooled"] = {}
    for (f, nm), v in pool.items():
        a = np.sum(v, 0)
        e["pooled"].setdefault(f"fpr_{f}", {})[nm] = {"enrichment_both": float((a[0] / a[1]) / (a[2] / a[3])), "enrichment_D[t]": float((a[4] / a[1]) / (a[5] / a[3])), "P(both own flags|flagged)": float(a[0] / a[1]), "share_of_flag_pairs_caught": float(a[0] / (a[0] + a[2]))}
    res[f"{key}/{name}"] = e; print(key, name, json.dumps(e["pooled"])[:700], flush=True)
out["one_sided_band_qec"] = res
# supervised check on qubit 50: threshold-centred band vs band on the 1 side only, same FPR
with open_file("ff") as f:
    r = f["reference_data"]; ld = lambda p: (r[p + "/result/soft_measurements/50"][:, 0].real.astype(float), r[p + "/result/hard_measurements/50"][:, 0].astype(int))
    x0 = np.r_[ld("measurement_fidelity/zeros")[0], ld("double_measurement/zeros")[0]]; x1 = np.r_[ld("measurement_fidelity/ones")[0], ld("double_measurement/ones")[0]]
B1 = json.load(open(os.path.join(ART, "B", "B1_clusters_q50.json"))); c = B1["stored_threshold_real"]
x = np.r_[x0, x1]; prep = np.r_[np.zeros(len(x0), int), np.ones(len(x1), int)]; hard = (x > c).astype(int); wrong = hard != prep; sup = {}
for f in FPRS:
    row = {}
    for nm, score in (("symmetric", -np.abs(x - c)), ("one_side_only", np.where(x > c, -(x - c), -np.inf)), ("zero_side_only", np.where(x <= c, -(c - x), -np.inf))):
        thr = np.quantile(score[~wrong], 1 - f); fl = score >= thr
        row[nm] = {"fpr_realised": float(fl[~wrong].mean()), "f_hard_pooled": float(1 - fl[wrong].mean()), "f_hard_prep0_read1": float(1 - fl[wrong & (prep == 0)].mean()), "f_hard_prep1_read0": float(1 - fl[wrong & (prep == 1)].mean()),
                   "precision_(share of flagged that are misreads)": float(wrong[fl].mean())}
    sup[f"fpr_{f}"] = row
out["one_sided_band_q50_calibration"] = sup; print("q50 supervised", json.dumps(sup)[:900])
# ---------- (2) sessions ----------
ses = {}
for key in ("s9", "s8", "s8r", "ff"):
    acc = {}
    for name, R in groups(key):
        f = get_fits(key, name)
        for q, v in f.items():
            a = acc.setdefault(q, {k: [] for k in ("sep", "off", "sh", "w0", "w1", "leak", "sy", "s")})
            a["sep"].append(v["separation_widths"]); a["off"].append(v["threshold_minus_midpoint_widths"]); a["sh"].append(v["w"][2] / (v["w"][1] + v["w"][2])); a["s"].append(v["width"]); a["sy"].append(np.mean(v["across_width"]))
            if "gmm3" in v and is_leak_cluster(v): a["leak"].append(v["gmm3"]["weights"][v["gmm3"]["third"]])
    ses[key] = {q: {"separation_widths": [float(np.median(a["sep"])), float(np.min(a["sep"])), float(np.max(a["sep"]))], "threshold_minus_midpoint_widths": [float(np.median(a["off"])), float(np.min(a["off"])), float(np.max(a["off"]))],
                    "shoulder_share_of_state1": float(np.median(a["sh"])), "width_units": float(np.median(a["s"])), "across_over_along_width": float(np.median(a["sy"]) / np.median(a["s"])),
                    "off_axis_cluster_weight": [float(np.median(a["leak"])), float(np.min(a["leak"])), float(np.max(a["leak"]))] if a["leak"] else None, "n_groups": len(a["sep"])} for q, a in sorted(acc.items())}
out["sessions"] = {"dates": {"s9": "2024-05-09", "s8": "2024-06-14 14:04-14:22", "s8r": "2024-06-14 14:35-14:45", "ff": "2024-07-17"}, "per_file_qubit": ses}
save_json("D", "D2_extra", out)

# ---------- (3) figures ----------
D = json.load(open(os.path.join(ART, "D", "D_s8_circuit_24.json")))
fig, ax = plt.subplots(1, 4, figsize=(15, 3.6), sharey=True)
for a, q in zip(ax, ("36", "38", "50", "52")):
    rows = D["H1c_H6a_flags_vs_along_position"][q]; xs = [np.clip((r["u_bin"][0] + r["u_bin"][1]) / 2, -3.5, 3.5) for r in rows]
    for k, col, lab in (("P(D[t+0])", C1_, "flag at round t (contains this readout)"), ("P(D[t+2])", C2_, "flag at round t+2 (contains this readout)"), ("P(D[t+1])", C3_, "flag at round t+1 (does not contain it)")):
        a.plot(xs, [r[k] for r in rows], color=col, lw=2, marker="o", ms=3, label=lab)
    a.axvline(0, color=INK, lw=1); a.set_title(f"Ancilla {q}", loc="left", fontsize=9, color=INK); a.set_xlabel("readout position, cluster widths from threshold\n(negative = read 0, positive = read 1)")
ax[0].set_ylabel("P(flag)"); ax[0].legend(frameon=False, fontsize=7, loc="upper left")
fig.suptitle("Flag probability vs analog position of one readout (no-reset run, 26 rounds, 100k shots)", x=0.01, ha="left", fontsize=10, color=INK)
fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "D_flags_vs_position.png"), dpi=140); plt.close(fig)

F = Feat("s8", "circuit_24"); G = F.G
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
z = G.soft[50]; H, xe, ye = np.histogram2d(z.real.ravel(), z.imag.ravel(), bins=160)
im = ax[0].imshow(np.log10(H.T + 1), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]], aspect="auto", cmap="Blues")
g = F.fits[50]["gmm3"]; m3 = g["means"][g["third"]]; ax[0].plot([m3[0]], [m3[1]], marker="x", color=C2_, ms=10, mew=2); ax[0].annotate("off-axis cluster\n(read as 1)", m3, xytext=(m3[0] - 3.3, m3[1] - 0.9), color=INK, fontsize=8, arrowprops=dict(arrowstyle="-", color=INK2))
ax[0].axvline(F.fits[50]["threshold"], color=INK, lw=1); ax[0].grid(False); ax[0].set_xlabel("Re z"); ax[0].set_ylabel("Im z"); ax[0].set_title("Ancilla 50, all readouts (log density)", loc="left", fontsize=9, color=INK)
cb = fig.colorbar(im, ax=ax[0], fraction=0.046); cb.set_label("log10(count + 1)", color=INK2)
C = json.load(open(os.path.join(ART, "C", "C1_C5_s8.json")))["circuit_24"]["C5"]
for q, col in (("50", C1_), ("52", C2_), ("36", C3_)):
    ax[1].plot(range(1, F.R + 1), np.array(C[q]["leak_like_population_by_round"]) * 100, color=col, lw=2, label=f"ancilla {q}")
ax[1].set_xlabel("round"); ax[1].set_ylabel("readouts in the off-axis cluster (%)"); ax[1].set_title("Off-axis (leakage-like) population grows with round", loc="left", fontsize=9, color=INK); ax[1].legend(frameon=False)
dec = json.load(open(os.path.join(ART, "C", "C6_decode_s8.json"))); rs = sorted((v["rounds"], v) for v in dec.values() if "rounds" in v)
xs = [r - 1 for r, _ in rs]
ax[2].plot(xs, [v["hard_circuit"][0] for _, v in rs], color=C1_, lw=2, marker="o", ms=4, label="hard flags, matching (this work)")
ax[2].plot(xs, [v["soft_replace"][0] for _, v in rs], color=C2_, lw=2, marker="o", ms=4, label="soft re-weighting (this work)")
ax[2].plot([x for x, (_, v) in zip(xs, rs) if v["published"]["hard_circuit"]], [v["published"]["hard_circuit"] for _, v in rs if v["published"]["hard_circuit"]], color=C1_, lw=0, marker="x", ms=7, label="hard, published")
ax[2].plot([x for x, (_, v) in zip(xs, rs) if v["published"]["soft_replace"]], [v["published"]["soft_replace"] for _, v in rs if v["published"]["soft_replace"]], color=C2_, lw=0, marker="x", ms=7, label="soft, published")
ax[2].set_xlabel("detector rounds (rounds - 1)"); ax[2].set_ylabel("logical error probability"); ax[2].set_title("Soft decoding check, stability-8 without resets", loc="left", fontsize=9, color=INK); ax[2].legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "CD_leak_and_decoding.png"), dpi=140); plt.close(fig)
print("figures done")
