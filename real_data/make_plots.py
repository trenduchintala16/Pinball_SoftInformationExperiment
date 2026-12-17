"""Phase 7 plots, from artifacts/phase7/summary_willow.json and summary_rigetti.json -> artifacts/phase7/plots/."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ART = os.path.join(ROOT, "artifacts", "phase7"); PLOTS = os.path.join(ART, "plots"); os.makedirs(PLOTS, exist_ok=True)
INK, INK2 = "#191919", "#666666"
# fixed categorical order: the colour follows the data source everywhere
COL = {"real": "#257de0", "uniform": "#f47230", "si1000": "#00b894", "fit": "#f2a600", "syndrome": "#ee7fac"}
QCOL = ["#257de0", "#f47230", "#00b894", "#f2a600"]
NAME = {"real": "real Willow", "uniform": "uniform rung", "si1000": "SI1000 rung", "fit": "fit rung", "syndrome": "syndrome rung (rounds <= 70)"}
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.facecolor": "white"})


def title(ax, t): ax.set_title(t, loc="left", fontsize=9.5, color=INK)


def willow():
    S = json.load(open(os.path.join(ART, "summary_willow.json")))
    srcs = ["real", "uniform", "si1000", "fit", "syndrome"]
    # ---- 1. sim-to-real coverage
    fig, ax = plt.subplots(figsize=(8.2, 3.6)); w = 0.16
    for i, s in enumerate(srcs):
        for j, d in enumerate((3, 5, 7)):
            e = S[f"d{d}"].get(f"{s}|si1000|obs")
            c = e and (e["rounds_le70"] if s == "syndrome" else e["all_rounds"])
            if not c: continue
            x = j + (i - 2) * w; v = 100 * c["coverage"]
            ax.bar(x, v, w * 0.88, color=COL[s], label=NAME[s] if j == 0 else None)
            ax.text(x, v + 1.2, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5, color=INK)
    ax.set_xticks(range(3)); ax.set_xticklabels(["d = 3", "d = 5", "d = 7"]); ax.set_ylim(0, 112); ax.set_ylabel("blocks resolved (%)"); ax.grid(axis="x", visible=False)
    title(ax, "Per-block coverage of Pinball-G: real Willow data against the four synthetic rungs\n(blocks of d rounds, observable-connected detectors, SI1000 prior, all patches, both bases)")
    ax.legend(ncol=5, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.1)); fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "willow_coverage_sim2real.png"), dpi=150); plt.close(fig)
    # ---- 2. logical error rate per cycle
    fig, axs = plt.subplots(1, 3, figsize=(8.6, 3.3))
    for ax, d in zip(axs, (3, 5, 7)):
        xs, lab = [], []
        for i, (s, mw) in enumerate((("real", "si1000"), ("fit", "si1000"))):
            L = S[f"d{d}"][f"{s}|si1000|obs"]["ler"].get(mw)
            if not L: continue
            a, b = 1e3 * L["ler_per_cycle_mwpm"], 1e3 * L["ler_per_cycle_pg_mwpm"]
            ax.bar(i - 0.19, a, 0.34, color=COL[s], alpha=0.45); ax.bar(i + 0.19, b, 0.34, color=COL[s])
            ax.text(i - 0.19, a, f"{a:.2f}", ha="center", va="bottom", fontsize=7.5); ax.text(i + 0.19, b, f"{b:.2f}", ha="center", va="bottom", fontsize=7.5)
            ax.text(i, -0.13, f"x{L['ratio']:.3f}", ha="center", va="top", fontsize=8, transform=ax.get_xaxis_transform(), color=INK2)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["real Willow", "fit rung"]); ax.grid(axis="x", visible=False); title(ax, f"d = {d}")
        if d == 3: ax.set_ylabel("logical errors per cycle (1e-3)")
    axs[0].bar([np.nan], [np.nan], color=INK2, alpha=0.45, label="MWPM alone"); axs[0].bar([np.nan], [np.nan], color=INK2, label="Pinball-G + MWPM"); fig.legend(*axs[0].get_legend_handles_labels(), fontsize=7.5, loc="lower center", ncol=2)
    fig.suptitle("Accuracy: MWPM alone (light) against Pinball-G + MWPM (dark), same shots; ratio under each pair\n(rounds 10, 13, 30; all patches, both bases; SI1000 prior; observable-connected detectors)", fontsize=9, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 0.9)); fig.savefig(os.path.join(PLOTS, "willow_ler.png"), dpi=150); plt.close(fig)
    # ---- 3. coverage by run length
    fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.2), sharex=True)
    for ax, d in zip(axs, (5, 7)):
        for s in ("real", "fit", "si1000"):
            br = S[f"d{d}"][f"{s}|si1000|obs"]["by_rounds"]; r = [int(k) for k, v in br.items() if v is not None and int(k) >= 10]; v = [100 * br[str(k)] for k in r]
            ax.plot(r, v, "-o", color=COL[s], lw=2, ms=4, label=NAME[s]); ax.text(r[-1] + 4, v[-1], NAME[s], color=INK, fontsize=7.5, va="center")
        ax.set_xlim(0, 330); ax.set_xlabel("rounds in the run"); title(ax, f"d = {d}")
    axs[0].set_ylabel("blocks resolved (%)"); axs[0].legend(fontsize=7.5, loc="center left")
    fig.suptitle("Per-block coverage against run length (SI1000 prior, observable-connected detectors, patches and bases pooled)", fontsize=9, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(os.path.join(PLOTS, "willow_coverage_by_rounds.png"), dpi=150); plt.close(fig)
    # ---- 4. coverage law
    fig, ax = plt.subplots(figsize=(4.8, 4.2))
    for d, mk in ((5, "o"), (7, "s")):
        for row in S[f"d{d}"]["c3"]:
            if row["coverage_real"] is None: continue
            ax.scatter(100 * row["law_coverage"], 100 * row["coverage_real"], s=34, marker=mk, color=COL["real"], edgecolor="white", linewidth=0.8, zorder=3)
            if row["coverage_fit"] is not None: ax.scatter(100 * row["law_coverage"], 100 * row["coverage_fit"], s=34, marker=mk, color=COL["fit"], edgecolor="white", linewidth=0.8, zorder=3)
    lo = 25; ax.plot([lo, 100], [lo, 100], color=INK2, lw=1, ls="--"); ax.text(60, 62, "law = measured", color=INK2, fontsize=7.5, rotation=40)
    ax.scatter([], [], color=COL["real"], label="real Willow"); ax.scatter([], [], color=COL["fit"], label="fit rung"); ax.scatter([], [], color=INK2, marker="o", label="d = 5"); ax.scatter([], [], color=INK2, marker="s", label="d = 7")
    ax.legend(fontsize=7.5, loc="upper left"); ax.set_xlabel("coverage predicted by the phase 1-5 law at the patch's effective p (%)"); ax.set_ylabel("measured per-block coverage (%)")
    title(ax, "Coverage law (fitted on a different circuit; indicative only)\none point per patch and basis, all round counts pooled")
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "willow_coverage_law.png"), dpi=150); plt.close(fig)
    # ---- 5. forwarded-block content at d = 7 (and d = 5 autocorrelation)
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.3)); C = S["d7"]["c4_obs"]
    ax = axs[0]
    for i, s in enumerate(("real", "fit")):
        h = np.array(C[f"_residual_hist_{s}"]); h = h / h.sum(); ax.bar(np.arange(1, 9) + (i - 0.5) * 0.38, 100 * h[1:9], 0.36, color=COL[s], label=NAME[s])
    ax.set_xlabel("residual flags left in a forwarded block"); ax.set_ylabel("share of forwarded blocks (%)"); ax.legend(fontsize=7.5); ax.grid(axis="x", visible=False); title(ax, "Residual flags per forwarded block, d = 7")
    ax = axs[1]
    for s in ("real", "fit"):
        v = [C.get(f"autocorr_lag{l}", {}).get(s, [np.nan])[0] for l in range(1, 11)]
        ax.plot(range(1, 11), np.abs(v), "-o", color=COL[s], lw=2, ms=4, label=NAME[s])
    ax.set_yscale("log"); ax.set_xlabel("lag (rounds)"); ax.set_ylabel("|correlation| of a check's flags"); ax.legend(fontsize=7.5); title(ax, "Same-detector autocorrelation, d = 7")
    ax = axs[2]
    for s in ("real", "fit"):
        e = C[f"_duration_hist_empirical_{s}"]; h = np.array(e["hist"]) / max(e["shots"], 1) * 1e4; k = np.arange(1, 21)
        ax.plot(k, np.where(h[1:21] > 0, h[1:21], np.nan), "-o", color=COL[s], lw=2, ms=4, label=NAME[s])
    ax.set_yscale("log"); ax.set_xlabel("consecutive flagged rounds (burst length)"); ax.set_ylabel("bursts per 10,000 runs"); ax.legend(fontsize=7.5); title(ax, "Burst length, d = 7 (z > 5, empirical)")
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "willow_forwarded_content.png"), dpi=150); plt.close(fig)
    # ---- 6. detection fraction drift over a 250-round run
    fig, ax = plt.subplots(figsize=(6.4, 3.1))
    for d, ls in ((5, "-"), (7, "--")):
        for s in ("real", "fit"):
            e = S[f"d{d}"]["drift_250_rounds"].get(s)
            if e: ax.plot(np.arange(1, 250), 100 * np.array(e["by_layer"])[1:250], ls, color=COL[s], lw=1.6, label=f"{NAME[s]}, d = {d}")
    ax.set_xlabel("round"); ax.set_ylabel("detection fraction (%)"); ax.legend(fontsize=7.5, ncol=2); title(ax, "Detection fraction by round, 250-round runs (all detectors)")
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "willow_detection_drift.png"), dpi=150); plt.close(fig)


def rigetti():
    S = json.load(open(os.path.join(ART, "summary_rigetti.json")))
    fig, axs = plt.subplots(1, 3, figsize=(12.6, 4.0))
    ax = axs[0]
    for i, (q, e) in enumerate(S["s8"]["checks"].items()):
        if "leaked_by_round_over_groups" not in e: continue
        v = [100 * x[0] for x in e["leaked_by_round_over_groups"]]
        ax.plot(range(1, len(v) + 1), v, "-", color=QCOL[i], lw=2, label=f"check q{q}")
    ax.text(26.5, 100 * S["s8"]["checks"]["50"]["leaked_by_round_over_groups"][-1][0], "q50", fontsize=7.5, va="center")
    ax.set_xlim(0, 29); ax.set_xlabel("round"); ax.set_ylabel("readouts in the off-axis cluster (%)"); ax.legend(fontsize=7.5, loc="center right")
    title(ax, "Check qubits, no reset: leaked share by round\n(phase 8 classifier, mean over run lengths)")
    for ax, grp, ttl in ((axs[1], "checks", "Check qubits, final readout"), (axs[2], "data", "Data qubits, final (only) readout")):
        for i, (q, e) in enumerate(S["s8"][grp].items()):
            r = [int(k) for k in e["tail_final_below"]]; v = [100 * x for x in e["tail_final_below"].values()]
            ax.plot(r, v, "-o", color=QCOL[i], lw=2, ms=4, label=f"q{q}")
            if "s8r" in S:
                er = S["s8r"][grp][q]; r2 = [int(k) for k in er["tail_final_below"]]; v2 = [100 * x for x in er["tail_final_below"].values()]
                ax.plot(r2, v2, "--s", color=QCOL[i], lw=1.3, ms=3.5, alpha=0.8)
        ax.plot([], [], "-o", color=INK2, lw=2, ms=4, label="no reset"); ax.plot([], [], "--s", color=INK2, lw=1.3, ms=3.5, label="with reset")
        ax.axhline(0.135, color=INK2, lw=1, ls=":"); ax.text(27, 0.135, "two-cluster\nexpectation", fontsize=6.5, color=INK2, va="center")
        ax.set_xlim(3, 31); ax.set_xlabel("rounds in the run"); ax.set_ylabel("final readouts > 3 widths off the axis (%)")
        ax.legend(fontsize=7, ncol=6, loc="upper center", bbox_to_anchor=(0.5, -0.17), columnspacing=0.9, handlelength=1.6); title(ax, ttl + "\n(off-axis tail, no classifier, same rule for all qubits)")
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "rigetti_leak_vs_rounds.png"), dpi=150); plt.close(fig)
    # onset after 1 versus after 0 (q38 omitted: its cluster holds under 0.02% of readouts after thresholding)
    fig, ax = plt.subplots(figsize=(6.8, 3.6)); x = 0; ticks = []
    for key, nm in (("s8", "no reset"), ("s8r", "reset")):
        if key not in S: continue
        for q, e in S[key]["checks"].items():
            if "hmm" not in e or q == "38": continue
            a, b = 100 * e["hmm"]["onset_after_0"]["mean"], 100 * e["hmm"]["onset_after_1"]["mean"]
            ax.plot([x, x], [a, b], color="#c8c8c8", lw=2, zorder=1)
            ax.scatter([x], [a], s=46, color=QCOL[0], zorder=3, edgecolor="white", linewidth=1, label="after outcome 0" if not ticks else None)
            ax.scatter([x], [b], s=46, color=QCOL[1], zorder=3, edgecolor="white", linewidth=1, label="after outcome 1" if not ticks else None)
            ax.text(x + 0.12, np.sqrt(a * b), f"x{e['hmm']['onset_ratio_1_over_0']['mean']:.1f}", fontsize=7.5, va="center")
            ticks.append((x, f"q{q}\n{nm}")); x += 1
        x += 0.5
    ax.set_yscale("log"); ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=7.5); ax.grid(axis="x", visible=False); ax.set_xlim(-0.5, x)
    ax.set_ylabel("chance of entering the leaked state\nin the next round (%)"); ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    title(ax, "Leakage onset on check qubits after a 1 outcome against after a 0 outcome\n(three-state hidden Markov fit, mean over run lengths; ratio beside each pair)")
    fig.tight_layout(); fig.savefig(os.path.join(PLOTS, "rigetti_onset.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["willow", "rigetti"]
    if "willow" in which: willow()
    if "rigetti" in which: rigetti()
    print("plots written to", PLOTS)
