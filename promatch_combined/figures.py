'''
Phase 11 figures (static PNG, light surface), from artifacts/phase11/results.json:
  fig1_ladder.png            logical errors per block along the ladder, one panel per point, MWPM as a line
  fig2_ratio_vs_p_and_d.png  ratio to MWPM against error rate (d = 11) and distance (p = 1e-3), baseline
                             and best design
  fig3_weight_precision.png  logical errors against weight precision (team of 8 and one copy)

Colors: the first categorical slots of the validated reference palette of the dataviz skill (blue, orange,
aqua), assigned by entity (baseline = orange, combined design = blue, MWPM = gray reference line).

  python promatch_combined/figures.py
'''
import json
import os
import sys
from os import path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import matplotlib.ticker   # noqa: E402,F401
import matplotlib.transforms   # noqa: E402,F401

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
ART = path.join(REPO, "artifacts", "phase11")
OUT = path.join(ART, "plots")
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SFQ = "SFQ 20 GHz"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "figure.facecolor": "white", "axes.facecolor": "white", "savefig.dpi": 160})


def fig1(R):
    order = ["d11_p0.001", "d9_p0.001", "d13_p0.001", "d11_p0.0007", "d11_p0.0005"]
    pts = [k for k in order if k in R["points"]]
    short = ["baseline", "+ single\npass", "+ cap 14", "+ team\nof 8", "+ formula", "+ confidence\n(29%)", "+ confidence\n(88.5%)"]
    fig, axes = plt.subplots(1, len(pts), figsize=(3.0 * len(pts), 4.1), sharey=False)
    if len(pts) == 1:
        axes = [axes]
    for ax, k in zip(axes, pts):
        P = R["points"][k]
        n = P["blocks"]
        vals, lab, col = [], [], []
        for i, e in enumerate(P["ladder"]):
            vals.append(e[SFQ]["errors"] / n)
            lab.append(short[i])
            col.append(ORANGE if i == 0 else BLUE)
        for j, e in enumerate(P["confidence_rungs"]):
            vals.append(e[SFQ]["errors"] / e["blocks"])
            lab.append(short[5 + j])
            col.append(AQUA)
        x = range(len(vals))
        ax.bar(x, vals, width=0.62, color=col, edgecolor="white", linewidth=1.0)
        m = P["mwpm_rate"]
        ax.axhline(m, color=INK2, linewidth=1.2, linestyle=(0, (4, 2)))
        ax.text(1.01, m, "MWPM", va="center", ha="left", color=INK2, fontsize=8,
                transform=matplotlib.transforms.blended_transform_factory(ax.transAxes, ax.transData))
        ax.set_yscale("log")
        ax.set_xticks(list(x))
        ax.set_xticklabels(lab, rotation=90, fontsize=7.5)
        ax.grid(axis="x", visible=False)
        for xi, v, e in zip(x, vals, list(P["ladder"]) + list(P["confidence_rungs"])):
            s = e[SFQ]
            if s["compare_ok"]:
                ax.text(xi, v * 1.06, f"{s['ratio_to_mwpm']:.1f}", ha="center", va="bottom", fontsize=7.5, color=INK)
        ax.set_ylim(min(m, min(vals)) * 0.5, max(vals) * 2.2)
        ax.set_title(f"d = {P['d']}, p = {P['p']:g}" + ("" if P["compare_ok"] else "\n(operational: MWPM < 200 errors)"),
                     fontsize=9, color=INK)
    axes[0].set_ylabel("logical errors per block, SFQ 20 GHz\n(over-time blocks counted)")
    fig.suptitle("Ladder: one lever added at a time. Numbers above the bars: logical errors divided by MWPM's "
                 "(only where MWPM has at least 200 errors).\nOrange = baseline, blue = levers added, aqua = with "
                 "one confidence bit.", fontsize=9, x=0.01, y=0.99, ha="left", va="top")
    fig.tight_layout(rect=(0, 0, 1, 0.91), w_pad=2.0)
    fig.savefig(path.join(OUT, "fig1_ladder.png"))
    plt.close(fig)


def fig2(R):
    V = R["C_verdict"]
    best = V["best_design"]
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), sharey=True)
    for ax, keys, xs, xl in ((axes[0], ["d11_p0.0005", "d11_p0.0007", "d11_p0.001"], [5e-4, 7e-4, 1e-3], "error rate p (d = 11)"),
                             (axes[1], ["d9_p0.001", "d11_p0.001", "d13_p0.001"], [9, 11, 13], "distance d (p = 1e-3)")):
        for name, colr, lab in (("base", ORANGE, "baseline Promatch (cap 10)"), (best, BLUE, "best design that fits at SFQ")):
            X, Y, lo, hi = [], [], [], []
            for k, x in zip(keys, xs):
                P = R["points"].get(k)
                if not P:
                    continue
                o = P["designs"].get(name) or P["designs"]["FULL"]
                s = o[SFQ]
                if not s["compare_ok"]:
                    if name == "base":
                        ax.annotate("operational\n(no ratio)", (x, 1.15), ha="center", fontsize=7.5, color=INK2)
                    continue
                X.append(x), Y.append(s["ratio_to_mwpm"])
                lo.append(s["ratio_to_mwpm"] - s["ratio_to_mwpm_ci95"][0])
                hi.append(s["ratio_to_mwpm_ci95"][1] - s["ratio_to_mwpm"])
            ax.errorbar(X, Y, yerr=[lo, hi], color=colr, marker="o", markersize=6, linewidth=2, capsize=3, label=lab,
                        markeredgecolor="white", markeredgewidth=1.0)
            for x, y in zip(X, Y):
                ax.annotate(f"{y:.1f}x", (x, y), textcoords="offset points", xytext=(6, 5), fontsize=8, color=INK)
        ax.axhline(1, color=INK2, linewidth=1.0, linestyle=(0, (4, 2)))
        ax.axhspan(2, 4, color=GRID, alpha=0.6, linewidth=0)
        ax.set_yscale("log")
        ax.set_xlabel(xl)
        if ax is axes[0]:
            ax.set_xscale("log")
            ax.set_xlim(4.4e-4, 1.2e-3)
            ax.set_xticks(xs)
            ax.set_xticklabels([f"{x:g}" for x in xs])
            ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
            ax.set_ylabel("logical errors / MWPM's, SFQ 20 GHz")
            ax.text(4.5e-4, 2.08, "2x to 4x: 'marginal'", fontsize=7.5, color=INK2, va="bottom")
        else:
            ax.set_xlim(8.3, 13.9)
            ax.set_xticks(xs)
        ax.set_ylim(0.8, 90)
    axes[1].legend(frameon=False, fontsize=8, loc="lower right")
    fig.suptitle("Ratio to MWPM against error rate and distance (bars: 95% intervals; dashed: MWPM)", fontsize=9,
                 x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path.join(OUT, "fig2_ratio_vs_p_and_d.png"))
    plt.close(fig)


def fig3(R):
    d3 = R.get("D_hardware", {}).get("D3_weight_precision")
    if not d3:
        return
    fig, ax = plt.subplots(figsize=(5.6, 3.6))
    bits = [3, 4, 6, 8]
    xs = list(range(len(bits) + 1))
    for key, base, colr, lab in (("one_copy", "FULL_n1", ORANGE, "one copy"), ("team_of_8", "FULL", BLUE, "team of 8 with referee")):
        ref = d3["errors"][base]
        y = [d3[key][f"{b}_bits"]["errors"] for b in bits] + [ref]
        lo = [-d3[key][f"{b}_bits"]["change_ci95"][0] * ref + (d3[key][f"{b}_bits"]["errors"] - ref) for b in bits] + [0]
        hi = [d3[key][f"{b}_bits"]["change_ci95"][1] * ref - (d3[key][f"{b}_bits"]["errors"] - ref) for b in bits] + [0]
        lo = [max(v, 0) for v in lo]
        hi = [max(v, 0) for v in hi]
        ax.errorbar(xs, y, yerr=[lo, hi], color=colr, marker="o", markersize=6, linewidth=2, capsize=3, label=lab,
                    markeredgecolor="white", markeredgewidth=1.0)
        for x, v in zip(xs, y):
            ax.annotate(f"{v:,}", (x, v), textcoords="offset points", xytext=(0, 9), ha="center", fontsize=8, color=INK)
    ax.axhline(d3["mwpm_errors"], color=INK2, linewidth=1.2, linestyle=(0, (4, 2)))
    ax.text(xs[-1], d3["mwpm_errors"], "MWPM (unquantized)", ha="right", va="bottom", fontsize=8, color=INK2)
    ax.set_xticks(xs)
    ax.set_xticklabels([f"{b} bits" for b in bits] + ["unquantized"])
    ax.set_ylim(0, max(d3["errors"]["FULL_n1"], d3["one_copy"]["3_bits"]["errors"]) * 1.15)
    ax.set_xlabel("precision of every weight used by the exact matcher and the referee\n(error bars: 95% interval of the change against unquantized)")
    ax.set_ylabel(f"logical errors in {d3['blocks'] / 1e6:.0f} M blocks")
    ax.legend(frameon=False, fontsize=8, loc="center right")
    ax.set_title("Full combination, d = 11, p = 1e-3", fontsize=9, loc="left")
    fig.tight_layout()
    fig.savefig(path.join(OUT, "fig3_weight_precision.png"))
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    R = json.load(open(path.join(ART, "results.json")))
    fig1(R)
    if "C_verdict" in R:
        fig2(R)
    fig3(R)
    print("figures written to", OUT)
