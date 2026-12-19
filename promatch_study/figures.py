'''
Phase 10 figures (from artifacts/phase10/results.json), written to artifacts/phase10/plots/:
  fig1_error_vs_budget.png   error rate (timeouts counted as errors) against the cycle budget, one line per cap
  fig2_cycles_per_block.png  cycles per block against the physical error rate, one line per distance
  fig3_partB_variants.png    errors relative to MWPM for the Part B variants
  fig4_team_size.png         errors relative to MWPM against team size

  python promatch_study/figures.py
'''

import json
import os
from os import path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
ART = path.join(REPO, "artifacts", "phase10")
OUT = path.join(ART, "plots")
# categorical slots in fixed order (validated reference palette), text inks, recessive grid
SER = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "lines.linewidth": 2, "lines.markersize": 5.5, "legend.frameon": False,
                     "figure.dpi": 150, "savefig.bbox": "tight", "axes.titlesize": 9.5,
                     "axes.titleweight": "bold", "axes.titlelocation": "left"})
CAPS = (6, 10, 12, 14, 16)


def pstr(p):
    return f"{p:g}"


def fig1(R):
    pts = [k for k in ("our_d9_p0.001", "our_d11_p0.001", "our_d13_p0.001") if k in R["points"]]
    if not pts:
        return
    fig, axs = plt.subplots(1, len(pts), figsize=(4.1 * len(pts), 3.6), sharey=False)
    axs = [axs] if len(pts) == 1 else list(axs)
    for ax, k in zip(axs, pts):
        P = R["points"][k]
        xs_lab = None
        for ci, cap in enumerate(CAPS):
            rows = dict(P["C2"][f"cap{cap}"])
            rows.update(P["C2_extra_budgets"][f"cap{cap}"])
            fin = sorted((int(b), v) for b, v in rows.items() if b not in ("unlimited", "126"))
            xs = [b for b, _ in fin] + [1e6]
            ys = [v["rate"] for _, v in fin] + [rows["unlimited"]["rate"]]
            ys = [max(y, 0.3 / P["shots"]) for y in ys]
            ax.plot(xs, ys, marker="o", color=SER[ci], label=f"cap {cap}", markeredgecolor="white",
                    markeredgewidth=0.8)
            xs_lab = xs
        m = max(P["mwpm_rate"], 0.3 / P["shots"])
        ax.axhline(m, color=INK2, linestyle="--", linewidth=1.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(m / 2.2, ax.get_ylim()[1])
        ax.text(1e6, m / 1.15, "MWPM" + ("" if P["errors"]["mwpm"] else " (no error seen)"), color=INK2,
                fontsize=8, va="top", ha="right")
        ax.set_xticks([240, 1000, 10000, 100000, 1e6])
        ax.set_xticklabels(["240", "1k", "10k", "100k", "no limit"])
        ax.minorticks_off()
        ax.set_xlabel("cycle budget for the predecoder")
        ax.set_title(f"d = {P['d']}, p = {pstr(P['p'])} ({P['shots'] / 1e6:.0f} M blocks)")
    axs[0].set_ylabel("logical errors per block\n(over-budget blocks count as errors)")
    axs[-1].legend(loc="upper right", title="hand over at", fontsize=8, title_fontsize=8)
    fig.suptitle("Error rate against the cycle budget (SI1000): the budget only matters below about 1,000 cycles",
                 x=0.01, y=1.02, ha="left", fontsize=10.5, fontweight="bold")
    fig.savefig(path.join(OUT, "fig1_error_vs_budget.png"))
    plt.close(fig)


def fig2(R):
    stats = (("mean", "mean (blocks above 10 flags)"), ("p9999", "99.99th percentile"), ("max", "largest seen"))
    fig, axs = plt.subplots(1, 3, figsize=(11.5, 3.5), sharey=True)
    for ax, (st, title) in zip(axs, stats):
        for di, d in enumerate((7, 9, 11, 13)):
            xs, ys = [], []
            for p in (3e-4, 5e-4, 1e-3):
                P = R["points"].get(f"our_d{d}_p{p:g}")
                if P and "cap10" in P["C1"]:
                    xs.append(p)
                    ys.append(P["C1"]["cap10"]["cycles_engaged"][st])
            if xs:
                ax.plot(xs, ys, marker="o", color=SER[di], label=f"d = {d}", markeredgecolor="white",
                        markeredgewidth=0.8)
                if st != "mean":
                    ax.annotate(f"d = {d}", (xs[-1], ys[-1]), textcoords="offset points", xytext=(6, 0),
                                fontsize=8, color=INK, va="center")
        ax.axhline(240, color=INK2, linestyle="--", linewidth=1.2)
        if st == "mean":
            ax.text(1.4e-3, 255, "240 cycles (960 ns at 250 MHz)", color=INK2, fontsize=7.5, va="bottom",
                    ha="right")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([3e-4, 5e-4, 1e-3])
        ax.set_xticklabels(["3e-4", "5e-4", "1e-3"])
        ax.set_xlim(2.7e-4, 1.45e-3)
        ax.minorticks_off()
        ax.set_xlabel("physical error rate p (SI1000)")
        ax.set_title(title)
    axs[0].set_ylabel("predecoder cycles per block (cap 10)")
    axs[0].legend(loc="upper left", fontsize=8)
    fig.suptitle("Promatch cycles per block: tens on average, hundreds in the tail",
                 x=0.01, y=1.02, ha="left", fontsize=10.5, fontweight="bold")
    fig.savefig(path.join(OUT, "fig2_cycles_per_block.png"))
    plt.close(fig)


def fig3(R):
    names = (("promatch", "cap10", "full Promatch"), ("no_rescan", "no_rescan", "no rescan"),
             ("no_stranded", "no_stranded", "no stranded-flag rule"),
             ("no_early_stop", "no_early_stop", "no early stop"),
             ("pf5", None, "phase 5 partial forwarding"))
    pts = [k for k, v in R.get("chain", {}).items() if v["compare_ok"]]
    src = "chain"
    if not pts:
        pts = [k for k, v in R["points"].items() if v["regime"] == "our" and v["compare_ok"]]
        src = "points"
    pts = sorted(pts, key=lambda k: (R[src][k]["d"], R[src][k]["p"]))[-4:]
    if not pts:
        return
    fig, axs = plt.subplots(1, len(pts), figsize=(3.3 * len(pts) + 1.6, 2.9), sharey=True)
    axs = [axs] if len(pts) == 1 else list(axs)
    for ax, k in zip(axs, pts):
        P = R[src][k]
        ys, labs = [], []
        for i, (cn, mn, lab) in enumerate(names):
            key = cn if src == "chain" else mn
            tab = P["vs_mwpm"] if src == "chain" else P["B"]
            if key is None or key not in tab:
                continue
            v = tab[key]
            y = len(names) - 1 - i
            lo, hi = v["ratio_ci95"]
            ax.plot([lo, hi], [y, y], color=SER[0], linewidth=2, solid_capstyle="round")
            ax.plot([v["ratio"]], [y], "o", color=SER[0], markersize=7, markeredgecolor="white", markeredgewidth=1)
            ax.annotate(f"{v['ratio']:.3g}x", (hi, y), textcoords="offset points", xytext=(6, 0), fontsize=8,
                        va="center", color=INK)
            ys.append(y)
            labs.append(lab)
        ax.axvline(1, color=INK2, linestyle="--", linewidth=1.2)
        ax.text(1.06, -0.5, "MWPM", color=INK2, fontsize=8, va="bottom")
        ax.set_xscale("log")
        ax.set_yticks(ys)
        ax.set_yticklabels(labs)
        ax.set_ylim(-0.6, len(names) - 0.4)
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("logical errors / MWPM errors")
        ax.set_title(f"d = {P['d']}, p = {pstr(P['p'])}")
        lo_, hi_ = ax.get_xlim()
        ax.set_xlim(min(lo_, 0.8), hi_ * 2.2)
    fig.suptitle("Part B: errors relative to MWPM on the same blocks (cap 10, no cycle limit; bars are 95% intervals)",
                 x=0.01, y=1.04, ha="left", fontsize=10.5, fontweight="bold")
    fig.savefig(path.join(OUT, "fig3_partB_variants.png"))
    plt.close(fig)


def fig4(R):
    pts = [k for k, v in R["points"].items() if v["regime"] == "our" and v["compare_ok"]
           and v["vs_mwpm"]["cap10"]["excess"] >= 20]
    pts = [k for k in pts if R["points"][k]["vs_mwpm"]["cap10"]["ratio"] >= 1.15]
    pts = sorted(pts, key=lambda k: -R["points"][k]["vs_mwpm"]["cap10"]["ratio"])[:4]
    if not pts:
        return
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    for i, k in enumerate(pts):
        P = R["points"][k]
        xs = [1, 2, 4, 8]
        rows = [P["K2"][f"N{n}"] for n in xs]
        ys = [r["ratio"] for r in rows]
        lo = [r["ratio"] - r["ratio_ci95"][0] for r in rows]
        hi = [r["ratio_ci95"][1] - r["ratio"] for r in rows]
        ax.errorbar(xs, ys, yerr=[lo, hi], marker="o", color=SER[i], capsize=2.5, elinewidth=1.2,
                    label=f"d = {P['d']}, p = {pstr(P['p'])}", markeredgecolor="white", markeredgewidth=0.8)
        ax.annotate(f"d = {P['d']}, p = {pstr(P['p'])}", (8, ys[-1]), textcoords="offset points", xytext=(7, 0),
                    fontsize=8, va="center", color=INK)
    ax.axhline(1, color=INK2, linestyle="--", linewidth=1.2)
    ax.text(1, 0.97, "MWPM", color=INK2, fontsize=8, va="top")
    ax.set_yscale("log")
    ax.set_yticks([1, 2, 3, 5, 10, 15])
    ax.set_yticklabels(["1", "2", "3", "5", "10", "15"])
    ax.set_ylim(0.85, 17)
    ax.minorticks_off()
    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8])
    ax.set_xticklabels(["1", "2", "4", "8"])
    ax.set_xlim(0.9, 15)
    ax.set_xlabel("number of Promatch copies (referee keeps the lowest total weight)")
    ax.set_ylabel("logical errors / MWPM errors (log scale)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, fontsize=8, columnspacing=1.2)
    ax.set_title("Team of perturbed copies: error rate against team size (cap 10)")
    fig.savefig(path.join(OUT, "fig4_team_size.png"))
    plt.close(fig)


def main():
    os.makedirs(OUT, exist_ok=True)
    R = json.load(open(path.join(ART, "results.json")))
    for f in (fig1, fig2, fig3, fig4):
        f(R)
        print("done", f.__name__)


if __name__ == "__main__":
    main()
