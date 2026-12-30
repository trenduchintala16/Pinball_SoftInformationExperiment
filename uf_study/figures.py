'''Phase 12 figures (artifacts/phase12/plots/), from results.json and the stored run files.

  fig1_ratio_vs_distance.png   ratio to MWPM against distance at p = 1e-3: union-find variants (this phase)
                               and the two Promatch designs (phase 11, different blocks)
  fig2_steps_and_diameter.png  distribution of growth steps per block and of cluster diameter, per distance
                               (drawn as the share at or above each value, which is what a design has to allow for)

Colours: categorical slots 1 to 5 of the default palette in their fixed order (blue, orange, aqua, yellow,
magenta); Promatch lines are also dashed with square markers and every line's last value is printed at its
end. Distances in figure 2 are an ordered quantity: one hue, light to dark, plus a marker shape per distance.
(The palette validator of the plotting guide needs node, which is not installed here; the five colours are
used in the guide's documented, pre-validated order.)
'''

import json
import sys
from os import path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import matplotlib.ticker   # noqa: E402,F401

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from uf_study.uf_core import ART   # noqa: E402
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
SEQ = {7: "#b6d5f8", 9: "#84b9f3", 11: "#338ced", 13: "#1b64be", 15: "#0e3d7e"}
MARK = {7: "v", 9: "o", 11: "s", 13: "^", 15: "D"}      # shape as well as shade, so distance is not colour alone
LEN = {"eq": "equal lengths", "q2": "2-bit weights", "q3": "3-bit weights", "q4": "4-bit weights"}
COR = {"peel": "peeling", "match": "matching inside clusters"}


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(AXIS)
    ax.tick_params(colors=INK2, labelsize=9, length=3)
    ax.grid(True, which="major", color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def vname(n):
    o, l, c = n.split("_")
    return f"union-find, {LEN[l]}, {COR[c]}"


def spread(ys, gap):
    '''Move label positions (log10 units) apart so that they do not overlap; keeps the order.'''
    idx = np.argsort(ys)
    out = np.array(ys, dtype=float)
    for _ in range(100):
        moved = False
        for a, b in zip(idx[:-1], idx[1:]):
            if out[b] - out[a] < gap:
                m = (gap - (out[b] - out[a])) / 2
                out[a] -= m
                out[b] += m
                moved = True
        if not moved:
            break
    return out


def fig1(R):
    A = R["A_accuracy"]
    pf = R["pulse_friendly"]["chosen"]
    pts = [("d9_p0.001", 9), ("d11_p0.001", 11), ("d13_p0.001", 13)]
    pts = [(k, d) for k, d in pts if k in A and A[k]["compare_ok"]]
    uf = ["a_eq_peel", R["pulse_friendly"]["best_with_peeling"], pf]
    uf = list(dict.fromkeys(uf))[:3]
    series = []
    for i, n in enumerate(uf):
        y = [A[k]["variants"][n]["ratio_to_mwpm"] for k, _ in pts]
        ci = [A[k]["variants"][n]["ratio_to_mwpm_ci95"] for k, _ in pts]
        series.append((vname(n) + (" (pulse-friendly choice)" if n == pf else ""), CAT[i], "-", "o", y, ci))
    for j, (key, lab) in enumerate((("baseline", "Promatch baseline (phase 11)"),
                                    ("full_combination", "Promatch full combination (phase 11)"))):
        y = [A[k]["phase11_promatch_different_blocks"][key][0] for k, _ in pts]
        ci = [A[k]["phase11_promatch_different_blocks"][key][1:] for k, _ in pts]
        series.append((lab, CAT[3 + j], (0, (4, 2)), "s", y, ci))
    fig, ax = plt.subplots(figsize=(9.2, 5.6), dpi=150)
    fig.patch.set_facecolor("white")
    xs = [d for _, d in pts]
    for thr, txt in ((2.0, "2.0: at or below, union-find clears the bar"), (4.0, "4.0: at or above, it does not")):
        ax.axhline(thr, color=AXIS, lw=1, zorder=1)
        ax.text(xs[0] - 0.55, thr * 1.04, txt, color=INK2, fontsize=8, va="bottom", ha="left")
    ends = []
    for lab, col, ls, mk, y, ci in series:
        y = np.array(y)
        lo = y - np.array([c[0] for c in ci])
        hi = np.array([c[1] for c in ci]) - y
        ax.errorbar(xs, y, yerr=[lo, hi], color=col, lw=2, ls=ls, marker=mk, ms=7, mec="white", mew=1.2,
                    capsize=3, elinewidth=1.2, zorder=3, label=lab)
        ends.append((lab, col, y[-1]))
    ly = spread([np.log10(e[2]) for e in ends], 0.075)
    for (lab, col, yv), yy in zip(ends, ly):
        ax.plot([xs[-1] + 0.08, xs[-1] + 0.2], [yv, 10 ** yy], color=AXIS, lw=0.8, clip_on=False)
        ax.text(xs[-1] + 0.24, 10 ** yy, f"{yv:.2f}" if yv < 10 else f"{yv:.1f}", color=INK, fontsize=9,
                va="center", ha="left", fontweight="bold")
    ax.set_yscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels([f"d = {d}" for d in xs])
    ax.set_xlim(xs[0] - 0.6, xs[-1] + 0.9)
    allv = [v for s in series for v in s[4]]
    ax.set_ylim(min(0.9, min(allv) * 0.85), max(allv) * 1.5)
    ticks = [t for t in (1, 2, 4, 10, 20, 50) if ax.get_ylim()[0] <= t <= ax.get_ylim()[1]]
    ax.set_yticks(ticks)
    ax.set_yticklabels([str(t) for t in ticks])
    ax.minorticks_off()
    style(ax)
    ax.set_ylabel("logical errors / MWPM's (log scale)", color=INK2, fontsize=10)
    ax.set_title("Logical errors relative to full matching (MWPM), SI1000, p = 1e-3", color=INK, fontsize=12,
                 loc="left", pad=26)
    ax.text(0, 1.035, "Bars: 95% paired intervals. Union-find: same blocks as its MWPM. Promatch: quoted from "
            "phase 11, measured on different blocks.", transform=ax.transAxes, color=INK2, fontsize=8.5)
    leg = ax.legend(loc="upper left", fontsize=8.5, frameon=False, labelcolor=INK2, handlelength=3.2)
    for t in leg.get_texts():
        t.set_color(INK2)
    fig.tight_layout()
    fig.savefig(path.join(ART, "plots", "fig1_ratio_vs_distance.png"), facecolor="white")
    plt.close(fig)


def fig2(R):
    pf = R["pulse_friendly"]["chosen"]
    lk = pf.split("_")[1]
    runs = []
    for tag, d in (("point", 9), ("main", 11), ("point", 13), ("point", 15)):
        fn = path.join(ART, tag, f"d{d}_p0.001.json")
        if path.exists(fn):
            runs.append((d, json.load(open(fn))))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), dpi=150)
    fig.patch.set_facecolor("white")
    unit = "half-edge steps" if lk == "eq" else f"unit steps; an edge of rounded weight q is 2q units ({LEN[lk]})"
    panels = (("steps", f"Growth steps until every cluster is even or at the boundary\n({unit})",
               "share of blocks needing at least this many steps"),
              ("diameter", "Cluster diameter in links\n(how far the odd-or-even signal travels)",
               "share of clusters at least this wide"))
    for ax, (hk, title, yl) in zip(axes, panels):
        for d, r in runs:
            h = np.asarray(r[f"hd/a_{lk}/{hk}"], dtype=float)
            nz = np.flatnonzero(h)
            x = np.arange(nz[-1] + 1)
            y = h[:nz[-1] + 1][::-1].cumsum()[::-1] / h.sum()      # share with at least x
            m = y > 0
            ax.plot(x[m], y[m], color=SEQ[d], lw=2, marker=MARK[d], ms=6, mec="white", mew=0.8, label=f"d = {d}")
        ax.set_yscale("log")
        style(ax)
        ax.set_title(title, color=INK, fontsize=10.5, loc="left")
        ax.set_ylabel(yl + " (log)", color=INK2, fontsize=9.5)
        ax.set_xlabel("steps" if hk == "steps" else "links", color=INK2, fontsize=9.5)
        ax.margins(x=0.05)
        ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        leg = ax.legend(fontsize=8.5, frameon=False, loc="upper right")
        for t in leg.get_texts():
            t.set_color(INK2)
    fig.suptitle(f"Union-find, all odd clusters growing at once, {LEN[lk]}, SI1000, p = 1e-3", color=INK,
                 fontsize=12, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(path.join(ART, "plots", "fig2_steps_and_diameter.png"), facecolor="white")
    plt.close(fig)


def main():
    import os
    os.makedirs(path.join(ART, "plots"), exist_ok=True)
    R = json.load(open(path.join(ART, "results.json")))
    fig1(R)
    fig2(R)
    print("wrote 2 figures")


if __name__ == "__main__":
    main()
