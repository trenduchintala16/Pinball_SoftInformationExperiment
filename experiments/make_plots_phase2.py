'''
Phase-2 plots from ../artifacts/{rescue,edge_gate,bulk_gate}/.

    python3 make_plots_phase2.py     # writes PNGs into ../artifacts/plots/
'''

import json
import glob
from os import makedirs, path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
PLOTS = path.join(REPO_ROOT, "artifacts", "plots")

# fixed categorical order (validated reference palette): f_hard series
FH_COLORS = {0.0: "#2a78d6", 0.3: "#eb6834", 0.6: "#1baf7a"}
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e7e6e2"
SURFACE = "#fcfcfb"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "text.color": INK, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.edgecolor": GRID, "axes.linewidth": 1.0,
    "grid.color": GRID, "grid.linewidth": 0.8,
    "font.size": 11, "axes.titlesize": 12,
    "legend.frameon": False,
})


def style_axes(ax):
    ax.grid(True, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def load_dir(name):
    out = {}
    for f in glob.glob(path.join(REPO_ROOT, "artifacts", name, "*.json")):
        with open(f) as fh:
            r = json.load(fh)
        out[(r["distance"], r["error_rate"])] = r
    return out


def plot_rescue(rescue):
    '''Coverage vs wrong-window rate, one panel per (d, p), one curve per
    f_hard, upstream Pinball marked.'''
    keys = sorted(rescue)
    ncol = 3
    nrow = (len(keys) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.0 * ncol, 3.6 * nrow))
    axes = np.atleast_1d(axes).ravel()
    for ax in axes[len(keys):]:
        ax.set_visible(False)
    for ax, (d, p) in zip(axes, keys):
        r = rescue[(d, p)]
        up = r["upstream"]
        n = r["num_shots"]
        for fh in r["f_hards"]:
            rows = r["rescue"][str(fh)]
            cov = [row["coverage_pct"] for row in rows]
            wr = [max(row["wrong_rate"], 0.3 / n) for row in rows]
            ax.plot(cov, wr, "-o", color=FH_COLORS[fh], lw=2, ms=4,
                    label=f"f_hard={fh}")
        ax.plot(up["coverage_pct"], max(up["wrong_rate"], 0.3 / n), "s",
                color=INK, ms=9, mfc="none", mew=2, label="upstream")
        ax.set_yscale("log")
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_title(f"d = {d}, p = {p:g}", color=INK)
        ax.set_xlabel("coverage (%)")
        ax.set_ylabel("wrong windows / shot")
        style_axes(ax)
    axes[0].legend(fontsize=8, loc="best")
    fig.suptitle("Soft rescue: coverage vs wrong-window rate "
                 "(threshold sweep; square = upstream Pinball)", y=1.0)
    fig.tight_layout()
    fig.savefig(path.join(PLOTS, "rescue_coverage_vs_wrong.png"), dpi=160)
    plt.close(fig)


def plot_rescue_coverage_gain(rescue, t_safe=0.001):
    '''Coverage gain (pp) at the fixed safe threshold vs d, per p, per
    f_hard: the headline Part B picture. (The "best" threshold would be
    0 at points whose wrong counts are all zero, where confidence is
    unused and the f_hard curves collapse -- the fixed safe threshold is
    the honest operating point.)'''
    ps = sorted({p for _, p in rescue})
    fig, axes = plt.subplots(1, len(ps), figsize=(4.0 * len(ps), 3.8),
                             sharey=True)
    for ax, p in zip(np.atleast_1d(axes), ps):
        ds = sorted(d for d, pp in rescue if pp == p)
        for fh in [0.0, 0.3, 0.6]:
            gains, xs = [], []
            for d in ds:
                r = rescue[(d, p)]
                up = r["upstream"]
                row = next(x for x in r["rescue"][str(fh)]
                           if x["threshold"] == t_safe)
                xs.append(d)
                gains.append(row["coverage_pct"] - up["coverage_pct"])
            ax.plot(xs, gains, "-o", color=FH_COLORS[fh], lw=2, ms=6,
                    label=f"f_hard={fh}")
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_title(f"p = {p:g}", color=INK)
        ax.set_xlabel("code distance d")
        style_axes(ax)
    np.atleast_1d(axes)[0].set_ylabel("coverage gain (pp)")
    np.atleast_1d(axes)[0].legend(fontsize=9)
    fig.suptitle(f"Soft rescue: coverage gained at threshold {t_safe}")
    fig.tight_layout()
    fig.savefig(path.join(PLOTS, "rescue_gain_vs_d.png"), dpi=160)
    plt.close(fig)


def plot_gates(gate, name, title):
    keys = sorted(gate)
    ncol = len(keys)
    fig, axes = plt.subplots(1, ncol, figsize=(3.6 * ncol, 3.8))
    for ax, (d, p) in zip(np.atleast_1d(axes), keys):
        r = gate[(d, p)]
        n = r["num_shots"]
        for fh in r["f_hards"]:
            rr = r["rescue"][str(fh)]
            cov = rr["coverage_pct"]
            wr = [max(w, 0.3 / n) for w in rr["wrong_rate"]]
            ax.plot(cov, wr, "-o", color=FH_COLORS[fh], lw=2, ms=4,
                    label=f"f_hard={fh}")
            ax.plot(cov[0], max(rr["wrong_rate"][0], 0.3 / n), "s",
                    color=INK, ms=9, mfc="none", mew=2)
        ax.set_yscale("log")
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_title(f"d = {d}, p = {p:g}", color=INK)
        ax.set_xlabel("coverage (%)")
        style_axes(ax)
    np.atleast_1d(axes)[0].set_ylabel("wrong windows / shot")
    np.atleast_1d(axes)[0].legend(fontsize=8)
    fig.suptitle(title + " (square = upstream, |z| threshold sweep)")
    fig.tight_layout()
    fig.savefig(path.join(PLOTS, name), dpi=160)
    plt.close(fig)


def main():
    makedirs(PLOTS, exist_ok=True)
    rescue = load_dir("rescue")
    if rescue:
        plot_rescue(rescue)
        plot_rescue_coverage_gain(rescue)
    edge = load_dir("edge_gate")
    if edge:
        plot_gates(edge, "edge_gate_cov_vs_wrong.png",
                   "Edge-primitive confidence gate")
    bulk = load_dir("bulk_gate")
    if bulk:
        plot_gates(bulk, "bulk_gate_cov_vs_wrong.png",
                   "Bulk space-like confidence gate")
    print(f"Phase-2 plots written to {PLOTS}")


if __name__ == "__main__":
    main()
