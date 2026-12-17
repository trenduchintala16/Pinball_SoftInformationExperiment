"""Phase 9 B4: logical error rate against bits sent per round, one point per scheme, d = 7.
Small multiples by readout model (shared axes). Colour = where confidence is sent (3 groups, validated
all-pairs palette slots 1-3); marker shape = bits of confidence. Traffic uses the sparse encoding for
quantized schemes and 8 bits per readout for full precision. Writes artifacts/phase9/plots/B4_ler_vs_bits_d7.png
and the plotted numbers as a table (B4_points.json)."""
import os, json
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sb_common import ART, atomic_json

C = {"none": "#666666", "all": "#257de0", "fwd": "#f47230", "fwdR": "#00b894"}
MK = {"hard": "o", "full": "s", "q1": "^", "q2": "D", "one1": "v"}
LAB = {"hard": "no confidence", "full": "full precision (8 bits)", "q1": "1 extra bit", "q2": "2 extra bits", "one1": "1 bit, one-sided"}
TITLE = {"gauss_f0": "Gaussian, f_hard parameter 0", "gauss_f0.5": "Gaussian, f_hard parameter 0.5", "gauss_f0.85": "Gaussian, f_hard parameter 0.85", "trace_T1_50": "trace model, T1 = 50 us, boxcar"}

def main(d=7):
    S = json.load(open(os.path.join(ART, "B", "summary.json")))
    models = [m for m in TITLE if f"{m}|d={d}" in S]
    if not models: print("no d=7 points yet"); return
    fig, axes = plt.subplots(1, len(models), figsize=(4.3 * len(models), 4.6), sharex=True, sharey=True, squeeze=False)
    table = {}
    for ax, m in zip(axes[0], models):
        p = S[f"{m}|d={d}"]; T = p["traffic"]; L = p["ler"]; pts = []
        pts.append(("none", "hard", T["hard_all"], L["hard_all"], "hard MWPM, every window"))
        for v in ("full", "q1", "q2", "one1"): pts.append(("all", v, T[f"soft_all|{v}"]["sparse"], L[f"soft_all|{v}"], None))
        pts.append(("fwd", "hard", T["up|hard"], L["up|hard"], "Pinball + hard MWPM"))
        for v in ("full", "q1", "q2", "one1"): pts.append(("fwd", v, T[f"up|soft|{v}"]["sparse"], L[f"up|soft|{v}"], None))
        pts.append(("fwdR", "hard", T["R|hard"], L["R|hard"], None))
        for v in ("full", "q1", "q2", "one1"): pts.append(("fwdR", v, T[f"R|soft|{v}"]["sparse"], L[f"R|soft|{v}"], None))
        best = min((q for q in pts if q[0] in ("fwd", "fwdR") and q[1] in ("q1", "q2", "one1")), key=lambda q: q[3][0])
        for g, v, x, (y, se), lab in pts:
            ax.errorbar(x, y, yerr=1.96 * se, fmt=MK[v], ms=8, color=C[g], mec="white", mew=1.2, elinewidth=1, ecolor=C[g], alpha=0.95, zorder=3)
            if lab: ax.annotate(lab, (x, y), xytext=(0, 12), textcoords="offset points", ha="center", fontsize=8, color="#191919")
        g, v, x, (y, se), _ = best
        ax.annotate(f"best soft-on-forwarded:\n{LAB[v]}" + (" (with stage R)" if g == "fwdR" else ""), (x, y), xytext=(28, -34), textcoords="offset points", fontsize=8, color="#191919",
                    arrowprops=dict(arrowstyle="-", color="#666666", lw=0.8))
        ax.set_xscale("log"); ax.set_title(f"{TITLE[m]}\n(misreads with no warning at 1% false alarms: {p['f_hard_fpr1']:.2f})", fontsize=9, color="#191919")
        ax.set_xlabel("bits to room temperature per round (one basis)", fontsize=9); ax.grid(True, color="#e6e6e6", lw=0.6, zorder=0)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        for s in ("left", "bottom"): ax.spines[s].set_color("#999999")
        ax.tick_params(colors="#666666", labelsize=8)
        table[m] = [{"confidence_sent": g, "scheme": v, "bits_per_round": x, "ler": y, "se": se} for g, v, x, (y, se), _ in pts]
    axes[0][0].set_ylabel(f"logical error rate per {d}-round window (95% interval)", fontsize=9)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", color=C[g], ms=8, label=l) for g, l in (("none", "no predecoder, hard"), ("all", "no predecoder, confidence for every window"), ("fwd", "Pinball in front, confidence for forwarded windows"), ("fwdR", "Pinball + stage R in front, same"))]
    h += [Line2D([], [], marker=MK[v], ls="", color="#666666", ms=8, label=LAB[v]) for v in MK]
    fig.legend(handles=h, loc="lower center", ncol=5, fontsize=8, frameon=False)
    fig.suptitle(f"Simulated surface code, d = {d}, SI1000 p = 1e-3: logical error rate against bits sent (sparse encoding)", fontsize=10, color="#191919")
    fig.tight_layout(rect=(0, 0.09, 1, 0.95))
    os.makedirs(os.path.join(ART, "plots"), exist_ok=True); fn = os.path.join(ART, "plots", f"B4_ler_vs_bits_d{d}.png")
    fig.savefig(fn, dpi=150); atomic_json(os.path.join(ART, "plots", "B4_points.json"), table); print("wrote", fn)

if __name__ == "__main__":
    main()
