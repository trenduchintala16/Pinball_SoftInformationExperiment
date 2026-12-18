"""Phase 9b figure: soft gain against readout error, one line per f_hard, d = 7, with the real device point.
Reads artifacts/phase9b/results.json; writes artifacts/phase9b/plots/gain_vs_readout_error.png."""
import os, json
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); ART = os.path.join(ROOT, "artifacts", "phase9b")
R = json.load(open(os.path.join(ART, "results.json"))); D = 7
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SER = {"0": ("#257de0", "o"), "0.5": ("#f47230", "s"), "0.85": ("#00b894", "^")}     # validated categorical slots 1-3
fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=160)
ax.axhline(0, color=INK2, lw=0.8)
ends = []
for fk, (col, mk) in SER.items():
    xs, ys, lo, hi = [], [], [], []
    for name, p in sorted(R["points"].items(), key=lambda kv: kv[1]["q"]):
        if p["d"] != D: continue
        o = p["f"][fk]["full"]; xs.append(100 * p["q"]); ys.append(100 * o["gain"]); lo.append(100 * (o["gain"] - o["gain_ci"][0])); hi.append(100 * (o["gain_ci"][1] - o["gain"]))
    if not xs: continue
    ax.errorbar(xs, ys, yerr=[lo, hi], color=col, lw=2, marker=mk, ms=8, mec="white", mew=1.5, capsize=3, elinewidth=1.2, label=f"simulated, f_hard parameter {fk}", zorder=3)
    ends.append((xs[-1], ys[-1], f"f_hard {fk}"))
dv = R["device"]; g = 100 * dv["real_soft_gain_s8"]["value"]; ci = [100 * x for x in dv["real_soft_gain_s8"]["ci95"]]
xq = 100 * dv["median_readout_error"]["all_8_qubits"]; xr = [100 * min(v for k, v in dv["readout_error_per_qubit_s8"].items() if k != "source"), 100 * max(v for k, v in dv["readout_error_per_qubit_s8"].items() if k != "source")]
ax.errorbar([xq], [g], yerr=[[g - ci[0]], [ci[1] - g]], xerr=[[xq - xr[0]], [xr[1] - xq]], color=INK, marker="D", ms=9, mec="white", mew=1.5, capsize=4, lw=0, elinewidth=1.4, zorder=4,
            label="Ankaa-2, real data (stability experiment)")
ax.annotate(f"real device: {g:.1f}% [{ci[0]:.1f}, {ci[1]:.1f}]\nqubits span {xr[0]:.1f}% to {xr[1]:.1f}% readout error", (xq, g), xytext=(xq + 1.0, g + 0.6), fontsize=9, color=INK, va="bottom")
ex = R.get("extra_matched_measured_f_hard", {}).get("points", {}).get(f"d={D}_q=0.05_fmatch")
if ex:
    o = ex["f"]["0.129"]["full"]; y = 100 * o["gain"]
    ax.errorbar([5.22], [y], yerr=[[y - 100 * o["gain_ci"][0]], [100 * o["gain_ci"][1] - y]], color=INK2, marker="o", ms=8, mfc="white", mec=INK2, mew=1.8, capsize=3, lw=0, elinewidth=1.2, zorder=5,
                label="simulated, f_hard set so 85.5% of misreads\ngive no warning (as on the device); 5% error, drawn offset")
for x, y, t in ends: ax.annotate(t, (x, y), xytext=(8, 0), textcoords="offset points", fontsize=9, color=INK, va="center")
ax.set_xlabel("readout error of every readout (%)", color=INK); ax.set_ylabel("soft gain: logical errors removed by soft decoding (%)", color=INK)
ax.set_title(f"Simulated soft gain against readout error, surface code distance {D}\n(bars: 95% paired bootstrap intervals; simulated final data readouts are decoded hard)", fontsize=10.5, color=INK, loc="left")
ax.set_xlim(0, max(9.4, xr[1] + 0.9)); ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
for s in ("left", "bottom"): ax.spines[s].set_color(INK2)
ax.tick_params(colors=INK2); ax.legend(frameon=False, fontsize=9, loc="upper right", labelcolor=INK)
os.makedirs(os.path.join(ART, "plots"), exist_ok=True); fig.tight_layout(); fig.savefig(os.path.join(ART, "plots", "gain_vs_readout_error.png")); print("wrote plot")
