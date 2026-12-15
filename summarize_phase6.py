'''
Summarize phase 6 (idempotent; works on partial results). Reads
artifacts/phase6/{testA,testB}, writes plots to artifacts/phase6/plots/,
rewrites the Phase 6 section of RESULTS.md between the PHASE6 markers.
Verdicts are computed from the pre-registered rules; the hand-written
assessment lives outside the markers.
'''

import glob
import json
import os
from os import path

import numpy as np

ROOT = path.dirname(path.abspath(__file__))
ART = path.join(ROOT, "artifacts", "phase6")
PLOTS = path.join(ART, "plots")
RESULTS = path.join(ROOT, "RESULTS.md")
START, END = "<!-- PHASE6 START -->", "<!-- PHASE6 END -->"

COL = {5: "#2a78d6", 7: "#2a78d6", 11: "#eb6834", 15: "#1baf7a"}
ACOL = {"hard": "#0b0b0b", "soft0.0": "#2a78d6", "soft0.5": "#eb6834"}


def load(pattern):
    out = {}
    for fn in sorted(glob.glob(path.join(ART, pattern))):
        try:
            with open(fn) as f:
                out[path.basename(fn)] = json.load(f)
        except Exception:
            pass
    return out


def testA_section(pts, lers, safety):
    L = []
    if not pts:
        return ["_Test A pending._"]
    rows = sorted(pts.values(), key=lambda r: (-r["p"], r["eta"], r["d"]))
    L.append("Grid results (`[syn f=x]`, matched FPR on correct readouts; "
             "'orc' = misread-oracle-recoverable share of forwarded windows, "
             "restricted k <= 3, correct class; ceiling = upstream coverage "
             "+ orc x forwarded):\n")
    L.append("| p | eta | ro err | d | up cov | fwd | 1P+mis | orc | ceiling"
             " | R gain 1% f0 | 3% f0 | 1% f.5 | 3% f.5 | true(3%,f.5) | "
             "new wrong (3%, f0 / f.5) | bw up->R(3%,f.5) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
             "---|")
    for r in rows:
        g = {k: r["rescue"][k] for k in r["rescue"]}
        k05, k03 = "fh=0.5_fpr=0.01", "fh=0.5_fpr=0.03"
        k00, k03f0 = "fh=0.0_fpr=0.01", "fh=0.0_fpr=0.03"
        L.append(
            f"| {r['p']:g} | {r['eta']} | {100 * r['readout_error']:.2f}% | "
            f"{r['d']} | {r['upstream']['coverage_pct']:.2f}% | "
            f"{100 * r['upstream']['forwarded_frac']:.1f}% | "
            f"{100 * r['census']['single_P_plus_misread_frac']:.1f}% | "
            f"{100 * r['census']['oracle_recoverable_frac']:.1f}% | "
            f"{r['census']['oracle_coverage_ceiling_pct']:.1f}% | "
            f"+{g[k00]['gain_pp']:.2f} | +{g[k03f0]['gain_pp']:.2f} | "
            f"+{g[k05]['gain_pp']:.2f} | +{g[k03]['gain_pp']:.2f} | "
            f"{g[k03]['true_rescue_frac']:.2f} | "
            f"{g[k03f0]['new_wrong_vs_upstream']} / "
            f"{g[k03]['new_wrong_vs_upstream']} | "
            f"{r['upstream']['bandwidth_reduction']:.2f}x -> "
            f"{g[k03]['bandwidth_reduction']:.2f}x |")
    if lers:
        L.append("\nEnd-to-end logical error rate at d = 7 (paired samples; "
                 "excess = Pinball+MWPM over MWPM-only):\n")
        L.append("| p | eta | shots | MWPM-only | Pinball+MWPM | excess |")
        L.append("|---|---|---|---|---|---|")
        for r in sorted(lers.values(), key=lambda r: (-r["p"], r["eta"])):
            L.append(f"| {r['p']:g} | {r['eta']} | {r['num_shots']:,} | "
                     f"{r['mwpm_only_ler']:.3g} ({r['mwpm_errors']}) | "
                     f"{r['pinball_mwpm_ler']:.3g} ({r['pinball_errors']}) |"
                     f" {r['excess_pct']:+.0f}% |")
    if safety:
        s = list(safety.values())[0]
        L.append(f"\nSafety run `[syn f={s['f_hard']}]`: d = {s['d']}, "
                 f"p = {s['p']:g}, eta = {s['eta']}, FPR = {s['fpr']}: "
                 f"{s['num_shots']:,} shots, {s['resolved']:,} rescued "
                 f"windows, new wrong = {s['wrong_new']} "
                 f"(rate {s['new_wrong_rate']:.2g}, 95% upper "
                 f"{s['new_wrong_upper95']:.2g}), true-rescue fraction "
                 f"{s['true_rescue_frac']:.3f}.")
    return L


def decide_HA(pts, safety):
    major = []
    all_f5_gains = []
    for r in pts.values():
        if r["readout_error"] > 0.02 + 1e-12:
            continue
        g = r["rescue"]["fh=0.5_fpr=0.03"]
        if r["d"] >= 11:
            all_f5_gains.append((g["gain_pp"], r["d"], r["p"], r["eta"]))
        orc = r["census"]["oracle_recoverable_frac"]
        if (orc >= 0.50 and r["d"] in (11, 15) and g["gain_pp"] >= 10.0
                and g["new_wrong_vs_upstream"] <= 2):
            major.append((r["d"], r["p"], r["eta"]))
    max_gain = max((x[0] for x in all_f5_gains), default=0.0)
    if major:
        verdict = "MAJOR lever in a regime"
    elif max_gain < 6.0:
        verdict = "MINOR everywhere"
    else:
        verdict = "MODERATE"
    return verdict, major, max_gain, all_f5_gains


def testB_section(pts):
    if not pts:
        return ["_Test B pending._"]
    L = []
    for name, r in sorted(pts.items()):
        n = r["num_shots"]
        L.append(f"\n**{r['code']}**, p = {r['p']:g}, eta = {r['eta']}, "
                 f"{n:,} shots `[syn]`"
                 + (f"; MWPM-alone LER {r['mwpm_alone_ler']:.3g}"
                    if "mwpm_alone_ler" in r else
                    f"; BP+OSD-alone LER {r['osd_alone_ler']:.3g}") + ":\n")
        L.append("| arm | cap | converged | 2nd-stage | wrong-conv rate | "
                 "mean iters | e2e LER (errors) |")
        L.append("|---|---|---|---|---|---|---|")
        for a in r["arms"]:
            for cap in ("5", "10", "20", "50"):
                v = r["arms"][a][cap]
                L.append(f"| {a} | {cap} | "
                         f"{100 * v['convergence_rate']:.2f}% | "
                         f"{100 * v['second_stage_rate']:.2f}% | "
                         f"{v['wrong_converged_rate']:.2g} | "
                         f"{v['mean_iters_converged']:.1f} | "
                         f"{v['e2e_ler']:.3g} ({v['e2e_errors']}) |")
        if "soft_syndrome_bp" in r:
            s = r["soft_syndrome_bp"]
            L.append(f"\nNative soft-syndrome BP (ldpc SoftInfoBpDecoder, "
                     f"measurement columns removed, detector LLRs by "
                     f"box-plus): convergence "
                     f"{100 * s['convergence_rate']:.2f}%, wrong-converged "
                     f"rate {s['wrong_converged_rate']:.2g}, BP-only e2e "
                     f"LER {s['e2e_ler_bp_only']:.3g}.")
    return L


def decide_HB(pts):
    promising, ratios = [], []
    for name, r in pts.items():
        for cap in ("50",):
            h = r["arms"]["hard"][cap]
            s = r["arms"]["soft0.5"][cap]
            ratio = (h["second_stage_rate"] /
                     max(s["second_stage_rate"], 1e-12))
            dconv = 100 * (s["convergence_rate"] - h["convergence_rate"])
            ok_safety = (s["wrong_converged_rate"]
                         <= h["wrong_converged_rate"] * 1.2 + 2.0 /
                         r["num_shots"]
                         and s["e2e_ler"] <= h["e2e_ler"] * 1.1 + 2.0 /
                         r["num_shots"])
            ratios.append((name, cap, ratio, dconv, ok_safety))
            if (ratio >= 1.5 or dconv >= 10.0) and ok_safety:
                promising.append((name, cap, ratio, dconv))
    best = max((x[2] for x in ratios), default=1.0)
    if promising:
        verdict = "PROMISING"
    elif best < 1.15:
        verdict = "WEAK"
    else:
        verdict = "MODERATE"
    return verdict, promising, ratios


def plots(ptsA, ptsB):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(PLOTS, exist_ok=True)
    if ptsA:
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
        for d, mk in ((7, "o"), (11, "s"), (15, "D")):
            for p, ls in ((1e-3, "-"), (5e-4, "--"), (2e-4, ":")):
                rs = sorted([r for r in ptsA.values()
                             if r["d"] == d and r["p"] == p],
                            key=lambda r: r["eta"])
                if not rs:
                    continue
                x = [r["readout_error"] * 100 for r in rs]
                axes[0].plot(x, [100 * r["census"][
                    "oracle_recoverable_frac"] for r in rs], ls, marker=mk,
                    color=COL[d], label=f"d={d}, p={p:g}", ms=5)
                axes[1].plot(x, [r["rescue"]["fh=0.5_fpr=0.03"]["gain_pp"]
                                 for r in rs], ls, marker=mk, color=COL[d],
                             ms=5)
        axes[0].axhline(50, color="#999", lw=0.8)
        axes[0].set_ylabel("oracle-recoverable share of forwarded (%)")
        axes[1].set_ylabel("stage R gain (pp), FPR 3%, f_hard 0.5")
        for ax in axes:
            ax.set_xlabel("readout error (%)")
            ax.grid(alpha=0.3, lw=0.6)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
        axes[0].legend(fontsize=7)
        fig.suptitle("Test A: misread-recoverable share and safe rescue "
                     "gain vs readout error [syn]")
        fig.tight_layout()
        fig.savefig(path.join(PLOTS, "a_vs_readout_error.png"), dpi=140)
        plt.close(fig)
    if ptsB:
        fig, ax = plt.subplots(figsize=(6.5, 4.2))
        xs = np.arange(len(ptsB))
        labels = []
        for i, (name, r) in enumerate(sorted(ptsB.items())):
            labels.append(f"{'BB72' if 'b2' in name else 'surf d=' + str(r.get('d', '?'))}\neta={r['eta']}")
            for j, a in enumerate(("hard", "soft0.0", "soft0.5")):
                v = r["arms"][a]["50"]
                ax.bar(i + (j - 1) * 0.25, 100 * v["second_stage_rate"],
                       width=0.23, color=ACOL[a],
                       label=a if i == 0 else None)
        ax.set_xticks(xs)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_ylabel("second-stage rate (%), cap 50")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3, axis="y", lw=0.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.suptitle("Test B: second-stage invocation, hard vs soft priors")
        fig.tight_layout()
        fig.savefig(path.join(PLOTS, "b_second_stage.png"), dpi=140)
        plt.close(fig)


def main():
    ptsA = load("testA/d=*.json")
    lers = load("testA/ler_*.json")
    safety = load("testA/safety_*.json")
    ptsB = load("testB/*.json")
    try:
        plots(ptsA, ptsB)
    except Exception as ex:
        print("plot failed:", ex)
    va, major, maxg, gains = decide_HA(ptsA, safety) if ptsA else (
        "pending", [], 0, [])
    vb, prom, ratios = decide_HB(ptsB) if ptsB else ("pending", [], [])

    body = [START, "# Phase 6 (branch `soft-regime`): readout-ratio sweep "
            "and BP with soft priors", "",
            "Generated by summarize_phase6.py. Pre-registration: "
            "docs/phase6_predictions.md (committed first). Labels: "
            "`[syn f=x]` synthetic Gaussian soft readout; every Test A "
            "number is SI1000 circuit noise at gate error p with the "
            "readout flip rescaled to eta*p (eta = 5 is stock SI1000). "
            "Matched FPR = share of correct readouts flagged.", ""]
    body += ["## Verdicts (pre-registered rules)", "",
             f"- **H-A: {va}.**" + (f" Qualifying points: {major}."
                                    if major else "") +
             f" Largest R gain at d >= 11, readout error <= 2%, FPR <= 3%, "
             f"f_hard = 0.5: **+{maxg:.2f} pp**.",
             f"- **H-B: {vb}.**" + (f" Qualifying: {prom}." if prom
                                    else "") + " Second-stage ratios "
             "(hard/soft0.5, cap 50): "
             + "; ".join(f"{n}: {r:.2f}x ({dc:+.1f} pp conv)"
                         for n, _, r, dc, _ in ratios) + ".", ""]
    body += ["## Test A: readout-ratio sweep", ""]
    body += testA_section(ptsA, lers, safety)
    body += ["", "Plot: artifacts/phase6/plots/a_vs_readout_error.png", ""]
    body += ["## Test B: BP with hard vs soft priors", ""]
    body += testB_section(ptsB)
    body += ["", "Plot: artifacts/phase6/plots/b_second_stage.png", "", END]
    section = "\n".join(body) + "\n"
    with open(RESULTS) as fh:
        txt = fh.read()
    if START in txt and END in txt:
        a = txt.index(START)
        b = txt.index(END) + len(END)
        txt = txt[:a] + section.rstrip("\n") + txt[b:]
    else:
        txt = txt.rstrip("\n") + "\n\n" + section
    tmp = RESULTS + ".tmp"
    with open(tmp, "w") as fh:
        fh.write(txt)
    os.replace(tmp, RESULTS)
    print(f"Phase 6 section written; A points {len(ptsA)}, LER {len(lers)},"
          f" B points {len(ptsB)}; H-A {va}; H-B {vb}")


if __name__ == "__main__":
    main()
