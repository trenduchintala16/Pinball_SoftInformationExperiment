'''
Summarize phase-4 results (idempotent; works on partial results).

Reads artifacts/phase4/E0..E5, writes tables and plots to
artifacts/phase4/plots/, and rewrites the "Phase 4" section of RESULTS.md
(between the PHASE4 markers). While any experiment is missing, the
section header says PARTIAL and lists what is pending. The comparison
against docs/phase4_predictions.md is generated as a table of measured
values next to each prediction. The verdicts are written by hand once
everything is in.

Plot colors: the dataviz skill's validated categorical palette, slots in
fixed order per discriminator (D0 blue, D1 aqua, D2 yellow, D3K8 green; E0
extras on other slots), plus a distinct marker per discriminator as a
second encoding. (The palette validator needs node, which is not
installed on this host; the palette is the skill's pre-validated
default.)

Usage: python summarize_phase4.py
'''

import glob
import json
import os
from os import path

import numpy as np

ROOT = path.dirname(path.abspath(__file__))
ART = os.environ.get("PHASE4_ART") or path.join(ROOT, "artifacts", "phase4")
PLOTS = path.join(ART, "plots")
RESULTS = os.environ.get("PHASE4_RESULTS") or path.join(ROOT, "RESULTS.md")
START, END = "<!-- PHASE4 START -->", "<!-- PHASE4 END -->"

COL = {"D0": "#257de0", "D0L": "#f47230", "D1": "#00b894", "D2": "#f2a600",
       "D2f": "#ee7fac", "D3K4": "#6a4ce2", "D3K8": "#008a17"}
MRK = {"D0": "o", "D0L": "v", "D1": "s", "D2": "D", "D2f": "P",
       "D3K4": "^", "D3K8": "X"}
QEC = ("D0", "D1", "D2", "D3K8")
EXPS = ("E0", "E1", "E2", "E3", "E4", "E5")


def load(pattern):
    out = {}
    for fn in sorted(glob.glob(path.join(ART, pattern))):
        try:
            with open(fn) as f:
                out[path.basename(fn)] = json.load(f)
        except Exception:
            pass
    return out


def f(x, n=2, pct=False):
    if x is None:
        return "-"
    if isinstance(x, float) and np.isnan(x):
        return "-"
    return f"{100 * x:.{n}f}%" if pct else f"{x:.{n}f}"


def t1_label(T1):
    return "inf" if T1 is None else f"{T1:g}"


# -- E0 -------------------------------------------------------------------

def e0_section(e0):
    if not e0:
        return ["_E0 pending._"], {}
    lines = []
    rows = {}
    for fn, r in e0.items():
        key = r["key"]
        rows[fn] = r
    lines.append("Calibration (boxcar, threshold 0, state-averaged error "
                 "= 5p unless infeasible):\n")
    lines.append("| point | T1/T_RO | s/sigma | feasible | P(err\\|0) | "
                 "P(err\\|1) | decay floor | library vs direct max\\|z\\| |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for fn, r in sorted(rows.items()):
        c = r["calibration"]
        lines.append(
            f"| {fn[:-5]} | {r['params']['T1_over_TRO']:.0f} | "
            f"{r['params']['snr']:.3f} | {c['feasible']} | "
            f"{f(c['err0'], 3, True)} | {f(c['err1'], 3, True)} | "
            f"{f(c['decay_floor'], 3, True)} | "
            f"{r['validation_vs_direct']['max_abs_z_misread']:.2f} |")
    lines.append("")
    lines.append("Per discriminator (`[trace T1=x, Dk]`; t = 0.001; "
                 "'pass|correct' = P(conf > t | correct readout), the veto's "
                 "false-pass rate):\n")
    lines.append("| point | disc | err\\|0 | err\\|1 | misread | decay share |"
                 " f_hard eff | f_hard (decay / noise) | pass\\|correct | "
                 "sum conf / misreads | herald prec / rec (transition) | "
                 "herald rec on decay misreads |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for fn, r in sorted(rows.items()):
        for k, s in r["discs"].items():
            lines.append(
                f"| {fn[:-5]} | {k} | {f(s['assign_err']['0'], 3, True)} | "
                f"{f(s['assign_err']['1'], 3, True)} | "
                f"{f(s['misread_rate'], 3, True)} | {f(s['decay_share'])} | "
                f"{f(s['f_hard_eff'], 3)} | {f(s['f_hard_eff_decay'])} / "
                f"{f(s['f_hard_eff_noise'])} | "
                f"{f(s['veto_pass_correct'], 3)} | "
                f"{f(s['sum_conf_over_misreads'])} | "
                f"{f(s['herald_precision_trans'])} / "
                f"{f(s['herald_recall_trans'])} | "
                f"{f(s['herald_recall_trans_misread'])} |")
    return lines, rows


def plot_e0(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(PLOTS, exist_ok=True)
    # f_hard vs T1/T_RO, one panel per p
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    for ai, (metric, title) in enumerate(
            (("f_hard_eff", "effective f_hard (misreads with conf <= t)"),
             ("misread_rate", "misread rate"),
             ("veto_pass_correct", "veto pass rate on correct readouts"))):
        ax = axes[ai]
        for p, ls in ((1e-3, "-"), (5e-4, "--")):
            pts = [(r["params"]["T1_over_TRO"], r) for r in rows.values()
                   if r["key"][0] == "si1000" and r["key"][1] == p
                   and r["key"][3] == 0 and r["key"][2] is not None]
            pts.sort(key=lambda x: x[0])
            if not pts:
                continue
            for k in ("D0", "D1", "D2", "D3K8", "D0L"):
                if k not in pts[0][1]["discs"]:
                    continue
                xs = [x for x, _ in pts]
                ys = [r["discs"][k][metric] for _, r in pts]
                if metric != "veto_pass_correct":
                    ys = [max(y, 1e-3) for y in ys]   # log axis floor
                ax.plot(xs, ys, ls, color=COL[k], marker=MRK[k], ms=8,
                        lw=2, label=f"{k}, p={p:g}")
        ax.set_xscale("log")
        if metric != "veto_pass_correct":
            ax.set_yscale("log")
        ax.set_xlabel("T1 / T_RO")
        ax.set_title(title, fontsize=10)
        ax.grid(alpha=0.25, lw=0.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    h, l_ = axes[0].get_legend_handles_labels()
    fig.legend(h, l_, fontsize=8, ncol=5, frameon=False, loc="lower center")
    fig.suptitle("E0: discriminators vs T1 / T_RO (solid p = 1e-3, dashed "
                 "p = 5e-4; log panels floored at 1e-3)  [trace]",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.savefig(path.join(PLOTS, "e0_fhard_vs_T1.png"), dpi=130)
    plt.close(fig)
    # calibration curves at T1 = 50, p = 1e-3
    r = rows.get("p=0.001_T1=50_gu=0.json")
    if r:
        fig, ax = plt.subplots(figsize=(5.5, 5))
        for k, s in r["discs"].items():
            cc = [c for c in s["calibration_curve"] if c["n"] >= 200]
            nz = [c for c in cc if c["n_misread"] > 0]
            z = [c for c in cc if c["n_misread"] == 0]
            ax.plot([c["pred_mean"] for c in nz],
                    [c["emp_misread"] for c in nz], "-",
                    color=COL.get(k, "#666"), marker=MRK.get(k, "o"), ms=6,
                    lw=1.5, label=k)
            # zero-misread bins: open marker at the 1/n upper bound
            ax.plot([c["pred_mean"] for c in z], [1.0 / c["n"] for c in z],
                    ls="none", marker=MRK.get(k, "o"), ms=6, mfc="none",
                    color=COL.get(k, "#666"))
        lo = 1e-8
        ax.plot([lo, 0.5], [lo, 0.5], color="#9c9c9c", lw=1, ls=":")
        ax.axvline(1e-3, color="#9c9c9c", lw=0.8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("predicted P(misread | trace)")
        ax.set_ylabel("empirical misread fraction")
        ax.set_title("E0 calibration, p = 1e-3, T1 = 50 us (bins n >= 200;"
                     " open = 0 misreads, plotted at 1/n)\nvertical line: "
                     "stage-R threshold t = 0.001",
                     fontsize=9)
        ax.legend(fontsize=8, frameon=False)
        ax.grid(alpha=0.25, lw=0.6)
        fig.tight_layout()
        fig.savefig(path.join(PLOTS, "e0_calibration_p1e-3_T1_50.png"),
                    dpi=130)
        plt.close(fig)


# -- QEC tables -------------------------------------------------------------

def qec_table(res_by_name, label_fn):
    lines = ["| point | disc | cov up | cov R | cov HR | R gain vs D0 up "
             "(pp, McNemar z) | wrong up / R / HR | new wrong R / HR "
             "(vs own up) | rescues/window R | R true frac | HR true frac |"
             " x misread | decay share | f_hard eff | pass\\|correct | "
             "oracle ceiling |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"
             "---|"]
    for name, r in res_by_name:
        for k, dd in r["per_disc"].items():
            u, R, H = dd["up"], dd["R"], dd["HR"]
            ro = dd["readout_in_context"]
            orc = dd.get("oracle", {}).get("restricted", {})
            lines.append(
                f"| {label_fn(name, r)} | {k} | {u['coverage_pct']:.2f}% | "
                f"{R['coverage_pct']:.2f}% | {H['coverage_pct']:.2f}% | "
                f"{R['cov_vs_D0_up_pp']:+.2f} ({R['cov_vs_D0_up_z']:.1f}) | "
                f"{u['n_wrong']} / {R['n_wrong']} / {H['n_wrong']} | "
                f"{R['new_wrong_vs_self_up']} / {H['new_wrong_vs_self_up']} "
                f"| {f(R.get('rescues_per_window'), 4)} | "
                f"{f(R.get('rescue_true_frac'), 3)} | "
                f"{f(H.get('rescue_true_frac'), 3)} | "
                f"{f(ro['x_misread_rate'], 3, True)} | "
                f"{f(ro['x_decay_share'])} | {f(ro['x_f_hard_eff'], 3)} | "
                f"{f(ro['x_veto_pass_correct'], 3)} | "
                + (f"{orc['coverage_ceiling_pct']:.2f}%" if orc else "-")
                + " |")
    return lines


def parse_e2(name):
    parts = dict(x.split("=") for x in name[:-5].split("_"))
    T1 = None if parts["T1"] == "inf" else float(parts["T1"])
    return int(parts["d"]), float(parts["p"]), T1, parts.get("frame",
                                                             "random")


def e2_section(e2):
    if not e2:
        return ["_E2 pending._"], []
    items = []
    for name, r in e2.items():
        try:
            items.append((parse_e2(name), name, r))
        except Exception:
            continue
    items.sort(key=lambda x: (x[0][3] != "random", -x[0][1], x[0][0],
                              x[0][2] if x[0][2] is not None else 1e9))
    lines = []
    scaled = [n for _, n, r in items if r.get("scaled_down")]
    if scaled:
        lines.append("**Scaled down by the 15-min cap:** "
                     + ", ".join(scaled) + "\n")
    lines += qec_table([(n, r) for _, n, r in items],
                       lambda n, r: f"d={r['meta']['d']} p={r['meta']['p']:g}"
                       f" T1={t1_label(parse_e2(n)[2])}"
                       + ("" if r['meta']['frame'] == "random"
                          else f" frame={r['meta']['frame']}")
                       + f" ({r['n_shots']} shots)")
    # recovery table (Q3)
    lines += ["", "Recovery of stage R's decay-limited gain (gain = R "
              "coverage minus D0-upstream coverage on the same shots; "
              "recovery = (gain_k - gain_D0) / (gain_D0,T1=inf - gain_D0)):\n",
              "| d | p | T1 | gain D0 | gain D1 | gain D2 | gain D3K8 | "
              "gain D0 at T1=inf | recovery D1 / D2 / D3K8 |",
              "|---|---|---|---|---|---|---|---|---|"]
    byk = {k: r for k, _, r in items}
    for (d, p, T1, fr), name, r in items:
        if fr != "random" or T1 is None:
            continue
        g = {k: r["per_disc"][k]["R"]["cov_vs_D0_up_pp"]
             for k in r["per_disc"]}
        ref = byk.get((d, p, None, "random"))
        ginf = ref["per_disc"]["D0"]["R"]["cov_vs_D0_up_pp"] if ref else None
        rec = []
        for k in ("D1", "D2", "D3K8"):
            if ginf is None or abs(ginf - g["D0"]) < 1e-9:
                rec.append("-")
            else:
                rec.append(f"{(g[k] - g['D0']) / (ginf - g['D0']):.2f}")
        lines.append(f"| {d} | {p:g} | {T1:g} | {g['D0']:+.2f} | "
                     f"{g.get('D1', 0):+.2f} | {g.get('D2', 0):+.2f} | "
                     f"{g.get('D3K8', 0):+.2f} | "
                     + (f"{ginf:+.2f}" if ginf is not None else "-")
                     + f" | {' / '.join(rec)} |")
    return lines, items


def plot_e2(items):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(PLOTS, exist_ok=True)
    ds = sorted({k[0] for k, _, _ in items})
    ps = sorted({k[1] for k, _, _ in items}, reverse=True)
    if not ds:
        return
    fig, axes = plt.subplots(len(ps), len(ds),
                             figsize=(4.6 * len(ds), 3.8 * len(ps)),
                             squeeze=False)
    for pi, p in enumerate(ps):
        for di, d in enumerate(ds):
            ax = axes[pi][di]
            pts = sorted([(k[2], r) for k, _, r in items
                          if k[0] == d and k[1] == p and k[3] == "random"],
                         key=lambda x: 1e9 if x[0] is None else x[0])
            if not pts:
                ax.axis("off")
                continue
            xs = np.arange(len(pts))
            for k in QEC:
                for pd, ls in (("up", ":"), ("R", "-")):
                    ys = [r["per_disc"][k][pd]["coverage_pct"]
                          for _, r in pts if k in r["per_disc"]]
                    if len(ys) != len(pts):
                        continue
                    ax.plot(xs, ys, ls, color=COL[k], marker=MRK[k], ms=8,
                            lw=2, label=f"{k} {pd}")
            ax.set_xticks(xs)
            ax.set_xticklabels([t1_label(t) for t, _ in pts])
            ax.set_xlabel("T1 (us)")
            ax.set_ylabel("coverage (%)")
            ax.set_title(f"d = {d}, p = {p:g}", fontsize=10)
            ax.grid(alpha=0.25, lw=0.6)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
    axes[0][0].legend(fontsize=7, ncol=2, frameon=False)
    fig.suptitle("E2 coverage [trace]:\nupstream (dotted), R(0.001) (solid)"
                 , fontsize=10)
    fig.tight_layout()
    fig.savefig(path.join(PLOTS, "e2_coverage_vs_T1.png"), dpi=130)
    plt.close(fig)


def e3_section(e3):
    if not e3:
        return ["_E3 pending._"]
    lines = []
    for name, r in e3.items():
        n = r["n_shots"]
        lines.append(f"{name}: {n:,} shots, {r['runtime_s'] / 3600:.2f} h"
                     + (" (stopped by the 1.5 h cap)" if r.get("scaled_down")
                        else "") + "\n")
        lines.append("| disc | predecoder | coverage | wrong | new wrong vs "
                     "own up (rate, 95% upper) | lost wrong | new wrong vs "
                     "D0 up | rescue true frac |")
        lines.append("|---|---|---|---|---|---|---|---|")
        for k, dd in r["per_disc"].items():
            for pn in ("up", "R", "HR"):
                e = dd[pn]
                nw = e["new_wrong_vs_self_up"]
                from math import sqrt
                z = 1.96
                ph = nw / n
                up95 = (ph + z * z / (2 * n) + z * sqrt(
                    ph * (1 - ph) / n + z * z / (4 * n * n))) / (1 + z * z / n)
                lines.append(
                    f"| {k} | {pn} | {e['coverage_pct']:.3f}% | "
                    f"{e['n_wrong']} | {nw} ({nw / n:.1e}, {up95:.1e}) | "
                    f"{e['lost_wrong_vs_self_up']} | "
                    f"{e['new_wrong_vs_D0_up']} | "
                    f"{f(e.get('rescue_true_frac'), 3)} |")
    return lines


def e4_section(e4):
    if not e4:
        return ["_E4 pending._"]
    return qec_table(sorted(e4.items()),
                     lambda n, r: f"[device] d={r['meta']['d']} "
                     f"({r['n_shots']} shots)")


def e1_section(e1):
    if not e1:
        return ["_E1 pending._"]
    lines = []
    for name, r in sorted(e1.items()):
        if name.startswith("seed"):
            lines.append(f"- (a) d={r['d']}: {r['equal_shots']:,} / "
                         f"{r['n_shots']:,} shots have identical detectors "
                         f"and observable -> **{'PASS' if r['pass'] else 'FAIL'}**")
        else:
            lines.append(
                f"- (b) d={r['d']}, {r['n_shots']:,} shots: upstream "
                f"coverage DEM {r['dem']['coverage_pct']:.3f}% vs trace "
                f"T1=inf D0 {r['trace_T1inf_D0']['coverage_pct']:.3f}% "
                f"(z = {r['z_coverage']:.2f}); wrong windows "
                f"{r['dem']['n_wrong']} vs {r['trace_T1inf_D0']['n_wrong']}"
                f" (z = {r['z_wrong']:.2f}) -> **{'PASS' if r['pass'] else 'FAIL'}**."
                f" For information, R(0.001): {r['dem']['R_coverage_pct_syn_f0']:.2f}%"
                f" `[syn f=0]` vs {r['trace_T1inf_D0']['R_coverage_pct']:.2f}%"
                f" `[trace T1=inf, D0]`.")
    return lines


def e5_section():
    fn = path.join(ART, "E5", "hardware_cost.md")
    if not path.exists(fn):
        return ["_E5 pending._"]
    with open(fn) as fh:
        return [fh.read()]


def prediction_check(e0, items, e3):
    '''Measured values next to each pre-registered numeric prediction.'''
    L = ["| prediction | predicted | measured |", "|---|---|---|"]

    def e0v(p, T1, k, m):
        r = e0.get(f"p={p:g}_T1={T1}_gu=0.json")
        return r["discs"][k][m] if r else None
    L.append(f"| P1 decay share D0, T1=50, p=1e-3 | 0.36-0.42 | "
             f"{f(e0v(0.001, 50, 'D0', 'decay_share'), 3)} |")
    L.append(f"| P1 decay share D0, T1=50, p=5e-4 | 0.71-0.79 | "
             f"{f(e0v(0.0005, 50, 'D0', 'decay_share'), 3)} |")
    for k, rng1, rng2 in (("D0", "0.20-0.26", "0.48-0.58"),
                          ("D2", "0.02-0.07", "0.04-0.10"),
                          ("D3K8", "0.01-0.06", "0.03-0.08")):
        L.append(f"| P2 f_hard {k}, T1=50, p=1e-3 / 5e-4 | {rng1} / {rng2} | "
                 f"{f(e0v(0.001, 50, k, 'f_hard_eff'), 3)} / "
                 f"{f(e0v(0.0005, 50, k, 'f_hard_eff'), 3)} |")
    byk = {k: r for k, _, r in items}
    r50 = byk.get((15, 0.001, 50.0, "random"))
    rinf = byk.get((15, 0.001, None, "random"))
    if r50:
        g = {k: r50["per_disc"][k]["R"]["cov_vs_D0_up_pp"]
             for k in r50["per_disc"]}
        L.append(f"| P3 D0 upstream coverage d=15 p=1e-3 T1=50 | 39.7 +- 1.5 "
                 f"| {r50['per_disc']['D0']['up']['coverage_pct']:.2f}% |")
        L.append(f"| P3 R gain D0, T1=50 | +3.5 to +6.5 pp | "
                 f"{g['D0']:+.2f} pp |")
        L.append(f"| P3 R gain best trace (D1/D2/D3K8), T1=50 | +5 to +9 pp "
                 f"| {g.get('D1', 0):+.2f} / {g.get('D2', 0):+.2f} / "
                 f"{g.get('D3K8', 0):+.2f} pp |")
        hr = {k: r50["per_disc"][k]["HR"]["coverage_pct"]
              - r50["per_disc"][k]["R"]["coverage_pct"] for k in ("D2", "D3K8")
              if k in r50["per_disc"]}
        L.append(f"| P4 HR - R coverage (D2, D3K8), d=15 T1=50 | < 0.3 pp | "
                 + " / ".join(f"{v:+.2f}" for v in hr.values()) + " pp |")
    if rinf:
        L.append(f"| P3 R gain D0, T1=inf | +4.5 to +8.5 pp | "
                 f"{rinf['per_disc']['D0']['R']['cov_vs_D0_up_pp']:+.2f} pp |")
    for name, r in (e3 or {}).items():
        nw = {k: (r["per_disc"][k]["R"]["new_wrong_vs_self_up"],
                  r["per_disc"][k]["HR"]["new_wrong_vs_self_up"])
              for k in r["per_disc"]}
        L.append("| P5 new wrong windows (R / HR) at d=11, E3 | D0-R 0-2; "
                 "trace R 0-5 | " + "; ".join(f"{k} {a}/{b}" for k, (a, b)
                                               in nw.items()) + " |")
    return L


def main():
    e0 = load("E0/*.json")
    e1 = load("E1/*.json")
    e2 = load("E2/*.json")
    e3 = load("E3/*.json")
    e4 = load("E4/*.json")
    e5 = path.exists(path.join(ART, "E5", "hardware_cost.json"))
    present = {"E0": bool(e0), "E1": len(e1) >= 4, "E2": len(e2) >= 25,
               "E3": bool(e3), "E4": len(e4) >= 2, "E5": e5}
    pending = [k for k in EXPS if not present[k]]
    e0_lines, e0_rows = e0_section(e0)
    e2_lines, items = e2_section(e2)
    try:
        if e0_rows:
            plot_e0(e0_rows)
        if items:
            plot_e2(items)
    except Exception as ex:   # plotting must never block the summary
        print("plot failed:", ex)
    hdr = "# Phase 4 (branch `trace-readout`): time-resolved readout"
    status = ("**PARTIAL: pending " + ", ".join(pending) + ".** Generated "
              "by summarize_phase4.py from whatever is on disk."
              if pending else "**All experiments present.** Generated by "
              "summarize_phase4.py. The hand-written assessment against "
              "docs/phase4_predictions.md is in the 'Phase 4 assessment' "
              "section above (kept outside these markers).")
    body = [START, hdr, "", status, "",
            "Labels: `[trace T1=x, Dk]` trace-model results, `[device]` E4, "
            "`[syn f=x]` phase 1-3 numbers. Pre-registration: "
            "docs/phase4_predictions.md (committed before launch). Model: "
            "src/trace_readout.py, src/discriminators.py, "
            "src/measurement_pipeline.py, src/predecoders_trace.py.", "",
            "## Pre-registered predictions vs measured (auto-generated)", ""]
    body += prediction_check(e0, items, e3)
    body += ["", "## E0. Discriminator characterization", ""] + e0_lines
    body += ["", "Plots: `artifacts/phase4/plots/e0_fhard_vs_T1.png`, "
             "`artifacts/phase4/plots/e0_calibration_p1e-3_T1_50.png`."]
    body += ["", "## E1. Pipeline validation", ""] + e1_section(e1)
    body += ["", "## E2. Coverage and safety `[trace T1=x, Dk]`", ""] + \
        e2_lines + ["", "Plot: `artifacts/phase4/plots/e2_coverage_vs_T1.png`."]
    body += ["", "## E3. Safety at scale (d = 11, p = 1e-3, T1 = 50 us)", ""] \
        + e3_section(e3)
    body += ["", "## E4. Device-calibrated readout `[device]` (circuit "
             "noise SI1000 at p = 1e-3; readout 1.2% at T1 = 23 us)", ""] + \
        e4_section(e4)
    body += ["", "## E5. Hardware cost (analytic)", ""] + e5_section()
    body += ["", END]
    section = "\n".join(body) + "\n"
    with open(RESULTS) as fh:
        txt = fh.read()
    if START in txt and END in txt:
        a = txt.index(START)
        b = txt.index(END) + len(END)
        # keep a hand-written assessment if one was placed after the markers
        txt = txt[:a] + section.rstrip("\n") + txt[b:]
    else:
        txt = txt.rstrip("\n") + "\n\n" + section
    tmp = RESULTS + ".tmp"
    with open(tmp, "w") as fh:
        fh.write(txt)
    os.replace(tmp, RESULTS)
    print("RESULTS.md Phase 4 section rewritten; pending:", pending or "none")


if __name__ == "__main__":
    main()
