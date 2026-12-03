#!/usr/bin/env python3
'''
Idempotent phase-3 summarizer. Reads whatever JSON exists under
artifacts/phase3/ (or $PHASE3_ART), writes plots to <art>/plots/, and
rewrites the "Phase 3" section of RESULTS.md between the markers
<!-- PHASE3:BEGIN --> / <!-- PHASE3:END --> (appended if absent). When
experiments are missing the section opens with a "partial" header that
lists them. Safe to run at any time, including while run_phase3.sh is
still going.

Usage:  python summarize_phase3.py [--no-results-md]
'''

import argparse
import glob
import json
import os
import re
import sys
import time
from os import path

import numpy as np

ROOT = path.dirname(path.abspath(__file__))
ART = os.environ.get("PHASE3_ART") or path.join(ROOT, "artifacts", "phase3")
PLOTS = path.join(ART, "plots")
RESULTS = path.join(ROOT, "RESULTS.md")
BEGIN, END = "<!-- PHASE3:BEGIN -->", "<!-- PHASE3:END -->"
# Hand-written assessment, inserted verbatim at the top of the section.
ASSESSMENT = path.join(ROOT, "docs", "phase3_assessment.md")

# reference categorical palette (dataviz skill), fixed slot order
SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
         "#6a4ce2", "#ec4647"]
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"

EXPECTED = {
    "D1 forwarded census": ("forwarded_census", 6),
    "D2 stage-U sweep": ("unknown_sweep", 24),
    "D2x d=7 safety supplement": ("unknown_sweep_d7x", 6),
    "D3 safety at scale": ("safety_at_scale", 1),
    "D4 continuous operation": ("continuous_ler", 1),
    "D5 calibrated rerun": ("calibrated_unknown", 2),
}


def jl(pattern):
    out = []
    for fn in sorted(glob.glob(path.join(ART, pattern))):
        try:
            with open(fn) as f:
                out.append(json.load(f))
        except Exception as e:  # half-written files are impossible
            print(f"skip {fn}: {e}")   # (atomic writes), but be safe
    return out


def pct(x, nd=2):
    return f"{x:.{nd}f}%"


def sci(x):
    return f"{x:.2e}"


def status():
    done, pending, progress = [], [], []
    for name, (sub, n) in EXPECTED.items():
        got = len(glob.glob(path.join(ART, sub, "*.json")))
        (done if got >= n else pending).append(f"{name} ({got}/{n})")
        for ck in glob.glob(path.join(ART, sub, "_partial", "*.json")):
            try:
                c = json.load(open(ck))
                progress.append(f"{name}: checkpoint {path.basename(ck)} "
                                f"{len(c['done'])} chunks done")
            except Exception:
                pass
    return done, pending, progress


# --------------------------------------------------------------------------
# plotting helpers

def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
        "xtick.color": TEXT2, "ytick.color": TEXT2, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "lines.linewidth": 2,
        "lines.markersize": 6})
    return plt


def _save(fig, name):
    os.makedirs(PLOTS, exist_ok=True)
    fn = path.join(PLOTS, name)
    fig.savefig(fn, dpi=150, bbox_inches="tight", facecolor="white")
    import matplotlib.pyplot as plt
    plt.close(fig)
    return path.relpath(fn, ROOT)


# --------------------------------------------------------------------------
# D1

def sec_d1(lines):
    data = jl("forwarded_census/*.json")
    lines.append("## D1. What is in the forwarded windows "
                 "(`experiments/forwarded_census.py`)\n")
    if not data:
        lines.append("_pending_\n")
        return {}
    data.sort(key=lambda x: (x["error_rate"], x["distance"]))
    wc = data[0]["window_classes"]
    lines.append("Window-level label = lowest-order ground-truth explanation "
                 "of the residual (definitions in `src/forwarded_census.py`). "
                 "Fractions are of forwarded windows.\n")
    hdr = ["d", "p", "shots", "upstream cov", "fwd"] + wc + ["capped (>8)"]
    lines.append("| " + " | ".join(hdr) + " |")
    lines.append("|" + "---|" * len(hdr))
    for x in data:
        s = x["summary"]
        row = [str(x["distance"]), f"{x['error_rate']:g}",
               f"{s['n_shots']:,}", pct(s["upstream_coverage_pct"]),
               pct(100 * s["forwarded_frac"], 1)]
        row += [pct(100 * s["window_label_frac"][k], 1) for k in wc]
        row.append(pct(100 * s["capped_frac"], 2))
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")
    lines.append("Cluster-level classes (fraction of residual clusters) and "
                 "the split of `other`:\n")
    cc = data[0]["cluster_classes"]
    hdr = ["d", "p"] + cc + ["other: M1D1 1-flag (edge ate partner)",
                             "other: M1D1 non-R"]
    lines.append("| " + " | ".join(hdr) + " |")
    lines.append("|" + "---|" * len(hdr))
    for x in data:
        s = x["summary"]
        ob = s.get("other_cluster_breakdown_frac", {})
        row = [str(x["distance"]), f"{x['error_rate']:g}"]
        row += [pct(100 * s["cluster_label_frac"][k], 1) for k in cc]
        row += [pct(100 * ob.get("M1D1_1flag", 0), 1),
                pct(100 * ob.get("M1D1_nonR", 0), 1)]
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")
    lines.append("**Oracle ceiling** (un-flip only TRUE misreads; "
                 "recoverable AND in the correct logical class). "
                 "Restricted = stage U's candidate region + weight cap "
                 "(perfect-confidence ceiling of stage U). Fractions of "
                 "forwarded windows; the coverage ceiling is upstream "
                 "coverage plus those windows.\n")
    hdr = ["d", "p", "restricted k<=1", "k<=2", "k<=3",
           "unrestricted k<=3", "un-flip all misreads", "coverage ceiling "
           "(restricted k<=3)", "size-0 decompositions"]
    lines.append("| " + " | ".join(hdr) + " |")
    lines.append("|" + "---|" * len(hdr))
    ceil = {}
    for x in data:
        s = x["summary"]
        r, u = s["oracle_restricted"], s["oracle_unrestricted"]
        row = [str(x["distance"]), f"{x['error_rate']:g}"]
        row += [pct(100 * r[f"k<={k}"]["recoverable_correct_frac"], 1)
                for k in (1, 2, 3)]
        row += [pct(100 * u["k<=3"]["recoverable_correct_frac"], 1),
                pct(100 * s["oracle_all"]["correct_frac"], 1),
                pct(r["k<=3"]["coverage_ceiling_pct"]),
                str(s["size0_decomposes"])]
        ceil[(x["distance"], x["error_rate"])] = \
            r["k<=3"]["coverage_ceiling_pct"]
        lines.append("| " + " | ".join(row) + " |")
    lines.append("")
    try:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(7.5, 0.45 * len(data) + 1.4))
        ylab = [f"d={x['distance']}, p={x['error_rate']:g}" for x in data]
        left = np.zeros(len(data))
        for ci, k in enumerate(wc):
            v = np.array([100 * x["summary"]["window_label_frac"][k]
                          for x in data])
            ax.barh(ylab, v, left=left, color=SLOTS[ci % 8], height=0.6,
                    edgecolor="white", linewidth=1, label=k)
            left += v
        ax.set_xlabel("share of forwarded windows (%)")
        ax.set_xlim(0, 100)
        ax.grid(axis="y", visible=False)
        ax.legend(ncol=4, fontsize=7, loc="upper center",
                  bbox_to_anchor=(0.5, -0.25))
        ax.set_title("D1: lowest-order explanation of forwarded windows",
                     color=TEXT, loc="left")
        lines.append(f"![census]({_save(fig, 'd1_census.png')})\n")
    except Exception as e:
        lines.append(f"_(plot failed: {e})_\n")
    return ceil


# --------------------------------------------------------------------------
# D2

def _key(r):
    return (r["use_R"], r["u_threshold"], r["k_max"], r["tiebreak"])


def sec_d2(lines, ceil):
    data = jl("unknown_sweep/*.json")
    d7x = {(x["error_rate"], x["f_hard"]): x
           for x in jl("unknown_sweep_d7x/*.json")}
    best = None
    bfn = path.join(ART, "best_u.json")
    if path.exists(bfn):
        best = json.load(open(bfn))
    lines.append("## D2. Stage U sweep (`experiments/unknown_sweep.py`)\n")
    if not data:
        lines.append("_pending_\n")
        return best
    lines.append("Synthetic confidence model (optimistic; read every row "
                 "with its f_hard). Paired samples: upstream, R and U see "
                 "identical windows, so `new wrong` = n_wrong(variant) - "
                 "n_wrong(upstream) is exactly the wrong windows the variant "
                 "created. Oracle ceiling = restricted k<=3, same samples.\n")
    if best:
        lines.append(f"**Selected best U** (pre-registered rule, "
                     f"`artifacts/phase3/best_u.json`): u = "
                     f"{best['u_threshold']}, k_max = {best['k_max']}, "
                     f"use_R = {best['use_R']}, tiebreak = "
                     f"{best['tiebreak']} -- source: {best.get('source')}.\n")
    data.sort(key=lambda x: (x["error_rate"], x["f_hard"], x["distance"]))
    hdr = ["d", "p", "f_hard", "shots", "upstream cov (wrong)",
           "R(0.001) cov (new wrong)", "selected U cov (new wrong, true%)",
           "max-cov U with new wrong <= R's", "oracle ceiling",
           "U share of oracle gap"]
    lines.append("| " + " | ".join(hdr) + " |")
    lines.append("|" + "---|" * len(hdr))
    curves = {}
    for x in data:
        up = x["upstream"]
        rr = next(r for r in x["R_only"] if r["threshold"] == 0.001)
        rnew = rr["n_wrong"] - up["n_wrong"]
        sel = None
        if best:
            sel = next((r for r in x["U"] if _key(r) ==
                        (best["use_R"], best["u_threshold"], best["k_max"],
                         best["tiebreak"])), None)
        ok = [r for r in x["U"] if r["n_wrong"] - up["n_wrong"] <= rnew]
        bp = max(ok, key=lambda r: r["coverage_pct"]) if ok else None
        oc = x["oracle"]["restricted"]["k<=3"]["coverage_ceiling_pct"]
        row = [str(x["distance"]), f"{x['error_rate']:g}", str(x["f_hard"]),
               f"{x['num_shots']:,}",
               f"{pct(up['coverage_pct'])} ({up['n_wrong']})",
               f"{pct(rr['coverage_pct'])} ({rnew})"]
        if sel:
            row.append(f"{pct(sel['coverage_pct'])} "
                       f"({sel['n_wrong'] - up['n_wrong']}, "
                       f"{100 * sel['u_true_frac']:.0f}%)")
        else:
            row.append("--")
        row.append(f"{pct(bp['coverage_pct'])} [u={bp['u_threshold']} "
                   f"k={bp['k_max']} R={int(bp['use_R'])} "
                   f"{bp['tiebreak'][:4]}]" if bp else "--")
        row.append(pct(oc))
        gap = oc - up["coverage_pct"]
        row.append(pct(100 * (sel["coverage_pct"] - up["coverage_pct"]) /
                       gap, 0) if sel and gap > 0 else "--")
        lines.append("| " + " | ".join(row) + " |")
        curves.setdefault((x["error_rate"], x["f_hard"]), []).append(
            (x["distance"], up["coverage_pct"], rr["coverage_pct"],
             sel["coverage_pct"] if sel else np.nan, oc))
    lines.append("")

    # k_max / tiebreak / use_R ablation at d=15 (or largest d), p=1e-3
    big = [x for x in data if x["error_rate"] == 0.001]
    if big:
        dmax = max(x["distance"] for x in big)
        lines.append(f"Ablation at d = {dmax}, p = 1e-3 (coverage %, new "
                     f"wrong in parentheses), u = 0.001 and u = 0.01:\n")
        hdr = ["f_hard", "u", "use_R", "k=1 none", "k=2 none", "k=3 none",
               "k=2 confidence", "ambiguous fwd (k=2)",
               "mean candidates", "mean / max brute cost (k=2)"]
        lines.append("| " + " | ".join(hdr) + " |")
        lines.append("|" + "---|" * len(hdr))
        for x in sorted((x for x in big if x["distance"] == dmax),
                        key=lambda x: x["f_hard"]):
            upw = x["upstream"]["n_wrong"]
            for u in (0.001, 0.01):
                for useR in (False, True):
                    def g(k, tb):
                        r = next((r for r in x["U"] if _key(r) ==
                                  (useR, u, k, tb)), None)
                        return r
                    cells = []
                    for k, tb in ((1, "none"), (2, "none"), (3, "none"),
                                  (2, "confidence")):
                        r = g(k, tb)
                        cells.append(f"{r['coverage_pct']:.2f} "
                                     f"({r['n_wrong'] - upw})" if r
                                     else "dropped")
                    r2 = g(2, "none")
                    lines.append("| " + " | ".join(
                        [str(x["f_hard"]), str(u), str(useR)] + cells +
                        [str(r2["u_ambiguous_forwarded"]),
                         f"{r2['mean_candidates']:.1f}",
                         f"{r2['mean_brute_cost']:.0f} / "
                         f"{r2['max_brute_cost']}"]) + " |")
        lines.append("")

    if d7x:
        lines.append("D2x (d = 7, 5 M-shot safety supplement), new wrong "
                     "windows vs upstream for R(0.001) and the selected U:\n")
        lines.append("| p | f_hard | shots | upstream wrong | R new wrong | "
                     "selected-U new wrong | selected-U coverage |")
        lines.append("|---|---|---|---|---|---|---|")
        for (p, fh), x in sorted(d7x.items()):
            up = x["upstream"]
            rr = next(r for r in x["R_only"] if r["threshold"] == 0.001)
            sel = next((r for r in x["U"] if best and _key(r) == (
                best["use_R"], best["u_threshold"], best["k_max"],
                best["tiebreak"])), None)
            lines.append(f"| {p:g} | {fh} | {x['num_shots']:,} | "
                         f"{up['n_wrong']} | {rr['n_wrong'] - up['n_wrong']}"
                         f" | {sel['n_wrong'] - up['n_wrong'] if sel else '--'}"
                         f" | {pct(sel['coverage_pct']) if sel else '--'} |")
        lines.append("")

    try:
        plt = _plt()
        keys = sorted(k for k in curves if k[0] == 0.001)
        if keys:
            fig, axs = plt.subplots(1, len(keys), figsize=(3.3 * len(keys),
                                                         3.0), sharey=True)
            axs = np.atleast_1d(axs)
            for ax, k in zip(axs, keys):
                c = sorted(curves[k])
                ds = [t[0] for t in c]
                for j, (lab, col) in enumerate((
                        ("upstream", SLOTS[0]), ("R (t=0.001)", SLOTS[1]),
                        ("selected U", SLOTS[2]),
                        ("oracle ceiling", SLOTS[6]))):
                    ax.plot(ds, [t[j + 1] for t in c], marker="o",
                            color=col, label=lab,
                            linestyle="--" if j == 3 else "-")
                ax.set_title(f"p=1e-3, f_hard={k[1]}", color=TEXT,
                             loc="left", fontsize=9)
                ax.set_xlabel("distance d")
                ax.set_xticks(ds)
            axs[0].set_ylabel("coverage (%)")
            axs[-1].legend(fontsize=7, loc="lower left")
            lines.append(f"![coverage]({_save(fig, 'd2_coverage_vs_d.png')})"
                         "\n")
    except Exception as e:
        lines.append(f"_(plot failed: {e})_\n")
    return best


# --------------------------------------------------------------------------
# D3-D5

def sec_d3(lines):
    lines.append("## D3. Safety at scale (`experiments/safety_at_scale.py`)"
                 "\n")
    data = jl("safety_at_scale/*.json")
    if not data:
        for ck in glob.glob(path.join(ART, "safety_at_scale", "_partial",
                                      "*.json")):
            c = json.load(open(ck))
            if c.get("counts"):
                n = int(np.asarray(c["counts"]["n_shots"]))
                w = c["counts"]["wrong"]
                lines.append(f"_running: {n:,} shots so far; wrong windows "
                             f"upstream/R/U = {w}_\n")
                return
        lines.append("_pending_\n")
        return
    x = data[0]
    v = x["variants"]
    n = x["num_shots"]
    upw = v["upstream"]["n_wrong"]
    lines.append(f"d = {x['distance']}, p = {x['error_rate']:g}, f_hard = "
                 f"{x['f_hard']}, **{n:,} shots** "
                 f"({x['runtime_seconds'] / 3600:.2f} h, "
                 f"{'stopped by the time cap' if x['stopped_by_deadline'] else 'shot target reached'}). "
                 f"U config: {x['U_config']}.\n")
    lines.append("| variant | coverage | wrong | new wrong vs upstream | "
                 "95% upper bound on new-wrong rate |")
    lines.append("|---|---|---|---|---|")
    from math import log
    for name, r in v.items():
        new = r["n_wrong"] - upw
        # Poisson 95% upper bound for the new-wrong count (exact for 0)
        ub = _poisson_upper(new) / n if name != "upstream" else None
        lines.append(f"| {name} | {pct(r['coverage_pct'], 3)} | "
                     f"{r['n_wrong']} | {new if name != 'upstream' else '--'}"
                     f" | {sci(ub) if ub is not None else sci(r['wrong_rate_upper95_wilson']) + ' (total)'} |")
    lines.append(f"\nU detail: {x['U_detail']}; R detail: {x['R_detail']}.\n")


def _poisson_upper(k, conf=0.95):
    from scipy.stats import chi2
    return 0.5 * chi2.ppf(conf, 2 * (k + 1))


def sec_d4(lines):
    lines.append("## D4. Continuous operation (`experiments/"
                 "continuous_ler.py`, `src/sliding_windows.py`)\n")
    data = jl("continuous_ler/*.json")
    if not data:
        lines.append("_pending_\n")
        return
    x = data[0]
    lines.append(f"d = {x['distance']}, p = {x['error_rate']:g}, W = "
                 f"{x['W']}, f_hard = {x['f_hard']}: {x['num_runs']:,} "
                 f"continuous runs and {x['num_isolated_windows']:,} "
                 f"isolated windows. Per-logical-window LER (error counts in "
                 f"parentheses). *Spliced frame* = the specified carry-"
                 f"forward (resolved windows' corrections in the frame, MWPM "
                 f"on forwarded windows only); *raw fallback* = MWPM on the "
                 f"whole raw history if anything is forwarded.\n")
    m = x["mwpm_only"]
    lines.append("| decoder | isolated | continuous, spliced frame | "
                 "continuous, raw fallback | errors in mixed runs | "
                 "coverage iso / cont |")
    lines.append("|---|---|---|---|---|---|")
    lines.append(f"| MWPM only | {sci(m['isolated_per_window_ler'])} "
                 f"({m['errors_isolated']}) | "
                 f"{sci(m['continuous_per_window_ler'])} "
                 f"({m['errors_continuous']}) | same | -- | -- |")
    for k, r in x["variants"].items():
        lines.append(
            f"| {k} + MWPM | {sci(r['isolated_per_window_ler'])} "
            f"({r['errors_isolated']}) | "
            f"{sci(r['continuous_per_window_ler'])} "
            f"({r['errors_continuous']}) | "
            f"{sci(r['continuous_rawfallback_per_window_ler'])} "
            f"({r['errors_continuous_rawfallback']}) | "
            f"{r['errors_continuous_mixed_runs']} | "
            f"{pct(r['isolated_coverage_pct'])} / "
            f"{pct(float(np.mean(r['continuous_coverage_by_window_pct'])))}"
            f" |")
    lines.append("")
    try:
        plt = _plt()
        fig, ax = plt.subplots(figsize=(6.5, 3))
        names = ["MWPM only"] + [f"{k}+MWPM" for k in x["variants"]]
        iso = [m["isolated_per_window_ler"]] + \
            [r["isolated_per_window_ler"] for r in x["variants"].values()]
        spl = [m["continuous_per_window_ler"]] + \
            [r["continuous_per_window_ler"] for r in x["variants"].values()]
        raw = [m["continuous_per_window_ler"]] + \
            [r["continuous_rawfallback_per_window_ler"]
             for r in x["variants"].values()]
        xs = np.arange(len(names))
        wdt = 0.26
        for j, (lab, vals) in enumerate((("isolated", iso),
                                         ("continuous, spliced", spl),
                                         ("continuous, raw fallback", raw))):
            ax.bar(xs + (j - 1) * wdt, vals, wdt * 0.92, color=SLOTS[j],
                   label=lab)
        ax.set_xticks(xs)
        ax.set_xticklabels(names)
        ax.set_ylabel("per-window LER")
        ax.grid(axis="x", visible=False)
        ax.legend(fontsize=7)
        ax.set_title("D4: isolated vs continuous", color=TEXT, loc="left")
        lines.append(f"![continuous]({_save(fig, 'd4_continuous.png')})\n")
    except Exception as e:
        lines.append(f"_(plot failed: {e})_\n")


def sec_d5(lines):
    lines.append("## D5. Calibrated readout model "
                 "(`experiments/calibrated_unknown.py`)\n")
    data = jl("calibrated_unknown/*.json")
    if not data:
        lines.append("_pending_\n")
        return
    x0 = data[0]
    lines.append(f"Calibrated: mu = {x0['mu_cal']:.3f}, f_hard = "
                 f"{x0['f_hard_cal']} (Ali et al.; f_hard is a "
                 f"placeholder). Same samples decoded with the invented "
                 f"model at f_hard = 0 and 0.6. U config: {x0['U_config']}."
                 f"\n")
    names = list(x0["variants"])
    lines.append("| d | shots | " + " | ".join(names) +
                 " | oracle ceiling | U gain retained (cal / inv f_hard=0) |")
    lines.append("|" + "---|" * (len(names) + 4))
    for x in sorted(data, key=lambda x: x["distance"]):
        v = x["variants"]
        upw = v["upstream"]["n_wrong"]
        cells = [f"{pct(v[k]['coverage_pct'])} ({v[k]['n_wrong'] - upw if k != 'upstream' else upw})"
                 for k in names]
        up = v["upstream"]["coverage_pct"]
        g_cal = v["U_cal"]["coverage_pct"] - up
        g_inv = v["U_inv_fh0"]["coverage_pct"] - up
        ret = f"{100 * g_cal / g_inv:.0f}%" if g_inv > 0 else "--"
        lines.append(f"| {x['distance']} | {x['num_shots']:,} | " +
                     " | ".join(cells) +
                     f" | {pct(x['oracle_restricted_ceiling_pct']['k<=3'])}"
                     f" | {ret} |")
    lines.append("\n(cells: coverage (new wrong vs upstream; upstream cell "
                 "shows its own wrong count))\n")


# --------------------------------------------------------------------------

def build():
    done, pending, progress = status()
    lines = [BEGIN, "", "# Phase 3 (branch `unknown-stage`)", ""]
    ts = time.strftime("%Y-%m-%d %H:%M %Z")
    if pending:
        lines.append(f"> **PARTIAL ({ts}): experiments still pending: "
                     f"{', '.join(pending)}.** Complete: "
                     f"{', '.join(done) or 'none'}. This section is "
                     f"regenerated by `python summarize_phase3.py`; numbers "
                     f"below are final only for completed experiments.")
        if progress:
            lines.append(">")
            for p in progress:
                lines.append(f"> - {p}")
        lines.append("")
    else:
        lines.append(f"_All phase-3 experiments complete; generated {ts} by "
                     f"`summarize_phase3.py`._\n")
    lines.append("Design: [docs/unknown_stage.md](docs/unknown_stage.md). "
                 "Predictions and decision rules, fixed before launch: "
                 "[docs/phase3_preregistration.md]"
                 "(docs/phase3_preregistration.md). All stage-R/U numbers "
                 "use the synthetic soft-readout model unless marked "
                 "calibrated (D5); f_hard = 0 is the optimistic extreme. "
                 "Interpretation against the pre-registered rules is added "
                 "by hand after all experiments finish.\n")
    # Hand-written interpretation lives outside the generated block so that
    # re-running this script never overwrites it.
    if path.exists(ASSESSMENT):
        lines.append(open(ASSESSMENT).read().rstrip("\n") + "\n")
    ceil = sec_d1(lines)
    sec_d2(lines, ceil)
    sec_d3(lines)
    sec_d4(lines)
    sec_d5(lines)
    lines += ["", END, ""]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-results-md", action="store_true")
    a = ap.parse_args()
    text = build()
    os.makedirs(ART, exist_ok=True)
    with open(path.join(ART, "SUMMARY.md"), "w") as f:
        f.write(text)
    if a.no_results_md:
        print(text)
        return
    old = open(RESULTS).read() if path.exists(RESULTS) else ""
    if BEGIN in old and END in old:
        new = re.sub(re.escape(BEGIN) + ".*?" + re.escape(END) + r"\n?",
                     lambda _: text, old, flags=re.S)
    else:
        new = old.rstrip("\n") + "\n\n" + text
    tmp = RESULTS + ".tmp"
    with open(tmp, "w") as f:
        f.write(new)
    os.replace(tmp, RESULTS)
    print(f"RESULTS.md Phase 3 section rewritten "
          f"({'partial' if status()[1] else 'complete'}); "
          f"summary also in {path.relpath(path.join(ART, 'SUMMARY.md'), ROOT)}")


if __name__ == "__main__":
    main()
