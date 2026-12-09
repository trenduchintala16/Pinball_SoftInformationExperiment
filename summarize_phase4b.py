#!/usr/bin/env python
'''
Phase 4b summary. Idempotent; works on partial results.

Reads artifacts/phase4b/B0..B6, writes tables to
artifacts/phase4b/plots/tables.md, plots to artifacts/phase4b/plots/, and
(re)writes the "Phase 4b" section of RESULTS.md between
<!-- PHASE4B START --> and <!-- PHASE4B END -->. If
docs/phase4b_assessment.md exists (hand-written answers to Q1-Q5), it is
placed at the top of the section. The numbers the assessment needs are
printed and saved to artifacts/phase4b/plots/key_numbers.json.

Usage: python summarize_phase4b.py [--art DIR] [--no_results]
'''

import argparse
import glob
import json
import os
from os import path

import numpy as np

ROOT = path.dirname(path.abspath(__file__))
START, END = "<!-- PHASE4B START -->", "<!-- PHASE4B END -->"
T1S = (20, 50, 100, 200)
DISCS = ("D0", "D1", "D3K4", "D3K8", "D2cK8", "D2cK16", "D2cK32", "D2")
MAIN3 = ("D0", "D3K8", "D2")
FPRS = ("0.0001", "0.001", "0.01")


def lj(fn):
    try:
        with open(fn) as f:
            return json.load(f)
    except Exception:
        return None


def pct(x, nd=2):
    return "n/a" if x is None else f"{100 * x:.{nd}f}%"


def tab(header, rows):
    out = ["| " + " | ".join(header) + " |",
           "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def sci(x):
    return "n/a" if x is None else f"{x:.2e}"


# ---------------------------------------------------------------- B0
def sec_b0(art, key):
    out = ["## B0. Calibration fix and validation"]
    cal = lj(path.join(art, "B0", "calibration.json"))
    if cal is None:
        return out + ["", "*pending*"]
    rows = []
    for name, r in cal["rows"].items():
        rows.append([name, f"{100*r['analytic_avg']:.4f}%",
                     f"{100*r['direct_avg']:.4f}% ({100*r['direct_rel_dev']:+.2f}% "
                     f"+- {100*r['direct_rel_se']:.2f}%, z = {r['direct_z']:+.1f})",
                     f"{100*r['lib_avg']:.5f}% ({100*r['lib_rel_dev']:+.4f}%)",
                     f"{100*r['lib_draw_rel_dev']:+.2f}%",
                     "n/a" if r["phase4_lib_avg"] is None else
                     f"{100*r['phase4_lib_avg']:.4f}% ({100*r['phase4_lib_rel_dev']:+.2f}%)"])
    out += ["",
            "**Cause of the phase-4 miss.** The analytic calibration is exact. "
            "The QEC simulation draws readouts from a finite library, so its "
            "effective boxcar error is the library's realized error. A 2^20-trace "
            "library has a binomial scatter of 1.0-1.4% relative (one sigma); the "
            "phase-4 libraries scatter around their targets with both signs, and "
            "the T1 = inf library landed 2.5% high (0.5126%). The ring-up transient "
            "is not involved: the analytic formula already integrates over it.",
            "",
            "**Fix.** Stratified libraries (`src/trace_readout_b.py`): for each "
            "prepared state the four strata {transition or not} x {boxcar correct or "
            "misread} get exactly their analytic share of the 2^21 library traces. "
            "The boxcar error is then exact to 1/L.",
            "",
            "Boxcar (D0) assignment error, average of the two prepared states. "
            "\"Direct\" = 10^7 freshly generated traces per state, no library. "
            "\"Library\" = population value of the new library. \"10^7 draws\" = "
            "relative deviation seen in 10^7 uniform draws per state from the library.",
            "",
            tab(["library", "target (analytic)", "direct, 10^7 traces/state",
                 "new library (rel. dev.)", "10^7 draws", "phase-4 library"],
                rows),
            "",
            f"New libraries within 0.5% of target: **{cal['library_within_0.5pct']}** "
            f"(largest deviation "
            f"{100*max(abs(r['lib_rel_dev']) for r in cal['rows'].values()):.4f}%). "
            f"Direct generation consistent with the analytic value at 3 sigma: "
            f"**{cal['direct_consistent_with_analytic_3sigma']}** "
            f"(max |z| = {cal['max_abs_direct_z']:.2f} over {len(cal['rows'])} libraries). "
            "The p = 5e-4, T1 = 20 us row is the pre-registered infeasible point "
            "(target = the fallback total error, not 5p)."]
    key["b0_lib_ok"] = cal["library_within_0.5pct"]
    rows = []
    for d in (7, 11):
        r = lj(path.join(art, "B0", f"seed_equality_d={d}.json"))
        if r:
            rows.append([d, f"{r['equal_shots']}/{r['n_shots']}",
                         "PASS" if r["pass"] else "FAIL"])
    if rows:
        out += ["", "**Test (a)**, perfect readout, measurement pipeline vs Stim's "
                "detector sampler, seed for seed:", "",
                tab(["d", "identical shots", "result"], rows)]
    rows = []
    allpass = True
    seen = False
    for d in (7, 11):
        for tag, lab in (("", "phase-4 shot count and seeds"),
                         ("_ext", "extended")):
            r = lj(path.join(art, "B0", f"dem_vs_trace_d={d}{tag}.json"))
            if not r:
                continue
            seen = True
            allpass &= r["pass"]
            key[f"b0_b_d{d}{tag}"] = {
                "dem": r["dem"]["coverage_pct"],
                "trace": r["trace_T1inf_D0"]["coverage_pct"],
                "diff": r["diff_pp"], "se": r["diff_se_pp"],
                "z": r["z_coverage"], "pass": r["pass"],
                "misread": r["trace_T1inf_D0"]["misread_rate"]}
            rows.append([d, lab, f"{r['n_shots']:,}",
                         f"{r['dem']['coverage_pct']:.3f} +- {r['dem']['se_pp']:.3f}",
                         f"{r['trace_T1inf_D0']['coverage_pct']:.3f} +- "
                         f"{r['trace_T1inf_D0']['se_pp']:.3f}",
                         f"{r['diff_pp']:+.3f} +- {r['diff_se_pp']:.3f}",
                         f"{r['z_coverage']:+.2f}",
                         f"{r['dem']['n_wrong']} / {r['trace_T1inf_D0']['n_wrong']}"
                         f" (z = {r['z_wrong']:+.2f})",
                         f"{100*r['trace_T1inf_D0']['misread_rate']:.4f}%",
                         "PASS" if r["pass"] else "FAIL"])
            if tag == "" and "phase4" in r:
                p4 = r["phase4"]
                rows.append([d, "phase 4 (old library), quoted",
                             f"{p4['n_shots']:,}",
                             f"{p4['dem_coverage_pct']:.3f}",
                             f"{p4['trace_coverage_pct']:.3f}",
                             f"{p4['trace_coverage_pct']-p4['dem_coverage_pct']:+.3f}",
                             f"{p4['z_coverage']:+.2f}", "",
                             f"{100*p4['trace_misread_rate']:.4f}%",
                             "PASS" if p4["pass"] else "FAIL"])
    if seen:
        key["b0_b_all_pass"] = bool(allpass)
        out += ["", "**Test (b)**, T1 = inf, boxcar D0 `[trace T1=inf, D0]` vs the "
                "DEM pipeline `[SI1000 DEM]`, upstream Pinball, p = 1e-3. Two-sample "
                "test; pass = |z| < 3 on coverage and on wrong windows.", "",
                tab(["d", "run", "shots", "DEM coverage %", "trace coverage %",
                     "difference (pp)", "z", "wrong windows DEM / trace",
                     "trace misread rate", "result"], rows),
                "",
                "**Pipeline status: " + ("VALIDATED** (all runs of test (b) pass)."
                                         if allpass else
                                         "UNVALIDATED PIPELINE** (test (b) fails "
                                         "in at least one run); every number below "
                                         "carries that label.")]
    return out


# ---------------------------------------------------------------- B1
def b1_file(art, p, T1):
    return lj(path.join(art, "B1", f"p={p:g}_T1={T1}.json"))


def sec_b1(art, key):
    out = ["## B1. Discriminator ROC and sanity checks (no QEC)"]
    any_ = False
    out += ["",
            "Flag rule R: confidence-of-misread > t. Rule HR: the same, or herald "
            "set. TPR = flagged fraction of that discriminator's own misreads; FPR "
            "= flagged fraction of its own correct readouts. 2.1M traces per "
            "prepared state. `+-` is one binomial standard error."]
    for p in (1e-3, 5e-4):
        for T1 in T1S:
            r = b1_file(art, p, T1)
            if not r:
                continue
            any_ = True
            rows = []
            for k, s in r["discs"].items():
                ta = s["roc_R"]["tpr_at"]
                hr = s["roc_HR"]
                p4 = s["phase4_point"]
                rows.append([
                    k, f"{100*s['err0']:.4f} / {100*s['err1']:.4f}",
                    f"{100*s['err']:.4f}", f"{s['roc_R']['auc']:.4f}"]
                    + [f"{ta[f]['tpr']:.3f} +- {ta[f]['se']:.3f}" for f in FPRS]
                    + ["none" if hr is None else
                       f"{hr['floor_fpr']:.2e} / {hr['floor_tpr']:.3f}",
                       f"{p4['R']['fpr']:.3f} / {p4['R']['tpr']:.3f}",
                       f"{p4['HR']['fpr']:.3f} / {p4['HR']['tpr']:.3f}",
                       f"{s['ece']:.2e} ({s['ece_over_error_rate']:.2f})"])
            out += ["", f"### p = {p:g}, T1 = {T1} us `[trace T1={T1}]`", "",
                    tab(["disc", "error % (prep 0 / prep 1)", "error % (avg)",
                         "AUC (rule R)", "TPR at FPR=1e-4", "TPR at FPR=1e-3",
                         "TPR at FPR=1e-2", "herald floor FPR / TPR (rule HR)",
                         "phase-4 point (t=0.001) FPR / TPR",
                         "phase-4 point with herald FPR / TPR",
                         "ECE (ECE / error rate)"], rows)]
            ck = r["d2_checks"]
            crow = []
            for k, v in ck.items():
                rr = v["roc_R_vs_D2"]
                crow.append([k, f"{v['k_wrong_D2_right']} / {v['D2_wrong_k_right']}",
                             f"{v['z_hard_error_D2_minus_k']:+.1f}",
                             f"{v['chow_worst_z_D2_above_k']:+.1f}"]
                            + [f"{rr[f]['tpr']-rr[f]['tpr_D2']:+.3f} (z = "
                               f"{rr[f]['z_k_minus_D2']:+.1f})" for f in FPRS])
            out += ["", "D2 sanity checks. Theorem violations (hard error or "
                    f"error-reject curve, beyond 3 sigma): "
                    f"**{r['d2_theorem_violations'] or 'none'}**.", "",
                    tab(["disc k", "misreads only k makes / only D2 makes",
                         "z (D2 error - k error; must be <= 0)",
                         "worst z of D2 above k on the error-reject curve "
                         "(must be < 3)", "TPR(k) - TPR(D2) at FPR=1e-4",
                         "at 1e-3", "at 1e-2"], crow)]
            if p == 1e-3:
                key.setdefault("b1", {})[str(T1)] = {
                    k: {"err": s["err"], "auc": s["roc_R"]["auc"],
                        "tpr": {f: s["roc_R"]["tpr_at"][f]["tpr"] for f in FPRS},
                        "tpr_se": {f: s["roc_R"]["tpr_at"][f]["se"] for f in FPRS},
                        "p4_fpr": s["phase4_point"]["R"]["fpr"],
                        "p4_tpr": s["phase4_point"]["R"]["tpr"],
                        "ece_rel": s["ece_over_error_rate"],
                        "unflagged_at": {f: s["err"] * (1 - s["roc_R"]["tpr_at"][f]["tpr"])
                                         for f in FPRS}}
                    for k, s in r["discs"].items()}
                key.setdefault("b1_violations", {})[str(T1)] = \
                    r["d2_theorem_violations"]
    r = lj(path.join(art, "B1", "device.json"))
    if r:
        rows = []
        for k, s in r["discs"].items():
            ta = s["roc_R"]["tpr_at"]
            rows.append([k, f"{100*s['err']:.4f}", f"{s['roc_R']['auc']:.4f}"]
                        + [f"{ta[f]['tpr']:.3f}" for f in FPRS]
                        + [f"{s['phase4_point']['R']['fpr']:.3f} / "
                           f"{s['phase4_point']['R']['tpr']:.3f}"])
        out += ["", "### Device-calibrated library `[device]`", "",
                tab(["disc", "error %", "AUC", "TPR at 1e-4", "TPR at 1e-3",
                     "TPR at 1e-2", "phase-4 point FPR / TPR"], rows),
                "", f"Theorem violations: **{r['d2_theorem_violations'] or 'none'}**."]
    if not any_:
        out += ["", "*pending*"]
    else:
        out += ["", "Plots: `artifacts/phase4b/plots/b1_roc_T1_*.png`, "
                "`b1_error_reject_T1_*.png`, `b1_reliability_T1_50.png`, "
                "`b1_phase4_operating_points.png`."]
    return out


# ---------------------------------------------------------------- B2
def sec_b2(art, key):
    out = ["## B2. Cost per readout (analytic)"]
    fn = path.join(art, "B2", "cost.md")
    c = lj(path.join(art, "B2", "cost.json"))
    if not c:
        return out + ["", "*pending*"]
    key["cost"] = {r["name"]: {"ops": r["ops_total"], "x": r["ops_vs_D0"],
                               "mult": r["multipliers"], "macs": r["macs"],
                               "bits": r["state_bits"], "lat": r["latency"]}
                   for r in c["rows"]}
    out += ["", "N = 105 samples of 4 ns, 12-bit samples. \"Multipliers\" = "
            "hardware multipliers needed when the multiply-accumulates (MACs) are "
            "spread over the window at the sample clock. D2c-K = the D2 model on K "
            "sub-window sums with K + 2 hypotheses.", "", open(fn).read().strip()]
    return out


# ---------------------------------------------------------------- B3
def sec_b3(art, key):
    out = ["## B3. What better readout buys the whole system (no rescue)"]
    any_ = False
    out += ["", "Hard bits only; no stage R. Paired samples: every discriminator "
            "reads the same physical traces. MWPM uses the standard SI1000 "
            "matching graph for every discriminator. z = paired (McNemar) z "
            "against D0 on the same shots; negative = fewer logical errors."]
    for d in (5, 7):
        for T1 in (20, 50, 100):
            r = lj(path.join(art, "B3", f"d={d}_p=0.001_T1={T1}.json"))
            if not r:
                continue
            any_ = True
            rows = []
            e0 = r["per_disc"]["D0"]
            for k, e in r["per_disc"].items():
                rows.append([
                    k, f"{100*e['x_misread_rate_state0']:.4f} / "
                    f"{100*e['x_misread_rate_state1']:.4f}",
                    f"{100*e['x_misread_rate']:.4f}",
                    f"{e['mwpm_ler']:.3e} +- {e['mwpm_ler_se']:.1e} "
                    f"({e['mwpm_n_err']})",
                    f"{100*(e['mwpm_ler']/e0['mwpm_ler']-1):+.1f}% "
                    f"(z = {e['mwpm_vs_D0_z']:+.1f})",
                    f"{e['up_coverage_pct']:.3f}",
                    f"{e['up_cov_vs_D0_pp']:+.3f} +- {e['up_cov_vs_D0_se_pp']:.3f}",
                    f"{e['up_wrong_rate']:.2e} ({e['up_n_wrong']})"])
                key.setdefault("b3", {}).setdefault(f"d{d}_T1{T1}", {})[k] = {
                    "mis": e["x_misread_rate"], "ler": e["mwpm_ler"],
                    "ler_rel": e["mwpm_ler"] / e0["mwpm_ler"] - 1,
                    "ler_z": e["mwpm_vs_D0_z"], "n_err": e["mwpm_n_err"],
                    "cov": e["up_coverage_pct"], "cov_d": e["up_cov_vs_D0_pp"],
                    "cov_se": e["up_cov_vs_D0_se_pp"],
                    "wrong_rate": e["up_wrong_rate"]}
            out += ["", f"### d = {d}, p = 1e-3, T1 = {T1} us, "
                    f"{r['n_shots']:,} shots `[trace T1={T1}, Dk, no rescue]`", "",
                    tab(["disc", "X-ancilla misread % (state 0 / state 1)",
                         "misread % (avg)", "MWPM-only LER (errors)",
                         "LER vs D0", "upstream coverage %",
                         "coverage vs D0 (pp)", "wrong-window rate (count)"],
                        rows)]
    rows = []
    for d in (11, 15):
        for T1 in (20, 50, 100):
            r = lj(path.join(art, "B4", f"d={d}_p=0.001_T1={T1}.json"))
            if not r:
                continue
            any_ = True
            pdn = r["per_disc"]
            rows.append([d, T1, f"{r['n_shots']:,}"]
                        + [f"{pdn[k]['up_coverage_pct']:.2f} "
                           f"({pdn[k]['up_cov_vs_D0_pp']:+.2f})" for k in DISCS
                           if k in pdn])
            for k in pdn:
                key.setdefault("b3", {}).setdefault(f"d{d}_T1{T1}", {})[k] = {
                    "mis": pdn[k]["x_misread_rate"],
                    "cov": pdn[k]["up_coverage_pct"],
                    "cov_d": pdn[k]["up_cov_vs_D0_pp"],
                    "cov_se": pdn[k]["up_cov_vs_D0_se_pp"],
                    "wrong_rate": pdn[k]["up_wrong_rate"]}
    if rows:
        out += ["", "### Upstream Pinball coverage % at d = 11 and 15 (from the B4 "
                "samples; in brackets: paired difference to D0 in pp) "
                "`[trace T1=x, Dk, no rescue]`", "",
                tab(["d", "T1 (us)", "shots"] + list(DISCS), rows)]
    if not any_:
        out += ["", "*pending*"]
    return out


# ---------------------------------------------------------------- B4
def b4_point(art, d, T1):
    return lj(path.join(art, "B4", f"d={d}_p=0.001_T1={T1}.json"))


def best_fpr(point, disc, min_true=0.90):
    rows = [e for e in point["per_config"].values()
            if e["disc"] == disc and e["rule"] == "R"]
    good = [e for e in rows if e["rescue_true_frac"] is not None
            and e["rescue_true_frac"] >= min_true]
    if good:
        return max(good, key=lambda e: e["coverage_pct"])["fpr_target"], True
    return max(rows, key=lambda e: e["rescue_true_frac"] or 0.0)[
        "fpr_target"], False


def sec_b4(art, key):
    out = ["## B4. Stage R at matched false-alarm rate"]
    any_ = False
    out += ["", "Rule R at FPR = 1e-4, 1e-3, 1e-2 on each discriminator's correct "
            "readouts; rule HR (with herald) at 1e-2 where reachable; \"P4\" = the "
            "phase-4 operating point (phase-4 confidence > 0.001) re-measured on "
            "the same samples. \"True rescues\" = share of rescues with at least "
            "one really misread hypothesized readout. \"Above oracle\" = windows "
            "the configuration resolved for which the misread oracle (given that "
            "discriminator's true misreads, up to 3) has no correct explanation, "
            "in pp of all windows (unrestricted / restricted oracle). \"Traffic "
            "reduction\" = forwarded windows of the same discriminator's upstream "
            "/ forwarded windows with stage R."]
    for T1 in (50, 20, 100):
        for d in (7, 11, 15):
            r = b4_point(art, d, T1)
            if not r:
                continue
            any_ = True
            pdn = r["per_disc"]
            rows = []
            for name, e in r["per_config"].items():
                k = e["disc"]
                u = pdn[k]
                tf = e["rescue_true_frac"]
                rows.append([
                    k, e["rule"],
                    "t=0.001" if e["fpr_target"] is None else f"{e['fpr_target']:g}",
                    f"{e['ctx_fpr']:.2e} / {e['ctx_tpr']:.3f}",
                    f"{u['up_coverage_pct']:.2f}", f"{e['coverage_pct']:.2f}",
                    f"{e['gain_vs_self_up_pp']:+.2f}",
                    f"{e['gain_vs_D0_up_pp']:+.2f}",
                    f"{100*e['forwarded_frac']:.2f}",
                    f"{e['traffic_reduction_vs_self_up']:.3f}x",
                    f"{u['up_n_wrong']} / {e['n_wrong']} "
                    f"(+{e['new_wrong_vs_self_up']})",
                    f"{e['rescues_per_window']:.4f}",
                    "n/a" if tf is None else f"{100*tf:.1f}",
                    f"{e.get('above_oracle_unrestricted_pp', float('nan')):.2f} / "
                    f"{e.get('above_oracle_restricted_pp', float('nan')):.2f}",
                    f"{e.get('coverage_minus_ceiling_unrestricted_pp', float('nan')):+.2f}"])
                key.setdefault("b4", {}).setdefault(f"d{d}_T1{T1}", {})[name] = {
                    "cov": e["coverage_pct"], "up": u["up_coverage_pct"],
                    "gain": e["gain_vs_self_up_pp"],
                    "gain_se": e["gain_vs_self_up_se_pp"],
                    "gain_D0": e["gain_vs_D0_up_pp"],
                    "traffic": e["traffic_reduction_vs_self_up"],
                    "true": tf, "new_wrong": e["new_wrong_vs_self_up"],
                    "above_u": e.get("above_oracle_unrestricted_pp"),
                    "minus_ceiling_u": e.get("coverage_minus_ceiling_unrestricted_pp"),
                    "ctx_fpr": e["ctx_fpr"], "ctx_tpr": e["ctx_tpr"],
                    "rescues_per_window": e["rescues_per_window"]}
            orow = [[k, f"{u['up_coverage_pct']:.2f}",
                     f"{u['oracle']['restricted']['coverage_ceiling_pct']:.2f}",
                     f"{u['oracle']['unrestricted']['coverage_ceiling_pct']:.2f}"]
                    for k, u in pdn.items() if "oracle" in u]
            for k, u in pdn.items():
                if "oracle" in u:
                    key.setdefault("b4_oracle", {}).setdefault(
                        f"d{d}_T1{T1}", {})[k] = [
                        u["up_coverage_pct"],
                        u["oracle"]["restricted"]["coverage_ceiling_pct"],
                        u["oracle"]["unrestricted"]["coverage_ceiling_pct"]]
            out += ["", f"### d = {d}, p = 1e-3, T1 = {T1} us, {r['n_shots']:,} "
                    f"shots" + (" (SCALED DOWN by deadline)" if r["scaled_down"]
                                else "") + f" `[trace T1={T1}, Dk, FPR=y]`", "",
                    tab(["disc", "rule", "FPR target", "FPR / TPR in context",
                         "upstream cov %", "coverage %", "gain vs own upstream (pp)",
                         "gain vs D0 upstream (pp)", "forwarded %",
                         "traffic reduction", "wrong windows up / with R (new)",
                         "rescues per window", "true rescues %",
                         "above oracle (pp) unrestr. / restr.",
                         "coverage - unrestricted ceiling (pp)"], rows)]
            if orow:
                out += ["", "Misread-oracle ceilings on the same samples:", "",
                        tab(["disc", "upstream cov %", "restricted ceiling %",
                             "unrestricted ceiling %"], orow)]
            if r.get("config_notes"):
                out += ["", "Unreachable: " + "; ".join(r["config_notes"]) + "."]
    # brief table
    p11 = b4_point(art, 11, 50)
    if p11:
        rows = []
        sel = {}
        for k in MAIN3:
            f, ok = best_fpr(p11, k)
            sel[k] = (f, ok)
            row = [k, f"{f:g}" + ("" if ok else " (below 90% true rescues)")]
            for d in (7, 11, 15):
                r = b4_point(art, d, 50)
                if not r:
                    row += ["pending"] * 2
                    continue
                e = r["per_config"][f"{k}|R|{f:g}"]
                row += [f"{r['per_disc'][k]['up_coverage_pct']:.2f} -> "
                        f"{e['coverage_pct']:.2f} ({e['gain_vs_self_up_pp']:+.2f} pp, "
                        f"true {pct(e['rescue_true_frac'], 0)})",
                        f"{e['traffic_reduction_vs_self_up']:.3f}x"]
                key.setdefault("brief_b4", {}).setdefault(k, {})[str(d)] = {
                    "fpr": f, "up": r["per_disc"][k]["up_coverage_pct"],
                    "cov": e["coverage_pct"], "gain": e["gain_vs_self_up_pp"],
                    "traffic": e["traffic_reduction_vs_self_up"],
                    "true": e["rescue_true_frac"],
                    "vs_D0_up": e["gain_vs_D0_up_pp"]}
            rows.append(row)
        key["best_fpr"] = {k: {"fpr": v[0], "meets90": v[1]} for k, v in sel.items()}
        out += ["", "### Table for the brief: best matched FPR, T1 = 50 us "
                "`[trace T1=50, Dk, FPR=best]`", "",
                "Best matched FPR = the FPR in {1e-4, 1e-3, 1e-2} (rule R) with the "
                "highest d = 11 coverage among those with true-rescue fraction >= "
                "90% (pre-registered).", "",
                tab(["disc", "best FPR", "d=7 coverage % (gain)", "d=7 traffic",
                     "d=11 coverage % (gain)", "d=11 traffic",
                     "d=15 coverage % (gain)", "d=15 traffic"], rows)]
    if not any_:
        out += ["", "*pending*"]
    return out


def sec_b4x(art, key):
    out = ["## B4x. Supplementary (not in the brief's grid, not pre-registered): "
           "larger matched FPRs, T1 = 50 us"]
    any_ = False
    rows = []
    for d in (7, 11, 15):
        r = lj(path.join(art, "B4x", f"d={d}_p=0.001_T1=50.json"))
        if not r:
            continue
        any_ = True
        for name, e in r["per_config"].items():
            u = r["per_disc"][e["disc"]]
            rows.append([d, e["disc"], f"{e['fpr_target']:g}",
                         f"{e['ctx_tpr']:.3f}", f"{u['up_coverage_pct']:.2f}",
                         f"{e['coverage_pct']:.2f}",
                         f"{e['gain_vs_self_up_pp']:+.2f}",
                         f"{e['traffic_reduction_vs_self_up']:.3f}x",
                         pct(e["rescue_true_frac"], 1),
                         f"{e['new_wrong_vs_self_up']} "
                         f"({1e6*e['new_wrong_vs_self_up']/r['n_shots']:.1f}/M)",
                         f"{e.get('above_oracle_unrestricted_pp', float('nan')):.2f}",
                         f"{e.get('coverage_minus_ceiling_unrestricted_pp', float('nan')):+.2f}"])
            key.setdefault("b4x", {}).setdefault(f"d{d}", {})[name] = {
                "cov": e["coverage_pct"], "gain": e["gain_vs_self_up_pp"],
                "true": e["rescue_true_frac"], "fpr": e["fpr_target"],
                "new_wrong": e["new_wrong_vs_self_up"], "n": r["n_shots"],
                "above_u": e.get("above_oracle_unrestricted_pp"),
                "minus_ceiling_u": e.get("coverage_minus_ceiling_unrestricted_pp"),
                "up": u["up_coverage_pct"]}
    if not any_:
        return None
    out += ["", "Same samples as B4 (same seeds). Rule R at matched FPR above the "
            "brief's grid, to connect FPR = 1e-2 with the phase-4 operating "
            "points (FPR 7% to 49%). `[trace T1=50, Dk, FPR=y]`", "",
            tab(["d", "disc", "FPR", "TPR in context", "upstream cov %",
                 "coverage %", "gain (pp)", "traffic reduction", "true rescues",
                 "new wrong windows", "above oracle (pp, unrestr.)",
                 "coverage - unrestricted ceiling (pp)"], rows)]
    return out


# ---------------------------------------------------------------- B5 / B6
def sec_b5(art, key):
    out = ["## B5. Safety at matched false-alarm rate (d = 11, p = 1e-3, T1 = 50 us)"]
    r = lj(path.join(art, "B5", "d=11_p=0.001_T1=50.json"))
    if not r:
        return out + ["", "*pending*"]
    n = r["n_shots"]
    rows = []
    for name, e in r["per_config"].items():
        k = e["disc"]
        u = r["per_disc"][k]
        rows.append([k, f"{e['fpr_target']:g}", f"{u['up_coverage_pct']:.3f}",
                     f"{e['coverage_pct']:.3f}", f"{u['up_n_wrong']}",
                     f"{e['n_wrong']}",
                     f"{e['new_wrong_vs_self_up']} / {e['lost_wrong_vs_self_up']}",
                     f"{e['new_wrong_rate_upper95']:.2e}",
                     f"{e['new_wrong_sign_p']:.3f}",
                     f"{e['new_wrong_vs_D0_up']} / {e['lost_wrong_vs_D0_up']}",
                     f"{e['windows_rescued']:,}",
                     pct(e["rescue_true_frac"], 1),
                     f"{e.get('windows_rescued_wrong_mwpm_right', 'n/a')}",
                     f"{e.get('windows_rescued_mwpm_wrong', 'n/a')}"])
        key.setdefault("b5", {})[k] = {
            "fpr": e["fpr_target"], "new": e["new_wrong_vs_self_up"],
            "lost": e["lost_wrong_vs_self_up"],
            "upper95": e["new_wrong_rate_upper95"],
            "sign_p": e["new_wrong_sign_p"], "cov": e["coverage_pct"],
            "up": u["up_coverage_pct"], "up_wrong": u["up_n_wrong"],
            "true": e["rescue_true_frac"], "n": n,
            "rescued": e["windows_rescued"],
            "wrong_mwpm_right": e.get("windows_rescued_wrong_mwpm_right"),
            "rescued_mwpm_wrong": e.get("windows_rescued_mwpm_wrong"),
            "new_vs_D0": e["new_wrong_vs_D0_up"],
            "lost_vs_D0": e["lost_wrong_vs_D0_up"]}
    key["b5_n"] = n
    out += ["", f"{n:,} shots" + (" (stopped by the 1.5 h cap)" if r["scaled_down"]
                                   else "") + f", {r['runtime_s']/60:.0f} min. "
            "Paired samples. Stage R only acts on windows upstream forwards, so "
            "\"lost\" wrong windows against the same discriminator's upstream are "
            "zero by construction; the discordant pair against D0 upstream is "
            "given as well. \"Upper 95%\" = one-sided Poisson bound on the rate of "
            "new wrong windows per shot. \"Sign p\" = one-sided exact test of new "
            "> lost (resolved from zero if < 0.05). The last two columns compare "
            "with the slow decoder (MWPM) on the same windows: rescued windows "
            "that R got wrong and MWPM would have got right, and rescued windows "
            "that MWPM would have got wrong.", "",
            f"`[trace T1=50, Dk, FPR=best]`", "",
            tab(["disc", "FPR", "upstream cov %", "coverage %", "upstream wrong",
                 "wrong with R", "new / lost vs own upstream", "upper 95% (per shot)",
                 "sign p", "new / lost vs D0 upstream", "windows rescued",
                 "true rescues", "R wrong, MWPM right", "rescued, MWPM wrong"],
                rows),
            "", "Selection (from B4, d = 11): " + "; ".join(
                f"{k}: FPR {v['fpr']:g}" + ("" if v["meets_true_frac_90"] else
                                            " (no FPR reached 90% true rescues)")
                for k, v in r.get("selection", {}).items()) + "."]
    return out


def sec_b6(art, key):
    out = ["## B6. Device-calibrated point `[device]` (readout 1.2% at T1 = 23 us; "
           "circuit noise SI1000, p = 1e-3)"]
    any_ = False
    for d in (7, 11):
        r = lj(path.join(art, "B6", f"d={d}_p=0.001_device.json"))
        if not r:
            continue
        any_ = True
        n = r["n_shots"]
        rows = []
        for name, e in r["per_config"].items():
            k = e["disc"]
            u = r["per_disc"][k]
            resolved = e["new_wrong_sign_p"] < 0.05
            rows.append([k, e["rule"],
                         "t=0.001" if e["fpr_target"] is None else f"{e['fpr_target']:g}",
                         f"{e['ctx_fpr']:.2e} / {e['ctx_tpr']:.3f}",
                         f"{u['up_coverage_pct']:.3f}", f"{e['coverage_pct']:.3f}",
                         f"{e['gain_vs_self_up_pp']:+.3f}",
                         f"{u['up_n_wrong']}",
                         f"{e['new_wrong_vs_self_up']} "
                         f"({1e6*e['new_wrong_vs_self_up']/n:.1f}/M)",
                         f"{1e6*e['new_wrong_rate_upper95']:.1f}/M",
                         "yes" if resolved else "no",
                         pct(e["rescue_true_frac"], 1),
                         f"{e.get('windows_rescued_wrong_mwpm_right', 'n/a')}"])
            key.setdefault("b6", {}).setdefault(str(d), {})[name] = {
                "gain": e["gain_vs_self_up_pp"], "new": e["new_wrong_vs_self_up"],
                "per_M": 1e6 * e["new_wrong_vs_self_up"] / n,
                "upper_per_M": 1e6 * e["new_wrong_rate_upper95"],
                "resolved": resolved, "true": e["rescue_true_frac"],
                "cov": e["coverage_pct"], "up": u["up_coverage_pct"],
                "up_wrong": u["up_n_wrong"], "n": n,
                "wrong_mwpm_right": e.get("windows_rescued_wrong_mwpm_right")}
        out += ["", f"### d = {d}, {n:,} shots `[device, Dk, FPR=y]`", "",
                tab(["disc", "rule", "FPR target", "FPR / TPR in context",
                     "upstream cov %", "coverage %", "gain (pp)", "upstream wrong",
                     "new wrong windows", "upper 95%", "resolved from zero",
                     "true rescues", "R wrong, MWPM right"], rows)]
    if not any_:
        out += ["", "*pending*"]
    return out


# ---------------------------------------------------------------- plots
def make_plots(art, key):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as ex:      # pragma: no cover
        print("no matplotlib:", ex)
        return []
    pd_ = path.join(art, "plots")
    os.makedirs(pd_, exist_ok=True)
    made = []
    cols = {"D0": "#4c4c4c", "D1": "#9a9a9a", "D3K4": "#e8a13a",
            "D3K8": "#d1602a", "D2cK8": "#7fb7d9", "D2cK16": "#3f8fc4",
            "D2cK32": "#1f5f99", "D2": "#111e6c"}
    for T1 in T1S:
        r = b1_file(art, 1e-3, T1)
        if not r:
            continue
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for k in DISCS:
            s = r["discs"].get(k)
            if not s:
                continue
            c = np.array(s["roc_R"]["curve"])
            ax[0].plot(c[:, 0], c[:, 1], color=cols[k], label=k, lw=1.6)
            ch = np.array(s["chow"])
            ax[1].plot(ch[:, 0], ch[:, 1], color=cols[k], label=k, lw=1.6)
            p4 = s["phase4_point"]["R"]
            ax[0].plot([p4["fpr"]], [p4["tpr"]], "o", color=cols[k], ms=5)
        ax[0].set_xscale("log"); ax[0].set_xlim(1e-5, 1)
        ax[0].set_xlabel("FPR (flagged fraction of correct readouts)")
        ax[0].set_ylabel("TPR (flagged fraction of own misreads)")
        ax[0].set_title(f"ROC, rule R, p=1e-3, T1={T1} us (dots: phase-4 point)")
        ax[0].grid(alpha=.3); ax[0].legend(fontsize=8)
        ax[1].set_xscale("log"); ax[1].set_yscale("log")
        ax[1].set_xlabel("fraction of all readouts flagged")
        ax[1].set_ylabel("unflagged misreads per readout")
        ax[1].set_title("Error-reject curve (lower is better; D2 is optimal)")
        ax[1].grid(alpha=.3, which="both")
        fig.tight_layout()
        fn = path.join(pd_, f"b1_roc_T1_{T1}.png")
        fig.savefig(fn, dpi=130); plt.close(fig); made.append(fn)
    r = b1_file(art, 1e-3, 50)
    if r:
        fig, ax = plt.subplots(figsize=(5.4, 4.6))
        for k in ("D0", "D1", "D3K8", "D2cK8", "D2"):
            rel = [x for x in r["discs"][k]["reliability"] if x["n_misread"] >= 5]
            ax.plot([x["pred_mean"] for x in rel], [x["emp_misread"] for x in rel],
                    "o-", color=cols[k], label=k, ms=3, lw=1.2)
        ax.plot([1e-7, .5], [1e-7, .5], "k--", lw=.8)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("predicted confidence-of-misread")
        ax.set_ylabel("empirical misread fraction")
        ax.set_title("Reliability, p=1e-3, T1=50 us"); ax.grid(alpha=.3)
        ax.legend(fontsize=8); fig.tight_layout()
        fn = path.join(pd_, "b1_reliability_T1_50.png")
        fig.savefig(fn, dpi=130); plt.close(fig); made.append(fn)
    if key.get("b1"):
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for k in DISCS:
            xs = [key["b1"][str(T)][k]["p4_fpr"] for T in T1S if str(T) in key["b1"]]
            ys = [key["b1"][str(T)][k]["p4_tpr"] for T in T1S if str(T) in key["b1"]]
            ax.plot(xs, ys, "o-", color=cols[k], label=k, ms=4, lw=1)
        ax.set_xscale("log"); ax.set_xlabel("FPR at the phase-4 point (t = 0.001)")
        ax.set_ylabel("TPR = 1 - f_hard")
        ax.set_title("Phase-4 operating points, p=1e-3, T1 = 20..200 us")
        ax.grid(alpha=.3); ax.legend(fontsize=8); fig.tight_layout()
        fn = path.join(pd_, "b1_phase4_operating_points.png")
        fig.savefig(fn, dpi=130); plt.close(fig); made.append(fn)
    # cost vs benefit at d = 15, T1 = 50
    if key.get("cost") and key.get("b4", {}).get("d15_T150"):
        b = key["b4"]["d15_T150"]
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
        for k in DISCS:
            x = key["cost"][k]["ops"]
            up = b.get(f"{k}|R|0.001", {}).get("up")
            if up is None:
                continue
            ax[0].plot([x], [up], "s", color=cols[k])
            for f, m in (("0.001", "o"), ("0.01", "^")):
                e = b.get(f"{k}|R|{f}")
                if e:
                    ax[0].plot([x], [e["cov"]], m, color=cols[k])
            ax[0].annotate(k, (x, up), fontsize=7, xytext=(3, -10),
                           textcoords="offset points")
            if key.get("b1", {}).get("50"):
                s = key["b1"]["50"][k]
                ax[1].plot([x], [100 * s["err"]], "s", color=cols[k])
                ax[1].plot([x], [100 * s["unflagged_at"]["0.01"]], "^",
                           color=cols[k])
                ax[1].annotate(k, (x, 100 * s["err"]), fontsize=7,
                               xytext=(3, 4), textcoords="offset points")
        ax[0].set_xscale("log"); ax[0].set_xlabel("operations per readout")
        ax[0].set_ylabel("coverage % at d=15")
        ax[0].set_title("d=15, T1=50 us: squares upstream, circles R at FPR 1e-3, "
                        "triangles 1e-2", fontsize=9)
        ax[0].grid(alpha=.3)
        ax[1].set_xscale("log"); ax[1].set_xlabel("operations per readout")
        ax[1].set_ylabel("% of readouts")
        ax[1].set_title("T1=50 us: squares misread rate, triangles unflagged "
                        "misreads at FPR 1e-2", fontsize=9)
        ax[1].grid(alpha=.3)
        fig.tight_layout()
        fn = path.join(pd_, "b2_cost_vs_benefit.png")
        fig.savefig(fn, dpi=130); plt.close(fig); made.append(fn)
    # B4 coverage vs FPR
    if key.get("b4"):
        fig, ax = plt.subplots(1, 3, figsize=(13, 4), sharey=False)
        for i, d in enumerate((7, 11, 15)):
            b = key["b4"].get(f"d{d}_T150")
            if not b:
                continue
            for k in MAIN3 + ("D2cK8",):
                xs, ys = [], []
                for f in FPRS:
                    e = b.get(f"{k}|R|{float(f):g}")
                    if e:
                        xs.append(float(f)); ys.append(e["cov"])
                if xs:
                    ax[i].plot(xs, ys, "o-", color=cols[k], label=f"R + {k}")
                    ax[i].axhline(b[f"{k}|R|0.001"]["up"], color=cols[k], ls=":",
                                  lw=1)
                bx = key.get("b4x", {}).get(f"d{d}", {})
                xx = sorted((e2["fpr"], e2["cov"]) for n2, e2 in bx.items()
                            if n2.startswith(k + "|R|"))
                if xx and xs:
                    ax[i].plot([xs[-1]] + [q[0] for q in xx],
                               [ys[-1]] + [q[1] for q in xx], "o--",
                               color=cols[k], mfc="white")
                e = b.get(f"{k}|P4|t=0.001")
                if e:
                    ax[i].plot([e["ctx_fpr"]], [e["cov"]], "x", color=cols[k], ms=8)
            ax[i].set_xscale("log"); ax[i].set_xlabel("FPR on correct readouts")
            ax[i].set_title(f"d={d}, T1=50 us (dotted: upstream; x: phase-4 point; open: B4x)",
                            fontsize=9)
            ax[i].grid(alpha=.3)
        ax[0].set_ylabel("coverage %"); ax[0].legend(fontsize=8)
        fig.tight_layout()
        fn = path.join(pd_, "b4_coverage_vs_fpr_T1_50.png")
        fig.savefig(fn, dpi=130); plt.close(fig); made.append(fn)
    return made


def verdict(key):
    '''The pre-registered Q5 rule, evaluated mechanically.'''
    v = {}
    b1 = key.get("b1", {})
    tp = {}
    for T1 in T1S:
        s = b1.get(str(T1))
        if s:
            tp[T1] = {k: s[k]["tpr"]["0.001"] for k in DISCS}
    b = key.get("b4", {}).get("d15_T150", {})
    cov = {k: b[f"{k}|R|0.001"]["cov"] for k in DISCS if f"{k}|R|0.001" in b}
    v["tpr_at_1e-3"] = tp
    v["cov_d15_fpr1e-3"] = cov
    if len(tp) == len(T1S) and "D2" in cov:
        ok = {}
        for k in DISCS:
            dt = max(abs(tp[T][k] - tp[T]["D2"]) for T in T1S)
            dc = abs(cov[k] - cov["D2"])
            ok[k] = {"max_abs_dTPR_pp": 100 * dt, "abs_dcov_pp": dc,
                     "tpr_clause": dt <= 0.05, "cov_clause": dc <= 0.5,
                     "within": dt <= 0.05 and dc <= 0.5,
                     "signed_dTPR_pp": {str(T): 100 * (tp[T][k] - tp[T]["D2"])
                                        for T in T1S},
                     "signed_dcov_pp": cov[k] - cov["D2"]}
        v["per_disc"] = ok
        v["verdict"] = "cheap suffices" if ok["D3K8"]["within"] else \
            "compute matters"
        order = sorted(DISCS, key=lambda k: key["cost"][k]["ops"]) \
            if key.get("cost") else list(DISCS)
        v["saturation_point"] = next((k for k in order if ok[k]["within"]), None)
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--art", default=path.join(ROOT, "artifacts", "phase4b"))
    ap.add_argument("--no_results", action="store_true")
    a = ap.parse_args()
    art = a.art
    key = {}
    secs = [sec_b0(art, key), sec_b1(art, key), sec_b2(art, key),
            sec_b3(art, key), sec_b4(art, key), sec_b4x(art, key),
            sec_b5(art, key), sec_b6(art, key)]
    secs = [x for x in secs if x is not None]
    pending = [s[0][3:5] for s in secs if any("*pending*" in x for x in s)]
    key["verdict"] = verdict(key)
    plots = make_plots(art, key)
    os.makedirs(path.join(art, "plots"), exist_ok=True)
    with open(path.join(art, "plots", "key_numbers.json"), "w") as f:
        json.dump(key, f, indent=1, default=str)
    status = "VALIDATED" if key.get("b0_b_all_pass") else (
        "UNVALIDATED PIPELINE" if "b0_b_all_pass" in key else "validation pending")
    head = ["# Phase 4b (branch `trace-readout`): fair comparison of readout "
            "discriminators", ""]
    if pending:
        head += [f"**PARTIAL: pending experiments: {', '.join(pending)}.**", ""]
    ass = path.join(ROOT, "docs", "phase4b_assessment.md")
    if path.exists(ass):
        head += [open(ass).read().strip(), ""]
    else:
        head += ["*(Hand-written assessment of Q1-Q5 pending: "
                 "docs/phase4b_assessment.md.)*", ""]
    v = key["verdict"]
    head += ["## Auto-generated tables", "",
             f"Pipeline status: **{status}**. Pre-registration: "
             "`docs/phase4b_predictions.md`. Labels: `[trace T1=x, Dk, FPR=y]` = "
             "trace-model readout at that T1, discriminator Dk, stage R at that "
             "matched false-alarm rate; `[device]` = device-calibrated readout. "
             "All QEC numbers are at p = 1e-3 (SI1000 circuit noise) with the "
             "steady-state random Pauli frame, as in phase 4.", ""]
    if v.get("verdict"):
        d3 = v["per_disc"]["D3K8"]
        head += [f"Q5 rule, evaluated mechanically: **{v['verdict']}**. D3K8 vs D2: "
                 f"largest |TPR difference| at FPR = 1e-3 over T1 = "
                 f"{d3['max_abs_dTPR_pp']:.1f} pp (signed, by T1: "
                 + ", ".join(f"{T} us {x:+.1f}" for T, x in
                             d3["signed_dTPR_pp"].items())
                 + f"); R coverage difference at d = 15 = "
                 f"{d3['signed_dcov_pp']:+.2f} pp. Cheapest discriminator inside "
                 f"both tolerances: {v['saturation_point']}.", ""]
    body = "\n".join(head) + "\n" + "\n\n".join("\n".join(s) for s in secs) + "\n"
    with open(path.join(art, "plots", "tables.md"), "w") as f:
        f.write(body)
    if not a.no_results:
        rf = path.join(ROOT, "RESULTS.md")
        txt = open(rf).read()
        block = f"{START}\n{body}{END}\n"
        if START in txt and END in txt:
            i, j = txt.index(START), txt.index(END) + len(END)
            txt = txt[:i] + block.rstrip("\n") + txt[j:]
        else:
            txt = txt.rstrip("\n") + "\n\n" + block
        with open(rf, "w") as f:
            f.write(txt)
    print(json.dumps(key["verdict"], indent=1, default=str))
    print("pending:", pending, "| plots:", len(plots), "| status:", status)


if __name__ == "__main__":
    main()
