"""Phase 9b summary: gates, the soft-gain table with paired bootstrap intervals, the part C verdict, and the
score of the pre-registered predictions. Idempotent; works on whatever points exist.
Writes artifacts/phase9b/results.json, artifacts/phase9b/summary.md and artifacts/phase9b/gates/G1b.json, G2.json.

Soft gain = (hard errors - soft errors) / hard errors on identical shots. Interval: paired Poisson bootstrap
over shots (10,000 resamples; only shots where some decoder erred carry weight, the rest contribute zero to
every count). 'Resolved' = the 95% interval excludes zero (phase 9 wording)."""
import os, sys, json, glob
import numpy as np
from scipy.stats import binomtest

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
ART = os.path.join(ROOT, "artifacts", "phase9b")
NB = 10000
VARS = ("full", "q1", "fix")
QS = (0.005, 0.01, 0.02, 0.03, 0.04, 0.05); FS = (0.0, 0.5, 0.85); DS = (5, 7)
PRED = json.load(open(os.path.join(ART, "predictions.json")))
DEV = PRED["design_fixed_before_running"]["device_numbers_used"]
DEV_GAIN, DEV_CI = DEV["real_soft_gain_s8"]["value"], DEV["real_soft_gain_s8"]["ci95"]
Q_DEVICE = DEV["closest_sweep_value_to_device_median"]


def _dump(fn, obj):
    def conv(o):
        if isinstance(o, (np.floating, np.integer, np.bool_)): return o.item()
        if isinstance(o, np.ndarray): return o.tolist()
        raise TypeError(type(o))
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    with open(fn + ".tmp", "w") as f: json.dump(obj, f, indent=1, default=conv)
    os.replace(fn + ".tmp", fn)


def analyse(r, seed=9):
    cols = r["cols"]; bit = {c: i for i, c in enumerate(cols)}
    masks = np.array([int(k) for k in r["rows_hist"]], dtype=np.int64); cnt = np.array([r["rows_hist"][str(k)] for k in masks], float)
    g = lambda c: ((masks >> bit[c]) & 1).astype(float)
    n = r["n_shots"]; C = r["counts"]; d = r["d"]
    rng = np.random.default_rng(seed); bc = rng.poisson(cnt, size=(NB, len(cnt))).astype(float)
    H = g("H"); nH = float(cnt @ H); bH = bc @ H
    out = {"d": d, "q": r["q"], "q_data": r.get("q_data", r["q"]), "n_shots": n, "stopped": r["stopped"], "runtime_s": r["runtime_s"], "core_hours": r["core_hours"],
           "hard": {"n_errors": nH, "ler": nH / n, "se": float(bH.std()) / n},
           "x_misread_rate": C["x_misreads"] / C["x_readouts"], "data_misread_rate": C["data_misreads"] / C["data_readouts"], "f": {}}
    has_pb = "n_fwd" in C
    if has_pb:
        fwd = g("fwd"); cw = g("covwrong")
        x = bc @ (H * fwd)
        out["pinball"] = {"coverage": 1 - C["n_fwd"] / n, "forwarded_share_of_windows": C["n_fwd"] / n, "zero_syndrome_share": C["n_zero_syn"] / n,
                          "share_of_hard_errors_in_forwarded_windows": float(cnt @ (H * fwd)) / max(nH, 1),
                          "share_ci": [float(np.percentile(x / np.maximum(bH, 1), 2.5)), float(np.percentile(x / np.maximum(bH, 1), 97.5))],
                          "pinball_own_errors": float(cnt @ cw), "ler_pinball_plus_hard": float(cnt @ (cw + fwd * H)) / n}
    for f in r["fs"]:
        k = f"{f:g}"; info = r["readout"][k]; o = {"f_hard_parameter": f, "measured_f_hard_fpr1": info["f_hard_at_fpr_1pct"], "measured_f_hard_fpr3": info["f_hard_at_fpr_3pct"],
                                                   "in_run_f_hard_fpr1": 1 - C[f"x_flag_and_misread|{k}"] / max(C["x_misreads"], 1), "in_run_flag_rate": C[f"x_flagged|{k}"] / C["x_readouts"],
                                                   "pbar": info["pbar"], "q1_edges_widths": info["quantizers"]["q1"]["edges"], "q1_level_p": info["quantizers"]["q1"]["level_p"]}
        for v in VARS:
            S = g(f"S_{v}|{k}"); nS = float(cnt @ S); bS = bc @ S; rel = (bH - bS) / np.maximum(bH, 1)
            n10 = float(cnt @ (H * (1 - S))); n01 = float(cnt @ ((1 - H) * S))
            ci = [float(np.percentile(rel, 2.5)), float(np.percentile(rel, 97.5))]
            o[v] = {"n_errors": nS, "ler": nS / n, "se": float(bS.std()) / n, "gain": (nH - nS) / max(nH, 1), "gain_se": float(rel.std()), "gain_ci": ci,
                    "hard_wrong_soft_right": n10, "hard_right_soft_wrong": n01, "resolved": bool(ci[0] > 0 or ci[1] < 0),
                    "sign_test_p": float(binomtest(int(n10), int(n10 + n01), 0.5).pvalue) if n10 + n01 > 0 else 1.0}
            if v != "full":
                c = np.array(C[f"cells|{v}|{k}|all"], float); o[v]["borderline_share"] = float((c[0] + c[2]) / c.sum())
                den = bH - bc @ g(f"S_full|{k}"); rr = (bH - bS) / np.where(den == 0, np.nan, den); dfull = nH - float(cnt @ g(f"S_full|{k}"))
                o[v]["share_of_full_gain_kept"] = {"value": (nH - nS) / dfull if dfull else None, "ci": [float(np.nanpercentile(rr, 2.5)), float(np.nanpercentile(rr, 97.5))]}
                if has_pb:
                    c = np.array(C[f"cells|{v}|{k}|fwd"], float); o[v]["borderline_share_in_forwarded"] = float((c[0] + c[2]) / max(c.sum(), 1))
        if has_pb:
            S = g(f"S_full|{k}"); num = float(cnt @ (fwd * (H - S))); den = float(cnt @ (H - S)); bn = bc @ (fwd * (H - S)); bd = bc @ (H - S)
            rr = bn / np.where(bd == 0, np.nan, bd)
            o["forwarded_only"] = {"share_of_soft_everywhere_gain_kept": num / den if den else None, "ci": [float(np.nanpercentile(rr, 2.5)), float(np.nanpercentile(rr, 97.5))],
                                   "ler_pinball_plus_soft_on_forwarded": float(cnt @ (cw + fwd * S)) / n}
        out["f"][k] = o
    return out


def load_points():
    pts = {}
    for fn in sorted(glob.glob(os.path.join(ART, "points", "d=*_q=*.json"))):
        r = json.load(open(fn)); name = os.path.basename(fn)[:-5]; pts[name] = analyse(r)
    return pts


def gates(pts):
    G = {}
    fn = os.path.join(ART, "gates", "G1a_d=5.json")
    if os.path.exists(fn): G["G1a"] = json.load(open(fn))
    fn = os.path.join(ART, "gates", "G1a_d=7.json")
    if os.path.exists(fn): G["G1a_d7"] = json.load(open(fn))
    p = pts.get("d=5_q=0.005")
    if p:
        s9 = json.load(open(os.path.join(ROOT, "artifacts", "phase9", "B", "summary.json")))["gauss_f0.85|d=5"]
        pg = s9["paired"]["hard_all_vs_soft_all|full"]; se9 = (pg["relative_ci"][1] - pg["relative_ci"][0]) / (2 * 1.96)
        o = p["f"]["0.85"]; rows = {}
        for nm, new, nse, old, ose in (("hard_ler", p["hard"]["ler"], p["hard"]["se"], s9["ler"]["hard_all"][0], s9["ler"]["hard_all"][1]),
                                       ("soft_full_ler", o["full"]["ler"], o["full"]["se"], s9["ler"]["soft_all|full"][0], s9["ler"]["soft_all|full"][1]),
                                       ("relative_gain", o["full"]["gain"], o["full"]["gain_se"], pg["relative"], se9)):
            z = (new - old) / np.hypot(nse, ose); rows[nm] = {"phase9b": new, "phase9b_se": nse, "phase9": old, "phase9_se": ose, "difference_in_standard_errors": float(z), "within_2": bool(abs(z) <= 2)}
        G["G1b"] = {"point": "d=5, q=0.5%, f 0.85, new seeds", "n_shots": p["n_shots"], "hard_errors": p["hard"]["n_errors"], "phase9_shots": s9["n_shots"], "rows": rows, "pass": all(v["within_2"] for v in rows.values())}
        _dump(os.path.join(ART, "gates", "G1b.json"), G["G1b"])
    p = pts.get("d=5_q=0.03"); fn = os.path.join(ART, "gates", "reference_stim_d=5_q=0.03.json")
    if p and os.path.exists(fn):
        ref = json.load(open(fn)); z = (p["hard"]["ler"] - ref["ler"]) / np.hypot(p["hard"]["se"], ref["se"])
        G["G2"] = {"point": "d=5, q=3%, hard decoding", "harness_ler": p["hard"]["ler"], "harness_se": p["hard"]["se"], "harness_shots": p["n_shots"], "harness_errors": p["hard"]["n_errors"],
                   "reference_ler": ref["ler"], "reference_se": ref["se"], "reference_shots": ref["n_shots"], "reference_errors": ref["n_errors"],
                   "difference_in_standard_errors": float(z), "pass": bool(abs(z) <= 2)}
        _dump(os.path.join(ART, "gates", "G2.json"), G["G2"])
    return G


def overlap(a, b): return a[0] <= b[1] and b[0] <= a[1]


def verdict(pts):
    V = {"device_gain": DEV_GAIN, "device_ci": DEV_CI, "q_used": Q_DEVICE, "per_d": {}}
    for d in DS:
        p = pts.get(f"d={d}_q={Q_DEVICE:g}")
        if not p: continue
        o = p["f"]["0.85"]["full"]
        st = "Verdict stands" if not o["resolved"] else ("Verdict flips" if overlap(o["gain_ci"], DEV_CI) and o["gain"] > 0 else "Mismatch remains")
        V["per_d"][str(d)] = {"gain": o["gain"], "ci": o["gain_ci"], "resolved_from_zero": o["resolved"], "hard_errors": p["hard"]["n_errors"], "n_shots": p["n_shots"],
                              "hard_wrong_soft_right": o["hard_wrong_soft_right"], "hard_right_soft_wrong": o["hard_right_soft_wrong"], "overlaps_device_interval": overlap(o["gain_ci"], DEV_CI), "statement": st}
    if "7" in V["per_d"]:
        V["C2_statement"] = V["per_d"]["7"]["statement"]
        V["C1_phase9_rule"] = ("the exclusion clause 'the simulated gain over hard decoding is not resolved from zero at f_hard = 0.85' is "
                               + ("still met at d = 7: 'not worth including'" if not V["per_d"]["7"]["resolved_from_zero"] else "no longer met at d = 7"))
    return V


def score(pts, G, V, extra):
    P = PRED["predictions"]; S = {}; pc = lambda x: f"{100 * x:.1f}%"
    def close(pred, got, rel=0.4, ab=1.0): return abs(got - pred) <= max(rel * abs(pred), ab)
    rows = []; right = 0
    for d in DS:
        for f in FS:
            for q in QS:
                p = pts.get(f"d={d}_q={q:g}")
                if not p: continue
                got = 100 * p["f"][f"{f:g}"]["full"]["gain"]; pred = P["P2_soft_gain_full_precision_percent"][f"d={d}"][f"f={f:g}"][f"{100 * q:g}%"]
                ok = close(pred, got); right += ok; rows.append({"d": d, "f": f, "q": q, "predicted": pred, "measured": round(got, 2), "right": bool(ok)})
    S["P2_soft_gain"] = {"right": int(right), "of": len(rows), "cells": rows}
    rows = []; right = 0
    for d in DS:
        for q in QS:
            p = pts.get(f"d={d}_q={q:g}")
            if not p: continue
            pred = P["P3_hard_logical_error_rate"][f"d={d}"][f"{100 * q:g}%"]; got = p["hard"]["ler"]; ok = 1 / 1.6 <= got / pred <= 1.6; right += ok
            rows.append({"d": d, "q": q, "predicted": pred, "measured": got, "right": bool(ok)})
    S["P3_hard_ler"] = {"right": int(right), "of": len(rows), "cells": rows}
    rows = []; right = 0
    for q in QS:
        p = pts.get(f"d=7_q={q:g}") or pts.get(f"d=5_q={q:g}")
        if not p: continue
        pred = P["P5_borderline_share_of_readouts_percent_f0.85"][f"{100 * q:g}%"]; got = 100 * p["f"]["0.85"]["q1"]["borderline_share"]; ok = abs(got - pred) <= 0.4 * pred; right += ok
        rows.append({"q": q, "predicted": pred, "measured": round(got, 2), "right": bool(ok)})
    S["P5_borderline_share"] = {"right": int(right), "of": len(rows), "cells": rows}
    rows = []; right = 0
    for key, (q, f) in {"0.5%": (0.005, 0.85), "3%": (0.03, 0.85), "5%": (0.05, 0.85), "and_parameter_0_at_5%": (0.05, 0.0)}.items():
        p = pts.get(f"d=5_q={q:g}")
        if not p: continue
        pred = P["P6_measured_f_hard_at_1pct_false_alarms_parameter_0.85"][key]; got = p["f"][f"{f:g}"]["measured_f_hard_fpr1"]; ok = abs(got - pred) <= 0.03; right += ok
        rows.append({"q": q, "f": f, "predicted": pred, "measured": round(got, 3), "right": bool(ok)})
    S["P6_measured_f_hard"] = {"right": int(right), "of": len(rows), "cells": rows, "tolerance": "+-0.03 (set when scoring; none was registered)"}
    rows = []; right = 0
    for q in QS:
        p = pts.get(f"d=7_q={q:g}")
        if not p: continue
        pred = P["P7_pinball_coverage_d7_percent"][f"{100 * q:g}%"]; got = 100 * p["pinball"]["coverage"]; ok = abs(got - pred) <= 10; right += ok
        rows.append({"q": q, "predicted": pred, "measured": round(got, 1), "right": bool(ok)})
    S["P7_pinball_coverage"] = {"right": int(right), "of": len(rows), "cells": rows}
    rows = []; right = 0
    for key, (q, d) in {"q=5%, d=5": (0.05, 5), "q=5%, d=7": (0.05, 7), "q=3%, d=5": (0.03, 5), "q=3%, d=7": (0.03, 7)}.items():
        p = pts.get(f"d={d}_q={q:g}")
        if not p: continue
        got = p["f"]["0.85"]["full"]["resolved"]; ok = not got; right += ok; rows.append({"cell": key, "predicted": "not resolved", "measured": "resolved" if got else "not resolved", "right": bool(ok)})
    S["P8_resolved"] = {"right": int(right), "of": len(rows), "cells": rows}
    S["P1_gates"] = {k: (G[k]["pass"] if k in G else None) for k in ("G1a", "G1b", "G2")}
    S["P9_verdict"] = {"predicted": "'Verdict stands' (60%)", "measured": V.get("C2_statement"), "right": V.get("C2_statement") == "Verdict stands"}
    if extra.get("variant_A"):
        rows = []
        for key, f in (("f=0.85, q=5%", 0.85), ("f=0, q=5%", 0.0)):
            for d in DS:
                p = extra["variant_A"].get(f"d={d}_q=0.05_qdata=0.005")
                if p:
                    got = 100 * p["f"][f"{f:g}"]["full"]["gain"]; pred = P["P10_variant_A_if_run"][key][f"d={d}"]; rows.append({"cell": f"{key}, d={d}", "predicted": pred, "measured": round(got, 2), "right": bool(close(pred, got))})
        S["P10_variant_A"] = {"right": sum(r["right"] for r in rows), "of": len(rows), "cells": rows}
    fnB = os.path.join(ART, "partB", "device_matched.json")
    if os.path.exists(fnB):
        b = json.load(open(fnB)); got = 100 * b["pooled"]["gain"]; lep = b["pooled"]["hard_lep"]
        S["P11_part_B"] = {"predicted_gain_percent": 12, "range": [6, 20], "measured": round(got, 2), "right": bool(6 <= got <= 20), "predicted_hard_lep": 0.20, "measured_hard_lep": lep, "lep_right": bool(0.10 <= lep <= 0.30)}
    return S


def table_md(pts, key="full"):
    L = ["| readout error | " + " | ".join(f"d = {d}, f_hard {f:g}" for d in DS for f in FS) + " |", "|---|" + "---|" * (len(DS) * len(FS))]
    for q in QS:
        row = [f"{100 * q:g}%"]
        for d in DS:
            p = pts.get(f"d={d}_q={q:g}")
            for f in FS:
                if not p: row.append("not run"); continue
                o = p["f"][f"{f:g}"][key]; star = "" if o["resolved"] else " (n.r.)"
                row.append(f"{100 * o['gain']:.1f}% [{100 * o['gain_ci'][0]:.1f}, {100 * o['gain_ci'][1]:.1f}]{star}")
        L.append("| " + " | ".join(row) + " |")
    return "\n".join(L)


def main():
    pts_all = load_points()
    fm = {k: v for k, v in pts_all.items() if "fmatch" in k}; pts_all = {k: v for k, v in pts_all.items() if "fmatch" not in k}
    pts = {k: v for k, v in pts_all.items() if "qdata" not in k}; varA = {k: v for k, v in pts_all.items() if "qdata" in k}
    G = gates(pts); V = verdict(pts); extra = {"variant_A": varA}
    R = {"written_by": "soft_bits_9b/summary9b.py", "definitions": {
            "soft_gain": "(hard errors - soft errors) / hard errors on identical shots; 95% interval from a paired Poisson bootstrap over shots, 10,000 resamples",
            "f_hard": PRED["design_fixed_before_running"]["f_hard_definition"], "resolved": "the 95% interval excludes zero",
            "borderline_share": "share of X-check readouts in the low-confidence level of the 1-bit quantizer"},
         "device": DEV, "gates": G, "points": pts, "variant_A_ancilla_readout_only": varA, "verdict": V}
    fnB = os.path.join(ART, "partB", "device_matched.json")
    if os.path.exists(fnB): R["part_B_device_matched"] = json.load(open(fnB))
    R["prediction_score"] = score(pts, G, V, extra)
    fnA = os.path.join(ART, "predictions_addendum.json")
    if fm and os.path.exists(fnA):
        add = json.load(open(fnA)); R["extra_matched_measured_f_hard"] = {"note": add["why"], "points": fm, "device_ci": DEV_CI}; rows = []
        for fk, pr in add["predictions_percent_gain_full_precision"].items():
            if not fk.startswith("f="): continue
            for d in DS:
                p = fm.get(f"d={d}_q=0.05_fmatch")
                if p:
                    o = p["f"][fk[2:]]["full"]; got = 100 * o["gain"]; pred = pr[f"d={d}"]
                    rows.append({"cell": f"{fk}, d={d}", "measured_f_hard_fpr1": p["f"][fk[2:]]["measured_f_hard_fpr1"], "predicted": pred, "measured": round(got, 2), "ci": [round(100 * x, 2) for x in o["gain_ci"]],
                                 "resolved": o["resolved"], "overlaps_device_interval": overlap(o["gain_ci"], DEV_CI), "right": bool(abs(got - pred) <= max(0.4 * pred, 1.0))})
        R["prediction_score"]["addendum_matched_f_hard"] = {"right": sum(r["right"] for r in rows), "of": len(rows), "cells": rows}
    R["compute"] = {"core_hours_sweep": round(sum(p["core_hours"] for p in pts.values()), 1), "core_hours_variant_A": round(sum(p["core_hours"] for p in varA.values()), 1),
                    "wall_s_sweep": round(sum(p["runtime_s"] for p in pts.values())), "wall_s_variant_A": round(sum(p["runtime_s"] for p in varA.values()))}
    _dump(os.path.join(ART, "results.json"), R)
    md = ["# Phase 9b summary (generated)", "", "## Gates", ""]
    for k, g in G.items(): md.append(f"- {k}: {'PASS' if g.get('pass') else 'FAIL'} " + json.dumps({kk: vv for kk, vv in g.items() if kk not in ('per_f', 'pass')}, default=float)[:900])
    md += ["", "## Soft gain, full precision [95% interval]; (n.r.) = not resolved from zero", "", table_md(pts, "full"), "", "## Soft gain, 1 symmetric bit (MI thresholds)", "", table_md(pts, "q1"),
           "", "## Soft gain, 1 symmetric bit (thresholds fixed at 0.7 widths)", "", table_md(pts, "fix"), "", "## Per point", "",
           "| d | q | shots | hard errors | stopped | hard LER | measured f_hard at 1% FPR (f 0 / 0.5 / 0.85) | borderline share, MI bit (f 0 / 0.5 / 0.85) | MI threshold, widths (f 0.85) | hard wrong, soft right / reverse (f 0.85, full) | Pinball coverage | hard errors in forwarded windows | forwarded-only keeps (f 0) |", "|" + "---|" * 13]
    for name, p in sorted(pts_all.items(), key=lambda kv: (kv[1]["q_data"] != kv[1]["q"], kv[1]["d"], kv[1]["q"])):
        f = p["f"]; pb = p.get("pinball"); o = f["0.85"]["full"]
        fo = f["0"].get("forwarded_only") if "0" in f else None
        md.append(f"| {p['d']} | {100 * p['q']:g}%{'' if p['q_data'] == p['q'] else ' (data readouts ' + format(100 * p['q_data'], 'g') + '%)'} | {p['n_shots']} | {p['hard']['n_errors']:.0f} | {p['stopped']} | {p['hard']['ler']:.3e} | "
                  + " / ".join(f"{f[k]['measured_f_hard_fpr1']:.2f}" for k in f) + " | " + " / ".join(f"{100 * f[k]['q1']['borderline_share']:.1f}%" for k in f)
                  + f" | {f['0.85']['q1_edges_widths'][0][0]:.2f} | {o['hard_wrong_soft_right']:.0f} / {o['hard_right_soft_wrong']:.0f} | "
                  + (f"{100 * pb['coverage']:.1f}% | {100 * pb['share_of_hard_errors_in_forwarded_windows']:.0f}% | " + (f"{100 * fo['share_of_soft_everywhere_gain_kept']:.0f}% [{100 * fo['ci'][0]:.0f}, {100 * fo['ci'][1]:.0f}]" if fo and fo['share_of_soft_everywhere_gain_kept'] is not None else "n/a") if pb else "- | - | -") + " |")
    md += ["", "## Verdict", "", "```", json.dumps(V, indent=1, default=float), "```", "", "## Prediction score", ""]
    for k, s in R["prediction_score"].items(): md.append(f"- {k}: " + (f"{s['right']} of {s['of']} right" if isinstance(s, dict) and "of" in s else json.dumps(s, default=float)))
    with open(os.path.join(ART, "summary.md"), "w") as fh: fh.write("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
