"""Phase 9 part C: synthesis table, decision-rule inputs and the f_hard lookup. Reads the part A and part B
summaries; writes artifacts/phase9/C/synthesis.json and synthesis.md. Idempotent."""
import os, json
import numpy as np
from sb_common import ART, atomic_json

REAL_FHARD = {"fpr1": 0.855, "fpr3": 0.667}      # phase 8, qubit 50, known states

def pc(x, digits=0):
    if x is None or x.get("value") is None: return "n/a"
    return f"{100 * x['value']:.{digits}f}% [{100 * x['lo']:.0f}, {100 * x['hi']:.0f}]"

def main(d=7):
    A = json.load(open(os.path.join(ART, "A", "summary.json"))); B = json.load(open(os.path.join(ART, "B", "summary.json")))
    out = {"real": {}, "sim": {}}; md = ["# Phase 9 synthesis", ""]
    comp = {k: A[k].get("comp_chosen_on_train") for k in A}
    rows = [("hard bit only (zero-bit control)", "k0", None), ("1 extra bit, one-sided comparator (position chosen on training half)", "COMP", "one1"), ("1 extra bit, one-sided, MI position", "oneside_k1", "one1"),
            ("1 extra bit, symmetric (MI thresholds)", "mi_k1", "q1"), ("2 extra bits (MI thresholds)", "mi_k2", "q2"), ("3 extra bits (MI)", "mi_k3", None), ("4 extra bits (MI)", "mi_k4", None), ("full precision", "full", "full")]
    sims = [m for m in ("gauss_f0", "gauss_f0.5", "gauss_f0.85", "trace_T1_50") if f"{m}|d={d}" in B]
    md += [f"| scheme | bits per readout: fixed / entropy / sparse (24-check frame) [real] | soft gain retained, real `s8` | real `s8r` | simulated d = {d}, confidence everywhere, share of full-precision gain ({', '.join(sims)}) | simulated, confidence on Pinball-forwarded windows only, share of full-precision-everywhere gain | traffic added to hard Pinball, sparse / fixed (simulated d = {d}, mean over models) |", "|---|---|---|---|---|---|---|"]
    for lab, va, vb in rows:
        cells = [lab]; r = {}
        for key in ("s8", "s8r"):
            if key not in A: continue
            v = comp[key] if va == "COMP" else va
            b = A[key]["bits"].get(v); ret = {"value": 1.0, "lo": 1.0, "hi": 1.0} if va == "full" else (A[key]["retained"].get(v) or {}).get("hard_circuit")
            r[key] = {"variant": v, "bits": b and {k: b[k] for k in ("fixed", "entropy", "sparse_N4", "sparse_N24", "sparse_N48", "suspicious_fraction")}, "retained": ret}
        b = r.get("s8", {}).get("bits")
        cells.append("8 (assumed word)" if va == "full" else ("n/a" if not b else f"{b['fixed']:.0f} / {b['entropy']:.2f} / {b['sparse_N24']:.2f}"))
        for key in ("s8", "s8r"): cells.append(pc(r.get(key, {}).get("retained")) + (f" ({r[key]['variant']})" if va == "COMP" and key in r else ""))
        if vb:
            ev = []; fw = []; tr = []
            for m in sims:
                p = B[f"{m}|d={d}"]
                ev.append("100%" if vb == "full" else pc(p["retained_vs_full_precision"][f"all|{vb}"])); fw.append(pc(p["forwarded_scheme_vs_full_everywhere"][f"up|{vb}"]))
                t = p["traffic"][f"up|soft|{vb}"]["added_vs_own_hard"]; tr.append((t["sparse"], t["fixed"]))
            cells += ["; ".join(ev), "; ".join(fw), f"+{100 * np.mean([t[0] for t in tr]):.0f}% / +{100 * np.mean([t[1] for t in tr]):.0f}%"]
            r["sim_traffic_added"] = {"sparse": float(np.mean([t[0] for t in tr])), "fixed": float(np.mean([t[1] for t in tr]))}
        else: cells += ["0%" if va == "k0" else "not run", "0%" if va == "k0" else "not run", "+0%" if va == "k0" else "not run"]
        out["real"][lab] = r; md.append("| " + " | ".join(cells) + " |")
    # lookup
    md += ["", "## Lookup: which simulated row represents today's hardware", "", "| row | misreads with no warning at FPR 1% | at FPR 3% | readout error | soft gain over hard, d = 5 | d = 7 | d = 9 |", "|---|---|---|---|---|---|---|",
           f"| Ankaa-2, qubit 50, known states (phase 8) | {REAL_FHARD['fpr1']} | {REAL_FHARD['fpr3']} | 3% to 5% | real `s8`: {100 * A['s8']['full_gain_relative']['hard_circuit']:.1f}% (different code) | | |"]
    for m in ("gauss_f0", "gauss_f0.5", "gauss_f0.85", "trace_T1_50"):
        g = []
        for dd in (5, 7, 9):
            p = B.get(f"{m}|d={dd}")
            g.append("n/a" if not p else f"{100 * p['paired']['hard_all_vs_soft_all|full']['relative']:.1f}% (z = {p['paired']['hard_all_vs_soft_all|full']['z']:.1f})")
        p = next((B[f"{m}|d={dd}"] for dd in (5, 7, 9) if f"{m}|d={dd}" in B), None)
        if p: md.append(f"| simulated {m} | {p['f_hard_fpr1']:.2f} | {p['f_hard_fpr3']:.2f} | {100 * p['misread_rate']:.2f}% | " + " | ".join(g) + " |")
        if p: out["sim"][m] = {"f_hard_fpr1": p["f_hard_fpr1"], "f_hard_fpr3": p["f_hard_fpr3"], "dist_to_real": abs(p["f_hard_fpr1"] - REAL_FHARD["fpr1"]) + abs(p["f_hard_fpr3"] - REAL_FHARD["fpr3"])}
    if out["sim"]: out["closest_sim_row"] = min(out["sim"], key=lambda m: out["sim"][m]["dist_to_real"])
    # decision rule inputs
    D = out["decision"] = {}
    if "s8" in A:
        D["real_best_retained_k1"] = A["s8"]["retained"][A["s8"]["best_per_k"]["1"]]["hard_circuit"]; D["real_best_retained_k2"] = A["s8"]["retained"][A["s8"]["best_per_k"]["2"]]["hard_circuit"]
        D["real_mi_k2"] = A["s8"]["retained"]["mi_k2"]["hard_circuit"]
    num = den = 0.0
    for m in ("gauss_f0", "gauss_f0.5"):
        p = B.get(f"{m}|d={d}")
        if p: x = p["retained_forwarded_only"]["up|full"]; num += x["num"]; den += x["den"]; D[f"sim_fwd_only_retained|{m}"] = x
    D["sim_fwd_only_retained_pooled_f0_f0.5"] = num / den if den else None
    for dd in (5, 7, 9):
        p = B.get(f"gauss_f0.85|d={dd}")
        if p: D[f"sim_gain_f0.85_d{dd}"] = {k: p["paired"]["hard_all_vs_soft_all|full"][k] for k in ("relative", "relative_ci", "z", "resolved")}
    tr = [B[f"{m}|d={d}"]["traffic"]["up|soft|q1"]["added_vs_own_hard"]["sparse"] for m in sims]; D["sim_sparse_traffic_added_1bit"] = tr
    tr2 = [B[f"{m}|d={d}"]["traffic"]["up|soft|q2"]["added_vs_own_hard"]["sparse"] for m in sims]; D["sim_sparse_traffic_added_2bit"] = tr2
    md += ["", "## Decision-rule inputs", "", "```", json.dumps(D, indent=1, default=float), "```"]
    atomic_json(os.path.join(ART, "C", "synthesis.json"), out)
    with open(os.path.join(ART, "C", "synthesis.md"), "w") as f: f.write("\n".join(md) + "\n")
    print("\n".join(md))

if __name__ == "__main__":
    main()
