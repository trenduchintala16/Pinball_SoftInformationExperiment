'''
Phase 11: predictions (artifacts/phase11/predictions.json, committed before any code or run) against results.
Writes artifacts/phase11/score.json and score.md. A numeric prediction is a hit when the result lies inside
its stated range; a categorical one when the stated point is what happened.

  python promatch_combined/score.py
'''
import json
import sys
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
ART = path.join(REPO, "artifacts", "phase11")
SFQ = "SFQ 20 GHz"
STYLE = {"nr": "no rescan", "ss": "one scan only", "full": "full"}


def main():
    P = json.load(open(path.join(ART, "predictions.json")))
    R = json.load(open(path.join(ART, "results.json")))
    rows = []

    def num(part, what, pred, val, rng=None):
        rng = rng or pred.get("range")
        pt = pred.get("point") if isinstance(pred, dict) else pred
        if val is None:
            rows.append((part, what, pt, rng, None, "not measured"))
            return
        hit = rng[0] <= val <= rng[1]
        rows.append((part, what, pt, rng, val, "hit" if hit else "miss"))

    def cat(part, what, pred, val):
        if val is None:
            rows.append((part, what, pred, None, None, "not measured"))
            return
        rows.append((part, what, pred, None, val, "hit" if str(pred) == str(val) else "miss"))

    def pm20(v):
        return [0.8 * v, 1.2 * v]

    # gates
    g = R.get("gates", {}).get("g1_gate")
    if g:
        m = {"G1_baseline_ratio": "baseline_ratio", "G1_cap14_ratio": "cap14_ratio",
             "G1_no_rescan_excess_removed": "no_rescan_excess_removed", "G1_team8_ratio": "team8_ratio",
             "G1_formula_more_errors": "formula_more_errors"}
        for k, kk in m.items():
            num("gates", k, P["gates"][k], g["checks"][kk]["phase11"])
            cat("gates", k + " passes", True, g["checks"][kk]["pass"])
    if "g2" in R.get("gates", {}):
        cat("gates", "G2 equals MWPM exactly", True, R["gates"]["g2"]["G2_pass"])
    # Part A
    A = R.get("partA")
    if A:
        pa = P["partA_pilot_d11_p1e-3_cap14_N1_20M_blocks"]
        num("A", "MWPM errors in the pilot", pa["mwpm_errors"], A["styles"]["full"]["none"]["errors_mwpm"])
        for st, nm in (("full", "full"), ("nr", "no_rescan"), ("ss", "single_scan")):
            num("A", f"errors, no time limit, {nm}", pa["errors_no_time_limit"][nm], A["styles"][st]["none"]["errors"])
            num("A", f"errors at SFQ 20 GHz, {nm}", pa["errors_at_SFQ_20GHz"][nm], A["styles"][st][SFQ]["errors"])
        num("A", "one scan only: blocks left above 14 flags", pa["single_scan_blocks_left_above_14_flags"],
            A["styles"]["ss"]["blocks_left_above_14_flags"])
        cat("A", "chosen style", pa["chosen_style"]["point"], STYLE[A["chosen_style"]])
    pts = R["points"]
    M = pts.get("d11_p0.001")
    if M:
        b1 = P["B1_ladder_ratio_to_MWPM_no_time_limit"]["d11_p1e-3"]
        lad = {e["name"]: e for e in M["ladder"]}
        for k, nm in (("baseline", "base"), ("plus_single_pass", "S_c10"), ("plus_cap14", "S_c14"),
                      ("plus_team8", "S_c14_n8"), ("plus_formula_FULL", "FULL")):
            num("B1 main", f"ratio to MWPM, {k}", b1[k], lad[nm]["none"]["ratio_to_mwpm"])
        num("B1 main", "excess removed by the full combination", b1["excess_removed_by_FULL_vs_baseline"],
            lad["FULL"]["none"]["excess_removed_vs_baseline"])
        for k, nm in (("FULL_plus_confidence_29pct", "FULL_conf0"), ("FULL_plus_confidence_88.5pct", "FULL_conf85")):
            e = next((x for x in M["confidence_rungs"] if x["name"] == nm), None)
            if e:
                num("B1 main", f"ratio to MWPM, {k}", b1[k], e["none"]["ratio_to_mwpm"])
                num("B1 main", f"excess removed against the full combination, {k}", b1[k]["excess_removed_vs_FULL"],
                    e["vs_FULL"].get("excess_removed_vs_ref"))
        b2 = P["B2_leave_one_out_d11_p1e-3_ratio_to_MWPM"]
        loo = {e["name"]: e for e in M["leave_one_out"]["rows"]}
        for k, nm in (("without_single_pass", "LOO_pass"), ("without_cap14_(cap10)", "LOO_cap"),
                      ("without_team_(N1)", "LOO_team"), ("without_formula_(table)", "S_c14_n8")):
            num("B2", f"ratio to MWPM, {k}", b2[k], loo[nm]["none"]["ratio_to_mwpm"])
        big = max(loo.values(), key=lambda e: e["minus_FULL"])
        cat("B2", "largest single contribution", b2["largest_single_contribution"]["point"], big["lever"])
        b3 = P["B3_grid_d11_p1e-3_single_pass_formula_ratio_to_MWPM"]
        for cap in (10, 12, 14):
            for N in (1, 4, 8):
                e = M["grid"].get(f"cap{cap}_N{N}")
                if e:
                    num("B3", f"cap {cap}, N = {N}", {"point": b3[f"cap{cap}"][f"N{N}"]}, e["none"]["ratio_to_mwpm"],
                        pm20(b3[f"cap{cap}"][f"N{N}"]))
        for N in (1, 8):
            e = M["grid"].get(f"cap16_N{N}")
            if e:
                v = b3["cap16_reference_does_not_fit"][f"N{N}"]
                num("B3", f"cap 16 (no time limit), N = {N}", {"point": v}, e["none"]["ratio_to_mwpm"], pm20(v))
        num("B3", "share of the N = 8 gain reached by N = 4 (cap 14)", b3["N4_gets_share_of_N8_gain"],
            M["grid_share_of_N8_gain_reached_by_N4"]["cap14"])
        cb = M["combine"]
        num("combine", "g(FULL) / product of single gains", P["combine"]["g_FULL_over_product_of_single_gains"],
            cb["g_FULL_over_product"])
        cat("combine", "statement", "overlap", cb["statement"])
        tm = P["timing"]
        Fd = M["designs"]["FULL"]
        for c, k in (("FPGA 250 MHz", "FPGA_250MHz"), ("SFQ 20 GHz", "SFQ_20GHz"), ("SFQ 50 GHz", "SFQ_50GHz"),
                     ("SFQ 90 GHz library", "SFQ_90GHz")):
            num("timing", f"full combination, share over time, {c}", tm["share_over_time_FULL_d11_p1e-3"][k],
                Fd["over_time_share"][c])
        num("timing", "baseline, share over time, FPGA", tm["share_over_time_baseline_d11_p1e-3_FPGA"],
            M["designs"]["base"]["over_time_share"]["FPGA 250 MHz"])
        if "R_c16_n8" in M["designs"]:
            num("timing", "cap 16, share over time at 90 GHz", tm["cap16_over_time_at_every_clock"]["share_over_time_at_90GHz"],
                M["designs"]["R_c16_n8"]["over_time_share"]["SFQ 90 GHz library"])
        w = P["weight_equals_mwpm_share_of_engaged_blocks_d11_p1e-3"]
        num("weights", "baseline: winner's weight equals MWPM's", w["baseline"], M["designs"]["base"]["weight_equals_mwpm_share_of_engaged"])
        num("weights", "full combination: winner's weight equals MWPM's", w["FULL"], Fd["weight_equals_mwpm_share_of_engaged"])
    b1 = P["B1_ladder_ratio_to_MWPM_no_time_limit"]
    for key, pk in (("d9_p0.001", "d9_p1e-3"), ("d13_p0.001", "d13_p1e-3"), ("d11_p0.0007", "d11_p7e-4")):
        Q = pts.get(key)
        if not Q:
            continue
        if "mwpm_errors" in b1[pk]:
            num("B1 other", f"{key}: MWPM errors", b1[pk]["mwpm_errors"], Q["mwpm_errors"])
        ok = Q["compare_ok"]
        num("B1 other", f"{key}: baseline ratio", b1[pk]["baseline"], Q["designs"]["base"]["none"]["ratio_to_mwpm"] if ok else None)
        num("B1 other", f"{key}: full combination ratio", b1[pk]["FULL"], Q["designs"]["FULL"]["none"]["ratio_to_mwpm"] if ok else None)
    Q = pts.get("d13_p0.001")
    if Q:
        cat("B1 other", "d13_p0.001 operational", False, Q["operational"])
        num("timing", "d = 13: full combination, share over time at 20 GHz", P["timing"]["share_over_time_FULL_d13_p1e-3_SFQ_20GHz"],
            Q["designs"]["FULL"]["over_time_share"][SFQ])
    Q = pts.get("d11_p0.0005")
    if Q:
        pk = b1["d11_p5e-4"]
        cat("B1 other", "d11_p0.0005 operational", True, Q["operational"])
        num("B1 other", "d11_p0.0005: MWPM errors", pk["mwpm_errors"], Q["mwpm_errors"])
        if Q["mwpm_errors"]:
            num("B1 other", "d11_p0.0005: baseline errors / MWPM errors", pk["baseline_errors_over_mwpm_errors"],
                Q["designs"]["base"]["none"]["errors"] / Q["mwpm_errors"])
        num("B1 other", "d11_p0.0005: full combination errors / baseline errors", pk["FULL_errors_over_baseline_errors"],
            Q["designs"]["FULL"]["none"]["ratio_to_baseline"])
    V = R.get("C_verdict")
    if V:
        pc = P["C_verdict"]
        word = {"Design is viable": "viable", "Design is not viable": "not viable", "marginal": "marginal"}
        cat("C", "verdict at d = 11, p = 1e-3", pc["d11_p1e-3"]["point"], word.get(V["d11_p1e-3"]["statement"], V["d11_p1e-3"]["statement"]))
        num("C", "best design ratio at d = 11, p = 1e-3", pc["d11_p1e-3"]["ratio"], V["d11_p1e-3"]["ratio"])
        e = V.get("d11_p0.0007")
        if e:
            cat("C", "verdict at d = 11, p = 7e-4", pc["d11_p7e-4"]["point"], word.get(e["statement"], "operational"))
            num("C", "best design ratio at d = 11, p = 7e-4", pc["d11_p7e-4"]["ratio"], e["ratio"] if e["compare_ok"] else None)
        if "d11_to_d13" in V:
            cat("C", "d = 11 to d = 13", pc["d11_to_d13"]["point"], V["d11_to_d13"]["statement"])
        cat("C", "best design is the full combination without the formula", "S_c14_n8", V["best_design"])
    H = R.get("D_hardware")
    if H:
        pd = P["D_hardware"]
        e = H["D1_state_bits"].get("d11")
        if e:
            num("D", "state bits per copy without path table, d = 11", pd["D1_state_bits_per_copy_without_path_table_d11"], e["N1"]["formula_all_per_copy"])
            num("D", "state bits, 8 copies, d = 11", pd["D1_state_bits_8_copies_d11"], e["N8"]["formula_all_per_copy"])
        dt = H["D2_exact_matcher"]["measured_FULL"]
        if dt:
            fl = dt["flags_to_exact_matcher_copy0"]
            pf = pd["D2_flags_left_FULL_copy0_d11_p1e-3"]
            num("D", "flags handed to the exact matcher: mean (predicted for blocks above 14 flags)", pf["mean"],
                R["points"]["d11_p0.001"]["designs"]["FULL"]["mean_flags_left_copy0_engaged"])
            num("D", "flags handed to the exact matcher: 99.99th percentile", pf["p9999"], fl["p9999"])
            num("D", "flags handed to the exact matcher: largest", pf["max"], fl["max"])
            cy = dt["cycles_copy0_engaged"]
            num("D", "predecoder cycles, mean", pd["D2_predecoder_cycles_FULL_copy0_d11_p1e-3"]["mean"], cy["mean"])
            num("D", "predecoder cycles, largest", pd["D2_predecoder_cycles_FULL_copy0_d11_p1e-3"]["max"], cy["max"])
            rf = dt.get("referee")
            if rf:
                num("D", "all 8 copies have the same weight (share of blocks above 14 flags)",
                    pd["D4_share_of_engaged_blocks_where_all_8_copies_have_the_same_weight"], rf["all_copies_share_the_lowest_weight_share"])
                num("D", "lowest weight shared by copies with different answers (share)",
                    pd["D4_share_where_lowest_weight_is_shared_by_copies_with_different_answers"],
                    rf["lowest_weight_shared_by_copies_with_different_answers_blocks"] / rf["engaged_blocks"])
        d3 = H.get("D3_weight_precision")
        if d3:
            for b in (8, 6, 4, 3):
                num("D", f"change in logical errors at {b} bits", pd["D3_change_in_logical_errors_FULL"][f"{b}_bits"],
                    d3["team_of_8"][f"{b}_bits"]["change"])
    E = R.get("E_groups")
    pe = P["E_groups_exploratory"]
    cat("E", "Part E was run", True, E is not None)
    if E:
        ks = sorted(E["T"], key=float)
        num("E", "grouped weight equals one-piece weight, largest T", pe["grouped_weight_equals_pymatching_share_at_largest_T"],
            E["T"][ks[-1]]["grouped_weight_equals_onepiece_share"])
        num("E", "grouped weight equals one-piece weight, smallest T", pe["grouped_weight_equals_pymatching_share_at_smallest_T"],
            E["T"][ks[0]]["grouped_weight_equals_onepiece_share"])
        best = min(E["T"].values(), key=lambda e: e["team_of_8"]["errors"])
        num("E", "errors with group hand-over / full combination (best T)", pe["errors_of_FULL_with_group_handover_over_FULL"],
            best["team_of_8"]["errors_over_ref"])
    run = R.get("compute", {}).get("runs", {}).get("main/d11_p0.001")
    if run:
        num("throughput", "blocks per second per core, main point", P["throughput"]["blocks_per_second_per_core_main_point_full_design_list"],
            run["blocks"] / run["seconds"] / run["workers"])
    scored = [r for r in rows if r[5] in ("hit", "miss")]
    hits = sum(r[5] == "hit" for r in scored)
    parts = {}
    for r in scored:
        a = parts.setdefault(r[0], [0, 0])
        a[0] += r[5] == "hit"
        a[1] += 1
    out = {"hits": hits, "scored": len(scored), "not_measured": sum(r[5] == "not measured" for r in rows),
           "by_part": {k: {"hits": v[0], "scored": v[1]} for k, v in parts.items()},
           "rows": [{"part": r[0], "what": r[1], "predicted": r[2], "range": r[3], "result": r[4], "outcome": r[5]} for r in rows]}
    with open(path.join(ART, "score.json"), "w") as f:
        json.dump(out, f, indent=1)

    def fmt(v):
        if v is None:
            return "-"
        if isinstance(v, bool) or isinstance(v, str):
            return str(v)
        if isinstance(v, (list, tuple)):
            return "[" + ", ".join(fmt(x) for x in v) + "]"
        return f"{v:.4g}"
    L = ["# Phase 11: predictions against results", "",
         f"{hits} hits out of {len(scored)} scored predictions ({out['not_measured']} could not be scored). By part: "
         + "; ".join(f"{k} {v[0]} of {v[1]}" for k, v in parts.items()) + ".", "",
         "| part | prediction | predicted | range | result | outcome |", "|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r[0]} | {r[1]} | {fmt(r[2])} | {fmt(r[3])} | {fmt(r[4])} | {r[5]} |")
    with open(path.join(ART, "score.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"score: {hits} of {len(scored)}; by part:", {k: tuple(v) for k, v in parts.items()})


if __name__ == "__main__":
    main()
