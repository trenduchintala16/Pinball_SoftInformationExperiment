'''
Phase 10: score of the pre-registered predictions (artifacts/phase10/predictions.json, committed before any
phase 10 code or run) against artifacts/phase10/results.json. A prediction is a hit when the result lies in
its pre-registered range (or equals the predicted statement). Writes artifacts/phase10/score.json and
artifacts/phase10/score.md.

  python promatch_study/score.py
'''

import json
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
ART = path.join(REPO, "artifacts", "phase10")


def main():
    P = json.load(open(path.join(ART, "predictions.json")))
    R = json.load(open(path.join(ART, "results.json")))
    pts = R["points"]
    rows = []

    def add(part, name, pred, rng, result, hit=None, note=""):
        if hit is None and result is not None and rng is not None:
            hit = bool(rng[0] <= result <= rng[1])
        rows.append({"part": part, "prediction": name, "predicted": pred, "range": rng, "result": result,
                     "hit": hit, "note": note})

    def num(part, name, node, result, note=""):
        add(part, name, node["point"], node.get("range"), result, note=note)

    A = P["A_gates"]
    a3 = [R["A"].get(f"a3_d{d}") for d in (11, 13)]
    if all(a3):
        num("A", "A3 identical pre-match set vs upstream (upstream-order mode)",
            A["A3_share_of_blocks_with_identical_prematch_set_vs_upstream"],
            min(a["transliteration_vs_upstream"]["identical_prematch_set"] for a in a3))
        num("A", "A3 identical logical outcome vs upstream",
            A["A3_share_with_identical_logical_outcome_vs_upstream"],
            min(a["transliteration_vs_upstream"]["identical_logical_outcome"] for a in a3))
    nat = R["A"]["a4_direct_sampling"]
    for d in (11, 13):
        if f"d{d}" in nat:
            n = nat[f"d{d}"]
            num("A", f"A4 Step-1-only share, d={d}, p=1e-4, direct sampling",
                A[f"A4_step1_only_share_d{d}_p1e-4_direct_sampling"], n["step1_only_share"])
            num("A", f"A4 mean latency in ns, d={d}, prompt cycle definition",
                A[f"A4_mean_latency_ns_d{d}_prompt_cycle_definition"], n["mean_latency_ns_prompt_cycle_definition"])
    if "d11" in nat and "d13" in nat:
        add("A", "A4 Step 1 gate", A["A4_step1_gate_passes"]["point"], None,
            f"d=11 {'pass' if nat['d11']['within_factor_2.5'] else 'fail'}, d=13 {'pass' if nat['d13']['within_factor_2.5'] else 'fail'}",
            hit=bool(nat["d11"]["within_factor_2.5"]), note="d=13 predicted marginal, it passed clearly")
        add("A", "A4 flags after predecoding at most 10 in every block", True, None,
            max(nat["d11"]["flags_after_max"], nat["d13"]["flags_after_max"]) <= 10,
            hit=max(nat["d11"]["flags_after_max"], nat["d13"]["flags_after_max"]) <= 10)
        lat_ok = all(54 <= nat[f"d{d}"]["mean_latency_ns_prompt_cycle_definition"] <= 84 for d in (11, 13))
        add("A", "A4 latency gate passes with the prompt's cycle definition", False, None, lat_ok, hit=(lat_ok is False))
    g = R["A"].get("graph_and_a5", {})
    if "A5_pass" in g:
        add("A", "A5 cap never reached equals MWPM exactly", True, None, g["A5_pass"], hit=bool(g["A5_pass"]))
    add("A", "A4 Table 2 reproduced", False, None, False, hit=True, note="not attempted: needs 1e8 shots per bucket")

    C1 = P["C1_distributions"]
    for d in (7, 9, 11, 13):
        for pk, pv in C1["mean_flags_per_block_our_regime"][f"d{d}"].items():
            p = float(pk[1:])
            k = f"our_d{d}_p{p:g}"
            if k in pts:
                add("C1", f"mean flags per block, d={d}, p={p:g}", pv, [0.75 * pv, 1.25 * pv],
                    pts[k]["C1"]["flags"]["mean"])
    for d in (7, 9, 11, 13):
        k = f"our_d{d}_p0.001"
        if k in pts:
            num("C1", f"share of blocks above 10 flags, d={d}, p=1e-3",
                C1["share_of_blocks_with_more_than_10_flags_p1e-3"][f"d{d}"], pts[k]["C1"]["share_more_than_10_flags"])
    for d in (9, 11, 13):
        k = f"our_d{d}_p0.001"
        if k in pts:
            c = pts[k]["C1"]["cap10"]["cycles_all_blocks"]
            num("C1", f"mean cycles per block (all blocks), cap 10, d={d}, p=1e-3",
                C1["mean_cycles_per_block_cap10_p1e-3"][f"d{d}"], c["mean"])
            if d > 9:
                num("C1", f"99th percentile cycles, d={d}", C1["p99_cycles_cap10_p1e-3"][f"d{d}"], c["p99"])
                num("C1", f"99.99th percentile cycles, d={d}", C1["p9999_cycles_cap10_p1e-3"][f"d{d}"], c["p9999"])
                num("C1", f"largest cycle count seen, d={d}", C1["max_cycles_cap10_p1e-3"][f"d{d}"], c["max"])
    for kk, node in C1["paper_regime_share_more_than_10_flags"].items():
        d, p = kk.split("_")
        k = f"paper_{d}_p{float(p[1:]):g}"
        if k in pts:
            num("C1", f"paper regime share above 10 flags, {kk}", node, pts[k]["C1"]["share_more_than_10_flags"])

    C2 = P["C2_error_rate_vs_cap_and_budget"]
    for kk, node in C2["ratio_to_MWPM_unlimited_budget_cap10"].items():
        d = kk.split("_")[0]
        k = f"our_{d}_p0.001"
        if k in pts:
            v = pts[k]["C2"]["cap10"]["unlimited"]
            num("C2", f"errors / MWPM, cap 10, no cycle limit, {d}, p=1e-3", node, v["ratio"],
                note="" if pts[k]["compare_ok"] else "MWPM has fewer than 200 errors here")
    k = "our_d11_p0.001"
    if k in pts:
        for cap, node in C2["ratio_to_MWPM_unlimited_budget_d11_p1e-3_by_cap"].items():
            num("C2", f"errors / MWPM, {cap}, no cycle limit, d=11, p=1e-3", node, pts[k]["C2"][cap]["unlimited"]["ratio"])
        num("C2", "error rate with timeouts, cap 10, 240 cycles, d=11, p=1e-3",
            C2["error_rate_with_timeouts_cap10_budget240_d11_p1e-3"], pts[k]["C2"]["cap10"]["240"]["rate"])
        num("C2", "share over budget at 1,000 cycles, cap 10, d=11, p=1e-3",
            C2["timeout_share_at_1000_cycles_cap10_d11_p1e-3"], pts[k]["C2"]["cap10"]["1000"]["timeout_share"])
    for d in (9, 11, 13):
        k = f"our_d{d}_p0.001"
        if k in pts:
            num("C2", f"share over budget at 240 cycles, cap 10, d={d}, p=1e-3",
                C2["timeout_share_at_240_cycles_cap10_p1e-3"][f"d{d}"], pts[k]["C2"]["cap10"]["240"]["timeout_share"])
    mono = all(pts[k]["C2"][f"cap{a}"]["unlimited"]["errors"] >= pts[k]["C2"][f"cap{b}"]["unlimited"]["errors"]
               for k in pts if pts[k]["regime"] == "our" and pts[k]["compare_ok"]
               for a, b in ((6, 10), (10, 12), (12, 14), (14, 16)))
    add("C2", "errors without timeouts fall as the cap rises (points with enough errors)", True, None, mono, hit=mono)

    C3 = P["C3_technology"]
    if k in pts or "our_d11_p0.001" in pts:
        T = pts["our_d11_p0.001"]["C3"]
        for a, b in (("FPGA_250MHz", "FPGA 250 MHz"), ("SFQ_20GHz", "SFQ 20 GHz"), ("SFQ_50GHz", "SFQ 50 GHz"),
                     ("SFQ_90GHz", "SFQ 90 GHz library")):
            pr = C3["best_cap_d11_p1e-3"][a]
            add("C3", f"best cap, {b}, d=11, p=1e-3", pr, None, T[b]["best_cap"], hit=(T[b]["best_cap"] == pr))
        feas16 = [x for x in T["SFQ 90 GHz library"]["rows"] if x["cap"] == 16][0]["feasible"]
        add("C3", "cap 16 fits at 90 GHz", False, None, feas16, hit=(feas16 is False))
        num("C3", "errors / MWPM at the best cap, FPGA, d=11, p=1e-3",
            C3["error_rate_over_MWPM_best_cap_d11_p1e-3"]["FPGA_250MHz"], T["FPGA 250 MHz"]["best"]["ratio"])
        num("C3", "errors / MWPM at the best cap, 90 GHz, d=11, p=1e-3",
            C3["error_rate_over_MWPM_best_cap_d11_p1e-3"]["SFQ_90GHz"], T["SFQ 90 GHz library"]["best"]["ratio"])
    add("C4", "verdict", P["C4_verdict"]["point"], None, R["C4"]["verdict"],
        hit=(R["C4"]["verdict"] == P["C4_verdict"]["point"]))
    if "our_d11_p0.001" in R["C4"]["by_point"]:
        f = R["C4"]["by_point"]["our_d11_p0.001"]["best_cap_with_matcher_time"]["factor"]
        add("C4", "factor from FPGA to 90 GHz at d=11, p=1e-3 (best cap, matcher time included)", 50, [3, 1000], f)

    D = P["D_state"]
    for d in (11, 13):
        k = f"our_d{d}_p0.001"
        if k in pts:
            num("D", f"D1 total bits with path table, d={d}", D["D1_total_bits_with_path_table"][f"d{d}"],
                pts[k]["D1"]["total_with_path_table"])
            num("D", f"D1 total bits without path table, d={d}", D["D1_total_bits_without_path_table"][f"d{d}"],
                pts[k]["D1"]["total_without_path_table"])
    if "our_d11_p0.001" in pts:
        num("D", "D1 path table share of bits, d=11", D["D1_path_table_share_of_bits"],
            pts["our_d11_p0.001"]["D1"]["path_table_share"])
        e = pts["our_d11_p0.001"]["D2"]["estimate_vs_table"]
        add("D", "D2 change in logical errors with the estimate (d=11, p=1e-3)", "none resolved", None,
            f"{e['excess']:+d}, 95% [{e['excess_ci95'][0]:.0f}, {e['excess_ci95'][1]:.0f}]",
            hit=bool(e["excess_ci95"][0] <= 0 <= e["excess_ci95"][1]))
    s2 = R["D2_static"].get("our_d11_p0.001")
    if s2 and "agree_share_all_pairs" in s2:
        num("D", "D2 estimate agrees with table, share of pairs (d=11)", D["D2_estimate_agrees_with_table_share_of_pairs"],
            s2["agree_share_all_pairs"])
    if "our_d13_p0.001" in pts:
        a = pts["our_d13_p0.001"]["D3"]
        num("D", "D3 area mm2, d=13, with path table, dense", D["D3_area_mm2_d13_with_path_table"]["dense_2.4um2"],
            a["dense_2.4um2_per_bit"]["with_path_table_mm2"])
        num("D", "D3 area mm2, d=13, with path table, standard", D["D3_area_mm2_d13_with_path_table"]["standard_625um2"],
            a["standard_625um2_per_bit"]["with_path_table_mm2"])
        num("D", "D3 area mm2, d=13, without path table, dense", D["D3_area_mm2_d13_without_path_table"]["dense_2.4um2"],
            a["dense_2.4um2_per_bit"]["without_path_table_mm2"])
        num("D", "D3 area mm2, d=13, without path table, standard", D["D3_area_mm2_d13_without_path_table"]["standard_625um2"],
            a["standard_625um2_per_bit"]["without_path_table_mm2"])

    B = P["B_safety"]
    if "our_d11_p0.001" in pts:
        b = pts["our_d11_p0.001"]["B"]
        res = {}
        for name, key in (("full_promatch", "cap10"), ("no_stranded_flag_rule", "no_stranded"),
                          ("no_rescan", "no_rescan"), ("no_early_stop", "no_early_stop")):
            num("B", f"errors / MWPM, {name}, d=11, p=1e-3", B[name], b[key]["ratio"])
            res[name] = b[key]["ratio"]
        C = R.get("chain", {}).get("our_d11_p0.001")
        if C:
            v = C["vs_mwpm"]["pf5"]
            num("B", "errors / MWPM, phase 5 partial forwarding, d=11, p=1e-3 (chain-run shots)",
                B["phase5_partial_forwarding"], v["ratio"],
                note="" if C["compare_ok"] else "MWPM has fewer than 200 errors in this run")
            res["phase5_partial_forwarding"] = v["ratio"]
        order = sorted(res, key=lambda x: -res[x])
        pred_order = [x for x in B["order_most_harmful_first"] if x in res]
        add("B", "order, most harmful first", " > ".join(pred_order), None, " > ".join(order), hit=(order == pred_order))
        carries = "stranded-flag rule" if res["no_stranded_flag_rule"] > res["no_early_stop"] else "early stop"
        add("B", "rule that carries the safety (d=11, p=1e-3)", "early stop first, stranded-flag rule second, rescan least",
            None, f"{carries} first; removing the rescan does not raise errors", hit=(carries == "early stop"))

    K = P["K_chain_and_team"]
    C = R.get("chain", {}).get("our_d11_p0.001")
    if C:
        num("K1", "share resolved by Pinball, d=11, p=1e-3", K["K1_share_resolved_by_pinball_d11_p1e-3"],
            C["share_resolved_by_pinball"])
        num("K1", "share of blocks where Promatch predecodes in the chain",
            K["K1_share_of_blocks_where_promatch_predecodes_d11_p1e-3"], C["share_reaching_promatch"])
        e = C["errors"]
        num("K1", "chain errors / Promatch-alone errors", K["K1_chain_errors_over_promatch_alone_errors_d11_p1e-3"],
            e["chain"] / e["promatch"] if e["promatch"] else None)
        num("K1", "chain errors / Pinball-then-MWPM errors", K["K1_chain_errors_over_pinball_then_mwpm_d11_p1e-3"],
            e["chain"] / e["pin_mwpm"] if e["pin_mwpm"] else None)
        num("K1", "mean cycles of blocks reaching Promatch / mean over blocks Promatch alone acts on",
            K["K1_mean_cycles_of_blocks_reaching_promatch_over_promatch_alone_mean_over_engaged_blocks"],
            C["cycles_blocks_reaching_promatch"]["mean"] / C["cycles_blocks_promatch_alone"]["mean"])
    if "our_d11_p0.001" in pts:
        t8 = pts["our_d11_p0.001"]["K2"]["N8"]
        num("K2", "share of excess errors removed by a team of 8, d=11, p=1e-3",
            K["K2_excess_errors_removed_by_team_of_8"], t8["excess_removed"]["point"])
    X = R.get("extra", {}).get("our_d11_p0.001")
    if X:
        num("K2", "winner weight equals MWPM's, N=1 (blocks above 10 flags)",
            K["K2_winner_weight_equals_mwpm_share_of_engaged_blocks_d11_p1e-3"]["N1"],
            X["rows"]["full"]["weight_equals_mwpm_share"])
        num("K2", "winner weight equals MWPM's, N=8",
            K["K2_winner_weight_equals_mwpm_share_of_engaged_blocks_d11_p1e-3"]["N8"],
            X["rows"]["team8"]["weight_equals_mwpm_share"])

    E = P["E_misreads"]
    S = R.get("soft", {}).get("our_d11_p0.001")
    if S:
        e1 = S["E1"]
        pe = E["E1_share_with_misread_two_link_path_d11_p1e-3"]
        num("E", "E1 stranded flags at start with a misread path", pe["stranded_flags_at_start"],
            e1["stranded_at_start_with_misread_path_share"])
        num("E", "E1 Step 3 uses with a misread path", pe["step3_uses"], e1["step3_uses_with_misread_path_share"])
        num("E", "E1 Step 4 uses with a misread path", pe["step4_uses"], e1["step4_uses_with_misread_path_share"])
        num("E", "E1 Promatch failures with a misread path (at a stranded or Step 3/4 flag)", pe["promatch_failures"],
            e1["failures_with_misread_path_at_stranded_or_step3_4_flag_share"],
            note=f"anywhere in the block: {e1['failures_with_misread_path_anywhere_share']:.3f}")
        o = S["rows"]["oracle"]
        num("E", "E2 oracle cut in excess errors, d=11, p=1e-3", E["E2_oracle_cut_in_excess_errors_d11_p1e-3"],
            o["excess_removed"]["point"])
        num("E", "E2 oracle change in Step 3 uses", E["E2_oracle_change_in_step3_uses"], o["change_step3_uses"])
        num("E", "E2 oracle change in Step 4 uses", E["E2_oracle_change_in_step4_uses"], o["change_step4_uses"])
        num("E", "E2 oracle change in mean cycles", E["E2_oracle_change_in_mean_cycles"], o["change_mean_cycles"])
        add("E", "E3 stop rule passes", True, None, R["E3"]["passes"], hit=(R["E3"]["passes"] is True))
        F = P["F_one_confidence_bit"]["share_of_oracle_gain_kept"]
        for f in ("0", "0.5", "0.85"):
            r = S["rows"].get(f"f{f}")
            if r and r.get("share_of_oracle_gain_kept", {}).get("point") is not None:
                num("F", f"share of oracle gain kept, model f_hard = {f}", F[f"f_hard_{f}"],
                    r["share_of_oracle_gain_kept"]["point"])
    hits = sum(1 for r in rows if r["hit"] is True)
    miss = sum(1 for r in rows if r["hit"] is False)
    out = {"hits": hits, "misses": miss, "not_scored": len(rows) - hits - miss, "rows": rows}
    by = {}
    for r in rows:
        b = by.setdefault(r["part"], [0, 0])
        if r["hit"] is True:
            b[0] += 1
        elif r["hit"] is False:
            b[1] += 1
    out["by_part"] = {k: {"hits": v[0], "misses": v[1]} for k, v in by.items()}
    json.dump(out, open(path.join(ART, "score.json"), "w"), indent=1)

    def f(x):
        if isinstance(x, float):
            return f"{x:.4g}"
        return str(x)
    L = ["# Phase 10: predictions against results\n",
         f"{hits} hits, {miss} misses, {len(rows) - hits - miss} not scored. Predictions were committed before any "
         "phase 10 code or run (commit f9d1651).\n",
         "| part | prediction | predicted | range | result | hit |", "|---|---|---|---|---|---|"]
    for r in rows:
        rng = "-" if r["range"] is None else f"[{f(r['range'][0])}, {f(r['range'][1])}]"
        h = "-" if r["hit"] is None else ("yes" if r["hit"] else "NO")
        L.append(f"| {r['part']} | {r['prediction']}{(' (' + r['note'] + ')') if r['note'] else ''} | {f(r['predicted'])} | {rng} | {f(r['result'])} | {h} |")
    open(path.join(ART, "score.md"), "w").write("\n".join(L) + "\n")
    print(f"score: {hits} hits, {miss} misses, {len(rows) - hits - miss} not scored;", out["by_part"])


if __name__ == "__main__":
    main()
