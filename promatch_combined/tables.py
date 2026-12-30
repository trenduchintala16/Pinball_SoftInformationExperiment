'''Phase 11: artifacts/phase11/tables.md from the summary (called by summarize.py).'''

from os import path

from promatch_combined import pc_common as C

SFQ = "SFQ 20 GHz"


def f(x, nd=2):
    if x is None:
        return "-"
    return f"{x:.{nd}f}"


def ci(c, nd=2, pct=False):
    if not c:
        return ""
    if pct:
        return f" [{100 * c[0]:.0f}, {100 * c[1]:.0f}]"
    return f" [{c[0]:.{nd}f}, {c[1]:.{nd}f}]"


def ratio_cell(s):
    '''ratio to MWPM, or the operational form (errors, ratio to baseline).'''
    if s["compare_ok"]:
        return f"{s['ratio_to_mwpm']:.2f}x{ci(s['ratio_to_mwpm_ci95'])}"
    return f"operational; {f(s['ratio_to_baseline'])} of baseline{ci(s['ratio_to_baseline_ci95'])}"


def removed_cell(s):
    if s.get("excess_removed_vs_baseline") is None:
        return "-"
    return f"{100 * s['excess_removed_vs_baseline']:.0f}%{ci(s['excess_removed_vs_baseline_ci95'], pct=True)}"


def share(x):
    if x is None:
        return "-"
    if x == 0:
        return "0"
    if x >= 0.001:
        return f"{100 * x:.1f}%"
    return f"{x:.1e}"


def design_line(label, e, o=None):
    n, q = e["none"], e[SFQ]
    ot = e["over_time_share"]
    weq = e.get("weight_equals_mwpm_share_of_engaged")
    fits = ot[SFQ] < 0.01
    return (f"| {label} | {n['errors']:,} | {ratio_cell(n)} | {removed_cell(n)} | {q['errors']:,} | "
            f"{(ratio_cell(q) if q['compare_ok'] else '-') if fits else 'does not fit'} | {share(ot['FPGA 250 MHz'])} / {share(ot['SFQ 20 GHz'])} / "
            f"{share(ot['SFQ 50 GHz'])} / {share(ot['SFQ 90 GHz library'])} | "
            f"{(f'{100 * weq:.2f}%') if weq is not None else '-'} |")


HEAD = ("| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | "
        "ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |\n"
        "|---|---|---|---|---|---|---|---|")


def write(R):
    L = ["# Phase 11 tables", "",
         "Ratios only where MWPM has at least 200 errors. Brackets: 95% paired bootstrap intervals. A block over "
         "time counts as a logical error at that clock. All designs of a point see the same blocks.", ""]
    G = R.get("gates", {})
    if "g1_gate" in G:
        g = G["g1_gate"]
        L += [f"## Gate G1 (dedicated run, {g['blocks']:,} new blocks, MWPM {g['mwpm_errors']} errors)", "",
              "| number | phase 10 | phase 11 | difference in combined standard errors | result |", "|---|---|---|---|---|"]
        for k, v in g["checks"].items():
            L.append(f"| {k} | {v['phase10']:.3f}{ci(v['phase10_ci95'], 3)} | {v['phase11']:.3f}{ci(v['phase11_ci95'], 3)} | "
                     f"{v['difference_in_combined_se']:+.2f} | {'pass' if v['pass'] else 'FAIL'} |")
        L += ["", f"G1: {'pass' if g['G1_pass'] else 'FAIL'}", ""]
        for k, v in g.get("confidence_sampler_check", {}).items():
            old = v["phase10"]
            L.append(f"- confidence sampler check, {k}: excess removed {100 * v['excess_removed']:.1f}%"
                     f"{ci(v['excess_removed_ci95'], pct=True)} on {v['blocks']:,} blocks (phase 10: "
                     f"{100 * old['point']:.1f}%{ci(old['ci95'], pct=True)}); "
                     f"{100 * v['share_of_misreads_that_look_confident']:.1f}% of wrong readouts look confident, "
                     f"{100 * v['share_of_readouts_flagged']:.2f}% of readouts flagged")
        L.append("")
    if "g1_main" in G:
        g = G["g1_main"]
        L += [f"## G1 again on the main pass ({g['blocks']:,} blocks, MWPM {g['mwpm_errors']})", "",
              "| number | phase 10 | phase 11 | z | result |", "|---|---|---|---|---|"]
        for k, v in g["checks"].items():
            L.append(f"| {k} | {v['phase10']:.3f}{ci(v['phase10_ci95'], 3)} | {v['phase11']:.3f}{ci(v['phase11_ci95'], 3)} | "
                     f"{v['difference_in_combined_se']:+.2f} | {'pass' if v['pass'] else 'FAIL'} |")
        L.append("")
    if "g2" in G:
        g = G["g2"]
        L += ["## Gate G2", "", f"Cap never reached equals MWPM exactly: {'pass' if g['G2_pass'] else 'FAIL'} "
              f"({sum(v['blocks'] for k, v in g.items() if isinstance(v, dict)):,} blocks over five points, three pass "
              "styles, plain / perturbed / formula).", ""]
    A = R.get("partA")
    if A:
        L += [f"## Part A: pilot ({A['blocks']:,} blocks, d = 11, p = 1e-3, cap 14, one copy)", "",
              "| pass style | errors, no time limit | errors at SFQ 20 GHz | blocks left above 14 flags | mean cycles (blocks above 14 flags) | errors at cap 10, no limit |",
              "|---|---|---|---|---|---|"]
        for st, x in A["styles"].items():
            L.append(f"| {x['name']} | {x['none']['errors']} | {x[SFQ]['errors']} | {x['blocks_left_above_14_flags']} | "
                     f"{x['mean_cycles_engaged']:.1f} | {x['cap10_errors_no_limit']} |")
        L += ["", f"MWPM: {A['styles']['full']['none']['errors_mwpm']} errors. Paired differences:", ""]
        for k, v in A["pairs"].items():
            L.append(f"- {k}: {v['minus_ref']:+d} [{v['minus_ref_ci95'][0]:.0f}, {v['minus_ref_ci95'][1]:.0f}]")
        L += ["", f"**Chosen: {A['chosen_style_name']}.** {A['why']}.", ""]
    for key, P in R["points"].items():
        L += [f"## d = {P['d']}, p = {P['p']:g}", "",
              f"{P['blocks']:,} blocks ({P['blocks_with_confidence_rungs']:,} with the confidence rungs), stopped by "
              f"{P['stopped_by']} after {P['seconds'] / 60:.0f} min; MWPM {P['mwpm_errors']} errors "
              f"({P['mwpm_rate']:.2e} per block){'' if P['compare_ok'] else ' -> OPERATIONAL'}; flags per block mean "
              f"{P['flags_per_block']['mean']:.1f}, 99.99th percentile {P['flags_per_block']['p9999']}; "
              f"{100 * P['share_above_10_flags']:.1f}% above 10 flags, {100 * P['share_above_14_flags']:.1f}% above 14.", "",
              "### Ladder (B1)", "", HEAD]
        for e in P["ladder"]:
            L.append(design_line(e["label"], e))
        L.append("")
        for e in P["confidence_rungs"]:
            v = e["vs_FULL"]
            fs = e["FULL_on_the_same_blocks"]
            rem = v.get("excess_removed_vs_ref")
            L.append(f"- {e['label']} ({e['blocks']:,} blocks): {v['errors']:,} errors against {v['errors_ref']:,} for the "
                     f"full combination on the same blocks (MWPM {v['errors_mwpm']}): {v['minus_ref']:+,} "
                     f"[{v['minus_ref_ci95'][0]:.0f}, {v['minus_ref_ci95'][1]:.0f}]"
                     + (f", excess removed {100 * rem:.1f}%{ci(v.get('excess_removed_vs_ref_ci95'), pct=True)}" if rem is not None else "")
                     + (f"; ratio to MWPM {e['none']['ratio_to_mwpm']:.2f}x{ci(e['none']['ratio_to_mwpm_ci95'])} against "
                        f"{fs['ratio_to_mwpm']:.2f}x" if fs["errors_mwpm"] >= 200 else "")
                     + f"; measured share of wrong readouts that look confident {100 * e['share_of_wrong_readouts_that_look_confident']:.1f}%")
        L += ["", "### Leave one out (B2)", "",
              "| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |",
              "|---|---|---|---|---|---|"]
        Fu = P["leave_one_out"]["FULL"]
        L.append(f"| full combination | {Fu['errors']:,} | {ratio_cell(Fu)} | | | |")
        for e in P["leave_one_out"]["rows"]:
            rem = e["lever_removes_share_of_excess_inside_FULL"]
            L.append(f"| {e['label']} | {e['none']['errors']:,} | {ratio_cell(e['none'])} | {e['minus_FULL']:+,} "
                     f"[{e['minus_FULL_ci95'][0]:.0f}, {e['minus_FULL_ci95'][1]:.0f}] | "
                     + (f"{100 * rem:.0f}%{ci(e['lever_removes_share_of_excess_inside_FULL_ci95'], pct=True)}" if rem is not None else "-")
                     + f" | {share(e['over_time_share'][SFQ])} |")
        L.append("")
        if "combine" in P:
            cb = P["combine"]
            L += ["### Do the levers add up?", "", "| lever | alone on the baseline: excess errors times | inside the full combination: times | inside / alone |",
                  "|---|---|---|---|"]
            for k, v in cb["per_lever"].items():
                L.append(f"| {k} | {v['alone_on_baseline_excess_factor']:.3f}{ci(v['alone_ci95'], 3)} | "
                         f"{v['inside_full_combination_excess_factor']:.3f}{ci(v['inside_ci95'], 3)} | "
                         f"{v['inside_over_alone']:.2f}{ci(v['inside_over_alone_ci95'])} |")
            L += ["", f"Full combination: excess times {cb['g']['FULL']['point']:.3f}{ci(cb['g']['FULL']['ci95'], 3)}; "
                  f"product of the four single factors {cb['product_of_single_g']:.3f}{ci(cb['product_ci95'], 3)}; "
                  f"ratio {cb['g_FULL_over_product']:.2f}{ci(cb['g_FULL_over_product_ci95'])} -> **{cb['statement']}** "
                  f"(had the single gains multiplied, the full combination would be at "
                  f"{cb['ratio_to_mwpm_if_the_single_gains_multiplied']:.2f}x MWPM).", ""]
            L += ["### Grid (B3): single pass, formula; ratio to MWPM, no time limit (= SFQ unless marked)", "",
                  "| cap | N = 1 | N = 4 | N = 8 |", "|---|---|---|---|"]
            for cap in (10, 12, 14, 16):
                cells = []
                for N in (1, 4, 8):
                    e = P["grid"].get(f"cap{cap}_N{N}")
                    if not e:
                        cells.append("-")
                        continue
                    s = ratio_cell(e["none"])
                    if e["over_time_share"][SFQ] > 0:
                        s += f" (does not fit: {share(e['over_time_share'][SFQ])} of blocks over time at 20 GHz)"
                    cells.append(s)
                L.append(f"| {cap}{' (reference)' if cap == 16 else ''} | " + " | ".join(cells) + " |")
            L += ["", "Share of the N = 8 gain reached by N = 4: " + ", ".join(
                f"cap {k[3:]}: {100 * v:.0f}%" for k, v in P["grid_share_of_N8_gain_reached_by_N4"].items() if v is not None), ""]
            L += ["### All designs of the main point", "", HEAD]
            for name, o in P["designs"].items():
                e = {"none": o["none"], SFQ: o[SFQ], "over_time_share": o["over_time_share"],
                     "weight_equals_mwpm_share_of_engaged": o.get("weight_equals_mwpm_share_of_engaged")}
                dsg = o["design"]
                lab = f"{name}: {dsg['style']}, cap {dsg['cap']}, N = {dsg['N']}, {'formula' if dsg['key'] == 'F' else 'table'}" + (
                    f", confidence f_hard = {dsg['conf']}" if dsg["conf"] is not None else "")
                L.append(design_line(lab, e))
            L.append("")
    V = R.get("C_verdict")
    if V:
        b = V["best_design_spec"]
        L += ["## Part C: verdict", "",
              f"Best design that fits at an SFQ clock without the confidence bit: **{V['best_design']}** "
              f"({b['style']}, cap {b['cap']}, N = {b['N']}, {'formula' if b['key'] == 'F' else 'table'}).", ""]
        for k in ("d11_p1e-3", "d11_p1e-3_FULL", "d11_p0.0007", "d13_p0.001", "d9_p0.001", "d11_p0.0005"):
            e = V.get(k)
            if e:
                L.append(f"- {k}: {e['errors']:,} errors, MWPM {e['errors_mwpm']:,}"
                         + (f", ratio {e['ratio']:.2f}x{ci(e['ratio_ci95'])}" if e["compare_ok"] else
                            f", {f(e['ratio_to_baseline'])} of baseline{ci(e['ratio_to_baseline_ci95'])}")
                         + f" -> {e['statement']}")
        if "d11_to_d13" in V:
            t = V["d11_to_d13"]
            L.append(f"- d = 11 to d = 13: {f(t['ratio_d11'])}x to {f(t.get('ratio_d13'))}x"
                     + (f", factor {t['ratio_d13_over_d11']:.2f}{ci(t['ratio_d13_over_d11_ci95'])}" if "ratio_d13_over_d11" in t else "")
                     + f" -> {t['statement']}")
        L.append("")
    H = R.get("D_hardware")
    if H:
        L += ["## Part D: hardware", "", "### D1 state (bits; phase 10 layout, sized for the 99.99th percentile flag count)", "",
              "| d | flags sized for | working arrays per copy | edge table | path table | N = 1 formula | N = 8 formula, all per copy | N = 8 formula, one shared edge table | N = 8 with path table (shared tables) |",
              "|---|---|---|---|---|---|---|---|---|"]
        for k, e in H["D1_state_bits"].items():
            L.append(f"| {k[1:]} | {e['sized_for_flags']} | {e['working_arrays_per_copy']:,} | {e['edge_table']:,} | {e['path_table']:,} | "
                     f"{e['N1']['formula_all_per_copy']:,} | {e['N8']['formula_all_per_copy']:,} | {e['N8']['formula_shared_edge_table']:,} | "
                     f"{e['N8']['table_shared_tables']:,} |")
        L += ["", "| area, mm^2 (N = 8, formula, all per copy / shared edge table / with path table) | " + " | ".join(H["D1_cell_area_um2_per_bit"]) + " |",
              "|---|---|---|---|"]
        for k, e in H["D1_state_bits"].items():
            a = e["N8"]["area_mm2"]
            L.append(f"| d = {k[1:]} | " + " | ".join(
                f"{a[c]['formula_all_per_copy']:.3g} / {a[c]['formula_shared_edge_table']:.3g} / {a[c]['table_shared_tables']:.3g}"
                for c in H["D1_cell_area_um2_per_bit"]) + " |")
        L.append("")
        m = H["D2_exact_matcher"]
        dt = m["measured_FULL"]
        if dt:
            fl, cy = dt["flags_to_exact_matcher_copy0"], dt["cycles_copy0_engaged"]
            L += ["### D2 exact-matcher work (full combination, main point)", "",
                  f"- measured: flags handed to the exact matcher per block (copy 0): mean {fl['mean']:.2f}, 99.99th percentile "
                  f"{fl['p9999']}, largest {fl['max']}; largest over the 8 copies: {dt.get('flags_to_exact_matcher_largest_copy', {}).get('max')}",
                  f"- measured: predecoder cycles (blocks above 14 flags, copy 0): mean {cy['mean']:.1f}, 99.99th percentile {cy['p9999']}, "
                  f"largest {cy['max']}; slowest copy: mean {dt.get('cycles_slowest_copy_engaged', {}).get('mean', 0):.1f}, largest "
                  f"{dt.get('cycles_slowest_copy_engaged', {}).get('max')}",
                  f"- measured: pairings examined per block, all 8 copies: mean {dt.get('pairings_per_block_all_copies_mean', 0):,.0f}",
                  "- model: " + "; ".join(f"{k.replace('_', ' ')}: {v['pairings']:,} pairings, {v['additions_per_pairing']} additions + "
                                          f"{v['comparisons_per_pairing']} comparison each, "
                                          + " / ".join(f"{v['matcher_ns'][c]:,.0f}" for c, _ in C.CLOCKS) + " ns"
                                          for k, v in m["model_by_flags"].items()) + " (FPGA / 20 / 50 / 90 GHz)",
                  "- model on measured blocks, whole block (slowest copy): mean " + " / ".join(f"{dt['mean_block_ns'][c]:,.0f}" for c, _ in C.CLOCKS)
                  + " ns; largest " + " / ".join(f"{dt['max_block_ns'][c]:,.0f}" for c, _ in C.CLOCKS) + " ns (window 960 ns)", ""]
        d3 = H.get("D3_weight_precision")
        if d3:
            L += [f"### D3 weight precision ({d3['blocks']:,} blocks, MWPM {d3['mwpm_errors']} errors; edge weights "
                  f"{d3['smallest_edge_weight']:.2f} to {d3['largest_edge_weight']:.2f})", "",
                  "| bits | distinct weight levels used | team of 8: errors | change vs unquantized | one copy: errors | change | ties between copies with different answers | bits for a total weight |",
                  "|---|---|---|---|---|---|---|---|",
                  f"| unquantized | | {d3['errors']['FULL']:,} | | {d3['errors']['FULL_n1']:,} | | "
                  f"{H['D4_referee_hw_pass']['lowest_shared_by_copies_with_different_answers']} | |"]
            for b in (3, 4, 6, 8):
                t, o = d3["team_of_8"][f"{b}_bits"], d3["one_copy"][f"{b}_bits"]
                L.append(f"| {b} | {d3['quant'][str(b)]['distinct_levels_used']} | {t['errors']:,} | {100 * t['change']:+.1f}%"
                         f" [{100 * t['change_ci95'][0]:+.1f}, {100 * t['change_ci95'][1]:+.1f}] | {o['errors']:,} | {100 * o['change']:+.1f}%"
                         f" [{100 * o['change_ci95'][0]:+.1f}, {100 * o['change_ci95'][1]:+.1f}] | "
                         f"{t['lowest_shared_by_copies_with_different_answers']} | {t['bits_for_total_weight']} |")
            rf = d3["referee_without_true_step3_weight"]
            L += ["", f"Referee charging a Step 3 pair with the formula's estimate instead of the true path weight: "
                  f"{rf['errors']:,} errors against {rf['errors_ref']:,} ({rf['minus_ref']:+d}); a Step 3 pair exists in "
                  f"{rf['blocks_with_step3_in_some_copy']:,} blocks, the answer changes in {rf['answer_differs_blocks']}.", ""]
        rf = H["D4_referee"]["measured_main_pass"]
        if rf:
            L += ["### D4 referee (full combination, main pass)", "",
                  f"8 total weights, 7 comparisons per block. Of {rf['engaged_blocks']:,} blocks above 14 flags: all 8 copies "
                  f"have the same weight in {100 * rf['all_copies_share_the_lowest_weight_share']:.2f}%; the lowest weight is "
                  f"shared by two or more copies in {100 * rf['lowest_weight_shared_by_two_or_more_copies_share']:.3f}%; the "
                  f"winner is not the unperturbed copy in {100 * rf['winner_is_not_copy0_share']:.3f}%; the lowest weight is "
                  f"shared by copies with different answers in {rf['lowest_weight_shared_by_copies_with_different_answers_blocks']} blocks.", ""]
    E = R.get("E_groups")
    if E:
        L += [f"## Part E (exploratory): hand over by groups ({E['blocks']:,} blocks, MWPM {E['mwpm_errors']} errors)", "",
              f"Full combination on these blocks: {E['FULL']['errors']:,} errors"
              + (f" ({E['FULL']['ratio_to_mwpm']:.2f}x{ci(E['FULL']['ratio_to_mwpm_ci95'])})" if E["compare_ok"] else "")
              + f"; one copy {E['FULL_n1']['errors']:,}.", "",
              "| T (typical edge weights) | handed over untouched | flags left: mean / largest | groups: mean | largest group: mean / max | grouped weight = one-piece weight | team of 8: errors | ratio to MWPM | over the full combination | one copy: errors | one-piece matcher on the same leftovers (reference), team of 8 | over time at 20 GHz |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for k, e in E["T"].items():
            t, o, x = e["team_of_8"], e["one_copy"], e["team_of_8_onepiece_reference"]
            L.append(f"| {k} | {100 * e['handed_over_untouched_share_of_engaged']:.1f}% | {e['flags_left']['mean']:.1f} / {e['flags_left']['max']} | "
                     f"{e['groups']['mean']:.1f} | {e['largest_group']['mean']:.1f} / {e['largest_group']['max']} | "
                     f"{100 * e['grouped_weight_equals_onepiece_share']:.3f}% | {t['errors']:,} | "
                     + (f"{t['ratio_to_mwpm']:.2f}x{ci(t['ratio_to_mwpm_ci95'])}" if E["compare_ok"] else "operational")
                     + f" | {t['errors_over_ref']:.2f}{ci(t['errors_over_ref_ci95'])} | {o['errors']:,} | {x['errors']:,} | "
                     f"{e['over_time_blocks_team'][SFQ]} |")
        L.append("")
    cp = R.get("compute")
    if cp:
        L += ["## Compute", "", f"{cp['core_hours']:.0f} core-hours in the stored runs.", ""]
        for k, v in cp["runs"].items():
            L.append(f"- {k}: {v['blocks']:,} blocks, {v['seconds'] / 60:.1f} min on {v['workers']} processes")
    with open(path.join(C.ART, "tables.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("wrote tables.md")
