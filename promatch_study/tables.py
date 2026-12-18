'''
Phase 10: artifacts/phase10/results.json -> artifacts/phase10/tables.md (the tables used in RESULTS.md and
in the brief). No number is computed here that is not in results.json.

  python promatch_study/tables.py
'''

import json
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
ART = path.join(REPO, "artifacts", "phase10")
CAPS = (6, 10, 12, 14, 16)
BUD = ("240", "1000", "10000", "100000", "unlimited")


def g(x, nd=3):
    if x is None:
        return "-"
    if isinstance(x, str):
        return x
    if x == 0:
        return "0"
    ax = abs(x)
    if ax >= 1e5 or ax < 1e-3:
        return f"{x:.{nd - 1}e}"
    return f"{x:.{nd}g}"


def n_(x):
    return "-" if x is None else f"{int(x):,}"


def pct(x, nd=1):
    return "-" if x is None else f"{100 * x:.{nd}f}%"


def ci(v, nd=3):
    return "-" if v is None else f"[{g(v[0], nd)}, {g(v[1], nd)}]"


def table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(out) + "\n"


def lab(P):
    return f"d={P['d']}, p={P['p']:g}"


def order(R, regime):
    ks = [k for k, v in R["points"].items() if v["regime"] == regime]
    return sorted(ks, key=lambda k: (R["points"][k]["d"], R["points"][k]["p"]))


def ratio_cell(v, ok=True):
    '''errors, ratio to MWPM with interval (only where MWPM has enough errors)'''
    if not ok or v.get("ratio") is None:
        return f"{n_(v['errors'])}"
    return f"{n_(v['errors'])} ({g(v['ratio'])}x {ci(v['ratio_ci95'])})"


def main():
    R = json.load(open(path.join(ART, "results.json")))
    T = []
    A = R["A"]
    # ------------------------------------------------------------------------------------------ A
    T.append("## Part A: gates\n")
    rows = []
    for d in (11, 13):
        a = A.get(f"a3_d{d}")
        if a:
            rows.append([f"d={d}"] + [json.dumps(a.get(k)) if isinstance(a.get(k), (dict, list)) else g(a.get(k), 6)
                                      for k in ("blocks_with_more_than_10_flags",)])
    T.append("A3 raw summaries are in artifacts/phase10/gates/a3_d11.json and a3_d13.json.\n")
    nat = A["a4_direct_sampling"]
    rows = []
    for k, v in nat.items():
        rows.append([k, n_(v["shots"]), n_(v["blocks_above_10_flags"]), g(v["share_above_10_flags"]),
                     f"{v['step1_only_share']:.5f}", f"{v['paper']:.4f}", g(v["ratio_to_paper"]),
                     v["flags_after_max"], g(v["mean_latency_ns_prompt_cycle_definition"]),
                     g(v["mean_latency_ns_upstream_serial_clock"]), g(v["mean_latency_ns_upstream_parallel_clock"]),
                     g(v["paper_mean_latency_ns"])])
    T.append("A4 by direct sampling (paper regime, p = 1e-4, blocks with more than 10 flags):\n")
    T.append(table(["d", "blocks", "above 10 flags", "share", "Step 1 only", "paper", "non-Step-1 share / paper's",
                    "max flags after", "mean ns (prompt cycles)", "mean ns (upstream serial clock)",
                    "mean ns (upstream parallel clock)", "paper mean ns"], rows))
    # ------------------------------------------------------------------------------------------ C1
    T.append("## Part C1: flags and cycles per block\n")
    for regime in ("our", "paper"):
        rows = []
        for k in order(R, regime):
            P = R["points"][k]
            c = P["C1"]
            f = c["flags"]
            c10 = c.get("cap10")
            row = [lab(P), n_(P["shots"]), g(f["mean"]), f["p99"], f["p9999"], f["max"],
                   g(c["share_more_than_10_flags"])]
            if c10:
                e, a = c10["cycles_engaged"], c10["cycles_all_blocks"]
                row += [g(a["mean"]), g(e["mean"]), e["p99"], e["p9999"], e["max"], a["p99"], a["p9999"]]
            else:
                row += ["-"] * 7
            rows.append(row)
        T.append(f"{'Our regime (SI1000)' if regime == 'our' else 'Paper regime (uniform circuit noise)'}:\n")
        T.append(table(["point", "blocks", "flags mean", "flags 99th", "flags 99.99th", "flags max",
                        "share above 10 flags", "cycles mean (all blocks)", "cycles mean (blocks above 10)",
                        "99th (above 10)", "99.99th (above 10)", "max", "99th (all blocks)",
                        "99.99th (all blocks)"], rows))
    # ------------------------------------------------------------------------------------------ C2
    T.append("## Part C2: error rate against cap and cycle budget\n")
    T.append("Each cell: logical errors (ratio to MWPM with 95% interval where MWPM has at least 200 errors); "
             "second line of the block: share of blocks over budget.\n")
    for regime in ("our", "paper"):
        for k in order(R, regime):
            P = R["points"][k]
            if regime == "paper" and P["p"] < 4e-4:
                continue
            T.append(f"**{regime} regime, {lab(P)}**: {n_(P['shots'])} blocks, MWPM {n_(P['errors']['mwpm'])} errors "
                     f"(rate {g(P['mwpm_rate'])}, 95% {ci(P['mwpm_rate_ci95'])})"
                     f"{'' if P['compare_ok'] else '; fewer than 200 MWPM errors, operational numbers only'}\n")
            rows = []
            for cap in CAPS:
                c = P["C2"][f"cap{cap}"]
                rows.append([f"cap {cap}: errors"] + [ratio_cell(c[b], P["compare_ok"]) for b in BUD])
                rows.append([f"cap {cap}: over budget"] + [g(c[b]["timeout_share"]) for b in BUD])
            T.append(table(["", "240 cycles", "1,000", "10,000", "100,000", "no limit"], rows))
    # discordant counts at no limit
    rows = []
    for k in order(R, "our"):
        P = R["points"][k]
        for cap in CAPS:
            v = P["C2"][f"cap{cap}"]["unlimited"]
            rows.append([lab(P), cap, n_(v["errors"]), n_(v["errors_mwpm"]), n_(v["excess"]), ci(v["excess_ci95"]),
                         n_(v["wrong_where_mwpm_right"]), n_(v["right_where_mwpm_wrong"])])
    T.append("No cycle limit, discordant counts (our regime):\n")
    T.append(table(["point", "cap", "errors", "MWPM errors", "excess", "95% interval", "wrong where MWPM right",
                    "right where MWPM wrong"], rows))
    # ------------------------------------------------------------------------------------------ C3
    T.append("## Part C3: technology table (modelling assumptions, see text)\n")
    rows = []
    for k in order(R, "our"):
        P = R["points"][k]
        for name, t in P["C3"].items():
            b = t["best"]
            feas = ", ".join(f"{x['cap']}:{x['predecoder_budget_cycles']:,}" for x in t["rows"] if x["feasible"])
            infe = ", ".join(str(x["cap"]) for x in t["rows"] if not x["feasible"])
            rows.append([lab(P), name, feas, infe or "-", b["cap"] if b else "-",
                         g(b["rate"]) if b else "-", g(b["timeout_share"]) if b else "-",
                         (f"{g(b['ratio'])}x {ci(b['ratio_ci95'])}" if b and b["ratio"] is not None and P["compare_ok"] else "-"),
                         n_(b["excess"]) if b else "-"])
    T.append(table(["point", "technology", "predecoder budget in cycles by cap", "caps that do not fit", "best cap",
                    "error rate", "over budget", "ratio to MWPM", "excess errors"], rows))
    # ------------------------------------------------------------------------------------------ C4
    T.append("## Part C4 verdict\n")
    rows = []
    for k, v in R["C4"]["by_point"].items():
        P = R["points"][k]
        c = v["cap10"]
        b = v["best_cap_with_matcher_time"]
        rows.append([lab(P), n_(c["errors_240_cycles"]), n_(c["errors_86400_cycles"]), g(c["factor"]),
                     f"{n_(b['fpga_errors'])} (cap {b['fpga_cap']})", f"{n_(b['sfq90_errors'])} (cap {b['sfq90_cap']})",
                     g(b["factor"]), "yes" if v["compare_ok"] else "no"])
    T.append(table(["point", "errors at 240 cycles (cap 10)", "errors at 86,400 cycles (cap 10)", "factor",
                    "FPGA best cap, matcher time included", "90 GHz best cap, matcher time included", "factor",
                    "MWPM >= 200 errors"], rows))
    T.append(f"Verdict: **{R['C4']['verdict']}**\n")
    # ------------------------------------------------------------------------------------------ D
    T.append("## Part D: state\n")
    rows = []
    for k in order(R, "our") + order(R, "paper"):
        P = R["points"][k]
        b = P["D1"]
        rows.append([f"{P['regime']} {lab(P)}", P["N"], P["n_edges"] + P["n_boundary_edges"], b["sized_for_flags"],
                     n_(b["vertex_array"]), n_(b["neighbour_array"]), n_(b["degree_array"]),
                     n_(b["dependents_array"]), n_(b["edge_table"]), n_(b["path_table"]),
                     n_(b["total_with_path_table"]), n_(b["total_without_path_table"]), pct(b["path_table_share"])])
    T.append(table(["point", "nodes", "edges", "99.99th flag count", "vertex array", "neighbour array", "degree array",
                    "dependents array", "edge table", "path table", "total bits", "total without path table",
                    "path table share"], rows))
    rows = []
    for k in order(R, "our") + order(R, "paper"):
        P = R["points"][k]
        a = P["D3"]
        rows.append([f"{P['regime']} {lab(P)}"] + [g(a[x][y]) for x in ("dense_2.4um2_per_bit", "our_estimate_5um2_per_bit", "standard_625um2_per_bit")
                                                    for y in ("with_path_table_mm2", "without_path_table_mm2")])
    T.append("Storage area in mm^2:\n")
    T.append(table(["point", "dense 2.4 um^2/bit, with table", "dense, without", "5 um^2/bit (our estimate), with",
                    "5 um^2/bit, without", "standard 625 um^2/bit, with", "standard, without"], rows))
    rows = []
    for k, v in R["D2_static"].items():
        if "error" in v:
            continue
        rows.append([k, n_(v["pairs"]), pct(v["agree_share_all_pairs"]), pct(v["off_by_more_than_one_group"], 2),
                     " / ".join(pct(x, 0) for x in v["agree_share_by_table_group"]),
                     pct(v.get("agree_share_node_to_boundary"))])
    T.append("D2, estimate against the table, all pairs of nodes:\n")
    T.append(table(["graph", "pairs", "same group", "off by more than one group", "same group, by table group 0/1/2/3",
                    "node to boundary: same group"], rows))
    rows = []
    for k in order(R, "our") + order(R, "paper"):
        P = R["points"][k]
        v = P["D2"]
        e = v["estimate_vs_table"]
        rows.append([f"{P['regime']} {lab(P)}", n_(P["engaged_cap10"]), n_(v["blocks_using_step3"]),
                     g(v["share_of_engaged"]), pct(v["estimate_same_matches_as_table"]),
                     pct(v["exact_weights_same_matches_as_table"]), n_(v["errors"]["table_2bit"]),
                     n_(v["errors"]["estimate"]), n_(v["errors"]["exact_weights"]),
                     f"{e['excess']:+d} {ci(e['excess_ci95'])}", f"{e['a_wrong_ref_right']} / {e['a_right_ref_wrong']}"])
    T.append("D2 on sampled blocks (cap 10):\n")
    T.append(table(["point", "blocks above 10 flags", "blocks using Step 3", "share", "estimate: same matches as table",
                    "exact weights: same matches as table", "errors with table", "errors with estimate",
                    "errors with exact weights", "estimate minus table (95%)", "estimate wrong only / table wrong only"],
                   rows))
    # ------------------------------------------------------------------------------------------ B
    T.append("## Part B: which rule carries the safety (cap 10, no cycle limit)\n")
    names = (("cap10", "full Promatch"), ("no_rescan", "no rescan"), ("no_stranded", "no stranded-flag rule"),
             ("no_early_stop", "no early stop"), ("upstream", "upstream control flow"),
             ("boundary_exact", "boundary left to the exact matcher"))
    rows = []
    for k in order(R, "our") + [x for x in order(R, "paper") if R["points"][x]["p"] > 4e-4]:
        P = R["points"][k]
        for key, name in names:
            v = P["B"][key]
            rows.append([f"{P['regime']} {lab(P)}", name, n_(v["errors"]), n_(v["errors_ref"]), f"{v['excess']:+,d}",
                         ci(v["excess_ci95"]), g(v["ratio"]) if P["compare_ok"] else "-",
                         f"{v['a_wrong_ref_right']:,} / {v['a_right_ref_wrong']:,}",
                         g(v.get("mean_flags_left")), g(v.get("mean_cycles_engaged"))])
    T.append(table(["point", "variant", "errors", "MWPM errors", "excess", "95% interval", "ratio to MWPM",
                    "wrong where MWPM right / right where MWPM wrong", "mean flags left", "mean cycles"], rows))
    if R.get("chain"):
        rows = []
        for k, C in R["chain"].items():
            for key, name in (("promatch", "full Promatch"), ("no_rescan", "no rescan"),
                              ("no_stranded", "no stranded-flag rule"), ("no_early_stop", "no early stop"),
                              ("pf5", "phase 5 partial forwarding")):
                v = C["vs_mwpm"][key]
                rows.append([lab(C), name, n_(C["shots"]), n_(v["errors"]), n_(v["errors_ref"]), f"{v['excess']:+,d}",
                             ci(v["excess_ci95"]), g(v["ratio"]) if C["compare_ok"] else "-",
                             f"{v['a_wrong_ref_right']:,} / {v['a_right_ref_wrong']:,}"])
        T.append("Same comparison on the shots of the chain run (these include phase 5 partial forwarding):\n")
        T.append(table(["point", "variant", "blocks", "errors", "MWPM errors", "excess", "95% interval",
                        "ratio to MWPM", "wrong where MWPM right / right where MWPM wrong"], rows))
        # -------------------------------------------------------------------------------------- K1
        T.append("## Part K1: chain (Pinball, then Promatch on the untouched block)\n")
        rows = []
        for k, C in R["chain"].items():
            rows.append([lab(C), n_(C["shots"]), pct(C["share_resolved_by_pinball"]),
                         pct(C["share_forwarded_at_most_10_flags_exact_matcher_only"]),
                         pct(C["share_reaching_promatch"]), pct(C["share_engaged_promatch_alone"]),
                         pct(C["share_resolved_although_above_10_flags"])])
        T.append(table(["point", "blocks", "resolved by Pinball", "to exact matcher directly (at most 10 flags)",
                        "reach Promatch", "Promatch alone would act on", "resolved by Pinball although above 10 flags"],
                       rows))
        rows = []
        for k, C in R["chain"].items():
            e = C["errors"]
            a, b, c = C["chain_vs_promatch_alone"], C["chain_vs_pinball_then_mwpm"], C["pinball_then_mwpm_vs_mwpm"]
            rows.append([lab(C), n_(e["mwpm"]), n_(e["pin_mwpm"]), n_(e["promatch"]), n_(e["chain"]),
                         f"{a['excess']:+,d} {ci(a['excess_ci95'])}", f"{a['a_wrong_ref_right']} / {a['a_right_ref_wrong']}",
                         f"{b['excess']:+,d} {ci(b['excess_ci95'])}", f"{c['excess']:+,d} {ci(c['excess_ci95'])}",
                         n_(C["resolved_blocks_wrong"])])
        T.append(table(["point", "MWPM errors", "Pinball then MWPM", "Promatch alone", "chain",
                        "chain minus Promatch alone (95%)", "chain wrong only / alone wrong only",
                        "chain minus Pinball then MWPM (95%)", "Pinball then MWPM minus MWPM (95%)",
                        "errors in blocks Pinball resolved"], rows))
        rows = []
        for k, C in R["chain"].items():
            for name, fk, ck in (("reach Promatch in the chain", "flags_blocks_reaching_promatch", "cycles_blocks_reaching_promatch"),
                                 ("Promatch alone", "flags_blocks_promatch_alone", "cycles_blocks_promatch_alone")):
                f, c = C[fk], C[ck]
                if f.get("n", 0) == 0:
                    continue
                rows.append([lab(C), name, n_(f["n"]), g(f["mean"]), f["p99"], f["p9999"], f["max"], g(c["mean"]),
                             c["p99"], c["p9999"], c["max"]])
        T.append(table(["point", "blocks that", "count", "flags mean", "99th", "99.99th", "max", "cycles mean", "99th",
                        "99.99th", "max"], rows))
        rows = []
        for k, C in R["chain"].items():
            for B, v in C["budgets"].items():
                rows.append([lab(C), B, n_(v["chain_timeouts"]), n_(v["chain_errors_with_timeouts"]),
                             n_(v["alone_timeouts"]), n_(v["alone_errors_with_timeouts"])])
        T.append(table(["point", "cycle budget", "chain: over budget", "chain: errors incl. over budget",
                        "alone: over budget", "alone: errors incl. over budget"], rows))
    # ------------------------------------------------------------------------------------------ K2
    T.append("## Part K2: team of N copies with a referee (cap 10, no cycle limit)\n")
    rows = []
    for k in order(R, "our"):
        P = R["points"][k]
        for N in (1, 2, 4, 8):
            v = P["K2"][f"N{N}"]
            er = v.get("excess_removed", {})
            rows.append([lab(P), N, n_(v["errors"]), n_(v["errors_ref"]), f"{v['excess']:+,d}", ci(v["excess_ci95"]),
                         g(v["ratio"]) if P["compare_ok"] else "-",
                         pct(er.get("point")) if er.get("point") is not None else "-",
                         ci(er.get("ci95")) if er.get("ci95") else "-"])
    T.append("(How often the winner's total weight equals MWPM's is in the supplementary table below; the main "
             "pass compared weights with too tight a tolerance.)\n")
    T.append(table(["point", "N", "errors", "MWPM errors", "excess", "95% interval", "ratio to MWPM",
                    "excess removed", "95% interval"], rows))
    if R.get("anatomy"):
        T.append("## Where Promatch's extra errors come from (diagnostic)\n")
        rows = []
        for k, a in R["anatomy"].items():
            for tag in ("full", "no_rescan"):
                for st, v in a[tag]["by_deepest_step"].items():
                    rows.append([k, tag, st, n_(v["blocks"]), pct(v["share_of_blocks"], 3), n_(v["failures"]),
                                 pct(v["share_of_failures"]), g(v["failures_per_block"])])
        T.append(table(["point", "variant", "deepest step used", "blocks", "share of blocks", "failures",
                        "share of failures", "failures per block"], rows))
    if R.get("extra"):
        T.append("## Supplementary pass (fresh shots; weight comparisons with tolerance 1e-4; single-scan variant)\n")
        rows = []
        names = {"full": "full Promatch", "batch": "no rescan (all Step 2 candidates of a scan, then rescan)",
                 "single_scan": "single scan only", "team2": "team of 2", "team4": "team of 4", "team8": "team of 8"}
        for k, X in R["extra"].items():
            for key, v in X["rows"].items():
                vf = v.get("vs_full")
                rows.append([f"{X['regime']} {lab(X)}", names[key], n_(X["shots"]), n_(v["errors"]), n_(v["errors_ref"]),
                             g(v["ratio"]) if X["compare_ok"] else "-",
                             (f"{vf['excess']:+,d} {ci(vf['excess_ci95'])}" if vf else "-"),
                             (f"{vf['a_wrong_ref_right']:,} / {vf['a_right_ref_wrong']:,}" if vf else "-"),
                             pct(v["weight_equals_mwpm_share"], 2),
                             pct(v.get("winner_is_not_plain_copy_share"), 2) if key.startswith("team") else "-",
                             n_(v.get("blocks_left_above_10_flags")) if "blocks_left_above_10_flags" in v else "-",
                             g(v.get("mean_cycles"))])
        T.append(table(["point", "decoder", "blocks", "errors", "MWPM errors", "ratio to MWPM",
                        "minus full Promatch (95%)", "wrong only / full wrong only", "total weight = MWPM's",
                        "winner is not the plain copy", "blocks left above 10 flags", "mean cycles"], rows))
    # ------------------------------------------------------------------------------------------ E / F
    if R.get("soft"):
        T.append("## Part E: misreads (true fault record)\n")
        rows = []
        for k, S in R["soft"].items():
            e = S["E1"]
            rows.append([lab(S), n_(S["shots"]), n_(e["blocks_above_10_flags"]),
                         f"{pct(e['stranded_at_start_with_misread_path_share'])} of {n_(e['stranded_flags_at_start'])}",
                         f"{pct(e['stranded_by_step4_with_misread_path_share'])} of {n_(e['stranded_flags_created_by_step4'])}",
                         f"{pct(e['step3_uses_with_misread_path_share'])} of {n_(e['step3_uses'])}",
                         f"{pct(e['step4_uses_with_misread_path_share'])} of {n_(e['step4_uses'])}",
                         f"{pct(e['failures_with_misread_path_at_stranded_or_step3_4_flag_share'])} of {n_(e['promatch_failures'])}",
                         pct(e["failures_with_misread_path_anywhere_share"]),
                         pct(e["all_blocks_with_misread_path_at_stranded_or_step3_4_flag_share"]),
                         pct(e["all_blocks_with_misread_path_anywhere_share"])])
        T.append("E1: share with a misread path (two links to another flag, one of them a truly wrong readout):\n")
        T.append(table(["point", "blocks", "above 10 flags", "stranded flags at start", "stranded flags made by Step 4",
                        "Step 3 uses", "Step 4 uses", "Promatch failures (path at a stranded or Step 3/4 flag)",
                        "Promatch failures (path anywhere in block)", "all blocks above 10 flags (stranded or Step 3/4 flag)",
                        "all blocks above 10 flags (anywhere)"], rows))
        rows = []
        for k, S in R["soft"].items():
            for key, v in S["rows"].items():
                er = v.get("excess_removed", {})
                kept = v.get("share_of_oracle_gain_kept", {})
                keptp = v.get("share_of_oracle_plus_gain_kept", {})
                rows.append([lab(S), key, n_(v["errors"]), n_(v["errors_ref"]), f"{v['excess']:+,d}", ci(v["excess_ci95"]),
                             (pct(er["point"]) + " " + ci(er["ci95"])) if er.get("point") is not None else "-",
                             n_(v.get("step3_uses")), n_(v.get("step4_uses")), g(v.get("mean_cycles_engaged"), 4),
                             n_(v.get("stranded_flags_at_start")),
                             (pct(kept["point"]) + " " + ci(kept["ci95"])) if kept.get("point") is not None else "-",
                             (pct(keptp["point"]) + " " + ci(keptp["ci95"])) if keptp.get("point") is not None else "-",
                             pct(v.get("measured_confident_share_of_misreads")) if key.startswith("f") else "-"])
        T.append("E2 and F (cap 10, no cycle limit; `base` is plain Promatch):\n")
        T.append(table(["point", "variant", "errors", "MWPM errors", "excess", "95% interval", "excess removed (95%)",
                        "Step 3 uses", "Step 4 uses", "mean cycles", "stranded flags at start",
                        "share of oracle gain kept", "share of oracle-plus gain kept",
                        "measured share of misreads that look confident"], rows))
        T.append(f"E3: oracle cut by point {json.dumps(R['E3']['oracle_cut_by_point'])}; passes: {R['E3']['passes']}\n")
    with open(path.join(ART, "tables.md"), "w") as f:
        f.write("# Phase 10 tables (generated by promatch_study/tables.py from results.json)\n\n" + "\n".join(T))
    print("wrote tables.md")


if __name__ == "__main__":
    main()
