'''
Phase 11 summary. Reads artifacts/phase11/{gates,pilot,main,point,hw,groups}/ and partA_choice.json and
writes
  artifacts/phase11/results.json   every number used in PHASE11_BRIEF.md and in the RESULTS.md section
  artifacts/phase11/tables.md      the same numbers as tables

Conventions (phase 10): ratio = logical errors / MWPM's on the same blocks, stated only where MWPM has at
least 200 errors (otherwise "operational"); excess = errors minus MWPM's; intervals are 95%, paired bootstrap
over blocks. A block over time counts as a logical error at that clock.

  python promatch_combined/summarize.py
'''

import json
import math
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C, pc_stats as ST   # noqa: E402
from promatch_study import summarize as S10   # noqa: E402
from promatch_study import pm_pool as PP   # noqa: E402

POINTS = [(11, 1e-3, "main"), (9, 1e-3, "point"), (13, 1e-3, "point"), (11, 7e-4, "point"), (11, 5e-4, "point")]
SFQ = "SFQ 20 GHz"
LADDER = [("base", "baseline (full Promatch, cap 10, one copy, table)"), ("S_c10", "+ single pass"),
          ("S_c14", "+ cap 14"), ("S_c14_n8", "+ team of 8"), ("FULL", "+ formula (= full combination)")]
CONF = [("FULL_conf0", "full combination + confidence bit, 29% of wrong readouts look confident"),
        ("FULL_conf85", "full combination + confidence bit, 88.5% look confident")]
LOO = [("LOO_pass", "without single pass (full Promatch)"), ("LOO_cap", "without cap 14 (cap 10)"),
       ("LOO_team", "without the team (one copy)"), ("S_c14_n8", "without the formula (table)")]
ALONE = {"LOO_pass": "S_c10", "LOO_cap": "full_c14", "LOO_team": "full_c10_n8", "S_c14_n8": "full_c10_F"}
LEVER = {"LOO_pass": "single pass", "LOO_cap": "cap 14", "LOO_team": "team of 8", "S_c14_n8": "formula"}
GRID = {10: {1: "G_c10_n1", 4: "G_c10_n4", 8: "LOO_cap"}, 12: {1: "G_c12_n1", 4: "G_c12_n4", 8: "G_c12_n8"},
        14: {1: "LOO_team", 4: "G_c14_n4", 8: "FULL"}, 16: {1: "R_c16_n1", 8: "R_c16_n8"}}


def pkey(d, p):
    return f"d{d}_p{p:g}"


def n_blocks(r, name):
    return r["shots_soft"] if name in r.get("conf_names", []) else r["shots"]


def row(r, name, ref="base"):
    '''Everything the prompt asks for one design at one point.'''
    only = "soft" if name in r.get("conf_names", []) else None
    o = {"design": next((x for x in r["designs"] if x["name"] == name), None)}
    if o["design"] is None:
        return None
    for cond in C.CONDS:
        s = ST.design_stats(r, name, cond, base=ref, only=only)
        if s is None:
            return None
        o[cond] = s
    sm = ST.sums(r, name)
    n = n_blocks(r, name)
    o["blocks"] = n
    o["engaged_share"] = sm["engaged"] / n
    o["over_time_share"] = {c: sm["over_time/" + c] / n for c in C.CONDS[1:]}
    o["over_time_blocks"] = {c: sm["over_time/" + c] for c in C.CONDS[1:]}
    if o["design"]["conf"] is None and sm["engaged"]:
        o["weight_equals_mwpm_share_of_engaged"] = sm["weight_eq_mwpm"] / sm["engaged"]
        o["weight_above_mwpm_per_million_blocks"] = (sm["engaged"] - sm["weight_eq_mwpm"]) / n * 1e6
        o["weight_below_mwpm_blocks"] = sm["weight_below_mwpm"]
    o["winner_is_not_copy0_share_of_engaged"] = sm["winner_not_copy0"] / sm["engaged"] if sm["engaged"] else None
    o["mean_cycles_copy0_engaged"] = sm["cycles_copy0"] / sm["engaged"] if sm["engaged"] else None
    o["mean_flags_left_copy0_engaged"] = sm["flags_left_copy0"] / sm["engaged"] if sm["engaged"] else None
    o["blocks_left_above_cap_copy0"] = sm["left_above_cap_copy0"]
    o["step3_blocks_copy0"] = sm["step3_blocks_copy0"]
    return o


def brief(o, cond="none"):
    s = o[cond]
    return {k: s[k] for k in ("errors", "errors_mwpm", "errors_baseline", "compare_ok", "ratio_to_mwpm",
                               "ratio_to_mwpm_ci95", "excess", "excess_ci95", "ratio_to_baseline",
                               "ratio_to_baseline_ci95", "excess_removed_vs_baseline",
                               "excess_removed_vs_baseline_ci95")}


def point_summary(d, p, tag):
    r = ST.load(tag, d, p)
    if r is None:
        return None
    hard = r.get("names_hard") or r.get("names_soft")
    M = sum(PP.pattern_errors(r[k], 0) for k in ("pat/hard/none", "pat/soft/none") if k in r)
    out = {"d": d, "p": p, "blocks": r["shots"], "blocks_with_confidence_rungs": r["shots_soft"],
           "stopped_by": r["stopped_by"], "seconds": r["seconds"], "minutes_limit": r["minutes_limit"],
           "workers": r["workers"], "single_pass": r["single_pass"], "mwpm_errors": M, "mwpm_rate": M / r["shots"],
           "compare_ok": M >= ST.MIN_ERR, "operational": M < ST.MIN_ERR,
           "flags_per_block": PP.hist_stats(r["h/flags"]),
           "share_above_10_flags": PP.count_above(r["h/flags"], 10) / r["shots"],
           "share_above_14_flags": PP.count_above(r["h/flags"], 14) / r["shots"],
           "graph": r["graph"], "designs": {}}
    for x in r["designs"]:
        o = row(r, x["name"])
        if o is not None:
            out["designs"][x["name"]] = o
    # ladder: each rung against the one before
    lad = []
    prev = None
    for name, label in LADDER:
        o = out["designs"][name]
        e = {"name": name, "label": label, "none": brief(o), SFQ: brief(o, SFQ),
             "over_time_share": o["over_time_share"],
             "weight_equals_mwpm_share_of_engaged": o.get("weight_equals_mwpm_share_of_engaged"),
             "weight_above_mwpm_per_million_blocks": o.get("weight_above_mwpm_per_million_blocks")}
        for c in C.CONDS[1:]:
            e.setdefault("errors_by_clock", {})[c] = o[c]["errors"]
            e.setdefault("ratio_by_clock", {})[c] = o[c]["ratio_to_mwpm"]
        if prev:
            ps = ST.pair_stats(r, name, prev)
            e["step_vs_previous"] = {k: ps.get(k) for k in ("minus_ref", "minus_ref_ci95", "ratio_to_ref",
                                                            "ratio_to_ref_ci95", "excess_removed_vs_ref",
                                                            "excess_removed_vs_ref_ci95")}
        lad.append(e)
        prev = name
    out["ladder"] = lad
    out["confidence_rungs"] = []
    for name, label in CONF:
        if name not in out["designs"]:
            continue
        o = out["designs"][name]
        ps = ST.pair_stats(r, name, "FULL", only="soft")
        psq = ST.pair_stats(r, name, "FULL", cond=SFQ, only="soft")
        sm = ST.sums(r, name)
        fs = ST.design_stats(r, "FULL", only="soft")
        out["confidence_rungs"].append({
            "name": name, "label": label, "blocks": o["blocks"], "none": brief(o), SFQ: brief(o, SFQ),
            "over_time_share": o["over_time_share"],
            "FULL_on_the_same_blocks": {k: fs[k] for k in ("errors", "errors_mwpm", "ratio_to_mwpm", "ratio_to_mwpm_ci95")},
            "vs_FULL": {k: ps.get(k) for k in ("errors", "errors_ref", "errors_mwpm", "minus_ref", "minus_ref_ci95",
                                               "ratio_to_ref", "ratio_to_ref_ci95", "excess_removed_vs_ref",
                                               "excess_removed_vs_ref_ci95")},
            "vs_FULL_at_SFQ_20GHz": {k: psq.get(k) for k in ("errors", "errors_ref", "minus_ref", "minus_ref_ci95")},
            "share_of_wrong_readouts_that_look_confident": 1 - sm["conf_low_and_misread"] / sm["conf_misreads"],
            "share_of_readouts_flagged_low_confidence": sm["conf_low"] / sm["conf_readouts"],
            "honorary_or_reweighted_edges_per_engaged_block": sm["conf_extra_edges"] / sm["engaged"]})
    # leave one out
    loo = []
    full = out["designs"]["FULL"]
    for name, label in LOO:
        o = out["designs"][name]
        ps = ST.pair_stats(r, name, "FULL")           # the design without the lever, against FULL
        inv = ST.pair_stats(r, "FULL", name)          # what the lever removes inside the full design
        e = {"name": name, "label": label, "lever": LEVER[name], "none": brief(o), SFQ: brief(o, SFQ),
             "over_time_share": o["over_time_share"],
             "weight_equals_mwpm_share_of_engaged": o.get("weight_equals_mwpm_share_of_engaged"),
             "minus_FULL": ps["minus_ref"], "minus_FULL_ci95": ps["minus_ref_ci95"],
             "errors_over_FULL": ps["ratio_to_ref"], "errors_over_FULL_ci95": ps["ratio_to_ref_ci95"],
             "lever_removes_share_of_excess_inside_FULL": inv.get("excess_removed_vs_ref"),
             "lever_removes_share_of_excess_inside_FULL_ci95": inv.get("excess_removed_vs_ref_ci95")}
        loo.append(e)
    out["leave_one_out"] = {"FULL": dict(brief(full), **{"at_SFQ_20GHz": brief(full, SFQ)}), "rows": loo}
    # main point only: single levers, combine rule, grid, cap 16, other styles
    if "full_c10_n8" in hard:
        out["combine"] = combine(r)
        g = {}
        for cap, rowd in GRID.items():
            for N, name in rowd.items():
                o = out["designs"].get(name)
                if o:
                    g[f"cap{cap}_N{N}"] = {"name": name, "none": brief(o), SFQ: brief(o, SFQ),
                                           "over_time_share": o["over_time_share"],
                                           "weight_equals_mwpm_share_of_engaged": o.get("weight_equals_mwpm_share_of_engaged")}
        out["grid"] = g
        t = {}
        for cap in (10, 12, 14):
            a, b4, b8 = (out["designs"][GRID[cap][N]]["none"]["excess"] for N in (1, 4, 8))
            t[f"cap{cap}"] = (a - b4) / (a - b8) if a != b8 else None
        out["grid_share_of_N8_gain_reached_by_N4"] = t
    out["detail"] = {}
    for name in ("base", "FULL", "S_c14", "LOO_cap", "R_c16_n8", "R_c16_n1", "ss_c14", "nr_c14", "full_c14"):
        if f"h/{name}/flags_to_matcher_copy0" not in r:
            continue
        n = r["shots"]
        dd = {"flags_to_exact_matcher_copy0": PP.hist_stats(r[f"h/{name}/flags_to_matcher_copy0"]),
              "cycles_copy0_engaged": PP.hist_stats(r[f"h/{name}/cycles_copy0_engaged"]),
              "cycles_copy0_all_blocks": PP.hist_stats(r[f"h/{name}/cycles_copy0_engaged"], n),
              "steps_copy0": r.get(f"s/{name}/steps_copy0"),
              "mean_block_ns": {c: r[f"s/{name}/ns_sum/{c}"] / n for c in C.CONDS[1:]},
              "max_block_ns": {c: r[f"s/{name}/ns/{c}_max"] for c in C.CONDS[1:]}}
        if f"h/{name}/cycles_slowest_engaged" in r:
            dd["cycles_slowest_copy_engaged"] = PP.hist_stats(r[f"h/{name}/cycles_slowest_engaged"])
            dd["flags_to_exact_matcher_largest_copy"] = PP.hist_stats(r[f"h/{name}/flags_to_matcher_largest_copy"])
            dd["pairings_per_block_all_copies_mean"] = r[f"s/{name}/pairings_all_copies"] / n
        sm = ST.sums(r, name)
        if sm["engaged"]:
            dd["referee"] = {"engaged_blocks": sm["engaged"],
                             "lowest_weight_shared_by_two_or_more_copies_share": sm["lowest_shared"] / sm["engaged"],
                             "all_copies_share_the_lowest_weight_share": sm["lowest_shared_all"] / sm["engaged"],
                             "some_copy_has_another_weight_share": sm["some_copy_differs"] / sm["engaged"],
                             "winner_is_not_copy0_share": sm["winner_not_copy0"] / sm["engaged"],
                             "lowest_weight_shared_by_copies_with_different_answers_blocks": sm["lowest_shared_diff_answer"]}
        out["detail"][name] = dd
    return out


def combine(r):
    '''The rule fixed in predictions.json: g(X) = excess(X) / excess(baseline), no time limit;
    g(FULL) against the product of the four single-lever g's, all on the same blocks.'''
    names = ["mwpm", "base", "FULL", "S_c10", "full_c14", "full_c10_n8", "full_c10_F"]
    if r["single_pass"] != "nr" and False:
        pass
    J = ST.joint(r, names)
    pt, bs = ST.boot(J, len(names))

    def g(v):
        return ST.div((v[..., 2:] - v[..., :1]).astype(float), (v[..., 1:2] - v[..., :1]).astype(float))
    gp, gb = g(pt[None, :])[0], g(bs)
    prod_p, prod_b = gp[1:].prod(), gb[:, 1:].prod(axis=1)
    ratio = gp[0] / prod_p
    ci = ST.q95(gb[:, 0] / prod_b)
    # the same on total errors (ratio to MWPM), for reference
    tp = pt[2:] / pt[1]
    tb = ST.div(bs[:, 2:].astype(float), bs[:, 1:2].astype(float))
    ratio_t = tp[0] / tp[1:].prod()
    ci_t = ST.q95(tb[:, 0] / tb[:, 1:].prod(axis=1))
    if ci[0] > 1:
        word = "overlap"
    elif ci[1] < 1:
        word = "help each other"
    else:
        word = "add up"
    labels = ["FULL", "single pass alone", "cap 14 alone", "team of 8 alone", "formula alone"]
    out = {"rule": "g(X) = excess errors of X / excess errors of the baseline, no time limit, same blocks",
           "g": {lab: {"point": float(gp[i]), "ci95": ST.q95(gb[:, i])} for i, lab in enumerate(labels)},
           "errors": {n: int(x) for n, x in zip(names, pt)},
           "product_of_single_g": float(prod_p), "product_ci95": ST.q95(prod_b),
           "g_FULL_over_product": float(ratio), "g_FULL_over_product_ci95": ci,
           "same_on_total_errors": {"FULL_over_product": float(ratio_t), "ci95": ci_t},
           "statement": word,
           "ratio_to_mwpm_if_the_single_gains_multiplied": float(1 + prod_p * (pt[1] - pt[0]) / pt[0])}
    # each lever alone on the baseline against the same lever inside the full combination
    per = {}
    for loo, alone in ALONE.items():
        Ja = ST.joint(r, ["mwpm", "base", alone, loo, "FULL"])
        p_, b_ = ST.boot(Ja, 5)
        ga = (p_[2] - p_[0]) / (p_[1] - p_[0])
        gi = (p_[4] - p_[0]) / (p_[3] - p_[0])
        gab = ST.div((b_[:, 2] - b_[:, 0]).astype(float), (b_[:, 1] - b_[:, 0]).astype(float))
        gib = ST.div((b_[:, 4] - b_[:, 0]).astype(float), (b_[:, 3] - b_[:, 0]).astype(float))
        per[LEVER[loo]] = {"alone_on_baseline_excess_factor": float(ga), "alone_ci95": ST.q95(gab),
                           "inside_full_combination_excess_factor": float(gi), "inside_ci95": ST.q95(gib),
                           "inside_over_alone": float(gi / ga), "inside_over_alone_ci95": ST.q95(gib / gab)}
    out["per_lever"] = per
    return out


def verdict(points):
    '''Part C, rule fixed in advance. Best design = fewest errors at SFQ 20 GHz among designs without the
    confidence bit and with cap at most 14, at the main point.'''
    P = points[pkey(11, 1e-3)]
    cand = {k: v for k, v in P["designs"].items() if v["design"]["conf"] is None and v["design"]["cap"] <= 14}
    best = min(cand, key=lambda k: (cand[k][SFQ]["errors"], cand[k]["design"]["N"]))
    b = cand[best]
    out = {"best_design": best, "best_design_spec": b["design"],
           "fits": {c: b["over_time_share"][c] for c in C.CONDS[1:]},
           "candidates_errors_at_SFQ_20GHz": {k: v[SFQ]["errors"] for k, v in sorted(cand.items(), key=lambda kv: kv[1][SFQ]["errors"])}}

    def state(pt, name):
        o = pt["designs"].get(name)
        if o is None:
            return None
        s = o[SFQ]
        e = {"errors": s["errors"], "errors_mwpm": s["errors_mwpm"], "blocks": s["blocks"],
             "ratio": s["ratio_to_mwpm"], "ratio_ci95": s["ratio_to_mwpm_ci95"], "compare_ok": s["compare_ok"],
             "ratio_by_clock": {c: o[c]["ratio_to_mwpm"] for c in C.CONDS}, "errors_baseline": s["errors_baseline"],
             "ratio_to_baseline": s["ratio_to_baseline"], "ratio_to_baseline_ci95": s["ratio_to_baseline_ci95"],
             "excess": s["excess"], "excess_ci95": s["excess_ci95"]}
        if not s["compare_ok"]:
            e["statement"] = "operational (MWPM has fewer than 200 errors): no ratio, no verdict"
        elif s["ratio_to_mwpm"] <= 2.0 and s["ratio_to_mwpm_ci95"][1] < 3.0:
            e["statement"] = "Design is viable"
        elif s["ratio_to_mwpm"] >= 4.0:
            e["statement"] = "Design is not viable"
        else:
            e["statement"] = "marginal"
        return e
    out["d11_p1e-3"] = state(P, best)
    out["d11_p1e-3_FULL"] = state(P, "FULL")
    for d, p in ((11, 7e-4), (13, 1e-3), (9, 1e-3), (11, 5e-4)):
        Q = points.get(pkey(d, p))
        if Q:
            nm = best if best in Q["designs"] else "FULL"
            out[pkey(d, p)] = dict(state(Q, nm), design=nm)
            out[pkey(d, p) + "_baseline"] = state(Q, "base")
    # d = 11 -> d = 13 at p = 1e-3
    a, b13 = out["d11_p1e-3"], out.get(pkey(13, 1e-3))
    if b13:
        tr = {"ratio_d11": a["ratio"], "ratio_d13": b13["ratio"], "d13_compare_ok": b13["compare_ok"]}
        if b13["compare_ok"]:
            # independent runs: combine the two intervals on the log scale
            la, lb = math.log(a["ratio"]), math.log(b13["ratio"])
            sa = (math.log(a["ratio_ci95"][1]) - math.log(a["ratio_ci95"][0])) / 3.92
            sb = (math.log(b13["ratio_ci95"][1]) - math.log(b13["ratio_ci95"][0])) / 3.92
            s = math.hypot(sa, sb)
            tr["ratio_d13_over_d11"] = math.exp(lb - la)
            tr["ratio_d13_over_d11_ci95"] = [math.exp(lb - la - 1.96 * s), math.exp(lb - la + 1.96 * s)]
            lo, hi = tr["ratio_d13_over_d11_ci95"]
            tr["statement"] = "still growing" if lo > 1 else ("shrinking" if hi < 1 else "level")
        else:
            tr["statement"] = "d = 13 is operational: no ratio"
        out["d11_to_d13"] = tr
    return out


def hardware(points):
    P = points[pkey(11, 1e-3)]
    out = {}
    # D1: state, phase 10 layout (promatch_study.summarize.state_bits), sized for the 99.99th percentile
    st = {}
    for d in (9, 11, 13):
        Q = points.get(pkey(d, 1e-3))
        if not Q:
            continue
        g = Q["graph"]
        F = Q["flags_per_block"]["p9999"]
        b = S10.state_bits(g["N"], g["n_edges"], g["n_boundary_edges"], g["max_degree"], F)
        work = b["vertex_array"] + b["neighbour_array"] + b["degree_array"] + b["dependents_array"]
        e = {"sized_for_flags": F, "per_copy": b, "working_arrays_per_copy": work,
             "edge_table": b["edge_table"], "path_table": b["path_table"]}
        for N in (1, 4, 8):
            e[f"N{N}"] = {"formula_all_per_copy": N * b["total_without_path_table"],
                          "formula_shared_edge_table": N * work + b["edge_table"],
                          "table_all_per_copy": N * b["total_with_path_table"],
                          "table_shared_tables": N * work + b["edge_table"] + b["path_table"]}
            e[f"N{N}"]["area_mm2"] = {k: {kk: vv * a * 1e-6 for kk, vv in e[f"N{N}"].items() if isinstance(vv, (int, float))}
                                      for k, a in S10.AREA.items()}
        st[f"d{d}"] = e
    out["D1_state_bits"] = st
    out["D1_cell_area_um2_per_bit"] = S10.AREA
    # D2: exact-matcher work
    dt = P["detail"].get("FULL", {})
    model = {}
    for k in (10, 12, 14, 16):
        model[f"{k}_flags"] = {"pairings": int(C.PAIR[k]), "additions_per_pairing": k // 2 - 1,
                               "comparisons_per_pairing": 1,
                               "matcher_ns": {c: float(C.matcher_ns(np.array(k), f)) for c, f in C.CLOCKS}}
    out["D2_exact_matcher"] = {"measured_FULL": dt, "model_by_flags": model,
                               "window_ns": C.WINDOW_NS,
                               "note": "flags left, cycles and pairings per block are measured; additions and "
                                       "comparisons per pairing and all times come from the phase 10 timing model"}
    # D3 / D4
    fn = path.join(C.ART, "hw", pkey(11, 1e-3) + ".json")
    if path.exists(fn):
        h = json.load(open(fn))
        names = h["names"]
        pat = h["patterns"]
        v, c = np.asarray(pat["v"], dtype=np.int64), np.asarray(pat["c"], dtype=np.int64)

        def pair(a, ref):
            code = ((v >> names.index("mwpm")) & 1) | (((v >> names.index(ref)) & 1) << 1) | (((v >> names.index(a)) & 1) << 2)
            u, inv = np.unique(code, return_inverse=True)
            cc = np.bincount(inv, weights=c, minlength=len(u)).astype(np.int64)
            keep = u != 0
            pt, bs = ST.boot((u[keep], cc[keep], h["shots"]), 3)
            return {"errors": int(pt[2]), "errors_ref": int(pt[1]), "errors_mwpm": int(pt[0]),
                    "change": float(pt[2] / pt[1] - 1), "change_ci95": [x - 1 for x in ST.q95(ST.div(bs[:, 2].astype(float), bs[:, 1].astype(float)))],
                    "minus_ref": int(pt[2] - pt[1]), "minus_ref_ci95": ST.q95(bs[:, 2] - bs[:, 1]),
                    "ratio_to_mwpm": float(pt[2] / pt[0]) if pt[0] else None}
        eng = h["engaged"]
        d3 = {"blocks": h["shots"], "mwpm_errors": h["errors"]["mwpm"], "errors": h["errors"],
              "largest_edge_weight": h["largest_edge_weight"], "smallest_edge_weight": h["smallest_edge_weight"],
              "quant": h["quant"], "team_of_8": {}, "one_copy": {}}
        for b in (3, 4, 6, 8):
            d3["team_of_8"][f"{b}_bits"] = dict(pair(f"q{b}", "FULL"),
                                                lowest_shared_by_copies_with_different_answers=h[f"q{b}/lowest_shared_diff_answer"],
                                                lowest_shared_share=h[f"q{b}/lowest_shared"] / eng,
                                                answer_differs_from_unquantized_blocks=h[f"q{b}/answer_differs_from_FULL"],
                                                largest_total_weight=h[f"q{b}/total_weight_max"],
                                                bits_for_total_weight=int(math.ceil(math.log2(h[f"q{b}/total_weight_max"] + 1))))
            d3["one_copy"][f"{b}_bits"] = pair(f"q{b}_n1", "FULL_n1")
        d3["referee_without_true_step3_weight"] = dict(pair("FULL_refest", "FULL"),
                                                       blocks_with_step3_in_some_copy=h["refest/blocks_with_step3_in_some_copy"],
                                                       answer_differs_blocks=h["refest/answer_differs_from_FULL"])
        d3["check_pre_weight_reconstruction_max_abs_diff"] = h["check/pre_weight_reconstruction_max_abs_diff_max"]
        out["D3_weight_precision"] = d3
        out["D4_referee_hw_pass"] = {"engaged_blocks": eng,
                                     "lowest_shared_share": h["float/lowest_shared"] / eng,
                                     "all_copies_share_lowest_share": h["float/lowest_shared_all"] / eng,
                                     "lowest_shared_by_copies_with_different_answers": h["float/lowest_shared_diff_answer"],
                                     "winner_not_copy0_share": h["float/winner_not_copy0"] / eng}
    rf = dt.get("referee")
    out["D4_referee"] = {"weights_compared_per_block": 8, "comparisons_per_block": 7, "measured_main_pass": rf}
    return out


def groups_summary():
    fn = path.join(C.ART, "groups", pkey(11, 1e-3) + ".json")
    if not path.exists(fn):
        return None
    h = json.load(open(fn))
    names = h["names"]
    pat = h["patterns"]
    v, c = np.asarray(pat["v"], dtype=np.int64), np.asarray(pat["c"], dtype=np.int64)

    def trio(a, ref):
        code = ((v >> 0) & 1) | (((v >> names.index(ref)) & 1) << 1) | (((v >> names.index(a)) & 1) << 2)
        u, inv = np.unique(code, return_inverse=True)
        cc = np.bincount(inv, weights=c, minlength=len(u)).astype(np.int64)
        keep = u != 0
        pt, bs = ST.boot((u[keep], cc[keep], h["shots"]), 3)
        M = int(pt[0])
        return {"errors": int(pt[2]), "errors_ref": int(pt[1]), "errors_mwpm": M,
                "ratio_to_mwpm": float(pt[2] / M) if M else None,
                "ratio_to_mwpm_ci95": ST.q95(ST.div(bs[:, 2].astype(float), bs[:, 0].astype(float))) if M else None,
                "errors_over_ref": float(pt[2] / pt[1]) if pt[1] else None,
                "errors_over_ref_ci95": ST.q95(ST.div(bs[:, 2].astype(float), bs[:, 1].astype(float))),
                "minus_ref": int(pt[2] - pt[1]), "minus_ref_ci95": ST.q95(bs[:, 2] - bs[:, 1])}
    eng = h["engaged"]
    out = {"exploratory": True, "blocks": h["shots"], "mwpm_errors": h["errors"]["mwpm"],
           "compare_ok": h["errors"]["mwpm"] >= ST.MIN_ERR, "errors": h["errors"],
           "budget_pairings": h["budget_pairings"], "typical_edge_weight": h["typical_edge_weight"],
           "engaged_blocks_above_14_flags": eng, "single_pass": h["single_pass"],
           "FULL": trio("FULL", "FULL"), "FULL_n1": trio("FULL_n1", "FULL"), "T": {}}
    for i, tm in enumerate(h["T_in_typical_edge_weights"]):
        t = f"T{i}/"
        la = h[t + "left_above_14"]
        e = {"T_in_typical_edge_weights": tm, "T_weight": tm * h["typical_edge_weight"],
             "handed_over_untouched_share_of_engaged": h[t + "handed_over_untouched"] / eng,
             "blocks_matched_by_groups": la,
             "grouped_weight_equals_onepiece_share": h[t + "grouped_weight_eq_onepiece_among_left_above_14"] / la if la else None,
             "grouped_answer_equals_onepiece_share": h[t + "grouped_answer_eq_onepiece_among_left_above_14"] / la if la else None,
             "grouped_weight_equals_mwpm_share_of_engaged_copy0": h[t + "grouped_weight_eq_mwpm"] / eng,
             "onepiece_weight_equals_mwpm_share_of_engaged_copy0": h[t + "onepiece_weight_eq_mwpm"] / eng,
             "team_weight_equals_mwpm_share_of_engaged": h[t + "team_weight_eq_mwpm"] / eng,
             "flags_left": PP.hist_stats(h[t + "h_flags_left"]), "groups": PP.hist_stats(h[t + "h_groups"]),
             "largest_group": PP.hist_stats(h[t + "h_largest_group"]), "cycles": PP.hist_stats(h[t + "h_cycles"]),
             "mean_pairings_copy0": h[t + "cost_sum"] / eng, "max_pairings_copy0": h[t + "cost_max"],
             "over_time_blocks_team": {c_: h[t + "over_time_team/" + c_] for c_ in C.CONDS[1:]},
             "team_of_8": trio(f"G{i}", "FULL"), "one_copy": trio(f"G{i}_n1", "FULL_n1"),
             "team_of_8_onepiece_reference": trio(f"X{i}", "FULL"), "one_copy_onepiece_reference": trio(f"X{i}_n1", "FULL_n1")}
        out["T"][f"{tm:g}"] = e
    return out


def main():
    R = {"conventions": {"ratio": "logical errors / MWPM's on the same blocks, only where MWPM has at least 200",
                         "intervals": "95%, paired bootstrap over blocks (Poisson resampling of joint pattern counts)",
                         "timing": "phase 10 model per block; over time = logical error; SFQ column = 20 GHz",
                         "tolerance": C.TOL, "perturbation": C.JITTER}}
    for k in ("g1_gate", "g1_main", "g2"):
        fn = path.join(C.ART, "gates", k + ".json")
        if path.exists(fn):
            R.setdefault("gates", {})[k] = json.load(open(fn))
    fn = path.join(C.ART, "partA_choice.json")
    if path.exists(fn):
        R["partA"] = json.load(open(fn))
    R["points"] = {}
    for d, p, tag in POINTS:
        s = point_summary(d, p, tag)
        if s:
            R["points"][pkey(d, p)] = s
    if pkey(11, 1e-3) in R["points"]:
        R["C_verdict"] = verdict(R["points"])
        R["D_hardware"] = hardware(R["points"])
    g = groups_summary()
    if g:
        R["E_groups"] = g
    secs = {}
    for tag in ("gate", "pilot", "main", "point", "hw", "groups"):
        import glob
        for fn in glob.glob(path.join(C.ART, tag, "*.json")):
            j = json.load(open(fn))
            secs[f"{tag}/{path.basename(fn)[:-5]}"] = {"seconds": j["seconds"], "workers": j.get("workers", 46),
                                                         "blocks": j["shots"]}
    R["compute"] = {"runs": secs, "core_hours": sum(v["seconds"] * v["workers"] for v in secs.values()) / 3600}
    with open(path.join(C.ART, "results.json"), "w") as f:
        json.dump(R, f, indent=1)
    print("wrote results.json;", ", ".join(R["points"].keys()))
    from promatch_combined import tables
    tables.write(R)


if __name__ == "__main__":
    main()
