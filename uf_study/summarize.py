'''
Phase 12 summary: artifacts/phase12/results.json and tables.md from the stored run files.

Statistics are those of phase 11 (promatch_combined.pc_stats: joint error patterns, 95% paired bootstrap over
blocks by Poisson resampling of the pattern counts, ratios only where MWPM has at least 200 errors).
The Promatch numbers are quoted from PHASE11_BRIEF.md; they were measured on different blocks.
'''

import json
import math
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_stats as PS   # noqa: E402
from promatch_combined.pc_common import PAIR   # noqa: E402  pairings(k), phase 10/11
from promatch_study import pm_pool as PP   # noqa: E402

from uf_study.uf_core import ART   # noqa: E402
MIN_ERR = PS.MIN_ERR
ORDERS = ("a", "b", "c")
LENGTHS = ("eq", "q2", "q3", "q4", "full")
CORR = ("peel", "match")
LNAME = {"eq": "equal lengths", "q2": "2-bit weights", "q3": "3-bit weights", "q4": "4-bit weights",
         "full": "full precision (16 bits)"}
ONAME = {"a": "all at once", "b": "smallest first, one at a time", "c": "smallest first, ties together"}
CNAME = {"peel": "peeling", "match": "exact matching inside clusters"}
POINTS = [("main", 11, 0.001), ("point", 9, 0.001), ("point", 13, 0.001), ("point", 11, 0.0007),
          ("point", 15, 0.001), ("point", 7, 0.001)]
# PHASE11_BRIEF.md (different blocks): ratio to MWPM [95% interval], errors, MWPM errors, blocks
PHASE11 = {
    "d9_p0.001": {"baseline": [3.62, 3.43, 3.82], "full_combination": [1.49, 1.43, 1.54], "mwpm_errors": 1082,
                  "blocks": 58_950_000},
    "d11_p0.001": {"baseline": [13.06, 12.29, 13.91], "full_combination": [4.54, 4.29, 4.80],
                   "best_design_that_fits": [4.53, 4.29, 4.80], "mwpm_errors": 1017, "blocks": 329_300_000,
                   "baseline_errors": 13281, "full_combination_errors": 4616},
    "d13_p0.001": {"baseline": [49.0, 45.0, 54.0], "full_combination": [12.7, 11.7, 13.9], "mwpm_errors": 469,
                   "blocks": 1_012_850_000},
    "d11_p0.0007": {"baseline": [11.3, 10.4, 12.4], "full_combination": [3.01, 2.80, 3.24], "mwpm_errors": 514,
                    "blocks": 1_465_050_000},
}
PHASE11_PAIRINGS = 135135


def key(d, p):
    return f"d{d}_p{p:g}"


def load(tag, d, p):
    fn = path.join(ART, tag, key(d, p) + ".json")
    return json.load(open(fn)) if path.exists(fn) else None


def vstats(r, name, seed=1):
    '''One decoder against MWPM on the same blocks -> (dict, bootstrap samples of (mwpm, decoder) errors).'''
    J = PS.joint(r, ["mwpm", name])
    pt, bs = PS.boot(J, 2, seed=seed)
    code, cnt, n = J
    M, X = int(pt[0]), int(pt[1])
    ok = M >= MIN_ERR
    o = {"errors": X, "errors_mwpm": M, "blocks": int(n), "rate": X / n, "compare_ok": ok,
         "wrong_where_mwpm_right": int(cnt[code == 2].sum()), "right_where_mwpm_wrong": int(cnt[code == 1].sum()),
         "both_wrong": int(cnt[code == 3].sum()),
         "excess": X - M, "excess_ci95": PS.q95(bs[:, 1] - bs[:, 0]),
         "ratio_to_mwpm": X / M if ok else None,
         "ratio_to_mwpm_ci95": PS.q95(PS.div(bs[:, 1], bs[:, 0])) if ok else None}
    return o, bs


def pstats(r, a, b, seed=1):
    '''Decoder a against decoder b on the same blocks.'''
    J = PS.joint(r, [b, a])
    pt, bs = PS.boot(J, 2, seed=seed)
    code, cnt, n = J
    B, A = int(pt[0]), int(pt[1])
    n10, n01 = int(cnt[code == 2].sum()), int(cnt[code == 1].sum())
    return {"a": a, "b": b, "errors_a": A, "errors_b": B, "blocks": int(n),
            "a_wrong_b_right": n10, "a_right_b_wrong": n01,
            "outcomes_agree_share": 1 - (n10 + n01) / n,
            "a_minus_b": A - B, "a_minus_b_ci95": PS.q95(bs[:, 1] - bs[:, 0]),
            "a_over_b": A / B if B else None, "a_over_b_ci95": PS.q95(PS.div(bs[:, 1], bs[:, 0])) if B else None,
            "difference_in_standard_errors": (n10 - n01) / math.sqrt(n10 + n01) if n10 + n01 else 0.0}


def dense_stats(h):
    h = np.asarray(h, dtype=np.int64)
    n = int(h.sum())
    if n == 0:
        return {"n": 0}
    v = np.arange(len(h))
    cum = np.cumsum(h)
    nz = np.flatnonzero(h)

    def pct(q):
        return int(np.searchsorted(cum, q * n, side="left"))
    return {"n": n, "mean": float((v * h).sum() / n), "p50": pct(0.5), "p99": pct(0.99), "p9999": pct(0.9999),
            "max": int(nz[-1]), "clipped_at": len(h) - 1 if nz[-1] == len(h) - 1 else None}


def state_bits(g, lk):
    '''State of the decoder model, counted from uf_study/core/uf_core.cpp (not from a circuit).'''
    N, E = g["N"], g["interior_edges"] + g["boundary_edges"]
    qmax = 1 if lk == "eq" else max(int(x) for x in g["levels"][lk])
    lmax = 2 * qmax
    counter = math.ceil(math.log2(lmax + 1))             # growth counter 0 .. length
    wbits = 0 if lk == "eq" else int(lk[1:])             # stored length, if it is not hard-wired
    ptr = math.ceil(math.log2(g["max_degree"] + 1))      # which link leads to the tree parent (or none)
    v_grow, e_grow = 3, counter                          # flag, occupied, "my cluster is growing"
    v_peel, e_peel = 1 + ptr, 1                          # leftover parity + parent link; "in the correction"
    return {"vertices": N, "edges": E, "max_degree": g["max_degree"], "longest_edge_units": lmax,
            "per_vertex_growth": v_grow, "per_edge_growth": e_grow,
            "per_vertex_peeling_extra": v_peel, "per_edge_peeling_extra": e_peel,
            "per_edge_stored_length": wbits,
            "total_growth": N * v_grow + E * e_grow,
            "total_growth_and_peeling": N * (v_grow + v_peel) + E * (e_grow + e_peel),
            "total_growth_and_peeling_with_stored_lengths": N * (v_grow + v_peel) + E * (e_grow + e_peel + wbits),
            "software_model_extra_per_vertex_root_pointer": math.ceil(math.log2(N))}


def part_b(r, lk):
    k = f"a_{lk}"
    n = r["shots"]
    c = r[f"c/{k}"]
    from uf_study.uf_core import CNT_NAMES
    cn = {v: int(c[i]) for i, v in CNT_NAMES.items() if i != 15}
    steps = dense_stats(r[f"hd/{k}/steps"])
    steps["max"] = int(r[f"c/{k}/steps_max"])
    steps["mean"] = cn["steps_sum"] / n
    fpc = dense_stats(r[f"hd/{k}/flags_per_cluster"])
    pb = PP.hist_stats(r[f"h/{k}/pairings_per_block"])
    ncl = fpc["n"]
    hf = np.asarray(r[f"hd/{k}/flags_per_cluster"], dtype=np.int64)
    kk = np.arange(len(hf))
    pair_k = PAIR[np.minimum(kk, len(PAIR) - 1)]
    out = {"lengths": lk, "blocks": n,
           "B1_growth_steps": steps,
           "B1_note": "unit steps; an edge of rounded weight q is 2 q units long (equal lengths: 2 units, so a "
                      "step is half an edge)",
           "B2_clusters_per_block": dense_stats(r[f"hd/{k}/clusters"]),
           "B2_flags_per_cluster": fpc,
           "B2_vertices_per_cluster": dense_stats(r[f"hd/{k}/vertices"]),
           "B2_diameter_links": dense_stats(r[f"hd/{k}/diameter"]),
           "B2_largest_cluster_of_block_flags": PP.hist_stats(r[f"h/{k}/largest_cluster"]),
           "B3_pairings_per_cluster": {"mean": float((hf[hf > 0] * pair_k[hf > 0]).sum() / ncl), "p9999": float(PAIR[fpc["p9999"]]),
                                       "max": float(PAIR[min(fpc["max"], len(PAIR) - 1)])},
           "B3_pairings_per_block": {"mean": r[f"s/{k}/pairings_sum"] / n, "p50": pb["p50"], "p99": pb["p99"],
                                     "p9999": pb["p9999"], "max": float(pb["max"]),
                                     "share_of_blocks_above_135135": r[f"s/{k}/blocks_above_135135_pairings"] / n,
                                     "blocks_above_135135": r[f"s/{k}/blocks_above_135135_pairings"],
                                     "share_of_blocks_above_945": r[f"s/{k}/blocks_above_945_pairings"] / n,
                                     "share_of_blocks_above_10395": r[f"s/{k}/blocks_above_10395_pairings"] / n,
                                     "share_of_blocks_above_2027025": r[f"s/{k}/blocks_above_2027025_pairings"] / n,
                                     "phase11_design_per_block": PHASE11_PAIRINGS},
           "B4_state_bits": state_bits(r["graph"], lk),
           "B5_same_step_same_place": {
               "clusters_joined_per_block": cn["clusters_joined"] / n,
               "meetings_inside_a_link_per_block": cn["meetings_inside_a_link"] / n,
               "vertex_races_per_block": cn["vertex_races"] / n,
               "share_of_blocks_with_a_vertex_race": cn["blocks_with_vertex_race"] / n,
               "three_at_one_vertex_per_block": cn["three_at_one_vertex"] / n,
               "share_of_blocks_with_three_at_one_vertex": cn["blocks_with_three_at_one_vertex"] / n,
               "three_or_more_clusters_into_one_per_block": cn["three_or_more_clusters_into_one"] / n,
               "share_of_blocks_with_three_or_more_into_one": cn["blocks_with_three_or_more_into_one"] / n,
               "share_of_joins_that_are_same_step_same_vertex":
                   (cn["three_at_one_vertex"] + cn["vertex_races"]) / max(cn["clusters_joined"], 1)},
           "clusters_at_boundary_share": cn["clusters_at_boundary"] / max(cn["clusters"], 1),
           "clusters_with_two_or_more_boundary_links_share":
               cn["clusters_with_two_or_more_boundary_links"] / max(cn["clusters"], 1),
           "steps_with_a_completion_per_block": cn["steps_with_a_completion"] / n,
           "counters": cn}
    return out


def verdict(ratio, ci):
    if ratio is None:
        return "operational (MWPM has fewer than 200 errors): no ratio, no verdict"
    if ratio <= 2.0 and ci[1] < 3.0:
        return "clears the bar"
    if ratio >= 4.0:
        return "does not clear the bar"
    return "marginal"


def main():
    res = {"conventions": {
        "blocks": "phase 10/11 definitions: SI1000 memory-X of d rounds, X-check detectors, sampled from the error model",
        "ratio": "logical errors / MWPM's on the same blocks, only where MWPM has at least 200 errors",
        "intervals": "95%, paired bootstrap over blocks (Poisson resampling of joint pattern counts, phase 11 code)",
        "variant_name": "order_lengths_correction: order a = all growing clusters at once, b = smallest first one "
                        "at a time (ties: lowest vertex number), c = smallest first with ties together; lengths eq / "
                        "q2 / q3 / q4 / full; correction peel / match",
        "promatch": "quoted from PHASE11_BRIEF.md, measured on different blocks",
        "reference_implementation": "fusion-blossom 0.2.13, SolverSerial(initializer, max_tree_size=0) (its "
                                    "union-find mode); ldpc 2.4.1 UnionFindDecoder(uf_method='inversion') as a second, "
                                    "non-equivalent reference (its peeling mode does not return on some blocks)"}}
    runs = {}
    for tag, d, p in POINTS:
        r = load(tag, d, p)
        if r is not None:
            runs[key(d, p)] = r
    main_r = runs.get("d11_p0.001")
    names = [n for n in main_r.get("names_run", main_r["names_hard"]) if n != "mwpm"] if main_r else []

    # -- Part A --------------------------------------------------------------------------------------------
    A, boots = {}, {}
    for i, (k, r) in enumerate(runs.items()):
        pt = {"d": r["d"], "p": r["p"], "blocks": r["shots"], "seconds": r["seconds"], "workers": r["workers"],
              "stopped_by": r["stopped_by"], "invalid_corrections": r["invalid"],
              "flags_per_block": PP.hist_stats(r["h/flags"]), "variants": {}}
        for n in [x for x in r.get("names_run", r["names_hard"]) if x != "mwpm"]:
            o, bs = vstats(r, n, seed=100 + i)
            o["differs_from_mwpm_outcome"] = r.get(f"s/{n}/differs_from_mwpm")
            pt["variants"][n] = o
            boots[(k, n)] = bs
        any_v = next(iter(pt["variants"].values()))
        pt["mwpm_errors"] = any_v["errors_mwpm"]
        pt["mwpm_rate"] = any_v["errors_mwpm"] / r["shots"]
        pt["compare_ok"] = any_v["compare_ok"]
        pt["operational"] = not any_v["compare_ok"]
        pt["phase11_promatch_different_blocks"] = PHASE11.get(k)
        A[k] = pt
    res["A_accuracy"] = A

    # -- the pulse-friendly decoder (rule written in predictions.json) ---------------------------------------
    if main_r:
        cand = [f"a_{l}_{c}" for l in ("eq", "q2", "q3", "q4") for c in CORR]
        order = sorted(cand, key=lambda n: (A["d11_p0.001"]["variants"][n]["errors"], cand.index(n)))
        pf = order[0]
        pf_peel = sorted([c for c in cand if c.endswith("peel")],
                         key=lambda n: A["d11_p0.001"]["variants"][n]["errors"])[0]
        res["pulse_friendly"] = {
            "rule": "order a; fewest logical errors at d = 11, p = 1e-3 among equal lengths and 2, 3, 4-bit "
                    "weights, peeling or exact matching inside clusters; the same variant at every point",
            "chosen": pf, "runner_up": order[1], "best_with_peeling": pf_peel,
            "candidates_errors_at_main_point": {n: A["d11_p0.001"]["variants"][n]["errors"] for n in order},
            "chosen_vs_runner_up": pstats(main_r, pf, order[1]),
            "chosen_vs_best_with_peeling": pstats(main_r, pf, pf_peel)}
        # trend over distance and the verdict
        C = {"decoder": pf, "rule": "clears the bar: ratio <= 2.0 and upper end of the interval < 3.0; does not "
                                    "clear the bar: ratio >= 4.0; otherwise marginal"}
        for label, k in (("p1e-3", "d11_p0.001"), ("p7e-4", "d11_p0.0007")):
            if k in A:
                for nm, tagv in ((pf, ""), (pf_peel, "_best_with_peeling")):
                    v = A[k]["variants"][nm]
                    C[f"d11_{label}{tagv}"] = {"decoder": nm, "errors": v["errors"], "errors_mwpm": v["errors_mwpm"],
                                               "blocks": v["blocks"], "ratio": v["ratio_to_mwpm"],
                                               "ratio_ci95": v["ratio_to_mwpm_ci95"],
                                               "wrong_where_mwpm_right": v["wrong_where_mwpm_right"],
                                               "right_where_mwpm_wrong": v["right_where_mwpm_wrong"],
                                               "statement": verdict(v["ratio_to_mwpm"], v["ratio_to_mwpm_ci95"])}
        trend = {}
        for n in names:
            t = {}
            for k in ("d9_p0.001", "d11_p0.001", "d13_p0.001"):
                if k in A and A[k]["variants"][n]["compare_ok"]:
                    t[k] = A[k]["variants"][n]["ratio_to_mwpm"]
            for ka, kb, lab in (("d9_p0.001", "d11_p0.001", "ratio11_over_ratio9"),
                                ("d11_p0.001", "d13_p0.001", "ratio13_over_ratio11")):
                if ka in t and kb in t:
                    ba, bb = boots[(ka, n)], boots[(kb, n)]
                    s = PS.div(bb[:, 1], bb[:, 0]) / PS.div(ba[:, 1], ba[:, 0])
                    t[lab] = t[kb] / t[ka]
                    t[lab + "_ci95"] = PS.q95(s)
            trend[n] = t
        res["A_trend_over_distance"] = trend
        tp = trend.get(pf, {})
        if "ratio13_over_ratio11" in tp:
            lo, hi = tp["ratio13_over_ratio11_ci95"]
            C["trend_d11_to_d13"] = {"ratio_d11": tp["d11_p0.001"], "ratio_d13": tp["d13_p0.001"],
                                     "factor": tp["ratio13_over_ratio11"], "factor_ci95": [lo, hi],
                                     "statement": "still growing" if lo > 1 else "shrinking" if hi < 1 else "level",
                                     "promatch_full_combination_factor_different_blocks": 12.7 / 4.54,
                                     "promatch_baseline_factor_different_blocks": 49.0 / 13.06}
        res["C_verdict"] = C

    # -- gates ---------------------------------------------------------------------------------------------
    G = {}
    if main_r:
        M, n = A["d11_p0.001"]["mwpm_errors"], main_r["shots"]
        M0, n0 = PHASE11["d11_p0.001"]["mwpm_errors"], PHASE11["d11_p0.001"]["blocks"]
        z = (M / n - M0 / n0) / math.sqrt(M / n ** 2 + M0 / n0 ** 2)
        G["G1"] = {"mwpm_errors": M, "blocks": n, "rate": M / n, "phase11_errors": M0, "phase11_blocks": n0,
                   "phase11_rate": M0 / n0, "difference_in_standard_errors": z, "pass": abs(z) <= 2}
    g2 = {}
    for k, r in runs.items():
        g2[k] = {"blocks": r["shots"], "configurations_checked_per_block": 5 * len(r["orders"]),
                 "invalid_corrections": r["invalid"]}
    G["G2"] = {"runs": g2, "pass": bool(g2) and all(v["invalid_corrections"] == 0 and v["blocks"] >= 1_000_000
                                                    for v in g2.values()),
               "note": "every peeling correction of every growth configuration is replayed and compared with the "
                       "block's flags inside the compiled decoder"}
    g3 = {}
    for refs in ("fb", "ldpc"):
        for d in (7, 9, 11):
            r = load("g3_" + refs, d, 0.001)
            if r is None:
                continue
            e = {"blocks": r["shots"], "errors": {n: PP.pattern_errors(r["pat/hard/none"], i)
                                                   for i, n in enumerate(r["names_hard"])},
                 "invalid_corrections_mine": r["invalid"], "pairs": {}}
            if refs == "fb":
                e["fb_union_find_weight_above_exact"] = r["fb_uf_weight_above_fb_mwpm"]
                e["fb_union_find_weight_below_exact"] = r["fb_uf_weight_below_fb_mwpm"]
                pairs = [("b_full_peel", "fb_full"), ("a_full_peel", "fb_full"), ("c_full_peel", "fb_full"),
                         ("a_full_match", "fb_full"), ("a_eq_peel", "fb_eq"), ("a_eq_match", "fb_eq"),
                         ("b_eq_peel", "fb_eq"), ("fb_mwpm", "mwpm"), ("b_full_peel", "a_full_peel"),
                         ("c_full_peel", "a_full_peel")]
            else:
                e["ldpc_invalid_corrections"] = r["ldpc_invalid"]
                pairs = [("b_full_peel", "ldpc_inv"), ("a_eq_peel", "ldpc_inv"), ("b_eq_peel", "ldpc_inv"),
                         ("c_eq_peel", "ldpc_inv"), ("b_full_peel", "ldpc_inv_llr1"), ("ldpc_inv", "mwpm")]
            for a, b in pairs:
                e["pairs"][f"{a} vs {b}"] = pstats(r, a, b)
            g3[f"{refs}_d{d}"] = e
    if g3:
        lit = {k: v["pairs"]["b_full_peel vs fb_full"] for k, v in g3.items() if k.startswith("fb")}
        clo = {k: v["pairs"]["a_full_peel vs fb_full"] for k, v in g3.items() if k.startswith("fb")}
        G["G3"] = {"runs": g3,
                   "literal_b_full_peel_vs_fusion_blossom_agreement": {k: v["outcomes_agree_share"] for k, v in lit.items()},
                   "literal_b_full_peel_vs_fusion_blossom_se": {k: v["difference_in_standard_errors"] for k, v in lit.items()},
                   "a_full_peel_vs_fusion_blossom_agreement": {k: v["outcomes_agree_share"] for k, v in clo.items()},
                   "a_full_peel_vs_fusion_blossom_se": {k: v["difference_in_standard_errors"] for k, v in clo.items()},
                   "pass_agreement_99.5": all(v["outcomes_agree_share"] >= 0.995 for v in lit.values()),
                   "same_order_error_rates_within_2se": all(abs(v["difference_in_standard_errors"]) <= 2
                                                            for v in clo.values())}
    if all(k in A for k in ("d7_p0.001", "d9_p0.001", "d11_p0.001")):
        g4 = {}
        for n in names:
            rates = [A[k]["variants"][n]["rate"] for k in ("d7_p0.001", "d9_p0.001", "d11_p0.001")]
            g4[n] = {"rates_d7_d9_d11": rates, "falls": rates[0] > rates[1] > rates[2]}
        if "d13_p0.001" in A:
            for n in names:
                g4[n]["rate_d13"] = A["d13_p0.001"]["variants"][n]["rate"]
        G["G4"] = {"variants": g4, "pass": all(v["falls"] for v in g4.values()),
                   "mwpm_rates_d7_d9_d11": [A[k]["mwpm_rate"] for k in ("d7_p0.001", "d9_p0.001", "d11_p0.001")]}
    res["gates"] = G

    # -- Part B --------------------------------------------------------------------------------------------
    B = {}
    for k, r in runs.items():
        B[k] = {lk: part_b(r, lk) for lk in ("eq", "q2", "q3", "q4")}
    res["B_pulse_design"] = B
    res["B_note"] = ("B1, B2, B3, B5 are measured on every block of the run, for growth order a. B4 is a count of "
                     "the state the decoder model uses, not a circuit. Pairings are (k - 1)!! for a cluster of k "
                     "flags (k!! for odd k), as in phases 10 and 11; the phase 11 design examines 135,135 per copy.")

    # -- compute -------------------------------------------------------------------------------------------
    comp = {k: {"seconds": r["seconds"], "workers": r["workers"], "blocks": r["shots"]} for k, r in runs.items()}
    tot = sum(v["seconds"] * v["workers"] for v in comp.values())
    for refs in ("fb", "ldpc"):
        for d in (7, 9, 11):
            r = load("g3_" + refs, d, 0.001)
            if r:
                comp[f"g3_{refs}_d{d}"] = {"seconds": r["seconds"], "blocks": r["shots"]}
                tot += r["seconds"] * 46
    res["compute"] = {"runs": comp, "core_hours": tot / 3600}

    with open(path.join(ART, "results.json"), "w") as f:
        json.dump(res, f, indent=1)
    write_tables(res)
    print("wrote results.json and tables.md;", len(runs), "points")
    if "C_verdict" in res:
        print(json.dumps({k: v for k, v in res["C_verdict"].items()}, indent=1)[:3000])


def fr(x, ci=None, nd=2):
    if x is None:
        return "-"
    s = f"{x:.{nd}f}"
    if ci:
        s += f" [{ci[0]:.{nd}f}, {ci[1]:.{nd}f}]"
    return s


def write_tables(res):
    L = ["# Phase 12 tables (generated by uf_study/summarize.py)", ""]
    A = res["A_accuracy"]
    L += ["Variant = growth order (a all at once; b smallest first, one at a time; c smallest first, ties "
          "together), edge lengths, correction. Ratios only where MWPM has at least 200 errors. Promatch rows are "
          "quoted from phase 11 and were measured on different blocks.", ""]
    for k, pt in A.items():
        L += [f"## d = {pt['d']}, p = {pt['p']:g}: {pt['blocks']:,} blocks, MWPM {pt['mwpm_errors']:,} errors"
              + (" (operational: no ratios)" if pt["operational"] else ""), "",
              "| variant | errors | ratio to MWPM | wrong where MWPM right | right where MWPM wrong | outcome differs from MWPM |",
              "|---|---|---|---|---|---|"]
        for n, v in pt["variants"].items():
            L.append(f"| {n} | {v['errors']:,} | {fr(v['ratio_to_mwpm'], v['ratio_to_mwpm_ci95'])} | "
                     f"{v['wrong_where_mwpm_right']:,} | {v['right_where_mwpm_wrong']:,} | "
                     f"{v['differs_from_mwpm_outcome']:,} |")
        ph = pt.get("phase11_promatch_different_blocks")
        if ph:
            L.append(f"| Promatch baseline (phase 11, different blocks) | | {fr(ph['baseline'][0], ph['baseline'][1:])} | | | |")
            L.append(f"| Promatch full combination (phase 11, different blocks) | | "
                     f"{fr(ph['full_combination'][0], ph['full_combination'][1:])} | | | |")
        L.append("")
    if "A_trend_over_distance" in res:
        L += ["## Ratio to MWPM against distance at p = 1e-3", "",
              "| variant | d = 9 | d = 11 | d = 13 | 11 over 9 | 13 over 11 |", "|---|---|---|---|---|---|"]
        for n, t in res["A_trend_over_distance"].items():
            L.append(f"| {n} | {fr(t.get('d9_p0.001'))} | {fr(t.get('d11_p0.001'))} | {fr(t.get('d13_p0.001'))} | "
                     f"{fr(t.get('ratio11_over_ratio9'), t.get('ratio11_over_ratio9_ci95'))} | "
                     f"{fr(t.get('ratio13_over_ratio11'), t.get('ratio13_over_ratio11_ci95'))} |")
        L += ["| Promatch baseline (phase 11) | 3.62 | 13.06 | 49.0 | 3.61 | 3.75 |",
              "| Promatch full combination (phase 11) | 1.49 | 4.54 | 12.7 | 3.05 | 2.80 |", ""]
    B = res["B_pulse_design"]
    L += ["## Part B (growth order a)", "",
          "| point | lengths | steps mean / 99.99% / max | clusters per block | flags per cluster | diameter in links | "
          "pairings per cluster | pairings per block (mean / 99.99% / max) | blocks above 135,135 pairings | "
          "state bits: growth / with peeling |", "|---|---|---|---|---|---|---|---|---|---|"]

    def t3(s, nd=2):
        return f"{s['mean']:.{nd}f} / {s['p9999']:,} / {s['max']:,}"
    for k, bb in B.items():
        for lk, b in bb.items():
            pc, pb, sb = b["B3_pairings_per_cluster"], b["B3_pairings_per_block"], b["B4_state_bits"]
            L.append(f"| {k} | {lk} | {t3(b['B1_growth_steps'])} | {t3(b['B2_clusters_per_block'])} | "
                     f"{t3(b['B2_flags_per_cluster'])} | {t3(b['B2_diameter_links'])} | "
                     f"{pc['mean']:.3g} / {pc['p9999']:.3g} / {pc['max']:.3g} | "
                     f"{pb['mean']:.3g} / {pb['p9999']:,} / {pb['max']:.3g} | {pb['share_of_blocks_above_135135']:.2e} | "
                     f"{sb['total_growth']:,} / {sb['total_growth_and_peeling']:,} |")
    L += ["", "| point | lengths | joins per block | vertex races per block (share of blocks) | three clusters at one "
          "vertex in one step, per block (share of blocks) | three or more clusters into one in one step (share of "
          "blocks) |", "|---|---|---|---|---|---|"]
    for k, bb in B.items():
        for lk, b in bb.items():
            s = b["B5_same_step_same_place"]
            L.append(f"| {k} | {lk} | {s['clusters_joined_per_block']:.2f} | {s['vertex_races_per_block']:.3f} "
                     f"({100 * s['share_of_blocks_with_a_vertex_race']:.1f}%) | {s['three_at_one_vertex_per_block']:.3f} "
                     f"({100 * s['share_of_blocks_with_three_at_one_vertex']:.1f}%) | "
                     f"{s['three_or_more_clusters_into_one_per_block']:.3f} "
                     f"({100 * s['share_of_blocks_with_three_or_more_into_one']:.1f}%) |")
    # compact tables for the brief
    cols = [k for k in ("d9_p0.001", "d11_p0.001", "d13_p0.001", "d11_p0.0007", "d15_p0.001") if k in A]
    rows = ["a_eq_peel", "a_q2_peel", "a_q3_peel", "a_q4_peel", "a_full_peel", "a_eq_match", "a_q2_match",
            "a_q3_match", "a_q4_match", "a_full_match", "a_q3_cap14", "a_q4_cap14", "c_full_peel", "b_full_peel"]
    L += ["", "## Compact accuracy table (errors; ratio to MWPM [95% interval]; operational points: errors only)", "",
          "| decoder | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols),
          "| blocks | " + " | ".join(f"{A[k]['blocks'] / 1e6:,.0f} M" for k in cols) + " |",
          "| MWPM errors | " + " | ".join(f"{A[k]['mwpm_errors']:,}" for k in cols) + " |"]
    for n in rows:
        cells = []
        for k in cols:
            v = A[k]["variants"].get(n)
            cells.append("-" if v is None else f"{v['errors']:,}" + (f"; {fr(v['ratio_to_mwpm'], v['ratio_to_mwpm_ci95'])}"
                                                                     if v["compare_ok"] else ""))
        L.append(f"| {n} | " + " | ".join(cells) + " |")
    for key, lab in (("baseline", "Promatch baseline (phase 11, different blocks)"),
                     ("full_combination", "Promatch full combination (phase 11, different blocks)")):
        cells = []
        for k in cols:
            ph = A[k].get("phase11_promatch_different_blocks")
            cells.append(fr(ph[key][0], ph[key][1:]) if ph else "-")
        L.append(f"| {lab} | " + " | ".join(cells) + " |")
    L += ["", "| decoder | wrong where MWPM right / right where MWPM wrong: " + " | ".join(cols) + " |",
          "|---|" + "---|" * len(cols)]
    for n in rows:
        L.append(f"| {n} | " + " | ".join(
            "-" if n not in A[k]["variants"] else
            f"{A[k]['variants'][n]['wrong_where_mwpm_right']:,} / {A[k]['variants'][n]['right_where_mwpm_wrong']:,}"
            for k in cols) + " |")
    G = res["gates"]
    if "G3" in G:
        L += ["", "## Gate G3: against existing union-find decoders (same blocks)", ""]
        for k, e in G["G3"]["runs"].items():
            L += [f"### {k}: {e['blocks']:,} blocks", "", "errors: " + ", ".join(f"{n} {c:,}" for n, c in e["errors"].items()), "",
                  "| pair | outcomes agree | a wrong, b right | a right, b wrong | difference in standard errors |",
                  "|---|---|---|---|---|"]
            for nm, s in e["pairs"].items():
                L.append(f"| {nm} | {100 * s['outcomes_agree_share']:.4f}% | {s['a_wrong_b_right']:,} | "
                         f"{s['a_right_b_wrong']:,} | {s['difference_in_standard_errors']:+.2f} |")
            L.append("")
    with open(path.join(ART, "tables.md"), "w") as f:
        f.write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
