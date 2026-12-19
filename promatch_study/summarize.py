'''
Phase 10 summary. Reads artifacts/phase10/{gates,main,chain,soft}/ and the error-shot records in
cache/phase10/, and writes
  artifacts/phase10/results.json     every number used in PHASE10_BRIEF.md and in the RESULTS.md section
  artifacts/phase10/tables.md        the same numbers as tables
  artifacts/phase10/score.json       predictions (artifacts/phase10/predictions.json) against results

Conventions
  ratio      logical errors of a decoder / logical errors of MWPM on the same shots
  excess     logical errors of a decoder - logical errors of MWPM on the same shots
  intervals  95%, paired bootstrap over shots (exact: Poisson resampling of the count of every joint
             error pattern)
  compare_ok MWPM has at least 200 logical errors at the point (error-rate comparisons are reported only
             there; elsewhere the numbers are operational)

  python promatch_study/summarize.py
'''

import glob
import json
import math
import os
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_study import pm_pool as PP   # noqa: E402

ART = path.join(REPO, "artifacts", "phase10")
CACHE = path.join(REPO, "cache", "phase10")
CAPS = (6, 10, 12, 14, 16)
BUDGETS = (240, 1000, 10000, 100000, None)
PAIRINGS = {6: 15, 8: 105, 10: 945, 12: 10395, 14: 135135, 16: 2027025}
TECH = (("FPGA 250 MHz", 250e6), ("SFQ 20 GHz", 20e9), ("SFQ 50 GHz", 50e9), ("SFQ 90 GHz library", 90e9))
WINDOW_NS = 960.0          # predecoder + exact matcher, as in the paper (240 cycles at 250 MHz)
MATCH_NS_CAP10 = 456.0     # exact matcher at 10 flags on the FPGA (Astrea), from the paper
MIN_ERR = 200
REPS = 2000
OUR = [(7, 3e-4), (7, 5e-4), (7, 1e-3), (9, 3e-4), (9, 5e-4), (9, 1e-3), (11, 3e-4), (11, 5e-4), (11, 1e-3),
       (13, 1e-3)]
PAPER = [(11, 1e-4), (13, 1e-4), (11, 3e-4), (13, 3e-4), (11, 5e-4), (13, 5e-4)]


def pname(regime, d, p):
    return f"{regime}_d{d}_p{p:g}"


def load_main(regime, d, p):
    fn = path.join(ART, "main", pname(regime, d, p) + ".json")
    if not path.exists(fn):
        return None
    r = json.load(open(fn))
    rf = path.join(CACHE, "main", pname(regime, d, p) + "_records.npz")
    r["rec"] = np.load(rf)["rec"] if path.exists(rf) else None
    r["BIT"] = {k: i for i, k in enumerate(r["bits"])}
    return r


def q95(x):
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def boot_counts(pat, bits, reps=REPS, seed=1):
    v, c = np.asarray(pat["v"], dtype=np.int64), np.asarray(pat["c"], dtype=np.int64)
    rng = np.random.default_rng(seed)
    b = rng.poisson(c[None, :].astype(float), size=(reps, len(c))) if len(c) else np.zeros((reps, 0))
    return {k: b[:, ((v >> k) & 1) == 1].sum(1) for k in bits}, {k: int(c[((v >> k) & 1) == 1].sum()) for k in bits}


def versus(pat, BIT, a, ref, n):
    '''decoder a against ref on the same shots'''
    r = PP.paired(pat, BIT[a], BIT[ref], n, reps=REPS)
    r["compare_ok"] = r["errors_ref"] >= MIN_ERR
    return r


def removed_share(pat, BIT, base, new, ref="mwpm"):
    '''share of the excess errors of `base` (over ref) that `new` removes'''
    bt, pt = boot_counts(pat, [BIT[base], BIT[new], BIT[ref]])
    B, N, R = pt[BIT[base]], pt[BIT[new]], pt[BIT[ref]]
    if B - R <= 0:
        return {"point": None, "ci95": None, "excess_base": B - R, "excess_new": N - R}
    den = bt[BIT[base]] - bt[BIT[ref]]
    ok = den > 0
    x = 1 - (bt[BIT[new]] - bt[BIT[ref]])[ok] / den[ok]
    return {"point": 1 - (N - R) / (B - R), "ci95": q95(x), "excess_base": B - R, "excess_new": N - R}


def rate_ci(k, n, reps=REPS, seed=2):
    rng = np.random.default_rng(seed)
    return [float(x) / n for x in np.percentile(rng.poisson(k, reps), [2.5, 97.5])]


# ---------------------------------------------------------------------------------------------- C2 / C3

def budget_stat(r, cap, B, seed=3):
    '''Promatch at this cap with a cycle budget B (None = unlimited). A block whose predecoding needs
    more than B cycles counts as a logical error.'''
    ci = CAPS.index(cap)
    bit = r["BIT"][f"cap{cap}"]
    n = r["shots"]
    h = r["hist"].get(f"cap{cap}/cycles", {"v": [], "c": []})
    T = PP.count_above(h, B) if B is not None else 0
    rec = r["rec"]
    m = rec["mask"].astype(np.int64)
    cyc = rec["cyc"][:, ci]
    to = (cyc > B) if B is not None else np.zeros(len(rec), bool)
    caperr = ((m >> bit) & 1) == 1
    mwerr = (m & 1) == 1
    err = T + int((caperr & ~to).sum())
    both = int((mwerr & (to | caperr)).sum())
    M = r["errors"]["mwpm"]
    a_only, b_only = err - both, M - both
    rng = np.random.default_rng(seed)
    bb, ba, bm = rng.poisson(both, REPS), rng.poisson(a_only, REPS), rng.poisson(b_only, REPS)
    A_, M_ = bb + ba, bb + bm
    return {"cap": cap, "budget_cycles": B, "errors": err, "timeouts": T, "rate": err / n,
            "rate_ci95": [float(x) / n for x in np.percentile(A_, [2.5, 97.5])],
            "timeout_share": T / n, "errors_mwpm": M, "excess": err - M, "excess_ci95": q95(A_ - M_),
            "ratio": err / M if M else None, "ratio_ci95": q95(A_ / np.maximum(M_, 1)) if M else None,
            "wrong_where_mwpm_right": a_only, "right_where_mwpm_wrong": b_only, "compare_ok": M >= MIN_ERR}


def tech_table(r):
    '''C3. Modelling assumptions: one subgraph edge per clock cycle at every clock rate; the exact matcher
    takes 456 ns at 10 flags on the FPGA, scales with the number of perfect matchings of `cap` flags and
    inversely with the clock rate; predecoder + matcher must fit in 960 ns.'''
    out = {}
    for name, f in TECH:
        rows = []
        for cap in CAPS:
            t_match = MATCH_NS_CAP10 * PAIRINGS[cap] / PAIRINGS[10] * (250e6 / f)
            cyc = math.floor((WINDOW_NS - t_match) * 1e-9 * f + 1e-9)
            row = {"cap": cap, "matcher_ns": t_match, "predecoder_budget_cycles": cyc, "feasible": cyc > 0}
            if cyc > 0:
                row.update(budget_stat(r, cap, cyc))
            rows.append(row)
        feas = [x for x in rows if x["feasible"]]
        best = min(feas, key=lambda x: (x["errors"], x["cap"])) if feas else None
        out[name] = {"clock_hz": f, "rows": rows, "best_cap": best["cap"] if best else None, "best": best}
    return out


# ---------------------------------------------------------------------------------------------- C1

def dist_tables(r):
    n = r["shots"]
    H = r["hist"]
    out = {"shots": n, "flags": PP.hist_stats(H["flags"]),
           "share_more_than_10_flags": PP.count_above(H["flags"], 10) / n}
    for cap in CAPS:
        t = f"cap{cap}"
        if t + "/cycles" not in H:
            continue
        eng = r["sum"][t + "/engaged"]
        out[t] = {"engaged": eng, "engaged_share": eng / n,
                  "cycles_all_blocks": PP.hist_stats(H[t + "/cycles"], n),
                  "cycles_engaged": PP.hist_stats(H[t + "/cycles"]),
                  "cycles_upstream_serial_engaged": PP.hist_stats(H[t + "/cyc_up"]),
                  "cycles_upstream_parallel_engaged": PP.hist_stats(H[t + "/cyc_par"]),
                  "scans_engaged": PP.hist_stats(H[t + "/scans"]),
                  "flags_after_max": r["sum"].get(t + "/flags_after_max"),
                  "steps": r["sum"].get(t + "/steps"),
                  "deepest_step_blocks": dict(zip(["none", "1", "2.1", "2.2", "3", "4.1", "4.2"],
                                                  r["sum"].get(t + "/deepest", [0] * 7))),
                  "stranded_flags_at_start": r["sum"].get(t + "/sing0"),
                  "stranded_flags_created_by_step4": r["sum"].get(t + "/s4new"),
                  "stuck_blocks": r["sum"].get(t + "/stuck"),
                  "weight_equals_mwpm_share": r["sum"].get(t + "/weight_eq_mwpm", 0) / eng if eng else None}
    if "upstream/cyc_par" in H:
        fc = r["sum"]["upstream/final_cap"]
        out["upstream"] = {"cycles_parallel_engaged": PP.hist_stats(H["upstream/cyc_par"]),
                           "cycles_serial_engaged": PP.hist_stats(H["upstream/cyc_up"]),
                           "final_cap_blocks": {"6": fc[0], "8": fc[1], "10": fc[2]},
                           "deepest_stage_blocks": dict(zip(["1", "2.1", "2.2", "3", "4.1", "4.2"],
                                                            r["sum"]["upstream/reached"]))}
    return out


# ---------------------------------------------------------------------------------------------- D

def state_bits(N, n_edges, n_bedges, max_deg, F):
    '''D1. F = 99.99th percentile flag count (size of the working arrays).'''
    idb = math.ceil(math.log2(N + 1))            # node id, boundary included
    slot = math.ceil(math.log2(F + 1))           # index into the vertex array
    dmax = max_deg + 1                           # neighbours + boundary
    degb = math.ceil(math.log2(dmax + 1))
    b = {"vertex_array": F * (idb + 1),
         "neighbour_array": F * dmax * slot,
         "degree_array": F * degb,
         "dependents_array": F * degb,
         "edge_table": 8 * (n_edges + n_bedges),
         "path_table": 2 * N * N}
    b["total_with_path_table"] = sum(b.values())
    b["total_without_path_table"] = b["total_with_path_table"] - b["path_table"]
    b["path_table_share"] = b["path_table"] / b["total_with_path_table"]
    b["sized_for_flags"] = F
    b["node_id_bits"] = idb
    return b


AREA = {"dense_2.4um2_per_bit": 2.4, "our_estimate_5um2_per_bit": 5.0, "standard_625um2_per_bit": 625.0}
GATE_AREA = {"dense_9.3um2_per_gate": 9.3, "standard_2500um2_per_gate": 2500.0}


def area(bits):
    return {k: {"with_path_table_mm2": bits["total_with_path_table"] * a * 1e-6,
                "without_path_table_mm2": bits["total_without_path_table"] * a * 1e-6}
            for k, a in AREA.items()}


def d2_static(regime, d, p):
    from promatch_study import pm_graph
    S = pm_graph.get_setup(regime, d, p)
    G = S.G
    est = np.asarray(G.est_group())
    tab = np.asarray(G.pgroup)
    N = G.N
    iu = np.triu_indices(N, 1)
    a, b = tab[:N, :N][iu], est[:N, :N][iu]
    out = {"pairs": int(len(a)), "agree_share_all_pairs": float((a == b).mean()),
           "agree_share_by_table_group": [float((b[a == g] == g).mean()) if (a == g).any() else None
                                          for g in range(4)],
           "pairs_by_table_group": [int((a == g).sum()) for g in range(4)],
           "off_by_more_than_one_group": float((np.abs(a.astype(int) - b.astype(int)) > 1).mean()),
           "fit": {k: float(v) for k, v in getattr(G, "est_coef", {}).items()} if isinstance(getattr(G, "est_coef", None), dict) else None}
    if tab.shape[0] > N:
        out["agree_share_node_to_boundary"] = float((tab[:N, N] == est[:N, N]).mean())
    return out


# ---------------------------------------------------------------------------------------------- per point

def point_summary(regime, d, p):
    r = load_main(regime, d, p)
    if r is None:
        return None
    n = r["shots"]
    BIT = r["BIT"]
    pat = r["patterns"]
    M = r["errors"]["mwpm"]
    out = {"regime": regime, "d": d, "p": p, "shots": n, "stopped_by": r["stopped_by"], "seconds": r["seconds"],
           "errors": r["errors"], "mwpm_rate": M / n, "mwpm_rate_ci95": rate_ci(M, n), "compare_ok": M >= MIN_ERR,
           "N": r["N"], "n_edges": r["n_edges"], "n_boundary_edges": r["n_boundary_edges"],
           "max_degree": r["max_degree"]}
    out["C1"] = dist_tables(r)
    out["C2"] = {f"cap{c}": {("unlimited" if B is None else str(B)): budget_stat(r, c, B) for B in BUDGETS}
                 for c in CAPS}
    out["C2_extra_budgets"] = {f"cap{c}": {str(B): budget_stat(r, c, B) for B in (126, 500, 2000, 5000)}
                               for c in CAPS}
    out["C3"] = tech_table(r)
    out["vs_mwpm"] = {k: versus(pat, BIT, k, "mwpm", n) for k in r["bits"] if k != "mwpm"}
    s = r["sum"]
    eng = s.get("cap10/engaged", 0)
    out["engaged_cap10"] = eng
    # Part B (compiled variants)
    out["B"] = {}
    for k in ("cap10", "no_stranded", "no_rescan", "no_early_stop", "boundary_exact", "upstream"):
        v = dict(out["vs_mwpm"][k])
        if k == "cap10" and eng:
            v["steps"] = s["cap10/steps"]
            v["mean_flags_left"] = PP.hist_stats(r["hist"]["cap10/flags_after"])["mean"]
            v["blocks_left_above_10_flags"] = PP.count_above(r["hist"]["cap10/flags_after"], 10)
            v["mean_cycles_engaged"] = PP.hist_stats(r["hist"]["cap10/cycles"])["mean"]
            v["weight_equals_mwpm_share"] = s["cap10/weight_eq_mwpm"] / eng
            v["same_outcome_as_full_share"] = 1.0
        elif k + "/flags_after_sum" in s:
            v["steps"] = s[k + "/steps"]
            v["mean_flags_left"] = s[k + "/flags_after_sum"] / eng if eng else None
            v["blocks_left_above_10_flags"] = s[k + "/flags_after_gt10"]
            v["mean_cycles_engaged"] = s[k + "/cycles_sum"] / eng if eng else None
            v["weight_equals_mwpm_share"] = s[k + "/weight_eq_mwpm"] / eng if eng else None
            v["same_outcome_as_full_share"] = s[k + "/same_outcome_as_cap10"] / eng if eng else None
        out["B"][k] = v
    # K2 team
    out["K2"] = {"N1": dict(out["vs_mwpm"]["cap10"],
                            weight_equals_mwpm_share=s.get("cap10/weight_eq_mwpm", 0) / eng if eng else None)}
    for N_ in (2, 4, 8):
        t = f"team{N_}"
        v = dict(out["vs_mwpm"][t])
        v["weight_equals_mwpm_share"] = s.get(t + "/weight_eq_mwpm", 0) / eng if eng else None
        v["winner_is_not_plain_copy_share"] = s.get(t + "/winner_not_copy0", 0) / eng if eng else None
        v["some_copy_differs_share"] = s.get(t + "/any_copy_differs", 0) / eng if eng else None
        v["excess_removed"] = removed_share(pat, BIT, "cap10", t)
        v["vs_plain"] = versus(pat, BIT, t, "cap10", n)
        out["K2"][f"N{N_}"] = v
    # D2 (dynamic part)
    n3 = s.get("d2/blocks_using_step3", 0)
    out["D2"] = {"blocks_using_step3": n3, "share_of_engaged": n3 / eng if eng else None,
                 "estimate_same_matches_as_table": s.get("d2/est/same_matches_as_table", 0) / n3 if n3 else None,
                 "exact_weights_same_matches_as_table": s.get("d2/exact/same_matches_as_table", 0) / n3 if n3 else None,
                 "estimate_vs_table": versus(pat, BIT, "key_est", "cap10", n),
                 "exact_vs_table": versus(pat, BIT, "key_exact", "cap10", n),
                 "errors": {"table_2bit": r["errors"]["cap10"], "estimate": r["errors"]["key_est"],
                            "exact_weights": r["errors"]["key_exact"]}}
    F = out["C1"]["flags"]["p9999"]
    out["D1"] = state_bits(r["N"], r["n_edges"], r["n_boundary_edges"], r["max_degree"], F)
    out["D3"] = area(out["D1"])
    # upstream control flow
    if eng:
        out["upstream"] = dict(out["vs_mwpm"]["upstream"],
                               weight_equals_mwpm_share=s["upstream/weight_eq_mwpm"] / eng,
                               same_outcome_as_cap10_share=s["upstream/same_outcome_as_cap10"] / eng,
                               vs_cap10=versus(pat, BIT, "upstream", "cap10", n),
                               timeouts_parallel_clock_above_240=PP.count_above(r["hist"]["upstream/cyc_par"], 240),
                               timeouts_serial_clock_above_240=PP.count_above(r["hist"]["upstream/cyc_up"], 240))
    return out


# ---------------------------------------------------------------------------------------------- A

def gates_summary(points):
    g = {}
    for d in (11, 13):
        fn = path.join(ART, "gates", f"a3_d{d}.json")
        if path.exists(fn):
            g[f"a3_d{d}"] = json.load(open(fn))
    fn = path.join(ART, "gates", "gates.json")
    if path.exists(fn):
        g["graph_and_a5"] = json.load(open(fn))
    nat = {}
    for d, paper in ((11, 0.9956), (13, 0.9983)):
        P = points.get(pname("paper", d, 1e-4))
        if P is None:
            continue
        c = P["C1"].get("cap10")
        if not c:
            continue
        eng = c["engaged"]
        s1 = c["deepest_step_blocks"]["1"]
        share = s1 / eng
        nat[f"d{d}"] = {"shots": P["shots"], "blocks_above_10_flags": eng, "share_above_10_flags": eng / P["shots"],
                        "step1_only_share": share, "paper": paper,
                        "more_than_step1_share": 1 - share, "paper_more_than_step1_share": 1 - paper,
                        "ratio_to_paper": (1 - share) / (1 - paper),
                        "within_factor_2.5": bool(1 / 2.5 <= (1 - share) / (1 - paper) <= 2.5),
                        "flags_after_max": c["flags_after_max"],
                        "mean_latency_ns_prompt_cycle_definition": 4 * c["cycles_engaged"]["mean"],
                        "mean_latency_ns_upstream_serial_clock": 4 * c["cycles_upstream_serial_engaged"]["mean"],
                        "mean_latency_ns_upstream_parallel_clock": 4 * c["cycles_upstream_parallel_engaged"]["mean"],
                        "max_latency_ns_prompt_cycle_definition": 4 * c["cycles_engaged"]["max"],
                        "paper_mean_latency_ns": 68.2 if d == 11 else 70.0,
                        "deepest_step_blocks": c["deepest_step_blocks"],
                        "weight_equals_mwpm_share": c["weight_equals_mwpm_share"]}
    g["a4_direct_sampling"] = nat
    return g


# ---------------------------------------------------------------------------------------------- K1, B (pf5)

def chain_summary(d, p):
    fn = path.join(ART, "chain", f"our_d{d}_p{p:g}.json")
    if not path.exists(fn):
        return None
    r = json.load(open(fn))
    BIT = {k: i for i, k in enumerate(r["bits"])}
    recs = [np.load(path.join(CACHE, "chain", f"our_d{d}_p{p:g}_records.npz"))["rec"]]
    runs = [{"file": path.basename(fn), "shots": r["shots"], "seconds": r["seconds"], "stopped_by": r["stopped_by"]}]
    # extra runs of the same point on fresh shots (pm_chain.py --tag) are merged in
    for fx in sorted(glob.glob(path.join(ART, "chain", f"our_d{d}_p{p:g}_*.json"))):
        x = json.load(open(fx))
        runs.append({"file": path.basename(fx), "shots": x["shots"], "seconds": x["seconds"], "stopped_by": x["stopped_by"]})
        for k, v in x.items():
            if isinstance(v, dict) and "v" in v and "c" in v:
                m = PP.merge_sparse({"v": np.asarray(r[k]["v"]), "c": np.asarray(r[k]["c"])},
                                    {"v": np.asarray(v["v"]), "c": np.asarray(v["c"])})
                r[k] = {"v": m["v"].tolist(), "c": m["c"].tolist()}
            elif k in ("shots", "seconds", "n", "resolved", "fwd_le10", "fwd_gt10", "engaged_alone", "resolved_wrong",
                       "resolved_and_gt10", "left_flags_sum"):
                r[k] += v
        recs.append(np.load(path.join(CACHE, "chain", path.basename(fx)[:-5] + "_records.npz"))["rec"])
    rec = np.concatenate(recs)
    n = r["shots"]
    pat = r["patterns"]
    r["errors"] = {k: PP.pattern_errors(pat, BIT[k]) for k in r["bits"]}
    r["stopped_by"] = "; ".join(f"{x['file']}: {x['stopped_by']}" for x in runs)
    budgets = {}
    ch = rec[(rec["mask"] >> BIT["chain"]) & 1 == 1]
    al = rec[(rec["mask"] >> BIT["promatch"]) & 1 == 1]
    for B in (126, 240, 1000, 10000, 100000):
        t_chain, t_alone = PP.count_above(r["h_cyc_reach"], B), PP.count_above(r["h_cyc_eng"], B)
        budgets[str(B)] = {"chain_timeouts": t_chain,
                           "chain_errors_with_timeouts": t_chain + int(((ch["resolved"] == 1) | (ch["nf"] <= 10) | (ch["cyc"] <= B)).sum()),
                           "alone_timeouts": t_alone,
                           "alone_errors_with_timeouts": t_alone + int((al["cyc"] <= B).sum())}
    r["budgets"] = budgets
    out = {"d": d, "p": p, "shots": n, "stopped_by": r["stopped_by"], "seconds": r["seconds"], "runs": runs,
           "errors": r["errors"], "compare_ok": r["errors"]["mwpm"] >= MIN_ERR,
           "share_resolved_by_pinball": r["resolved"] / n,
           "share_forwarded_at_most_10_flags_exact_matcher_only": r["fwd_le10"] / n,
           "share_reaching_promatch": r["fwd_gt10"] / n,
           "share_engaged_promatch_alone": r["engaged_alone"] / n,
           "share_resolved_although_above_10_flags": r["resolved_and_gt10"] / n,
           "resolved_blocks_wrong": r["resolved_wrong"],
           "flags_all_blocks": PP.hist_stats(r["h_flags_all"]),
           "flags_blocks_reaching_promatch": PP.hist_stats(r["h_flags_reach"]),
           "flags_blocks_promatch_alone": PP.hist_stats(r["h_flags_eng"]),
           "cycles_blocks_reaching_promatch": PP.hist_stats(r["h_cyc_reach"]),
           "cycles_blocks_promatch_alone": PP.hist_stats(r["h_cyc_eng"]),
           "cycles_per_block_chain_all_blocks": PP.hist_stats(r["h_cyc_reach"], n),
           "cycles_per_block_alone_all_blocks": PP.hist_stats(r["h_cyc_eng"], n),
           "budgets": r["budgets"],
           "vs_mwpm": {k: versus(pat, BIT, k, "mwpm", n) for k in r["bits"] if k != "mwpm"},
           "chain_vs_promatch_alone": versus(pat, BIT, "chain", "promatch", n),
           "chain_vs_pinball_then_mwpm": versus(pat, BIT, "chain", "pin_mwpm", n),
           "pinball_then_mwpm_vs_mwpm": versus(pat, BIT, "pin_mwpm", "mwpm", n)}
    return out


# ---------------------------------------------------------------------------------------------- E, F

def soft_summary(d, p):
    fn = path.join(ART, "soft", f"our_d{d}_p{p:g}.json")
    if not path.exists(fn):
        return None
    r = json.load(open(fn))
    n = r["shots"]
    BIT = {k: i for i, k in enumerate(r["bits"])}
    pat = r["patterns"]
    eng = r["engaged"]

    def sh(a, b):
        return r[a] / r[b] if r.get(b) else None

    e1 = {"blocks_above_10_flags": eng,
          "flags_with_misread_path_share": sh("e1/flags_h", "e1/flags"),
          "stranded_flags_at_start": r["e1/sing0"], "stranded_at_start_with_misread_path_share": sh("e1/sing0_h", "e1/sing0"),
          "stranded_flags_created_by_step4": r["e1/s4new"], "stranded_by_step4_with_misread_path_share": sh("e1/s4new_h", "e1/s4new"),
          "step3_uses": r["e1/s3"], "step3_uses_with_misread_path_share": sh("e1/s3_h", "e1/s3"),
          "step4_uses": r["e1/s4"], "step4_uses_with_misread_path_share": sh("e1/s4_h", "e1/s4"),
          "promatch_failures": r["e1/fail"],
          "failures_with_misread_path_anywhere_share": sh("e1/fail_block_h", "e1/fail"),
          "failures_with_misread_path_at_stranded_or_step3_4_flag_share": sh("e1/fail_risky_h", "e1/fail"),
          "failures_with_stranded_or_step3_4_flag_share": sh("e1/fail_risky", "e1/fail"),
          "all_blocks_with_misread_path_anywhere_share": sh("e1/blocks_h", "e1/blocks"),
          "all_blocks_with_misread_path_at_stranded_or_step3_4_flag_share": sh("e1/blocks_risky_h", "e1/blocks"),
          "all_blocks_with_stranded_or_step3_4_flag_share": sh("e1/blocks_risky", "e1/blocks"),
          "misreads_per_block": sh("e1/misreads", "e1/blocks")}
    rows = {}
    for k in r["bits"]:
        if k == "mwpm":
            continue
        v = versus(pat, BIT, k, "mwpm", n)
        st = r.get(k + "/steps")
        if st:
            v.update({"steps": st, "step3_uses": st[3], "step4_uses": st[4] + st[5],
                      "blocks_using_step3": r[k + "/blocks_step3"], "blocks_using_step4": r[k + "/blocks_step4"],
                      "mean_cycles_engaged": r[k + "/cycles"] / eng, "stranded_flags_at_start": r[k + "/sing0"],
                      "extra_edges_per_block": r.get(k + "/extra_edges", 0) / eng})
        if k != "base":
            v["excess_removed"] = removed_share(pat, BIT, "base", k)
            v["vs_plain"] = versus(pat, BIT, k, "base", n)
            b = r["base/steps"]
            v["change_step3_uses"] = (st[3] / b[3] - 1) if b[3] else None
            v["change_step4_uses"] = ((st[4] + st[5]) / (b[4] + b[5]) - 1) if (b[4] + b[5]) else None
            v["change_mean_cycles"] = r[k + "/cycles"] / r["base/cycles"] - 1
            v["change_stranded_at_start"] = r[k + "/sing0"] / r["base/sing0"] - 1 if r["base/sing0"] else None
        if k.startswith("f"):
            v["low_confidence_share_of_readouts"] = r[k + "/low_readouts"] / r[k + "/readouts"]
            v["misreads_flagged_low_share"] = r[k + "/low_and_misread"] / r["e1/misreads"] if r["e1/misreads"] else None
            v["measured_confident_share_of_misreads"] = 1 - v["misreads_flagged_low_share"] if r["e1/misreads"] else None
            # share of the oracle gain kept
            for orc in ("oracle", "oracle_plus"):
                bt, pt = boot_counts(pat, [BIT["base"], BIT[k], BIT[orc]])
                den = pt[BIT["base"]] - pt[BIT[orc]]
                if den > 0:
                    dd = bt[BIT["base"]] - bt[BIT[orc]]
                    ok = dd > 0
                    v[f"share_of_{orc}_gain_kept"] = {
                        "point": (pt[BIT["base"]] - pt[BIT[k]]) / den,
                        "ci95": q95((bt[BIT["base"]] - bt[BIT[k]])[ok] / dd[ok])}
                else:
                    v[f"share_of_{orc}_gain_kept"] = {"point": None, "ci95": None}
        rows[k] = v
    cut = rows["oracle"]["excess_removed"]
    return {"d": d, "p": p, "shots": n, "stopped_by": r["stopped_by"], "seconds": r["seconds"],
            "errors": r["errors"], "compare_ok": r["errors"]["mwpm"] >= MIN_ERR, "E1": e1, "rows": rows,
            "E2_oracle_cut_in_excess_errors": cut,
            "E2_oracle_plus_cut_in_excess_errors": rows["oracle_plus"]["excess_removed"],
            "model_share_of_soft_misreads_that_look_confident": r["share_of_soft_misreads_that_look_confident"]}


# ---------------------------------------------------------------------------------------------- extra

def extra_summary(regime, d, p):
    fn = path.join(ART, "extra", pname(regime, d, p) + ".json")
    if not path.exists(fn):
        return None
    r = json.load(open(fn))
    n, eng = r["shots"], r["engaged"]
    BIT = {k: i for i, k in enumerate(r["bits"])}
    pat = r["patterns"]
    out = {"regime": regime, "d": d, "p": p, "shots": n, "stopped_by": r["stopped_by"], "seconds": r["seconds"],
           "errors": r["errors"], "compare_ok": r["errors"]["mwpm"] >= MIN_ERR, "blocks_above_10_flags": eng,
           "tolerance": r["tolerance"], "rows": {}}
    for k in r["bits"]:
        if k == "mwpm":
            continue
        v = versus(pat, BIT, k, "mwpm", n)
        v["weight_equals_mwpm_share"] = r.get(k + "/weight_eq_mwpm", 0) / eng if eng else None
        if k != "full":
            v["vs_full"] = versus(pat, BIT, k, "full", n)
            v["excess_removed"] = removed_share(pat, BIT, "full", k)
        if k + "/flags_after_gt10" in r:
            v["blocks_left_above_10_flags"] = r[k + "/flags_after_gt10"]
            v["mean_flags_left"] = r[k + "/flags_after_sum"] / eng
            v["mean_cycles"] = r[k + "/cycles"] / eng
            v["steps"] = r[k + "/steps"]
        if k.startswith("team"):
            v["winner_is_not_plain_copy_share"] = r[k + "/winner_not_copy0"] / eng
            v["some_copy_has_other_weight_share"] = r[k + "/some_copy_has_other_weight"] / eng
        out["rows"][k] = v
    out["full_differs_from_mwpm_outcome"] = r.get("full/differs_from_mwpm_outcome")
    out["full_differs_from_mwpm_outcome_with_equal_weight"] = r.get("full/wrong_or_different_with_equal_weight")
    if "single_scan/h_flags_after" in r:
        out["single_scan_flags_left"] = PP.hist_stats(r["single_scan/h_flags_after"])
    return out


# ---------------------------------------------------------------------------------------------- main

def main():
    res = {"conventions": __doc__.split("Conventions")[1].split("python")[0].strip().splitlines()}
    points = {}
    for regime, lst in (("our", OUR), ("paper", PAPER)):
        for d, p in lst:
            s = point_summary(regime, d, p)
            if s is not None:
                points[pname(regime, d, p)] = s
                print("summarised", pname(regime, d, p), s["shots"], s["errors"]["mwpm"], flush=True)
    res["points"] = points
    res["note_on_weight_shares"] = ("fields named weight_equals_mwpm_share / winner_is_not_plain_copy_share / "
                                    "some_copy_differs_share under points[...] come from the main pass, which "
                                    "compared weights with a tolerance below PyMatching's rounding (1e-6 / 1e-9); "
                                    "they are biased and are superseded by extra[...] (tolerance 1e-4)")
    res["A"] = gates_summary(points)
    # D2 static agreement (needs the graphs)
    res["D2_static"] = {}
    for regime, d, p in (("our", 7, 1e-3), ("our", 9, 1e-3), ("our", 11, 1e-3), ("our", 13, 1e-3),
                         ("paper", 11, 1e-4), ("paper", 13, 1e-4)):
        if pname(regime, d, p) in points:
            try:
                res["D2_static"][pname(regime, d, p)] = d2_static(regime, d, p)
            except Exception as e:      # noqa: BLE001
                res["D2_static"][pname(regime, d, p)] = {"error": repr(e)}
    res["D3_logic_area_per_10000_gates_mm2"] = {k: 1e4 * a * 1e-6 for k, a in GATE_AREA.items()}
    # small diagnostics
    res["anatomy"] = {}
    for fn in sorted(glob.glob(path.join(ART, "anatomy", "*.json"))):
        a = json.load(open(fn))
        rows = {}
        for tag in ("full", "no_rescan"):
            b, f = a[tag + "/blocks_by_deepest_step"], a[tag + "/failures_by_deepest_step"]
            rows[tag] = {"failures": a[tag + "/failures"],
                         "by_deepest_step": {st: {"blocks": b[i], "share_of_blocks": b[i] / a["engaged"],
                                                  "failures": f[i],
                                                  "share_of_failures": f[i] / max(a[tag + "/failures"], 1),
                                                  "failures_per_block": f[i] / b[i] if b[i] else None}
                                             for i, st in enumerate(a["steps"])},
                         "failures_with_stranded_flag_at_start_share": a[tag + "/failures_with_stranded_flag_at_start"] / max(a[tag + "/failures"], 1),
                         "blocks_with_stranded_flag_at_start_share": a[tag + "/blocks_with_stranded_flag_at_start"] / a["engaged"],
                         "failures_boundary_used_share": a[tag + "/failures_boundary_used"] / max(a[tag + "/failures"], 1),
                         "blocks_boundary_used_share": a[tag + "/blocks_boundary_used"] / a["engaged"]}
        res["anatomy"][path.basename(fn)[:-5]] = {"shots": a["shots"], "blocks_above_10_flags": a["engaged"],
                                                  "failures_in_both": a["failures_in_both"], **rows}
    fn = path.join(ART, "gates", "a4_latency_by_bucket.json")
    if path.exists(fn):
        res["A"]["a4_latency_by_bucket"] = json.load(open(fn))
    res["extra"] = {}
    for regime, lst in (("our", OUR), ("paper", PAPER)):
        for d, p in lst:
            e = extra_summary(regime, d, p)
            if e is not None:
                res["extra"][pname(regime, d, p)] = e
    res["chain"] = {}
    res["soft"] = {}
    for d, p in OUR:
        c = chain_summary(d, p)
        if c is not None:
            res["chain"][pname("our", d, p)] = c
        s = soft_summary(d, p)
        if s is not None:
            res["soft"][pname("our", d, p)] = s
    # C4 verdict (fixed in advance): "speed matters" if going from 240 cycles to the 90 GHz budget cuts the
    # error rate (timeouts included) by 2x or more at one or more points in our regime
    c4 = {}
    for k, P in points.items():
        if P["regime"] != "our":
            continue
        row = {}
        for cap in CAPS:
            a = P["C2"][f"cap{cap}"]["240"]["errors"]
            b = budget_stat(load_main("our", P["d"], P["p"]), cap, int(WINDOW_NS * 90)) ["errors"]
            row[f"cap{cap}"] = {"errors_240_cycles": a, "errors_86400_cycles": b, "factor": a / b if b else None}
        fp = P["C3"]["FPGA 250 MHz"]["best"]
        sf = P["C3"]["SFQ 90 GHz library"]["best"]
        row["best_cap_with_matcher_time"] = {
            "fpga_errors": fp["errors"] if fp else None, "fpga_cap": fp["cap"] if fp else None,
            "sfq90_errors": sf["errors"] if sf else None, "sfq90_cap": sf["cap"] if sf else None,
            "factor": (fp["errors"] / sf["errors"]) if fp and sf and sf["errors"] else None}
        row["compare_ok"] = P["compare_ok"]
        c4[k] = row
    fac = [(k, v["cap10"]["factor"]) for k, v in c4.items() if v["cap10"]["factor"] is not None]
    res["C4"] = {"by_point": c4,
                 "largest_factor_cap10": max(fac, key=lambda x: x[1]) if fac else None,
                 "verdict": ("speed matters" if any(f >= 2 for _, f in fac) else "speed does not matter here")}
    # E3 stop rule
    cuts = {k: v["E2_oracle_cut_in_excess_errors"]["point"] for k, v in res["soft"].items()}
    res["E3"] = {"oracle_cut_by_point": cuts,
                 "passes": bool(any(c is not None and c >= 0.2 for c in cuts.values())) if cuts else None}
    # compute actually used (46 worker processes per run)
    def hours(folder):
        return sum(json.load(open(f))["seconds"] for f in glob.glob(path.join(ART, folder, "*.json"))) * 46 / 3600
    comp = {k: round(hours(k), 1) for k in ("main", "chain", "soft", "extra")}
    comp["soft_first_run_lost_to_bug_estimate"] = 20
    comp["gates_upstream_diagnostics_estimate"] = 4
    comp["total_core_hours"] = round(sum(comp.values()))
    comp["wall_clock_hours"] = 8.5
    res["compute_core_hours"] = comp
    res["blocks_compared_with_upstream_A3"] = sum(res["A"][k]["blocks_with_more_than_10_flags"]
                                                  for k in ("a3_d11", "a3_d13") if k in res["A"])
    res["context_from_earlier_phases"] = {"share_of_misreads_that_look_confident_on_the_real_device": 0.85,
                                          "source": "phases 8, 9 and 9b (RESULTS.md)"}
    with open(path.join(ART, "results.json"), "w") as f:
        json.dump(res, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print("wrote results.json")


if __name__ == "__main__":
    main()
