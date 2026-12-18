'''
Phase 10, A3: shot-by-shot comparison with the unmodified upstream Promatch code.

Input: files written by `pm_driver dump` and `pm_driver bucket` (upstream's own graph, its own bucket
sampler, and its decisions for every block with more than 10 flags). The same blocks are replayed through
  (a) pm_run_upstream  our transliteration of upstream's control flow (ties ordered as upstream orders them)
  (b) pm_run           Promatch as specified in the prompt (Algorithm 1), same boundary treatment
and compared with upstream: set of pre-matched pairs, cycles, rounds, deepest stage, final cap, logical
outcome. Also evaluates the paper's gate quantities with upstream's own bucket-weighted estimator.

  python a3_compare.py <dump folder> [--out json]
'''

import argparse
import glob
import json
import sys
from os import path

import numpy as np

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..")))
from promatch_study import pm_core, pm_graph


def read_shots(fn):
    rows = []
    with open(fn) as f:
        for line in f:
            parts = line.rstrip("\n").split("|")
            if len(parts) != 3 or not line.endswith("\n"):
                continue                      # a line still being written
            head, flags, pairs = parts
            h = head.split()
            rs = [int(c) for c in h[11]]
            pr = set()
            for t in pairs.split():
                a, b = t.split(":")
                pr.add((int(a), int(b)))
            rows.append({"k": int(h[0]), "hw": int(h[1]), "obs": int(h[2]), "cyc": int(h[3]),
                         "cycp": int(h[4]), "rounds": int(h[5]), "maxbf": int(h[6]), "err": int(h[7]),
                         "mwerr": int(h[8]), "w": float(h[9]), "wm": float(h[10]), "reached": rs,
                         "flags": np.array(flags.split(), dtype=np.int32), "pairs": pr})
    return rows


def pairs_of(r, s, N):
    out = set()
    for k in range(r["mptr"][s], r["mptr"][s + 1]):
        a, b = int(r["mu"][k]), int(r["mv"][k])
        a = -1 if a == N else a
        b = -1 if b == N else b
        lo, hi = (a, b) if (b == -1 or (a != -1 and a < b)) else (b, a)
        out.add((lo, hi))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("folder")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    G = pm_graph.load_upstream_dump(a.folder)
    N = G.N
    core = pm_core.Core(G, key="group")
    rows = []
    for fn in sorted(glob.glob(path.join(a.folder, "shots_seed*.txt"))):
        rows += read_shots(fn)
    n = len(rows)
    fptr = np.zeros(n + 1, np.int64)
    np.cumsum([len(r["flags"]) for r in rows], out=fptr[1:])
    fidx = np.concatenate([r["flags"] for r in rows]).astype(np.int32)
    obs = np.array([r["obs"] for r in rows], np.uint8)
    up_err = np.array([r["err"] for r in rows], bool)
    up_mwerr = np.array([r["mwerr"] for r in rows], bool)

    # MWPM reference on the same graph
    dense = pm_core.csr_to_dense(fptr, fidx, N)
    mw, mww = G.matching.decode_batch(dense, return_weights=True)
    mw = mw[:, 0]

    res = {"folder": a.folder, "blocks_with_more_than_10_flags": n, "N": N,
           "k_range": [min(r["k"] for r in rows), max(r["k"] for r in rows)]}
    res["mwpm_outcome_agrees_with_upstream_mwpm"] = float(np.mean((mw != obs) == up_mwerr))

    # (a) transliteration
    ru = core.run_upstream(fptr, fidx)
    pu, wu = core.finish(ru)
    same_pairs = np.array([pairs_of(ru, s, N) == rows[s]["pairs"] for s in range(n)])
    same_cyc = np.array([ru["cyc_up"][s] == rows[s]["cyc"] for s in range(n)])
    same_cycp = np.array([ru["cyc_par"][s] == rows[s]["cycp"] for s in range(n)])
    same_rounds = np.array([ru["rounds"][s] == rows[s]["rounds"] for s in range(n)])
    same_stage = np.array([list(ru["reached"][s]) == rows[s]["reached"] for s in range(n)])
    same_cap = np.array([ru["final_cap"][s] == rows[s]["maxbf"] for s in range(n)])
    same_out = (pu != obs) == up_err
    res["transliteration_vs_upstream"] = {
        "identical_prematch_set": float(same_pairs.mean()), "n_different": int((~same_pairs).sum()),
        "identical_cycles_serial": float(same_cyc.mean()), "identical_cycles_parallel": float(same_cycp.mean()),
        "identical_rounds": float(same_rounds.mean()), "identical_deepest_stage": float(same_stage.mean()),
        "identical_final_cap": float(same_cap.mean()), "identical_logical_outcome": float(same_out.mean()),
        "n_outcome_different": int((~same_out).sum()),
        "all_identical": float((same_pairs & same_cyc & same_cycp & same_rounds & same_stage & same_cap).mean())}

    # (b) Algorithm 1 as specified (fixed cap 10, one match then rescan, 2-bit path groups)
    for name, kw in (("spec_cap10", {}),):
        rs = core.run(fptr, fidx, cap=10, boundary_mode=1)
        ps, ws = core.finish(rs)
        sp = np.array([pairs_of(rs, s, N) == rows[s]["pairs"] for s in range(n)])
        deep_up = np.array([int(np.argmax(r["reached"])) for r in rows])
        deep_sp = rs["stats"][:, pm_core.ST["deepest"]]
        step1_only = (rs["steps"][:, 1:].sum(1) == 0)
        up_s1 = np.array([r["reached"][0] == 1 for r in rows])
        res[name + "_vs_upstream"] = {
            "identical_prematch_set": float(sp.mean()),
            "identical_prematch_set_given_upstream_kept_cap_10": float(sp[same_cap & np.array([r["maxbf"] == 10 for r in rows])].mean()),
            "identical_logical_outcome": float(((ps != obs) == up_err).mean()),
            "step1_only_agrees": float((step1_only == up_s1).mean()),
            "errors_spec": int((ps != obs).sum()), "errors_upstream": int(up_err.sum()),
            "errors_mwpm_ours": int((mw != obs).sum()), "errors_mwpm_upstream": int(up_mwerr.sum()),
            "max_flags_after": int(rs["flags_after"].max())}

    # the paper's gate quantities with upstream's estimator: per bucket k, rate among blocks with more than
    # 10 flags, weighted by P(k) / sum P(k); cycles averaged over ALL blocks of the bucket (0 for the others)
    buckets = {}
    for fn in sorted(glob.glob(path.join(a.folder, "buckets_seed*.txt"))):
        for line in open(fn):
            k, pk, shots, nlow, sumc, sumcp = line.split()
            b = buckets.setdefault(int(k), {"pk": float(pk), "shots": 0, "nlow": 0, "sumc": 0, "sumcp": 0})
            b["shots"] += int(shots); b["nlow"] += int(nlow); b["sumc"] += int(sumc); b["sumcp"] += int(sumcp)
    ks = np.array([r["k"] for r in rows])
    est = {}
    for label, kmin, kmax in (("upstream_default_k>=d//2", 0, 99), ("important_buckets_k7to9", 7, 9),
                              ("k6to9", 6, 9)):
        sel = [k for k in sorted(buckets) if kmin <= k <= kmax]
        if not sel:
            continue
        tot = sum(buckets[k]["pk"] for k in sel)
        o = {"k": [sel[0], sel[-1]]}
        for who, s1, cyc, cycp in (
                ("upstream", np.array([r["reached"][0] == 1 for r in rows]),
                 np.array([r["cyc"] for r in rows]), np.array([r["cycp"] for r in rows])),
                ("transliteration", ru["reached"][:, 0] == 1, ru["cyc_up"], ru["cyc_par"]),
                ("spec", rs["steps"][:, 1:].sum(1) == 0, rs["cycles"], rs["cyc_par"])):
            s1r = cyc_all = cyc_hi = cycp_all = cycp_hi = 0.0
            for k in sel:
                m = ks == k
                if m.sum() == 0:
                    continue
                wk = buckets[k]["pk"] / tot
                s1r += wk * s1[m].mean()
                cyc_all += wk * cyc[m].sum() / buckets[k]["shots"]
                cyc_hi += wk * cyc[m].mean()
                cycp_all += wk * cycp[m].sum() / buckets[k]["shots"]
                cycp_hi += wk * cycp[m].mean()
            o[who] = {"step1_only_share": s1r,
                      "mean_ns_serial_clock_over_all_blocks": 4 * cyc_all,
                      "mean_ns_serial_clock_over_blocks_with_more_than_10_flags": 4 * cyc_hi,
                      "mean_ns_parallel_clock_over_all_blocks": 4 * cycp_all,
                      "mean_ns_parallel_clock_over_blocks_with_more_than_10_flags": 4 * cycp_hi}
        est[label] = o
    res["bucket_weighted_estimates"] = est
    res["max_ns_serial_upstream"] = 4 * int(max(r["cyc"] for r in rows))
    res["max_ns_parallel_upstream"] = 4 * int(max(r["cycp"] for r in rows))
    res["deepest_stage_counts_upstream"] = np.bincount([int(np.argmax(r["reached"])) for r in rows], minlength=6).tolist()
    res["final_cap_counts_upstream"] = {str(c): int(sum(r["maxbf"] == c for r in rows)) for c in (10, 8, 6)}
    print(json.dumps(res, indent=1))
    if a.out:
        with open(a.out, "w") as f:
            json.dump(res, f, indent=1)
    # a few examples of differences, for debugging
    bad = np.flatnonzero(~same_pairs)[:5]
    for s in bad:
        print("DIFF", s, "k", rows[s]["k"], "hw", rows[s]["hw"], "upstream", sorted(rows[s]["pairs"]),
              "ours", sorted(pairs_of(ru, s, N)), "reached", rows[s]["reached"], list(ru["reached"][s]),
              "cyc", rows[s]["cyc"], int(ru["cyc_up"][s]), file=sys.stderr)


if __name__ == "__main__":
    main()
