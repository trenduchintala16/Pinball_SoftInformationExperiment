'''
Phase 10, Part K1 (chain) and the Pinball arm of Part B. Our regime only (upstream Pinball is written for
the memory-X layout of this repository).

On the same shots:
  mwpm           PyMatching on the untouched block
  promatch       Promatch (cap 10) + exact matcher, alone
  pin_mwpm       upstream Pinball; if it resolves the block its answer is kept, else the untouched block
                 goes to MWPM (the upstream scheme)
  chain          upstream Pinball; if it resolves the block, done; else the untouched block goes to Promatch
                 (cap 10) + exact matcher
  pf5            phase 5 partial forwarding, unchanged code (src.predecoders_cluster.ClusterPinball,
                 WindowAnalysis.joint_pred): Pinball's corrections are kept and only the flags it left go to
                 MWPM
  no_stranded / no_rescan / no_early_stop   the Part B variants of Promatch, on these same shots

  python pm_chain.py -d 11 -p 0.001 --minutes 25 --workers 46
'''

import argparse
import json
import os
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_study import pm_core, pm_graph, pm_pool as PP   # noqa: E402
from promatch_study.pm_run import sub_csr   # noqa: E402

ART = path.join(REPO, "artifacts", "phase10", "chain")
BITS = ["mwpm", "promatch", "pin_mwpm", "chain", "pf5", "no_stranded", "no_rescan", "no_early_stop"]
BIT = {k: i for i, k in enumerate(BITS)}
REC = np.dtype([("mask", np.uint32), ("nf", np.int32), ("cyc", np.int64), ("resolved", np.uint8)])
_S = {}


def setup(d, p):
    if (d, p) not in _S:
        from src.clusters import WindowGraph, get_graph
        from src.predecoders_cluster import ClusterPinball
        S = pm_graph.get_setup("our", d, p)
        core = pm_core.Core(S.G, key="group")
        cached = path.exists(path.join(REPO, "cache", "phase5", f"hop_d={d}.npz"))
        WG = get_graph(d, p) if cached else WindowGraph(d, p, use_cache=False)
        cp = ClusterPinball(d, p, graph=WG)
        assert np.array_equal(WG.det_of_node, S.det_of_node)
        _S[(d, p)] = (S, core, cp)
    return _S[(d, p)]


def worker(args):
    d, p, seed, n = args
    S, core, cp = setup(d, p)
    G = S.G
    flags, obs, _ = S.sample(S.sampler(seed), n)
    mw = G.matching.decode_batch(flags)[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    nf = np.diff(fptr).astype(np.int64)
    eng = np.flatnonzero(nf > 10)
    pm = mw.copy()
    cyc = np.zeros(n, np.int64)
    var = {k: mw.copy() for k in ("no_stranded", "no_rescan", "no_early_stop")}
    if len(eng):
        ptr, ix = sub_csr(fptr, fidx, eng)
        r = core.run(ptr, ix, cap=10)
        pr, _ = core.finish(r)
        pm[eng] = pr
        cyc[eng] = r["cycles"]
        for v, name in (("no_stranded_rule", "no_stranded"), ("no_rescan", "no_rescan"),
                        ("no_early_stop", "no_early_stop")):
            rv = core.run(ptr, ix, cap=10, variant=v)
            pv, _ = core.finish(rv)
            var[name][eng] = pv
    # upstream Pinball, shot by shot (unmodified code)
    syn = flags.reshape(n, d + 1, -1).astype(np.uint8)
    resolved = np.ones(n, bool)
    pin = np.zeros(n, np.uint8)
    pf5 = np.zeros(n, np.uint8)
    left = np.zeros(n, np.int64)
    for s in np.flatnonzero(nf > 0):
        wa = cp.analyze(syn[s])
        pin[s] = wa.pin
        if wa.forwarded_by_baseline:
            resolved[s] = False
            left[s] = len(wa.nodes)
            pf5[s] = wa.joint_pred()
        else:
            pf5[s] = wa.pin
    pin_mwpm = np.where(resolved, pin, mw)
    chain = np.where(resolved, pin, pm)
    mask = np.zeros(n, np.uint32)
    for name, pred in (("mwpm", mw), ("promatch", pm), ("pin_mwpm", pin_mwpm), ("chain", chain), ("pf5", pf5),
                       ("no_stranded", var["no_stranded"]), ("no_rescan", var["no_rescan"]),
                       ("no_early_stop", var["no_early_stop"])):
        mask |= (pred != obs).astype(np.uint32) << BIT[name]
    reach = (~resolved) & (nf > 10)
    out = {"n": n, "resolved": int(resolved.sum()), "fwd_le10": int(((~resolved) & (nf <= 10)).sum()),
           "fwd_gt10": int(reach.sum()), "engaged_alone": int(len(eng)),
           "resolved_wrong": int((resolved & (pin != obs)).sum()),
           "resolved_and_gt10": int((resolved & (nf > 10)).sum()),
           "left_flags_sum": int(left.sum()),
           "h_flags_all": PP.sparse_hist(nf), "h_flags_reach": PP.sparse_hist(nf[reach]),
           "h_flags_eng": PP.sparse_hist(nf[eng]),
           "h_cyc_reach": PP.sparse_hist(cyc[reach]), "h_cyc_eng": PP.sparse_hist(cyc[eng]),
           "patterns": PP.sparse_hist(mask[mask != 0])}
    core_bits = (1 << BIT["mwpm"]) | (1 << BIT["promatch"]) | (1 << BIT["chain"]) | (1 << BIT["pin_mwpm"])
    keep = np.flatnonzero((mask & core_bits) != 0)
    rec = np.zeros(len(keep), REC)
    rec["mask"], rec["nf"], rec["cyc"], rec["resolved"] = mask[keep], nf[keep], cyc[keep], resolved[keep]
    out["rec"] = rec
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=25)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=2000)
    ap.add_argument("--tag", default="", help="extra run on fresh shots; summarize.py merges it into the point")
    a = ap.parse_args()
    os.makedirs(ART, exist_ok=True)
    name = f"our_d{a.d}_p{a.p:g}" + (f"_{a.tag}" if a.tag else "")
    fn = path.join(ART, name + ".json")
    if path.exists(fn):
        print(name, "exists, skipping")
        return
    setup(a.d, a.p)
    acc, nch, reason, secs = PP.pool_run(
        worker, lambda i: (a.d, a.p, PP.stable_seed("P10-chain", a.d, a.p, i) if not a.tag
                           else PP.stable_seed("P10-chain", a.tag, a.d, a.p, i), a.chunk), a.minutes, a.workers,
        done_fn=lambda acc: PP.pattern_errors(acc["patterns"], BIT["mwpm"]) >= a.target)
    rec = np.concatenate(acc.pop("rec")) if acc.get("rec") else np.zeros(0, REC)
    os.makedirs(path.join(REPO, "cache", "phase10", "chain"), exist_ok=True)
    np.savez_compressed(path.join(REPO, "cache", "phase10", "chain", name + "_records.npz"), rec=rec)
    n = int(acc["n"])
    out = {"d": a.d, "p": a.p, "shots": n, "stopped_by": reason, "seconds": round(secs, 1), "bits": BITS,
           "errors": {k: PP.pattern_errors(acc["patterns"], BIT[k]) for k in BITS}}
    for k, v in acc.items():
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        else:
            out[k] = int(v)
    # chain with a cycle budget: timeouts of the blocks that reach Promatch count as errors
    budgets = {}
    for B in (126, 240, 1000, 10000, 100000):
        t_chain = PP.count_above(acc["h_cyc_reach"], B)
        t_alone = PP.count_above(acc["h_cyc_eng"], B)
        ch = rec[(rec["mask"] >> BIT["chain"]) & 1 == 1]
        al = rec[(rec["mask"] >> BIT["promatch"]) & 1 == 1]
        budgets[str(B)] = {
            "chain_timeouts": t_chain,
            "chain_errors_with_timeouts": t_chain + int(((ch["resolved"] == 1) | (ch["cyc"] <= B)).sum()),
            "alone_timeouts": t_alone,
            "alone_errors_with_timeouts": t_alone + int((al["cyc"] <= B).sum())}
    out["budgets"] = budgets
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    print(f"{name}: {n:,} shots in {secs:.0f}s ({reason}) errors {out['errors']} resolved {acc['resolved']/n:.4f} "
          f"reach promatch {acc['fwd_gt10']/n:.4f}", flush=True)


if __name__ == "__main__":
    main()
