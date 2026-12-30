'''
Phase 12 runner: one point; MWPM and every union-find variant decode the same blocks.

Variants (bit order in uf_core.NAMES): growth order a / b / c  x  edge lengths eq / q2 / q3 / q4 / full  x
correction peel / match. Per chunk the worker returns the count of every joint error pattern (bit 0 = MWPM,
bit i = variant i is wrong), so that every paired interval can be computed afterwards, the number of invalid
peeling corrections (gate G2), and for the all-at-once order the Part B histograms and counters.

The result file uses the phase 11 keys (names_hard, pat/hard/none, shots, shots_soft = 0) so that the phase 11
statistics code (promatch_combined.pc_stats.joint / boot) reads it unchanged.

  python uf_study/uf_run.py -d 11 -p 0.001 --minutes 30 --workers 46 --tag main
'''

import argparse
import json
import os
import sys
import time
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from uf_study import uf_core as U   # noqa: E402
from promatch_study import pm_pool as PP   # noqa: E402

PAIR_LIMITS = (945, 10395, 135135, 2027025)      # pairings of 10, 12, 14, 16 flags (phases 10 and 11)


def worker(args):
    d, p, seed, n, orders = args
    Z = U.setup(d, p)
    uf = Z["uf"]
    flags, obs, mw, fptr, fidx = U.sample_chunk(Z, seed, n)
    nf = np.diff(fptr)
    out = {"n": n, "h/flags": PP.sparse_hist(nf), "invalid": 0}
    mask = (mw != obs).astype(np.int64)
    outs, cfgs = [], []
    for o, l in U.CONFIGS:
        if o not in orders:
            continue
        r = uf.decode(fptr, fidx, o, l, stats=(o == "a"), match=True)
        out["invalid"] += r["invalid"]
        outs.append(r)
        cfgs.append((o, l))
        if o == "a":
            k = f"{o}_{l}"
            for h in ("h_steps", "h_clusters", "h_flags_per_cluster", "h_diameter", "h_vertices"):
                out[f"hd/{k}/{h[2:]}"] = r[h]
            c = r["counters"].copy()
            out[f"c/{k}/steps_max"] = int(c[15])
            c[15] = 0
            out[f"c/{k}"] = c
            pb = r["pairings"]
            out[f"h/{k}/pairings_per_block"] = PP.sparse_hist(np.minimum(pb, 4e18).astype(np.int64))
            out[f"h/{k}/largest_cluster"] = PP.sparse_hist(r["largest_cluster"])
            out[f"s/{k}/pairings_sum"] = float(np.minimum(pb, 1e30).sum())
            for lim in PAIR_LIMITS:
                out[f"s/{k}/blocks_above_{lim}_pairings"] = int((pb > lim).sum())
    match, nuniq = uf.finish_match(outs, n, cap=U.MATCH_CAP)
    allnames = U.NAMES + U.NAMES_CAP
    out["rows_to_pymatching"] = int(nuniq)
    for (o, l), r, m in zip(cfgs, outs, match):
        for cname, pred in (("peel", r["peel"]), ("match", m)):
            name = f"{o}_{l}_{cname}"
            mask |= (pred != obs).astype(np.int64) << allnames.index(name)
            out[f"s/{name}/differs_from_mwpm"] = int((pred != mw).sum())
        if o == "a":
            name = f"a_{l}_cap{U.MATCH_CAP}"
            mask |= (r["capped"] != obs).astype(np.int64) << allnames.index(name)
            out[f"s/{name}/differs_from_mwpm"] = int((r["capped"] != mw).sum())
            out[f"s/{name}/differs_from_match"] = int((r["capped"] != m).sum())
    out["pat"] = PP.sparse_hist(mask[mask != 0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=30)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=10 ** 9, help="stop after this many MWPM errors")
    ap.add_argument("--chunk", type=int, default=None)
    ap.add_argument("--max-chunks", type=int, default=None)
    ap.add_argument("--orders", default="abc")
    ap.add_argument("--tag", default="point")
    a = ap.parse_args()
    os.makedirs(path.join(U.ART, a.tag), exist_ok=True)
    name = f"d{a.d}_p{a.p:g}"
    fn = path.join(U.ART, a.tag, name + ".json")
    if path.exists(fn):
        print(a.tag, name, "exists, skipping")
        return
    chunk = a.chunk or (50_000 if a.d <= 11 else 25_000 if a.d <= 13 else 15_000)
    Z = U.setup(a.d, a.p)                      # graph, tables, compiled decoder before forking
    uf = Z["uf"]

    def make(i):
        return (a.d, a.p, PP.stable_seed("P12", a.tag, a.d, a.p, i), chunk, a.orders)

    def done(acc):
        return PP.pattern_errors(acc["pat"], 0) >= a.target

    acc, nch, reason, secs = PP.pool_run(worker, make, a.minutes, a.workers, done, a.max_chunks)
    allnames = U.NAMES + U.NAMES_CAP
    names = [x for x in allnames if x == "mwpm" or x[0] in a.orders]
    out = {"tag": a.tag, "d": a.d, "p": a.p, "shots": int(acc["n"]), "shots_soft": 0, "chunk": chunk,
           "chunks": nch, "stopped_by": reason, "seconds": round(secs, 1), "workers": a.workers,
           "minutes_limit": a.minutes, "orders": a.orders, "names_hard": allnames, "names_run": names,
           "match_cap": U.MATCH_CAP,
           "graph": {"N": uf.N, "interior_edges": uf.EI, "boundary_edges": uf.NB,
                     "max_degree": int(np.diff(uf.G.nptr).max() + 1), "w_min": uf.wmin, "w_max": uf.wmax,
                     "levels": {k: {int(x): int(c) for x, c in zip(*np.unique(q, return_counts=True))}
                                for k, q in uf.q.items() if k != "full"}}}
    for k, v in acc.items():
        if k == "n":
            continue
        if k == "pat":
            out["pat/hard/none"] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        else:
            out[k] = float(v) if isinstance(v, float) else int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    pat = acc["pat"]
    msg = " ".join(f"{k}={PP.pattern_errors(pat, i)}" for i, k in enumerate(allnames) if k in names)
    print(f"{a.tag} {name}: {out['shots']:,} blocks in {secs:.0f}s ({reason}); invalid corrections "
          f"{out['invalid']}; errors: {msg}", flush=True)


if __name__ == "__main__":
    main()
