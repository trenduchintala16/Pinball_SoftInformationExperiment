'''
Phase 10, small diagnostic (not a headline number): which blocks do Promatch's extra errors come from?
Blocks with more than 10 flags are grouped by the deepest step Promatch used (cap 10); for each group the
number of blocks and the number of failures (Promatch wrong, MWPM right) are counted, for Promatch as
specified and for the "no rescan" variant, on the same shots.

  python anatomy.py -d 11 -p 0.001 --chunks 200 --workers 2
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

_S = {}


def worker(args):
    d, p, seed, n = args
    if (d, p) not in _S:
        S = pm_graph.get_setup("our", d, p)
        _S[(d, p)] = (S, pm_core.Core(S.G, key="group"))
    S, core = _S[(d, p)]
    G = S.G
    flags, obs, _ = S.sample(S.sampler(seed), n)
    mw = G.matching.decode_batch(flags)[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    nf = np.diff(fptr)
    idx = np.flatnonzero(nf > 10)
    out = {"n": n, "engaged": int(len(idx))}
    if len(idx) == 0:
        return out
    ptr, ix = sub_csr(fptr, fidx, idx)
    o = obs[idx]
    ok = mw[idx] == o
    for tag, kw in (("full", {}), ("no_rescan", {"variant": "no_rescan"})):
        r = core.run(ptr, ix, cap=10, **kw)
        pr, _ = core.finish(r)
        deep = r["stats"][:, pm_core.ST["deepest"]].astype(np.int64)
        fail = (pr != o) & ok
        out[tag + "/blocks_by_deepest_step"] = np.bincount(deep, minlength=6)
        out[tag + "/failures_by_deepest_step"] = np.bincount(deep[fail], minlength=6)
        out[tag + "/failures"] = int(fail.sum())
        out[tag + "/failures_boundary_used"] = int((fail & (r["b_used"] > 0)).sum())
        out[tag + "/blocks_boundary_used"] = int((r["b_used"] > 0).sum())
        s0 = r["stats"][:, pm_core.ST["sing0"]] > 0
        out[tag + "/failures_with_stranded_flag_at_start"] = int((fail & s0).sum())
        out[tag + "/blocks_with_stranded_flag_at_start"] = int(s0.sum())
        if tag == "full":
            f_full = fail
        else:
            out["failures_in_both"] = int((fail & f_full).sum())
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, default=11)
    ap.add_argument("-p", type=float, default=1e-3)
    ap.add_argument("--chunks", type=int, default=200)
    ap.add_argument("--chunk", type=int, default=50000)
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args()
    acc, nch, reason, secs = PP.pool_run(
        worker, lambda i: (a.d, a.p, PP.stable_seed("P10-anatomy", a.d, a.p, i), a.chunk), 600, a.workers,
        max_chunks=a.chunks)
    out = {"d": a.d, "p": a.p, "shots": int(acc["n"]), "seconds": round(secs, 1),
           "steps": list(pm_core.STEP_NAMES)}
    for k, v in acc.items():
        out[k] = v.tolist() if isinstance(v, np.ndarray) else int(v)
    os.makedirs(path.join(REPO, "artifacts", "phase10", "anatomy"), exist_ok=True)
    fn = path.join(REPO, "artifacts", "phase10", "anatomy", f"our_d{a.d}_p{a.p:g}.json")
    json.dump(out, open(fn, "w"), indent=1)
    print(json.dumps(out))


if __name__ == "__main__":
    main()
