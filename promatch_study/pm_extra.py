'''
Phase 10 supplementary pass (written after the first main-pass results; two reasons, both stated in the
brief):

 1. The main pass compared total weights with a tolerance of 1e-6 (and picked the team winner with 1e-9).
    PyMatching's reported weights carry rounding of about 1e-6, so those "weight equals MWPM's" shares are
    too low and the referee broke exact ties by rounding noise. Here the tolerance is 1e-4 (true differences
    between two matchings are far larger). Logical outcomes of the main pass are not affected by this,
    apart from which of two equal-weight copies the referee kept.
 2. The main pass's "no rescan" variant applies every Step 2 candidate of a scan and then scans again. It
    made fewer errors than Promatch itself. Here a strict version is added: one scan only (Step 1 and every
    Step 2 candidate found in it), then hand over whatever is left, even if that is more than the cap.

On the same fresh shots: mwpm, full (cap 10), batch (the main pass's "no rescan"), single_scan, team2/4/8
(ties keep the earlier copy).

  python pm_extra.py --regime our -d 11 -p 0.001 --minutes 6 --workers 46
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

ART = path.join(REPO, "artifacts", "phase10", "extra")
BITS = ["mwpm", "full", "batch", "single_scan", "team2", "team4", "team8"]
BIT = {k: i for i, k in enumerate(BITS)}
TOL = 1e-4
JITTER = 0.10
_S = {}


def setup(regime, d, p):
    k = (regime, d, p)
    if k not in _S:
        S = pm_graph.get_setup(regime, d, p)
        _S[k] = (S, pm_core.Core(S.G, key="group"))
    return _S[k]


def worker(args):
    regime, d, p, seed, n = args
    S, core = setup(regime, d, p)
    G = S.G
    flags, obs, _ = S.sample(S.sampler(seed), n)
    mw, mww = G.matching.decode_batch(flags, return_weights=True)
    mw = mw[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    nf = np.diff(fptr).astype(np.int64)
    eng = np.flatnonzero(nf > 10)
    mwerr = (mw != obs).astype(np.uint32)
    mask = np.zeros(n, np.uint32)
    for k in BITS:
        mask |= mwerr << BIT[k]
    out = {"n": n, "engaged": int(len(eng))}
    if len(eng):
        mask[eng] = mwerr[eng] << BIT["mwpm"]
        o = obs[eng]
        wm = mww[eng]
        ptr, ix = sub_csr(fptr, fidx, eng)

        def one(tag, **kw):
            r = core.run(ptr, ix, cap=10, **kw)
            pr, wt = core.finish(r)
            mask[eng] |= (pr != o).astype(np.uint32) << BIT[tag]
            out[tag + "/weight_eq_mwpm"] = int((np.abs(wt - wm) < TOL).sum())
            out[tag + "/weight_below_mwpm"] = int((wt < wm - TOL).sum())
            out[tag + "/flags_after_sum"] = int(r["flags_after"].sum())
            out[tag + "/flags_after_gt10"] = int((r["flags_after"] > 10).sum())
            out[tag + "/steps"] = r["steps"].sum(0).astype(np.int64)
            out[tag + "/cycles"] = int(r["cycles"].sum())
            return r, pr, wt

        r0, p0, w0 = one("full")
        one("batch", variant="no_rescan")
        rs, _, _ = one("single_scan", variant="no_rescan", max_scans=1)
        out["single_scan/h_flags_after"] = PP.sparse_hist(rs["flags_after"])
        # outcome differs from MWPM although the total weight is the same (a tie between two classes)
        out["full/wrong_or_different_with_equal_weight"] = int(((p0 != mw[eng]) & (np.abs(w0 - wm) < TOL)).sum())
        out["full/differs_from_mwpm_outcome"] = int((p0 != mw[eng]).sum())
        best_w, best_p = w0.copy(), p0.copy()
        diff = np.zeros(len(eng), bool)
        for j in range(1, 8):
            rj = core.run(ptr, ix, cap=10, jitter_eps=JITTER, jitter_seed=j)
            pj, wj = core.finish(rj)
            better = wj < best_w - TOL
            diff |= np.abs(wj - w0) > TOL
            best_w = np.where(better, wj, best_w)
            best_p = np.where(better, pj, best_p)
            if (j + 1) in (2, 4, 8):
                t = f"team{j + 1}"
                mask[eng] |= (best_p != o).astype(np.uint32) << BIT[t]
                out[t + "/weight_eq_mwpm"] = int((np.abs(best_w - wm) < TOL).sum())
                out[t + "/winner_not_copy0"] = int((best_w < w0 - TOL).sum())
                out[t + "/some_copy_has_other_weight"] = int(diff.sum())
    out["patterns"] = PP.sparse_hist(mask[mask != 0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regime", default="our")
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=6)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=50000)
    a = ap.parse_args()
    os.makedirs(ART, exist_ok=True)
    name = f"{a.regime}_d{a.d}_p{a.p:g}"
    fn = path.join(ART, name + ".json")
    if path.exists(fn):
        print(name, "exists, skipping")
        return
    setup(a.regime, a.d, a.p)
    acc, nch, reason, secs = PP.pool_run(
        worker, lambda i: (a.regime, a.d, a.p, PP.stable_seed("P10-extra", a.regime, a.d, a.p, i), a.chunk),
        a.minutes, a.workers,
        done_fn=lambda acc: PP.pattern_errors(acc["patterns"], BIT["mwpm"]) >= a.target)
    n = int(acc["n"])
    out = {"regime": a.regime, "d": a.d, "p": a.p, "shots": n, "stopped_by": reason, "seconds": round(secs, 1),
           "bits": BITS, "tolerance": TOL, "jitter": JITTER,
           "errors": {k: PP.pattern_errors(acc["patterns"], BIT[k]) for k in BITS}}
    for k, v in acc.items():
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        else:
            out[k] = int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    print(f"{name}: {n:,} shots in {secs:.0f}s ({reason}) errors {out['errors']}", flush=True)


if __name__ == "__main__":
    main()
