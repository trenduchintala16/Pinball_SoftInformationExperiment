'''
Phase 10 main pass (Parts C, D, B without Pinball, K2, and the operational numbers for A4).

Every decoder below sees the same shots. Per chunk the worker returns only sums, sparse histograms, the
count of every joint error pattern, and one record per shot on which MWPM or a Promatch cap run is wrong,
so nothing large is kept.

Decoders (bit in the per-shot error mask):
  mwpm                          PyMatching on the untouched block (one check type)
  cap6 cap10 cap12 cap14 cap16  Promatch (Algorithm 1, upstream boundary treatment, 2-bit path groups) +
                                exact matcher (PyMatching on the leftover flags)
  key_exact key_est             cap 10 with exact path weights / with the computed estimate (Part D2)
  no_stranded no_rescan no_early_stop   Part B variants at cap 10
  boundary_exact                cap 10, boundary matches left to the exact matcher (A2 variant)
  team2 team4 team8             referee over N copies (cap 10; copy 0 is plain Promatch, the others use
                                edge weights perturbed by up to +-JITTER) (K2)
  upstream                      transliteration of the upstream simulator's control flow (adaptive cap)

  python pm_run.py --regime our -d 11 -p 0.001 --minutes 25 --workers 48

Known flaw, left as run so that the stored results can be reproduced: total weights are compared with a
tolerance of 1e-6 (1e-9 for the team referee), which is below the rounding of PyMatching's reported weights.
The */weight_eq_mwpm, */winner_not_copy0 and */any_copy_differs sums are therefore biased, and the referee
breaks exact ties by rounding noise instead of keeping the earlier copy. Logical outcomes are otherwise
unaffected. pm_extra.py repeats these measurements with a tolerance of 1e-4.
'''

import argparse
import json
import os
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_study import pm_core, pm_graph   # noqa: E402

ART = path.join(REPO, "artifacts", "phase10")
CACHE = path.join(REPO, "cache", "phase10")
CAPS = (6, 10, 12, 14, 16)
JITTER = 0.10
TEAM = (2, 4, 8)
BITS = ["mwpm"] + [f"cap{c}" for c in CAPS] + ["key_exact", "key_est", "no_stranded", "no_rescan",
                                               "no_early_stop", "boundary_exact", "team2", "team4", "team8",
                                               "upstream"]
BIT = {k: i for i, k in enumerate(BITS)}
CORE_BITS = sum(1 << BIT[k] for k in ["mwpm"] + [f"cap{c}" for c in CAPS] + ["upstream"])
REC_DTYPE = np.dtype([("mask", np.uint32), ("nf", np.int32), ("cyc", np.int64, (len(CAPS),)),
                      ("cyc_up_par", np.int64), ("up_cap", np.int8)])


def stable_seed(*parts):
    return zlib.crc32(repr(parts).encode()) & 0x7FFFFFFF


def sub_csr(fptr, fidx, idx):
    cnt = (fptr[1:] - fptr[:-1])[idx]
    ptr = np.zeros(len(idx) + 1, np.int64)
    np.cumsum(cnt, out=ptr[1:])
    take = np.repeat(fptr[:-1][idx], cnt) + (np.arange(ptr[-1]) - np.repeat(ptr[:-1], cnt))
    return ptr, np.ascontiguousarray(fidx[take])


def sparse_hist(x):
    v, c = np.unique(np.asarray(x), return_counts=True)
    return {"v": v.astype(np.int64), "c": c.astype(np.int64)}


def merge_sparse(a, b):
    if a is None:
        return {"v": b["v"].copy(), "c": b["c"].copy()}
    v = np.concatenate([a["v"], b["v"]])
    c = np.concatenate([a["c"], b["c"]])
    u, inv = np.unique(v, return_inverse=True)
    return {"v": u, "c": np.bincount(inv, weights=c, minlength=len(u)).astype(np.int64)}


_CORES = {}


def get_core(regime, d, p):
    k = (regime, d, p)
    if k not in _CORES:
        S = pm_graph.get_setup(regime, d, p)
        _CORES[k] = (S, pm_core.Core(S.G, key="group"))
    return _CORES[k]


def worker(args):
    regime, d, p, seed, n, light = args
    S, core = get_core(regime, d, p)
    G = S.G
    flags, obs, _ = S.sample(S.sampler(seed), n)
    mw, mww = G.matching.decode_batch(flags, return_weights=True)
    mw = mw[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    del flags
    nf = np.diff(fptr).astype(np.int64)
    mask = (mw != obs).astype(np.uint32) << BIT["mwpm"]
    out = {"n": n, "sum": {}, "hist": {"flags": sparse_hist(nf)}}
    sm = out["sum"]
    cyc_all = np.zeros((n, len(CAPS)), np.int64)

    def run_sub(idx, **kw):
        ptr, ix = sub_csr(fptr, fidx, idx)
        r = core.run(ptr, ix, **kw)
        pred, wt = core.finish(r)
        return r, pred, wt

    base10 = None
    for ci, cap in enumerate(CAPS):
        idx = np.flatnonzero(nf > cap)
        tag = f"cap{cap}"
        sm[tag + "/engaged"] = len(idx)
        if len(idx) == 0:
            continue
        r, pred, wt = run_sub(idx, cap=cap)
        cyc_all[idx, ci] = r["cycles"]
        mask[idx] |= (pred != obs[idx]).astype(np.uint32) << BIT[tag]
        sm[tag + "/steps"] = r["steps"].sum(0).astype(np.int64)
        sm[tag + "/deepest"] = np.bincount(r["stats"][:, pm_core.ST["deepest"]] + 1, minlength=7)
        sm[tag + "/stuck"] = int((r["stats"][:, pm_core.ST["stuck"]] > 0).sum())
        sm[tag + "/b_used"] = int(r["b_used"].sum())
        sm[tag + "/weight_eq_mwpm"] = int((np.abs(wt - mww[idx]) < 1e-6).sum())
        sm[tag + "/flags_after_max"] = int(r["flags_after"].max())
        sm[tag + "/sing0"] = int(r["stats"][:, pm_core.ST["sing0"]].sum())
        sm[tag + "/s4new"] = int(r["stats"][:, pm_core.ST["s4new"]].sum())
        sm[tag + "/flags_engaged"] = int(nf[idx].sum())
        out["hist"][tag + "/cycles"] = sparse_hist(r["cycles"])
        out["hist"][tag + "/cyc_up"] = sparse_hist(r["cyc_up"])
        out["hist"][tag + "/cyc_par"] = sparse_hist(r["cyc_par"])
        out["hist"][tag + "/scans"] = sparse_hist(r["scans"])
        out["hist"][tag + "/flags_after"] = sparse_hist(r["flags_after"])
        if cap == 10:
            out["hist"]["cap10/edges0"] = sparse_hist(r["stats"][:, pm_core.ST["edges0"]])
            out["hist"]["cap10/flags_engaged"] = sparse_hist(nf[idx])
            base10 = (idx, r, pred, wt)
    # non-engaged shots inherit the MWPM answer
    mwerr = (mw != obs)
    for ci, cap in enumerate(CAPS):
        ne = nf <= cap
        mask[ne] |= mwerr[ne].astype(np.uint32) << BIT[f"cap{cap}"]
    cap10_bits = ["key_exact", "key_est", "no_stranded", "no_rescan", "no_early_stop", "boundary_exact",
                  "team2", "team4", "team8", "upstream"]
    ne10 = nf <= 10
    for k in cap10_bits:
        mask[ne10] |= mwerr[ne10].astype(np.uint32) << BIT[k]
    up_par = np.zeros(n, np.int64)
    up_cap = np.full(n, 10, np.int8)
    if base10 is not None:
        idx, r0, pred0, wt0 = base10
        o_idx = obs[idx]
        # Part D2: the path key only matters where Step 3 was used
        s3 = np.flatnonzero(r0["steps"][:, 3] > 0)
        sm["d2/blocks_using_step3"] = len(s3)
        for key, bit in (("exact", "key_exact"), ("est", "key_est")):
            pred = pred0.copy()
            if len(s3):
                core.set_key(key)
                rk, pk, wk = run_sub(idx[s3], cap=10)
                core.set_key("group")
                pred[s3] = pk
                # agreement of the Step 3 choice with the table
                same = np.array([np.array_equal(rk["mu"][rk["mptr"][i]:rk["mptr"][i + 1]],
                                                r0["mu"][r0["mptr"][s3[i]]:r0["mptr"][s3[i] + 1]]) and
                                 np.array_equal(rk["mv"][rk["mptr"][i]:rk["mptr"][i + 1]],
                                                r0["mv"][r0["mptr"][s3[i]]:r0["mptr"][s3[i] + 1]])
                                 for i in range(len(s3))])
                sm[f"d2/{key}/same_matches_as_table"] = int(same.sum())
                sm[f"d2/{key}/weight_eq_mwpm"] = int((np.abs(wk - mww[idx[s3]]) < 1e-6).sum())
            mask[idx] |= (pred != o_idx).astype(np.uint32) << BIT[bit]
        sm["d2/table/weight_eq_mwpm_on_step3_blocks"] = int((np.abs(wt0[s3] - mww[idx[s3]]) < 1e-6).sum())
        # upstream control flow
        ptr, ix = sub_csr(fptr, fidx, idx)
        ru = core.run_upstream(ptr, ix)
        pu, wu = core.finish(ru)
        mask[idx] |= (pu != o_idx).astype(np.uint32) << BIT["upstream"]
        up_par[idx] = ru["cyc_par"]
        up_cap[idx] = ru["final_cap"]
        out["hist"]["upstream/cyc_par"] = sparse_hist(ru["cyc_par"])
        out["hist"]["upstream/cyc_up"] = sparse_hist(ru["cyc_up"])
        sm["upstream/final_cap"] = np.bincount(ru["final_cap"], minlength=11)[[6, 8, 10]]
        sm["upstream/reached"] = ru["reached"].sum(0).astype(np.int64)
        sm["upstream/weight_eq_mwpm"] = int((np.abs(wu - mww[idx]) < 1e-6).sum())
        sm["upstream/same_outcome_as_cap10"] = int((pu == pred0).sum())
        if not light:
            # Part B variants and the A2 boundary variant
            for var, bit, kw in (("no_stranded_rule", "no_stranded", {}), ("no_rescan", "no_rescan", {}),
                                 ("no_early_stop", "no_early_stop", {}),
                                 ("full", "boundary_exact", {"boundary_mode": 0})):
                rv = core.run(ptr, ix, cap=10, variant=var, **kw)
                pv, wv = core.finish(rv)
                mask[idx] |= (pv != o_idx).astype(np.uint32) << BIT[bit]
                sm[bit + "/weight_eq_mwpm"] = int((np.abs(wv - mww[idx]) < 1e-6).sum())
                sm[bit + "/steps"] = rv["steps"].sum(0).astype(np.int64)
                sm[bit + "/flags_after_sum"] = int(rv["flags_after"].sum())
                sm[bit + "/flags_after_gt10"] = int((rv["flags_after"] > 10).sum())
                sm[bit + "/cycles_sum"] = int(rv["cycles"].sum())
                sm[bit + "/stuck"] = int((rv["stats"][:, pm_core.ST["stuck"]] > 0).sum())
                sm[bit + "/same_outcome_as_cap10"] = int((pv == pred0).sum())
            # K2: team with a referee (lowest total weight wins; ties keep the earlier copy)
            best_w, best_p = wt0.copy(), pred0.copy()
            ndiff = np.zeros(len(idx), bool)
            for j in range(1, max(TEAM)):
                rj = core.run(ptr, ix, cap=10, jitter_eps=JITTER, jitter_seed=j)
                pj, wj = core.finish(rj)
                better = wj < best_w - 1e-9
                ndiff |= np.abs(wj - wt0) > 1e-9
                best_w = np.where(better, wj, best_w)
                best_p = np.where(better, pj, best_p)
                if (j + 1) in TEAM:
                    bit = f"team{j + 1}"
                    mask[idx] |= (best_p != o_idx).astype(np.uint32) << BIT[bit]
                    sm[bit + "/weight_eq_mwpm"] = int((np.abs(best_w - mww[idx]) < 1e-6).sum())
                    sm[bit + "/winner_not_copy0"] = int((best_w < wt0 - 1e-9).sum())
                    sm[bit + "/any_copy_differs"] = int(ndiff.sum())
    # joint error patterns of every shot, and records where MWPM / a cap run / upstream is wrong
    nz = np.flatnonzero(mask)
    out["patterns"] = sparse_hist(mask[nz])
    keep = nz[(mask[nz] & CORE_BITS) != 0]
    rec = np.zeros(len(keep), REC_DTYPE)
    rec["mask"] = mask[keep]
    rec["nf"] = nf[keep]
    rec["cyc"] = cyc_all[keep]
    rec["cyc_up_par"] = up_par[keep]
    rec["up_cap"] = up_cap[keep]
    out["rec"] = rec
    return out


def merge(acc, new):
    if acc is None:
        acc = {"n": 0, "sum": {}, "hist": {}, "patterns": None, "rec": []}
    acc["n"] += new["n"]
    for k, v in new["sum"].items():
        if k.endswith("_max"):
            acc["sum"][k] = max(acc["sum"].get(k, 0), v)
        else:
            acc["sum"][k] = acc["sum"].get(k, 0) + v
    for k, v in new["hist"].items():
        acc["hist"][k] = merge_sparse(acc["hist"].get(k), v)
    acc["patterns"] = merge_sparse(acc["patterns"], new["patterns"])
    if len(new["rec"]):
        acc["rec"].append(new["rec"])
    return acc


def errors_from_patterns(pat):
    return {k: int(pat["c"][(pat["v"] >> BIT[k]) & 1 == 1].sum()) for k in BITS}


def run_point(regime, d, p, minutes, workers, target=1000, chunk=None, max_shots=None, light=False,
              tag="main", min_shots=0):
    os.makedirs(path.join(ART, tag), exist_ok=True)
    os.makedirs(path.join(CACHE, tag), exist_ok=True)
    name = f"{regime}_d{d}_p{p:g}"
    fn_json = path.join(ART, tag, name + ".json")
    if path.exists(fn_json):
        print(f"{name}: exists, skipping", flush=True)
        return
    get_core(regime, d, p)        # build graph + path table before forking
    chunk = chunk or (100_000 if d <= 9 else 50_000)
    t0 = time.time()
    acc = None
    i = 0
    stopped = "target"
    ctx = get_context("fork")
    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        pending = set()

        def more():
            if time.time() - t0 > minutes * 60:
                return False
            if max_shots is not None and i * chunk >= max_shots:
                return False
            if acc is not None and acc["n"] >= min_shots and errors_from_patterns(acc["patterns"])["mwpm"] >= target:
                return False
            return True

        while True:
            while len(pending) < 2 * workers and more():
                pending.add(ex.submit(worker, (regime, d, p, stable_seed("P10", tag, regime, d, p, i), chunk, light)))
                i += 1
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                acc = merge(acc, f.result())
            if not more():
                for f in list(pending):
                    if f.cancel():
                        pending.discard(f)
        if time.time() - t0 > minutes * 60:
            stopped = "deadline"
        elif max_shots is not None and i * chunk >= max_shots:
            stopped = "max_shots"
    rec = np.concatenate(acc["rec"]) if acc["rec"] else np.zeros(0, REC_DTYPE)
    np.savez_compressed(path.join(CACHE, tag, name + "_records.npz"), rec=rec)
    S, core = get_core(regime, d, p)
    out = {"regime": regime, "d": d, "p": p, "shots": int(acc["n"]), "chunk": chunk, "stopped_by": stopped,
           "minutes_limit": minutes, "seconds": round(time.time() - t0, 1), "workers": workers,
           "bits": BITS, "caps": list(CAPS), "jitter": JITTER, "light": light,
           "N": int(S.G.N), "n_edges": int(len(S.G.eu)), "n_boundary_edges": int(np.isfinite(S.G.bw).sum()),
           "max_degree": int(np.diff(S.G.nptr).max()),
           "errors": errors_from_patterns(acc["patterns"]),
           "sum": {k: (v.tolist() if isinstance(v, np.ndarray) else int(v)) for k, v in acc["sum"].items()},
           "hist": {k: {"v": v["v"].tolist(), "c": v["c"].tolist()} for k, v in acc["hist"].items()},
           "patterns": {"v": acc["patterns"]["v"].tolist(), "c": acc["patterns"]["c"].tolist()},
           "n_records": int(len(rec))}
    tmp = fn_json + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f)
    os.replace(tmp, fn_json)
    e = out["errors"]
    print(f"{name}: {out['shots']:,} shots in {out['seconds']:.0f}s ({stopped}); mwpm {e['mwpm']} cap10 {e['cap10']} "
          f"cap16 {e['cap16']} no_stranded {e['no_stranded']} no_early_stop {e['no_early_stop']} "
          f"team8 {e['team8']} upstream {e['upstream']}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--regime", default="our")
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=25)
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=None)
    ap.add_argument("--max-shots", type=int, default=None)
    ap.add_argument("--min-shots", type=int, default=0)
    ap.add_argument("--light", action="store_true")
    ap.add_argument("--tag", default="main")
    a = ap.parse_args()
    run_point(a.regime, a.d, a.p, a.minutes, a.workers, a.target, a.chunk, a.max_shots, a.light, a.tag,
              a.min_shots)


if __name__ == "__main__":
    main()
