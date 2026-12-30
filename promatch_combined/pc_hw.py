'''
Phase 11 Part D3 / D4: weight precision and referee ties for the best design (FULL = single pass, cap 14,
team of 8, formula), main point.

Quantization to b bits: every edge weight of the decoding graph (boundary edges included) becomes an
integer in 1 .. 2^b - 1, weight / step rounded to nearest, with step = largest edge weight / (2^b - 1).
  exact matcher  PyMatching on the graph with these integer weights (ties between equal-weight answers are
                 broken arbitrarily, as a hardware matcher would)
  referee        total = integer weights of the pairs the predecoder made (the edge's integer weight; for a
                 Step 3 pair the shortest path in the integer graph) + the exact matcher's integer total;
                 lowest total wins, exact ties keep the earlier copy.
The predecoder's own ordering of candidate pairs is not quantized (phase 10 stores 8 bits per edge for it).

Bits: mwpm, FULL, FULL_n1 (one copy), q{b} and q{b}_n1 for b = 3, 4, 6, 8, and FULL_refest (unquantized, but
the referee charges a Step 3 pair with the formula's estimate instead of the true path weight, which a design
without the path table does not have).

  python promatch_combined/pc_hw.py -d 11 -p 0.001 --minutes 30 --workers 46
'''

import argparse
import json
import os
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C   # noqa: E402
from promatch_combined.pc_common import PP   # noqa: E402
from promatch_combined.pc_run import pool_run   # noqa: E402

BITS_Q = (3, 4, 6, 8)
NAMES = ["mwpm", "FULL", "FULL_n1", "FULL_refest"] + [f"q{b}" for b in BITS_Q] + [f"q{b}_n1" for b in BITS_Q]
BIT = {k: i for i, k in enumerate(NAMES)}
CAP, NCOPY = 14, 8
_Q = {}


def qsetup(d, p):
    k = (d, p)
    if k in _Q:
        return _Q[k]
    import pymatching
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import shortest_path
    Z = C.setup(d, p)
    G = Z["S"].G
    N = G.N
    bn = np.flatnonzero(np.isfinite(G.bw))
    wmax = max(float(G.ew.max()), float(G.bw[bn].max()))
    out = {"wmax": wmax, "wmin": min(float(G.ew.min()), float(G.bw[bn].min())), "q": {}}

    def tables(ew, bw):
        EW = np.zeros((N + 1, N + 1))
        EW[G.eu, G.ev] = ew
        EW[G.ev, G.eu] = ew
        EW[bn, N] = bw
        EW[N, bn] = bw
        PW = shortest_path(csr_matrix(EW), method="D", directed=False)
        return EW, PW
    out["float"] = tables(G.ew, G.bw[bn])          # to check the reconstruction of the predecoder's weight
    for b in BITS_Q:
        step = wmax / (2 ** b - 1)
        ewq = np.maximum(1, np.rint(G.ew / step))
        bwq = np.maximum(1, np.rint(G.bw[bn] / step))
        m = pymatching.Matching()
        for u, v, w, par in zip(G.eu, G.ev, ewq, G.epar):
            m.add_edge(int(u), int(v), fault_ids={0} if par else set(), weight=float(w))
        for u, w in zip(bn, bwq):
            m.add_boundary_edge(int(u), fault_ids={0} if G.bpar[u] else set(), weight=float(w))
        assert m.num_detectors == N
        EW, PW = tables(ewq, bwq)
        out["q"][b] = {"step": step, "matching": m, "EW": EW, "PW": PW,
                       "distinct_levels": int(len(np.unique(np.concatenate([ewq, bwq]))))}
    _Q[k] = out
    return out


def pre_weight(r, EW, PW, n):
    '''Total weight of the pairs the predecoder made, per block, from weight tables.'''
    mu, mv, ms = r["mu"], r["mv"], r["mstep"]
    tot = int(r["mptr"][-1])
    blk = np.repeat(np.arange(n), np.diff(r["mptr"]))
    w = np.where(ms[:tot] == 3, PW[mu[:tot], mv[:tot]], EW[mu[:tot], mv[:tot]])
    return np.bincount(blk, weights=w, minlength=n)


def leftover_dense(r, N):
    n = len(r["rptr"]) - 1
    dense = np.zeros((n, N), np.uint8)
    rows = np.repeat(np.arange(n), np.diff(r["rptr"]))
    dense[rows, r["ridx"][:len(rows)]] = 1
    return dense


def referee(ws, ps, tol):
    best_w, best_p = ws[0].copy(), ps[0].copy()
    nlow = np.ones(len(best_w), np.int32)
    lowdiff = np.zeros(len(best_w), bool)
    for w, p_ in zip(ws[1:], ps[1:]):
        better = w < best_w - tol
        tie = np.abs(w - best_w) <= tol
        lowdiff = np.where(better, False, lowdiff | (tie & (p_ != best_p)))
        nlow = np.where(better, 1, nlow + tie)
        best_w = np.where(better, w, best_w)
        best_p = np.where(better, p_, best_p)
    return best_w, best_p, nlow, lowdiff


def worker(args):
    d, p, seed, n, sp = args
    Q = qsetup(d, p)
    ch = C.Chunk(d, p, seed, n, keep_raw=True)
    G = ch.G
    idx, ptr, ix = ch.engaged(CAP)
    m = len(idx)
    o = ch.obs[idx]
    mask = np.zeros(n, np.int64)
    for k in NAMES:
        mask |= ch.mwerr.astype(np.int64) << BIT[k]
    out = {"n": n, "engaged": m}
    if m:
        mask[idx] = ch.mwerr[idx].astype(np.int64) << BIT["mwpm"]
        runs = [ch.run(sp, CAP, j, "F") for j in range(NCOPY)]
        dense = [leftover_dense(x.raw, G.N) for x in runs]
        # unquantized: FULL, one copy, and the referee without the true Step 3 path weight
        ws, ps = [x.wt for x in runs], [x.pred for x in runs]
        bw_, bp_, nlow, lowdiff = referee(ws, ps, C.TOL)
        mask[idx] |= (bp_ != o).astype(np.int64) << BIT["FULL"]
        mask[idx] |= (ps[0] != o).astype(np.int64) << BIT["FULL_n1"]
        out["float/lowest_shared"] = int((nlow >= 2).sum())
        out["float/lowest_shared_all"] = int((nlow == NCOPY).sum())
        out["float/lowest_shared_diff_answer"] = int(lowdiff.sum())
        out["float/winner_not_copy0"] = int((bw_ < ws[0] - C.TOL).sum())
        EWf, PWf = Q["float"]
        rec = pre_weight(runs[0].raw, EWf, PWf, m)
        out["check/pre_weight_reconstruction_max_abs_diff_max"] = float(np.abs(rec - runs[0].raw["pre_w"]).max())
        NP_ = G.N + 1
        wse = []
        for x in runs:
            r = x.raw
            tot = int(r["mptr"][-1])
            blk = np.repeat(np.arange(m), np.diff(r["mptr"]))
            s3 = r["mstep"][:tot] == 3
            delta = np.zeros(m)
            if s3.any():
                u, v = r["mu"][:tot][s3], r["mv"][:tot][s3]
                delta = np.bincount(blk[s3], weights=G.est_w[u, v] - G.pw[u, v].astype(np.float64), minlength=m)
            wse.append(x.wt + delta)
        _, bpe, _, _ = referee(wse, ps, C.TOL)
        mask[idx] |= (bpe != o).astype(np.int64) << BIT["FULL_refest"]
        out["refest/blocks_with_step3_in_some_copy"] = int(np.any([x.s3 for x in runs], axis=0).sum())
        out["refest/answer_differs_from_FULL"] = int((bpe != bp_).sum())
        for b in BITS_Q:
            q = Q["q"][b]
            wq, pq = [], []
            for x, dn in zip(runs, dense):
                pr, w = q["matching"].decode_batch(dn, return_weights=True)
                pq.append(pr[:, 0] ^ x.raw["pre_par"])
                wq.append(np.rint(w) + np.rint(pre_weight(x.raw, q["EW"], q["PW"], m)))
            qw, qp, qlow, qdiff = referee(wq, pq, 0.5)
            mask[idx] |= (qp != o).astype(np.int64) << BIT[f"q{b}"]
            mask[idx] |= (pq[0] != o).astype(np.int64) << BIT[f"q{b}_n1"]
            out[f"q{b}/lowest_shared"] = int((qlow >= 2).sum())
            out[f"q{b}/lowest_shared_all"] = int((qlow == NCOPY).sum())
            out[f"q{b}/lowest_shared_diff_answer"] = int(qdiff.sum())
            out[f"q{b}/winner_not_copy0"] = int((qw < wq[0] - 0.5).sum())
            out[f"q{b}/answer_differs_from_FULL"] = int((qp != bp_).sum())
            out[f"q{b}/copy0_answer_differs_from_unquantized_copy0"] = int((pq[0] != ps[0]).sum())
            out[f"q{b}/total_weight_max"] = int(max(x.max() for x in wq))
    out["patterns"] = PP.sparse_hist(mask[mask != 0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, default=11)
    ap.add_argument("-p", type=float, default=1e-3)
    ap.add_argument("--minutes", type=float, default=30)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=25000)
    ap.add_argument("--max-chunks", type=int, default=None)
    ap.add_argument("--single-pass", default=None)
    a = ap.parse_args()
    os.makedirs(path.join(C.ART, "hw"), exist_ok=True)
    fn = path.join(C.ART, "hw", f"d{a.d}_p{a.p:g}.json")
    if path.exists(fn):
        print("hw exists, skipping")
        return
    sp = a.single_pass or json.load(open(path.join(C.ART, "partA_choice.json")))["chosen_style"]
    Q = qsetup(a.d, a.p)
    acc, nch, reason, secs = pool_run(
        worker, lambda i: (a.d, a.p, PP.stable_seed("P11", "hw", a.d, a.p, i), a.chunk, sp), a.minutes, a.workers,
        lambda acc: PP.pattern_errors(acc["patterns"], 0) >= a.target, a.max_chunks)
    out = {"d": a.d, "p": a.p, "shots": int(acc["n"]), "stopped_by": reason, "seconds": round(secs, 1),
           "single_pass": sp, "names": NAMES, "cap": CAP, "copies": NCOPY,
           "largest_edge_weight": Q["wmax"], "smallest_edge_weight": Q["wmin"],
           "quant": {str(b): {"step": Q["q"][b]["step"], "distinct_levels_used": Q["q"][b]["distinct_levels"]}
                     for b in BITS_Q},
           "errors": {k: PP.pattern_errors(acc["patterns"], BIT[k]) for k in NAMES}}
    for k, v in acc.items():
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif k != "n":
            out[k] = float(v) if isinstance(v, float) else int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    print(f"hw d{a.d} p{a.p:g}: {out['shots']:,} blocks in {secs:.0f}s ({reason}) errors {out['errors']}", flush=True)


if __name__ == "__main__":
    main()
