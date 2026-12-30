'''
Phase 12 gate G3: the mesh-style decoder against existing union-find decoders, on the same blocks.

References (interfaces read from the installed packages, not from memory):
  fb_full  fusion-blossom 0.2.13, SolverSerial(initializer, max_tree_size=0): with the tree size limited to 0
           the solver never builds an alternating tree, which is its union-find mode (clusters grow together at
           unit speed on the weighted graph). It is given exactly the integer edge lengths of our "full"
           configuration (2 x 16-bit rounded weight; one virtual vertex per boundary edge). Its answer is the
           parity of solver.subgraph().
  fb_eq    the same with every edge length 2 (unweighted).
  fb_mwpm  the same solver without the limit (exact matching), to check the graph handed to it against
           PyMatching.
  ldpc_inv, ldpc_inv_llr1
           ldpc 2.4.1, ldpc.union_find_decoder.UnionFindDecoder(pcm, uf_method="inversion") on the incidence
           matrix (a boundary edge is a column with a single 1): decode(syndrome) and
           decode(syndrome, llrs=weights, bits_per_step=1). Its peeling mode (uf_method="") does not return
           on some of our blocks (first seen: d = 7, flags [156, 159, 160]), so only the matrix-solve mode is
           used. Its C++ source is not shipped with the package; how it grows is inferred from its results.

  python uf_study/uf_ref.py -d 9 -p 0.001 --minutes 4 --workers 46 --refs fb
'''

import argparse
import json
import os
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from uf_study import uf_core as U   # noqa: E402
from promatch_study import pm_pool as PP   # noqa: E402

MINE = [(o, l) for o in ("a", "b", "c") for l in ("full", "eq")]
_R = {}


def refs(d, p, which):
    k = (d, p, which)
    if k in _R:
        return _R[k]
    Z = U.setup(d, p)
    uf, G = Z["uf"], Z["G"]
    N = uf.N
    eu = np.concatenate([G.eu, uf.bn]).astype(np.int64)
    ev = np.concatenate([G.ev, N + np.arange(uf.NB)]).astype(np.int64)
    R = {"eu": eu, "ev": ev}
    if "fb" in which:
        import fusion_blossom as fb
        virt = [int(N + j) for j in range(uf.NB)]
        R["fb"] = fb
        for name, ln, kw in (("fb_full", uf.len["full"], {"max_tree_size": 0}),
                             ("fb_eq", uf.len["eq"], {"max_tree_size": 0}),
                             ("fb_mwpm", uf.len["full"], {})):
            init = fb.SolverInitializer(N + uf.NB, [(int(a), int(b), int(w)) for a, b, w in zip(eu, ev, ln)], virt)
            R[name] = fb.SolverSerial(init, **kw)
    if "ldpc" in which:
        from ldpc.union_find_decoder import UnionFindDecoder
        from scipy.sparse import csr_matrix
        rows = np.concatenate([G.eu, G.ev, uf.bn])
        cols = np.concatenate([np.arange(uf.EI), np.arange(uf.EI), uf.EI + np.arange(uf.NB)])
        H = csr_matrix((np.ones(len(rows), np.uint8), (rows, cols)), shape=(N, uf.E))
        R["H"] = H
        R["ldpc"] = UnionFindDecoder(H, uf_method="inversion")
    _R[k] = R
    return R


def worker(args):
    d, p, seed, n, which = args
    Z = U.setup(d, p)
    uf = Z["uf"]
    R = refs(d, p, which)
    flags, obs, mw, fptr, fidx = U.sample_chunk(Z, seed, n)
    preds = {"mwpm": mw}
    outs = [uf.decode(fptr, fidx, o, l, match=True) for o, l in MINE]
    match, _ = uf.finish_match(outs, n)
    invalid = sum(o["invalid"] for o in outs)
    for (o, l), r, m in zip(MINE, outs, match):
        preds[f"{o}_{l}_peel"] = r["peel"]
        preds[f"{o}_{l}_match"] = m
    out = {"n": n, "invalid": invalid}
    if "fb" in which:
        fb = R["fb"]
        full_len = uf.len["full"].astype(np.int64)
        for name in ("fb_full", "fb_eq", "fb_mwpm"):
            s = R[name]
            pr = np.zeros(n, np.uint8)
            wt = np.zeros(n, np.int64)
            for b in range(n):
                fl = fidx[fptr[b]:fptr[b + 1]]
                if len(fl) == 0:
                    continue
                s.solve(fb.SyndromePattern([int(x) for x in fl]))
                sg = s.subgraph()
                s.clear()
                if len(sg):
                    pr[b] = uf.par[sg].sum() & 1
                    wt[b] = full_len[sg].sum()
            preds[name] = pr
            out["w/" + name] = wt
        out["fb_uf_weight_above_fb_mwpm"] = int((out["w/fb_full"] > out["w/fb_mwpm"]).sum())
        out["fb_uf_weight_below_fb_mwpm"] = int((out["w/fb_full"] < out["w/fb_mwpm"]).sum())
        for name in ("fb_full", "fb_eq", "fb_mwpm"):
            del out["w/" + name]
    if "ldpc" in which:
        dec, H = R["ldpc"], R["H"]
        w = uf.w.astype(np.float64)
        par = uf.par.astype(np.int64)
        f8 = flags.astype(np.uint8)
        bad = 0
        for name, kw in (("ldpc_inv", {}), ("ldpc_inv_llr1", {"llrs": w, "bits_per_step": 1})):
            pr = np.zeros(n, np.uint8)
            for b in range(n):
                c = dec.decode(f8[b], **kw)
                pr[b] = int(c.astype(np.int64) @ par) & 1
                if not np.array_equal((H @ c) % 2, f8[b]):
                    bad += 1
            preds[name] = pr
        out["ldpc_invalid"] = bad
    names = list(preds)
    mask = np.zeros(n, np.int64)
    for i, k in enumerate(names):
        mask |= (preds[k] != obs).astype(np.int64) << i
    out["pat"] = PP.sparse_hist(mask[mask != 0])
    out["names"] = names
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=4)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--refs", default="fb")
    ap.add_argument("--chunk", type=int, default=5000)
    ap.add_argument("--max-chunks", type=int, default=None)
    a = ap.parse_args()
    tag = "g3_" + a.refs.replace(",", "_")
    os.makedirs(path.join(U.ART, tag), exist_ok=True)
    fn = path.join(U.ART, tag, f"d{a.d}_p{a.p:g}.json")
    if path.exists(fn):
        print(tag, "exists, skipping")
        return
    U.setup(a.d, a.p)
    names = {}

    def wrk(args):
        return worker(args)

    def make(i):
        return (a.d, a.p, PP.stable_seed("P12", tag, a.d, a.p, i), a.chunk, a.refs)

    # names (strings) are kept out of the sums
    import concurrent.futures as cf
    from multiprocessing import get_context
    import time
    t0 = time.time()
    acc, i, nd = None, 0, 0
    with cf.ProcessPoolExecutor(max_workers=a.workers, mp_context=get_context("fork")) as ex:
        pending = set()
        while True:
            while len(pending) < 2 * a.workers and time.time() - t0 < a.minutes * 60 and \
                    (a.max_chunks is None or i < a.max_chunks):
                pending.add(ex.submit(worker, make(i)))
                i += 1
            if not pending:
                break
            fin, pending = cf.wait(pending, return_when=cf.FIRST_COMPLETED)
            for f in fin:
                r = f.result()
                nm = r.pop("names")
                assert names.setdefault("names", nm) == nm
                acc = PP.merge(acc, r)
                nd += 1
            if time.time() - t0 >= a.minutes * 60:
                for f in list(pending):
                    if f.cancel():
                        pending.discard(f)
    out = {"tag": tag, "d": a.d, "p": a.p, "shots": int(acc["n"]), "shots_soft": 0, "chunks": nd,
           "seconds": round(time.time() - t0, 1), "names_hard": names["names"], "refs": a.refs,
           "pat/hard/none": {"v": acc["pat"]["v"].tolist(), "c": acc["pat"]["c"].tolist()}}
    for k, v in acc.items():
        if k not in ("n", "pat"):
            out[k] = int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    msg = " ".join(f"{k}={PP.pattern_errors(acc['pat'], j)}" for j, k in enumerate(names["names"]))
    print(f"{tag} d={a.d} p={a.p:g}: {out['shots']:,} blocks in {out['seconds']:.0f}s; errors: {msg}", flush=True)


if __name__ == "__main__":
    main()
