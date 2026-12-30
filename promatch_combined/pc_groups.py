'''
Phase 11 Part E (exploratory): hand over by groups instead of at a fixed flag count.

The leftover flags are split into groups such that two flags in different groups are farther apart than T
(path weight inside the lattice, not through the boundary). Each group is matched exactly on its own
(PyMatching on that group's flags alone; every flag may still match the boundary) and the cost charged is
the sum over groups of pairings(group size). The predecoder (the phase 10 loop, copied unchanged into
core/pc_core.cpp with this one extra stop test) hands over as soon as that sum is at most 135,135, the cost
of 14 flags. Blocks that end with at most 14 flags are matched in one piece, as before.

On the same blocks: mwpm, FULL (single pass, cap 14, team of 8, formula) and FULL_n1, and for each T
  G{i}      team of 8 with the group hand-over and the grouped exact matcher
  G{i}_n1   one copy
  X{i}      same leftovers, but matched in one piece by PyMatching (reference only: not affordable)
  X{i}_n1
T = 2.5, 3.5, 4.5 typical edge weights (the phase 10 path-group limits).

  python promatch_combined/pc_groups.py -d 11 -p 0.001 --minutes 40 --workers 46
'''

import argparse
import ctypes as CT
import json
import os
import subprocess
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C   # noqa: E402
from promatch_combined.pc_common import PP, pm_core   # noqa: E402
from promatch_combined.pc_run import pool_run   # noqa: E402

HERE = path.dirname(path.abspath(__file__))
SRC = path.join(HERE, "core", "pc_core.cpp")
LIB = path.join(HERE, "core", "libpc.so")
BUDGET = 135135.0
TMULT = (2.5, 3.5, 4.5)
CAP, NCOPY = 14, 8
NAMES = ["mwpm", "FULL", "FULL_n1"] + [f"{a}{i}{s}" for i in range(len(TMULT)) for a in "GX" for s in ("", "_n1")]
BIT = {k: i for i, k in enumerate(NAMES)}


class Opts2(CT.Structure):
    _fields_ = [("cap", CT.c_int32), ("boundary_mode", CT.c_int32), ("variant", CT.c_int32),
                ("xmode", CT.c_int32), ("adaptive_cap", CT.c_int32), ("use_feature", CT.c_int32),
                ("step3_multi", CT.c_int32), ("max_scans", CT.c_int32), ("jitter_eps", CT.c_double),
                ("jitter_seed", CT.c_uint64), ("group_mode", CT.c_int32), ("group_T", CT.c_double),
                ("group_budget", CT.c_double), ("gdist", CT.c_void_p)]


_lib = None


def lib():
    global _lib
    if _lib is None:
        if not path.exists(LIB) or os.stat(LIB).st_mtime < os.stat(SRC).st_mtime:
            tmp = LIB + f".{os.getpid()}.tmp"
            subprocess.check_call(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", "-o", tmp, SRC])
            os.replace(tmp, LIB)
        _lib = CT.CDLL(LIB)
        _lib.pm_graph_new.restype = CT.c_void_p
        _lib.pm_graph_new.argtypes = [CT.c_int32] + [CT.c_void_p] * 13
        _lib.pm_graph_set_key.argtypes = [CT.c_void_p, CT.c_void_p]
        _lib.pc_run.argtypes = [CT.c_void_p, CT.POINTER(Opts2), CT.c_int64] + [CT.c_void_p] * 23
        _lib.pc_groups.argtypes = [CT.c_void_p, CT.c_int32, CT.c_double, CT.c_int64] + [CT.c_void_p] * 6
    return _lib


def _p(a):
    return None if a is None else a.ctypes.data_as(CT.c_void_p)


class GCore:
    '''The phase 10 graph arrays bound to the phase 11 copy of the loop.'''

    def __init__(self, core):
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import shortest_path
        self.core = core
        G = self.G = core.G
        self.N = G.N
        self.h = lib().pm_graph_new(G.N, *[_p(a) for a in core._keep])
        W = csr_matrix((G.ew, (G.eu, G.ev)), shape=(G.N, G.N))
        self.gdist = np.ascontiguousarray(shortest_path(W, method="D", directed=False).astype(np.float32))
        self.nstat = core.nstat

    def set_key(self, key):
        self.core.set_key(key)                      # makes sure the array exists (and is kept alive)
        self.core.set_key("group")
        lib().pm_graph_set_key(self.h, _p(self.core._keys[key]))

    def run(self, fptr, fidx, cap=10, variant="full", jitter_eps=0.0, jitter_seed=0, max_scans=1_000_000,
            group_T=None, budget=BUDGET):
        n = len(fptr) - 1
        tot = int(fptr[-1])
        o = Opts2(cap, 1, pm_core.VARIANTS[variant], 0, 0, 0, 0, max_scans, jitter_eps, jitter_seed,
                  0 if group_T is None else 1, 0.0 if group_T is None else float(group_T), float(budget),
                  _p(self.gdist))
        r = {"flags_after": np.zeros(n, np.int32), "cycles": np.zeros(n, np.int64),
             "cyc_up": np.zeros(n, np.int64), "cyc_par": np.zeros(n, np.int64),
             "scans": np.zeros(n, np.int32), "steps": np.zeros((n, 6), np.uint16),
             "pre_par": np.zeros(n, np.uint8), "pre_w": np.zeros(n, np.float64),
             "b_used": np.zeros(n, np.uint8), "stats": np.zeros((n, self.nstat), np.int32),
             "rptr": np.zeros(n + 1, np.int64), "ridx": np.zeros(tot + 1, np.int32),
             "mptr": np.zeros(n + 1, np.int64), "mu": np.zeros(tot + 1, np.int32),
             "mv": np.zeros(tot + 1, np.int32), "mstep": np.zeros(tot + 1, np.uint8)}
        lib().pc_run(self.h, CT.byref(o), n, _p(fptr), _p(fidx), None, None, None, None, None,
                     *[_p(r[k]) for k in ("flags_after", "cycles", "cyc_up", "cyc_par", "scans", "steps",
                                          "pre_par", "pre_w", "b_used", "stats", "rptr", "ridx", "mptr",
                                          "mu", "mv", "mstep")])
        return r

    def groups(self, T, ptr, idx):
        n = len(ptr) - 1
        grp = np.zeros(max(int(ptr[-1]), 1), np.int32)
        cost = np.zeros(n)
        ng = np.zeros(n, np.int32)
        big = np.zeros(n, np.int32)
        lib().pc_groups(_p(self.gdist), self.N, float(T), n, _p(ptr), _p(idx), _p(grp), _p(cost), _p(ng), _p(big))
        return grp, cost, ng, big

    def match_by_groups(self, ptr, idx, grp, rows_per_batch=200_000):
        '''Exact matching of each group on its own. -> (parity (n,), total weight (n,)).'''
        n = len(ptr) - 1
        blk = np.repeat(np.arange(n, dtype=np.int64), np.diff(ptr))
        tot = len(blk)
        key = blk * 4096 + grp[:tot]
        u, row = np.unique(key, return_inverse=True)
        rblk = u // 4096
        par = np.zeros(n, np.int64)
        wt = np.zeros(n)
        m = self.G.matching
        order = np.argsort(row, kind="stable")
        row_s, node_s = row[order], idx[:tot][order]
        bounds = np.searchsorted(row_s, np.arange(0, len(u) + rows_per_batch, rows_per_batch))
        for a in range(len(bounds) - 1):
            lo, hi = bounds[a], bounds[a + 1]
            if hi <= lo:
                continue
            r0 = a * rows_per_batch
            nr = min(rows_per_batch, len(u) - r0)
            dense = np.zeros((nr, self.N), np.uint8)
            dense[row_s[lo:hi] - r0, node_s[lo:hi]] = 1
            p_, w_ = m.decode_batch(dense, return_weights=True)
            par += np.bincount(rblk[r0:r0 + nr], weights=p_[:, 0], minlength=n).astype(np.int64)
            wt += np.bincount(rblk[r0:r0 + nr], weights=w_, minlength=n)
        return (par & 1).astype(np.uint8), wt


_GS = {}


def gsetup(d, p):
    k = (d, p)
    if k not in _GS:
        Z = C.setup(d, p)
        _GS[k] = GCore(Z["core"])
    return _GS[k]


def referee(ws, ps):
    bw, bp = ws[0].copy(), ps[0].copy()
    for w, p_ in zip(ws[1:], ps[1:]):
        better = w < bw - C.TOL
        bw = np.where(better, w, bw)
        bp = np.where(better, p_, bp)
    return bw, bp


def worker(args):
    d, p, seed, n, sp = args
    gc = gsetup(d, p)
    ch = C.Chunk(d, p, seed, n)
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
        r = ch.decide(C.D("FULL", sp, CAP, NCOPY, "F"))
        mask[idx] |= (r["best_p"] != o).astype(np.int64) << BIT["FULL"]
        mask[idx] |= (r["runs"][0].pred != o).astype(np.int64) << BIT["FULL_n1"]
        kw = dict(C.STYLE_KW[sp])
        gc.set_key("est")
        for i, tm in enumerate(TMULT):
            T = tm * G.wbar
            wg, pg, wx, px = [], [], [], []
            ot = {name: np.zeros(m, bool) for name, _ in C.CLOCKS}
            for j in range(NCOPY):
                jk = dict(kw)
                if j > 0:
                    jk.update(jitter_eps=C.JITTER, jitter_seed=j)
                rr = gc.run(ptr, ix, cap=CAP, group_T=T, **jk)
                px_, wx_ = ch.core.finish(rr)                      # leftover matched in one piece
                grp, cost, ng, big = gc.groups(T, rr["rptr"], rr["ridx"])
                fa = rr["flags_after"]
                pgj, wgj = px_.copy(), wx_.copy()
                big_ = np.flatnonzero(fa > CAP)                    # these are matched by groups
                if len(big_):
                    sp_, si_ = C.sub_csr(rr["rptr"], rr["ridx"], big_)
                    g2, c2, _, _ = gc.groups(T, sp_, si_)
                    par, w = gc.match_by_groups(sp_, si_, g2)
                    pgj[big_] = par ^ rr["pre_par"][big_]
                    wgj[big_] = w + rr["pre_w"][big_]
                cost_eff = np.where(fa > CAP, cost, C.PAIR[np.minimum(fa, 399)])
                for name, f in C.CLOCKS:
                    t = rr["cycles"] * (1e9 / f) + C.MATCH_NS_CAP10 * cost_eff / C.PAIRINGS[10] * (250e6 / f)
                    ot[name] |= t > C.WINDOW_NS + 1e-6
                wg.append(wgj), pg.append(pgj), wx.append(wx_), px.append(px_)
                if j == 0:
                    t = f"T{i}/"
                    out[t + "handed_over_untouched"] = int((rr["cycles"] == 0).sum())
                    out[t + "left_above_14"] = int(len(big_))
                    out[t + "grouped_weight_eq_onepiece_among_left_above_14"] = int(
                        (np.abs(wgj[big_] - wx_[big_]) <= C.TOL).sum())
                    out[t + "grouped_answer_eq_onepiece_among_left_above_14"] = int((pgj[big_] == px_[big_]).sum())
                    out[t + "grouped_weight_eq_mwpm"] = int((np.abs(wgj - ch.mww[idx]) <= C.TOL).sum())
                    out[t + "onepiece_weight_eq_mwpm"] = int((np.abs(wx_ - ch.mww[idx]) <= C.TOL).sum())
                    out[t + "h_flags_left"] = PP.sparse_hist(fa)
                    out[t + "h_groups"] = PP.sparse_hist(ng)
                    out[t + "h_largest_group"] = PP.sparse_hist(big)
                    out[t + "h_cycles"] = PP.sparse_hist(rr["cycles"])
                    out[t + "cost_sum"] = float(cost_eff.sum())
                    out[t + "cost_max"] = float(cost_eff.max())
                    out[t + "steps"] = rr["steps"].sum(0).astype(np.int64)
            bw, bp = referee(wg, pg)
            mask[idx] |= (bp != o).astype(np.int64) << BIT[f"G{i}"]
            mask[idx] |= (pg[0] != o).astype(np.int64) << BIT[f"G{i}_n1"]
            out[f"T{i}/team_weight_eq_mwpm"] = int((np.abs(bw - ch.mww[idx]) <= C.TOL).sum())
            bw, bp = referee(wx, px)
            mask[idx] |= (bp != o).astype(np.int64) << BIT[f"X{i}"]
            mask[idx] |= (px[0] != o).astype(np.int64) << BIT[f"X{i}_n1"]
            for name, _ in C.CLOCKS:
                out[f"T{i}/over_time_team/{name}"] = int(ot[name].sum())
        gc.set_key("group")
    out["patterns"] = PP.sparse_hist(mask[mask != 0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, default=11)
    ap.add_argument("-p", type=float, default=1e-3)
    ap.add_argument("--minutes", type=float, default=40)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=20000)
    ap.add_argument("--max-chunks", type=int, default=None)
    ap.add_argument("--single-pass", default=None)
    a = ap.parse_args()
    os.makedirs(path.join(C.ART, "groups"), exist_ok=True)
    fn = path.join(C.ART, "groups", f"d{a.d}_p{a.p:g}.json")
    if path.exists(fn):
        print("groups exists, skipping")
        return
    sp = a.single_pass or json.load(open(path.join(C.ART, "partA_choice.json")))["chosen_style"]
    gc = gsetup(a.d, a.p)
    acc, nch, reason, secs = pool_run(
        worker, lambda i: (a.d, a.p, PP.stable_seed("P11", "groups", a.d, a.p, i), a.chunk, sp), a.minutes,
        a.workers, lambda acc: PP.pattern_errors(acc["patterns"], 0) >= a.target, a.max_chunks)
    out = {"d": a.d, "p": a.p, "shots": int(acc["n"]), "stopped_by": reason, "seconds": round(secs, 1),
           "single_pass": sp, "names": NAMES, "budget_pairings": BUDGET,
           "T_in_typical_edge_weights": list(TMULT), "typical_edge_weight": float(gc.G.wbar),
           "errors": {k: PP.pattern_errors(acc["patterns"], BIT[k]) for k in NAMES}}
    for k, v in acc.items():
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        elif k != "n":
            out[k] = float(v) if isinstance(v, float) else int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    print(f"groups d{a.d} p{a.p:g}: {out['shots']:,} blocks in {secs:.0f}s ({reason}) errors {out['errors']}", flush=True)


if __name__ == "__main__":
    main()
