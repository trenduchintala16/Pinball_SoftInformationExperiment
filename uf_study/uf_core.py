'''
Phase 12: the mesh-style union-find decoder (uf_study/core/uf_core.cpp) bound to the phase 10/11 graph.

Graph, block sampling and MWPM are those of phases 10 and 11, imported unchanged
(promatch_study.pm_graph.get_setup("our", d, p): SI1000 memory-X, X-check detectors, blocks of d rounds
sampled from the error model, MWPM = PyMatching on that graph).

A configuration is (V1 growth order, V2 edge lengths):
  order   "a" all growing clusters at once; "b" smallest growing cluster first, strictly one at a time (ties:
          lowest vertex number); "c" smallest first with ties served together (all growing clusters that
          share the fewest vertices grow in the same step). "b" is the definition written down before the
          run; "c" was added after the first test (see RESULTS.md, Phase 12, deviations).
  lengths "eq" equal (2 units per edge: one step is half an edge)
          "q2", "q3", "q4" weights rounded to b bits: q = max(1, round(w / step)), step = largest weight /
                (2^b - 1) (the phase 11 Part D3 rule, boundary edges included); edge length 2 q units
          "full" the same with 16 bits (reference)
Every configuration gives two answers per block (V3): "peel" and "match" (PyMatching on each cluster's
flags; clusters of one or two flags are answered from tables that PyMatching itself filled).
'''

import ctypes as C
import os
import subprocess
import sys
from os import path

import numpy as np

HERE = path.dirname(path.abspath(__file__))
REPO = path.abspath(path.join(HERE, ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
from promatch_study import pm_graph, pm_core   # noqa: E402

SRC = path.join(HERE, "core", "uf_core.cpp")
LIB = path.join(HERE, "core", "libuf.so")
CACHE = path.join(REPO, "cache", "phase12")
ART = os.environ.get("P12_ART") or path.join(REPO, "artifacts", "phase12")   # P12_ART: dry runs only

ORDERS = ("a", "b", "c")
MODE = {"a": 0, "b": 1, "c": 2}
LENGTHS = ("eq", "q2", "q3", "q4", "full")
CORR = ("peel", "match")
CONFIGS = [(o, l) for o in ORDERS for l in LENGTHS]
NAMES = ["mwpm"] + [f"{o}_{l}_{c}" for o, l in CONFIGS for c in CORR]     # bit order of the error patterns
# added during the run (see RESULTS.md, Phase 12, deviations): exact matching inside a cluster only when the
# cluster has at most MATCH_CAP flags (135,135 pairings, the phase 11 matcher), peeling for larger clusters
MATCH_CAP = 14
NAMES_CAP = [f"a_{l}_cap{MATCH_CAP}" for l in LENGTHS]
BITS = {"eq": 0, "q2": 2, "q3": 3, "q4": 4, "full": 16}
CNT_NAMES = {0: "clusters_joined", 1: "vertices_claimed", 2: "vertex_races", 3: "three_at_one_vertex",
             4: "three_or_more_clusters_into_one", 5: "blocks_with_vertex_race",
             6: "blocks_with_three_at_one_vertex", 7: "blocks_with_three_or_more_into_one",
             8: "meetings_inside_a_link", 9: "steps_with_a_completion", 10: "clusters",
             11: "clusters_at_boundary", 12: "clusters_with_two_or_more_boundary_links",
             13: "links_completed", 15: "steps_max", 16: "steps_sum"}


def build(force=False):
    if force or not path.exists(LIB) or os.stat(LIB).st_mtime < os.stat(SRC).st_mtime:
        tmp = LIB + f".{os.getpid()}.tmp"
        subprocess.check_call(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", "-o", tmp, SRC])
        os.replace(tmp, LIB)
    return LIB


_lib = None


def lib():
    global _lib
    if _lib is None:
        _lib = C.CDLL(build())
        _lib.uf_graph_new.restype = C.c_void_p
        _lib.uf_graph_new.argtypes = [C.c_int32, C.c_int32, C.c_void_p, C.c_void_p, C.c_void_p, C.c_int32,
                                      C.c_void_p, C.c_void_p]
        _lib.uf_decode.restype = C.c_int64
        _lib.uf_decode.argtypes = [C.c_void_p, C.c_void_p, C.c_int32, C.c_int32, C.c_int64] + [C.c_void_p] * 21
        _lib.uf_rows_dense.argtypes = [C.c_int64, C.c_void_p, C.c_void_p, C.c_int32, C.c_void_p]
        _lib.uf_hist_sizes.argtypes = [C.c_void_p]
    return _lib


def _p(a):
    return None if a is None else a.ctypes.data_as(C.c_void_p)


def quantize(w, wmax, bits):
    '''phase 11 Part D3: integer in 1 .. 2^b - 1.'''
    step = wmax / (2 ** bits - 1)
    return np.maximum(1, np.rint(w / step)).astype(np.int64)


class UF:
    '''One decoding graph (a pm_graph.PGraph) bound to the compiled decoder.'''

    def __init__(self, G, tables=True, tag=None):
        self.G = G
        self.N = N = G.N
        self.bn = np.flatnonzero(np.isfinite(G.bw)).astype(np.int32)
        self.EI, self.NB = len(G.eu), len(self.bn)
        self.E = self.EI + self.NB
        self.w = np.concatenate([G.ew, G.bw[self.bn]])                  # edge weights, boundary edges last
        self.par = np.concatenate([G.epar, G.bpar[self.bn]]).astype(np.uint8)
        self._keep = [np.ascontiguousarray(G.eu.astype(np.int32)), np.ascontiguousarray(G.ev.astype(np.int32)),
                      np.ascontiguousarray(G.epar.astype(np.uint8)), np.ascontiguousarray(self.bn),
                      np.ascontiguousarray(G.bpar[self.bn].astype(np.uint8))]
        k = self._keep
        self.h = lib().uf_graph_new(N, self.EI, _p(k[0]), _p(k[1]), _p(k[2]), self.NB, _p(k[3]), _p(k[4]))
        hs = np.zeros(6, np.int32)
        lib().uf_hist_sizes(_p(hs))
        self.hs = [int(x) for x in hs]
        self.wmax, self.wmin = float(self.w.max()), float(self.w.min())
        self.len = {}
        self.q = {}
        for name, b in BITS.items():
            q = np.ones(self.E, np.int64) if b == 0 else quantize(self.w, self.wmax, b)
            self.q[name] = q
            self.len[name] = np.ascontiguousarray((2 * q).astype(np.int32))
        self.T1 = self.T2 = None
        if tables:
            self.T1, self.T2 = self._tables(tag)

    def _tables(self, tag):
        '''PyMatching's answer for every syndrome of one flag (T1) and of two flags (T2).'''
        N = self.N
        fn = path.join(CACHE, f"pairs_{tag}.npz") if tag else None
        if fn and path.exists(fn):
            z = np.load(fn)
            return np.ascontiguousarray(z["T1"]), np.ascontiguousarray(z["T2"])
        m = self.G.matching
        T1 = np.ascontiguousarray(m.decode_batch(np.eye(N, dtype=np.uint8))[:, 0].astype(np.uint8))
        T2 = np.zeros((N, N), np.uint8)
        eye = np.eye(N, dtype=np.uint8)
        for u in range(N):
            s = eye.copy()
            s[:, u] ^= 1
            T2[u] = m.decode_batch(s)[:, 0]          # row u, column u: empty syndrome -> 0
        assert np.array_equal(T2, T2.T)
        T2 = np.ascontiguousarray(T2)
        if fn:
            os.makedirs(CACHE, exist_ok=True)
            tmp = fn + f".{os.getpid()}.tmp.npz"
            np.savez_compressed(tmp, T1=T1, T2=T2)
            os.replace(tmp, fn)
        return T1, T2

    def decode(self, fptr, fidx, order="a", lengths="eq", stats=False, match=True, use_tables=True,
               len_override=None, per_block=False):
        '''-> dict: peel (n,), invalid, and with match: match_partial (n,), rows (block, ptr, flags, hash);
        with stats: histograms and counters; with per_block: pairings, largest cluster, steps per block.'''
        n = len(fptr) - 1
        tot = int(fptr[-1])
        ln = self.len[lengths] if len_override is None else np.ascontiguousarray(len_override.astype(np.int32))
        o = {"peel": np.zeros(n, np.uint8)}
        pm = np.zeros(n, np.uint8) if match else None
        rb = np.zeros(tot + 1, np.int64) if match else None
        rp = np.zeros(tot + 2, np.int64) if match else None
        rf = np.zeros(tot + 1, np.int32) if match else None
        rh = np.zeros(tot + 1, np.uint64) if match else None
        rpe = np.zeros(tot + 1, np.uint8) if match else None
        nrows = np.zeros(1, np.int64)
        H = [np.zeros(s, np.int64) for s in self.hs] if stats else [None] * 6
        want_pb = per_block or stats
        pb = np.zeros(n, np.float64) if want_pb else None
        fm = np.zeros(n, np.int32) if want_pb else None
        sb = np.zeros(n, np.int32) if want_pb else None
        T1 = self.T1 if (match and use_tables) else None
        T2 = self.T2 if (match and use_tables) else None
        inv = lib().uf_decode(self.h, _p(ln), MODE[order], (1 if stats else 0) | (2 if match else 0),
                              n, _p(fptr), _p(fidx), _p(o["peel"]), _p(pm), _p(T1), _p(T2), _p(rb), _p(rp), _p(rf),
                              _p(rh), _p(nrows), _p(H[0]), _p(H[1]), _p(H[2]), _p(H[3]), _p(H[4]), _p(H[5]),
                              _p(pb), _p(fm), _p(sb), _p(rpe))
        o["invalid"] = int(inv)
        if match:
            k = int(nrows[0])
            o["match_partial"] = pm
            o["rows"] = (rb[:k], rp[:k + 1], rf[:int(rp[k])], rh[:k], rpe[:k])
        if stats:
            o["h_steps"], o["h_clusters"], o["h_flags_per_cluster"], o["h_diameter"], o["h_vertices"] = H[:5]
            o["counters"] = H[5]
        if want_pb:
            o["pairings"], o["largest_cluster"], o["steps"] = pb, fm, sb
        return o

    def rows_dense(self, ptr, flags):
        k = len(ptr) - 1
        out = np.zeros((k, self.N), np.uint8)
        if k:
            lib().uf_rows_dense(k, _p(np.ascontiguousarray(ptr)), _p(np.ascontiguousarray(flags)), self.N, _p(out))
        return out

    def finish_match(self, outs, n, cap=None):
        '''Exact matching inside the clusters for several configurations at once: the rows of all of them are
        pooled, equal rows are decoded once by PyMatching, and each configuration's answer is the XOR of its
        table answers and its rows. -> list of (n,) uint8, and the number of rows PyMatching decoded.
        With cap, each o in outs also gets o["capped"]: the same, except that a cluster with more than cap
        flags keeps its peeling answer (a matcher that cannot take more than cap flags).'''
        hs = [o["rows"][3] for o in outs]
        allh = np.concatenate(hs) if hs else np.zeros(0, np.uint64)
        if len(allh) == 0:
            if cap is not None:
                for o in outs:
                    o["capped"] = o["match_partial"].copy()
            return [o["match_partial"].copy() for o in outs], 0
        uh, first, inv = np.unique(allh, return_index=True, return_inverse=True)
        # CSR of the unique rows, taken from wherever each was first seen
        lens = np.concatenate([np.diff(o["rows"][1]) for o in outs])
        offs = np.concatenate([o["rows"][1][:-1] + off for o, off in zip(outs, np.cumsum([0] + [len(o["rows"][2]) for o in outs[:-1]]))])
        flags = np.concatenate([o["rows"][2] for o in outs])
        ul = lens[first]
        uptr = np.zeros(len(uh) + 1, np.int64)
        np.cumsum(ul, out=uptr[1:])
        take = np.repeat(offs[first], ul) + (np.arange(uptr[-1]) - np.repeat(uptr[:-1], ul))
        dense = self.rows_dense(uptr, flags[take].astype(np.int32))
        pr = self.G.matching.decode_batch(dense)[:, 0].astype(np.int64)
        res = []
        pos = 0
        for o in outs:
            k = len(o["rows"][0])
            x = pr[inv[pos:pos + k]]
            pos += k
            par = (np.bincount(o["rows"][0], weights=x, minlength=n).astype(np.int64) & 1).astype(np.uint8)
            res.append(o["match_partial"] ^ par)
            if cap is not None:
                xc = np.where(np.diff(o["rows"][1]) > cap, o["rows"][4].astype(np.int64), x)
                parc = (np.bincount(o["rows"][0], weights=xc, minlength=n).astype(np.int64) & 1).astype(np.uint8)
                o["capped"] = o["match_partial"] ^ parc
        return res, len(uh)


_S = {}


def setup(d, p, tables=True):
    '''-> dict with the phase 10 Setup S (graph, sampler, MWPM) and the bound decoder.'''
    k = (d, p)
    if k not in _S:
        S = pm_graph.get_setup("our", d, p)
        _S[k] = {"S": S, "G": S.G, "uf": UF(S.G, tables=tables, tag=f"our_d{d}_p{p:.6f}"), "d": d, "p": p}
    return _S[k]


def sample_chunk(Z, seed, n):
    '''n blocks: flags (CSR), true outcome, MWPM answer. Same calls as promatch_combined.pc_common.Chunk.'''
    S = Z["S"]
    flags, obs, _ = S.sample(S.sampler(seed), n)
    mw = Z["G"].matching.decode_batch(flags)[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    return flags, obs, mw, fptr, fidx
