'''ctypes wrapper around promatch_study/core/promatch_core.cpp (built by build_core()).'''

import ctypes as C
import os
import subprocess
from os import path

import numpy as np

HERE = path.dirname(path.abspath(__file__))
SRC = path.join(HERE, "core", "promatch_core.cpp")
LIB = path.join(HERE, "core", "libpromatch.so")

STEP_NAMES = ("1", "2.1", "2.2", "3", "4.1", "4.2")
VARIANTS = {"full": 0, "no_stranded_rule": 1, "no_rescan": 2, "no_early_stop": 3}
ST = {k: i for i, k in enumerate(
    ("sing0", "sing0_h", "s4new", "s4new_h", "s3_h", "s4_h", "block_h", "stuck", "cap", "flags_h",
     "deepest", "edges0"))}


def build_core(force=False):
    if force or not path.exists(LIB) or os.stat(LIB).st_mtime < os.stat(SRC).st_mtime:
        tmp = LIB + f".{os.getpid()}.tmp"
        subprocess.check_call(["g++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", "-o", tmp, SRC])
        os.replace(tmp, LIB)
    return LIB


class Opts(C.Structure):
    _fields_ = [("cap", C.c_int32), ("boundary_mode", C.c_int32), ("variant", C.c_int32),
                ("xmode", C.c_int32), ("adaptive_cap", C.c_int32), ("use_feature", C.c_int32),
                ("step3_multi", C.c_int32), ("max_scans", C.c_int32), ("jitter_eps", C.c_double),
                ("jitter_seed", C.c_uint64)]


_lib = None


def lib():
    global _lib
    if _lib is None:
        _lib = C.CDLL(build_core())
        _lib.pm_graph_new.restype = C.c_void_p
        _lib.pm_graph_new.argtypes = [C.c_int32] + [C.c_void_p] * 13
        _lib.pm_graph_set_key.argtypes = [C.c_void_p, C.c_void_p]
        _lib.pm_run.argtypes = [C.c_void_p, C.POINTER(Opts), C.c_int64] + [C.c_void_p] * 23
        _lib.pm_run_upstream.argtypes = [C.c_void_p, C.POINTER(Opts), C.c_int64] + [C.c_void_p] * 17
        _lib.pm_nstat.restype = C.c_int
    return _lib


def _p(a):
    return None if a is None else a.ctypes.data_as(C.c_void_p)


def flags_to_csr(flags):
    '''bool (n, N) -> (fptr int64 (n+1), fidx int32) with ascending node ids per shot.'''
    rows, cols = np.nonzero(flags)
    cnt = np.bincount(rows, minlength=flags.shape[0])
    fptr = np.zeros(flags.shape[0] + 1, dtype=np.int64)
    np.cumsum(cnt, out=fptr[1:])
    return fptr, cols.astype(np.int32)


def csr_to_dense(ptr, idx, N):
    n = len(ptr) - 1
    out = np.zeros((n, N), dtype=np.uint8)
    rows = np.repeat(np.arange(n), np.diff(ptr))
    out[rows, idx[:len(rows)]] = 1
    return out


class Core:
    '''One decoding graph bound to the compiled routines. `G` is a pm_graph.PGraph.'''

    def __init__(self, G, key="group"):
        self.G = G
        self.N = G.N
        self._keep = [np.ascontiguousarray(x) for x in (
            G.nptr.astype(np.int32), G.nidx.astype(np.int32), G.nw.astype(np.float64),
            G.np_.astype(np.float64), G.npar.astype(np.uint8), G.bw.astype(np.float64),
            G.bp.astype(np.float64), G.bpar.astype(np.uint8), G.pw.astype(np.float32),
            G.ppar.astype(np.uint8), G.key(key).astype(np.float32), G.phop.astype(np.uint8),
            G.feat.astype(np.float64))]
        self.h = lib().pm_graph_new(G.N, *[_p(a) for a in self._keep])
        self._keys = {key: self._keep[10]}
        self.nstat = lib().pm_nstat()

    def set_key(self, key):
        if key not in self._keys:
            self._keys[key] = np.ascontiguousarray(self.G.key(key).astype(np.float32))
        lib().pm_graph_set_key(self.h, _p(self._keys[key]))

    def run(self, fptr, fidx, cap=10, boundary_mode=1, variant="full", extra=None, xmode=0,
            jitter_eps=0.0, jitter_seed=0, max_scans=1_000_000):
        '''extra = (xptr int64, xu int32, xv int32, xw float64, xpar uint8) per-shot extra edges.'''
        n = len(fptr) - 1
        tot = int(fptr[-1])
        o = Opts(cap, boundary_mode, VARIANTS[variant], xmode if extra is not None else 0, 0, 0, 0,
                 max_scans, jitter_eps, jitter_seed)
        r = {"flags_after": np.zeros(n, np.int32), "cycles": np.zeros(n, np.int64),
             "cyc_up": np.zeros(n, np.int64), "cyc_par": np.zeros(n, np.int64),
             "scans": np.zeros(n, np.int32), "steps": np.zeros((n, 6), np.uint16),
             "pre_par": np.zeros(n, np.uint8), "pre_w": np.zeros(n, np.float64),
             "b_used": np.zeros(n, np.uint8), "stats": np.zeros((n, self.nstat), np.int32),
             "rptr": np.zeros(n + 1, np.int64), "ridx": np.zeros(tot + 1, np.int32),
             "mptr": np.zeros(n + 1, np.int64), "mu": np.zeros(tot + 1, np.int32),
             "mv": np.zeros(tot + 1, np.int32), "mstep": np.zeros(tot + 1, np.uint8)}
        ex = extra if extra is not None else (None,) * 5
        lib().pm_run(self.h, C.byref(o), n, _p(fptr), _p(fidx), *[_p(a) for a in ex],
                     *[_p(r[k]) for k in ("flags_after", "cycles", "cyc_up", "cyc_par", "scans", "steps",
                                          "pre_par", "pre_w", "b_used", "stats", "rptr", "ridx", "mptr",
                                          "mu", "mv", "mstep")])
        return r

    def run_upstream(self, fptr, fidx, cap=10, adaptive_cap=1, use_feature=1, step3_multi=1,
                     max_scans=100_000):
        n = len(fptr) - 1
        tot = int(fptr[-1])
        o = Opts(cap, 1, 0, 0, adaptive_cap, use_feature, step3_multi, max_scans, 0.0, 0)
        r = {"flags_after": np.zeros(n, np.int32), "cyc_up": np.zeros(n, np.int64),
             "cyc_par": np.zeros(n, np.int64), "rounds": np.zeros(n, np.int32),
             "reached": np.zeros((n, 6), np.uint8), "pre_par": np.zeros(n, np.uint8),
             "pre_w": np.zeros(n, np.float64), "b_used": np.zeros(n, np.uint8),
             "final_cap": np.zeros(n, np.int32), "rptr": np.zeros(n + 1, np.int64),
             "ridx": np.zeros(tot + 1, np.int32), "mptr": np.zeros(n + 1, np.int64),
             "mu": np.zeros(tot + 1, np.int32), "mv": np.zeros(tot + 1, np.int32),
             "mstep": np.zeros(tot + 1, np.uint8)}
        lib().pm_run_upstream(self.h, C.byref(o), n, _p(fptr), _p(fidx),
                              *[_p(r[k]) for k in ("flags_after", "cyc_up", "cyc_par", "rounds", "reached",
                                                   "pre_par", "pre_w", "b_used", "final_cap", "rptr",
                                                   "ridx", "mptr", "mu", "mv", "mstep")])
        return r

    # -- exact matcher on the leftover flags, and the full pipeline ------------------------------------

    def finish(self, r, engaged=None):
        '''Exact matcher (PyMatching on the same sub-graph) on the leftover flags of the shots in
        `engaged` (bool mask; default all). Returns (pred uint8 (n,), total_weight float64 (n,)); entries
        of shots not in `engaged` are left at 0 / nan.'''
        n = len(r["rptr"]) - 1
        if engaged is None:
            engaged = np.ones(n, bool)
        pred = np.zeros(n, np.uint8)
        wt = np.full(n, np.nan)
        idx = np.flatnonzero(engaged)
        if len(idx) == 0:
            return pred, wt
        cnt = np.diff(r["rptr"])[idx]
        dense = np.zeros((len(idx), self.N), dtype=np.uint8)
        starts = r["rptr"][idx]
        rows = np.repeat(np.arange(len(idx)), cnt)
        take = (np.repeat(starts, cnt) + (np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)))
        dense[rows, r["ridx"][take]] = 1
        p, w = self.G.matching.decode_batch(dense, return_weights=True)
        pred[idx] = p[:, 0] ^ r["pre_par"][idx]
        wt[idx] = w + r["pre_w"][idx]
        return pred, wt
