'''Shared chunk pool and statistics for the phase 10 runners that came after pm_run.py.'''

import time
import zlib
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context

import numpy as np


def stable_seed(*parts):
    return zlib.crc32(repr(parts).encode()) & 0x7FFFFFFF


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


def merge(acc, new):
    '''dict of: ints / arrays (summed), {"v","c"} sparse histograms, lists of arrays under key "rec".'''
    if acc is None:
        acc = {}
    for k, v in new.items():
        if isinstance(v, dict) and "v" in v and "c" in v:
            acc[k] = merge_sparse(acc.get(k), v)
        elif k == "rec":
            acc.setdefault(k, []).append(v)
        elif k.endswith("_max"):
            acc[k] = max(acc.get(k, 0), v)
        else:
            acc[k] = acc.get(k, 0) + v
    return acc


def pool_run(worker, make_args, minutes, workers, done_fn=None, max_chunks=None):
    '''Run worker(make_args(i)) for i = 0, 1, ... until done_fn(acc) is true, the deadline passes or
    max_chunks is reached. Returns (acc, n_chunks, reason, seconds).'''
    t0 = time.time()
    acc = None
    i = 0
    ndone = 0
    ctx = get_context("fork")

    def more():
        if time.time() - t0 > minutes * 60:
            return False
        if max_chunks is not None and i >= max_chunks:
            return False
        if acc is not None and done_fn is not None and done_fn(acc):
            return False
        return True

    with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        pending = set()
        while True:
            while len(pending) < 2 * workers and more():
                pending.add(ex.submit(worker, make_args(i)))
                i += 1
            if not pending:
                break
            fin, pending = wait(pending, return_when=FIRST_COMPLETED)
            for f in fin:
                acc = merge(acc, f.result())
                ndone += 1
            if not more():
                for f in list(pending):
                    if f.cancel():
                        pending.discard(f)
    if time.time() - t0 > minutes * 60:
        reason = "deadline"
    elif max_chunks is not None and i >= max_chunks:
        reason = "max_chunks"
    else:
        reason = "target"
    return acc, ndone, reason, time.time() - t0


# -- paired statistics from joint error patterns ----------------------------------------------------------

def pattern_errors(pat, bit):
    v, c = np.asarray(pat["v"]), np.asarray(pat["c"])
    return int(c[((v >> bit) & 1) == 1].sum())


def paired(pat, bit_a, bit_b, n, reps=2000, seed=1):
    '''Decoder a against decoder b on the same shots. Returns errors, discordant counts and 95% intervals
    from a paired bootstrap over shots (done exactly, by resampling the counts of the joint patterns).'''
    v, c = np.asarray(pat["v"], dtype=np.int64), np.asarray(pat["c"], dtype=np.int64)
    ea = ((v >> bit_a) & 1) == 1
    eb = ((v >> bit_b) & 1) == 1
    A, B = int(c[ea].sum()), int(c[eb].sum())
    only_a, only_b = int(c[ea & ~eb].sum()), int(c[eb & ~ea].sum())
    rng = np.random.default_rng(seed)
    # multinomial over (patterns..., no error at all); Poisson counts are the same to first order in 1/n
    boot = rng.poisson(c[None, :].astype(float), size=(reps, len(c)))
    a = boot[:, ea].sum(1)
    b = boot[:, eb].sum(1)
    ex = a - b
    ratio = a / np.maximum(b, 1)
    q = lambda x: [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]
    return {"errors": A, "errors_ref": B, "excess": A - B, "excess_ci95": q(ex),
            "ratio": (A / B) if B else None, "ratio_ci95": q(ratio) if B else None,
            "a_wrong_ref_right": only_a, "a_right_ref_wrong": only_b,
            "rate": A / n, "rate_ref": B / n, "shots": int(n)}


def hist_stats(h, total=None):
    '''mean / percentiles / max of a sparse histogram. If total is given, the histogram is padded with
    zeros (value 0) up to that many entries.'''
    v, c = np.asarray(h["v"], dtype=np.int64), np.asarray(h["c"], dtype=np.int64)
    if total is not None and total > c.sum():
        v = np.concatenate([[0], v])
        c = np.concatenate([[total - c.sum()], c])
        o = np.argsort(v, kind="stable")
        v, c = v[o], c[o]
    n = c.sum()
    if n == 0:
        return {"n": 0}
    cum = np.cumsum(c)

    def pct(q):
        return int(v[np.searchsorted(cum, q * n, side="left")])
    return {"n": int(n), "mean": float((v * c).sum() / n), "p50": pct(0.5), "p99": pct(0.99),
            "p9999": pct(0.9999), "max": int(v.max())}


def count_above(h, thr):
    v, c = np.asarray(h["v"], dtype=np.int64), np.asarray(h["c"], dtype=np.int64)
    return int(c[v > thr].sum())
