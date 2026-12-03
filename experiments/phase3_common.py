'''
Shared machinery for the phase-3 experiment scripts.

- Worker count: at most half the machine (standing compute rule for this
  shared host): N = cpu_count()//2 - 1 unless PHASE3_WORKERS is set.
  run_phase3.sh also runs everything under `nice`.
- Stable seeds: zlib.crc32 of a descriptive key (phase 2 used Python
  hash() of tuples, which is salted per process for strings and so not
  reproducible across runs).
- Atomic JSON writes: temp file + os.replace.
- run_chunks(): a process pool over numbered chunks, with an optional
  wall-clock deadline (no new chunks are started after it), a periodic
  checkpoint of the merged raw counts plus the set of finished chunk ids,
  and resume from that checkpoint.
'''

import json
import os
import sys
import time
import traceback
import zlib
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
from os import path

import numpy as np

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
sys.path.insert(0, REPO_ROOT)

# PHASE3_ART redirects every phase-3 input/output (used by smoke tests so
# they never touch, or leave a best_u.json in, the real artifacts tree)
ART = os.environ.get("PHASE3_ART") or path.join(REPO_ROOT, "artifacts",
                                                "phase3")
_T0 = time.time()


def n_workers():
    env = os.environ.get("PHASE3_WORKERS")
    if env:
        return max(1, int(env))
    return max(1, (os.cpu_count() or 2) // 2 - 1)


def stable_seed(*parts):
    return zlib.crc32(repr(parts).encode()) & 0x7FFFFFFF


def log(msg):
    ts = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts} +{time.time() - _T0:7.0f}s] {msg}", flush=True)


def atomic_write_json(fn, obj):
    os.makedirs(path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp.{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=_jsonable)
    os.replace(tmp, fn)


def _jsonable(x):
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x))


def load_json(fn):
    with open(fn) as f:
        return json.load(f)


# -- counts: dict name -> np.ndarray (int64 or float64) -------------------

def merge_counts(acc, new):
    '''Sum arrays elementwise; concatenate lists (keys starting with
    "_" hold lists of per-event records; keys ending "_max" merge by
    elementwise maximum).'''
    if acc is None:
        return {k: (list(v) if k.startswith("_") else np.array(v, copy=True))
                for k, v in new.items()}
    for k, v in new.items():
        if k.startswith("_"):
            acc[k] = acc[k] + list(v)
        elif k.endswith("_max"):
            acc[k] = np.maximum(acc[k], v)   # maxima merge by max, not sum
        else:
            acc[k] = acc[k] + v
    return acc


def counts_to_json(c):
    return {k: (v if k.startswith("_") else np.asarray(v).tolist())
            for k, v in c.items()}


def counts_from_json(j):
    return {k: (v if k.startswith("_") else np.array(v))
            for k, v in j.items()}


def wilson_upper(k, n, z=1.96):
    '''Upper 95% bound on a rate (Wilson; for k=0 this is ~3.8/n; the
    rule-of-three 3/n is also reported where relevant).'''
    if n == 0:
        return float("nan")
    ph = k / n
    den = 1 + z * z / n
    centre = ph + z * z / (2 * n)
    half = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n))
    return float((centre + half) / den)


def run_chunks(worker, make_args, n_chunks, ckpt_file, meta,
               deadline_s=None, ckpt_every_s=300, label="",
               on_first_wave=None):
    '''
    Run worker(make_args(i)) for chunk ids 0..n_chunks-1 not yet done,
    merging returned count dicts. Resumes from ckpt_file if present (and
    its meta matches). Returns (counts, done_ids, stopped_by_deadline,
    overrides).

    on_first_wave(elapsed_s, n_done, counts) may return a dict of
    overrides passed to make_args for all later chunks (used for grid
    pruning); the overrides are recorded in the checkpoint.
    '''
    counts, done, overrides = None, set(), {}
    if ckpt_file and path.exists(ckpt_file):
        ck = load_json(ckpt_file)
        if ck.get("meta") == meta:
            counts = counts_from_json(ck["counts"]) if ck["counts"] else None
            done = set(ck["done"])
            overrides = ck.get("overrides", {})
            log(f"{label}: resuming, {len(done)}/{n_chunks} chunks done")
        else:
            log(f"{label}: checkpoint meta mismatch, starting fresh")

    def checkpoint():
        if ckpt_file:
            atomic_write_json(ckpt_file, {
                "meta": meta, "done": sorted(done), "overrides": overrides,
                "counts": counts_to_json(counts) if counts else None,
                "partial": True})

    todo = iter([i for i in range(n_chunks) if i not in done])
    N = n_workers()
    t_start = time.time()
    last_ck = time.time()
    stopped = False
    first_wave_done = bool(done)
    n_new = 0
    ctx = get_context("fork")
    with ProcessPoolExecutor(max_workers=N, mp_context=ctx) as ex:
        pending = {}

        def submit_next():
            nonlocal stopped
            if deadline_s is not None and time.time() - t_start > deadline_s:
                stopped = True
                return False
            i = next(todo, None)
            if i is None:
                return False
            pending[ex.submit(worker, make_args(i, **overrides))] = i
            return True

        for _ in range(2 * N):
            if not submit_next():
                break
        while pending:
            fin, _ = wait(list(pending), return_when=FIRST_COMPLETED)
            for fut in fin:
                i = pending.pop(fut)
                res = fut.result()  # worker exceptions propagate
                counts = merge_counts(counts, res)
                done.add(i)
                n_new += 1
                if (not first_wave_done and on_first_wave is not None
                        and n_new >= N):
                    first_wave_done = True
                    ov = on_first_wave(time.time() - t_start, n_new, counts)
                    if ov:
                        overrides.update(ov)
                        log(f"{label}: overrides {ov}")
                submit_next()
            if time.time() - last_ck > ckpt_every_s:
                checkpoint()
                last_ck = time.time()
                log(f"{label}: {len(done)}/{n_chunks} chunks")
    checkpoint()
    return counts, done, stopped, overrides


def guarded(fn, *a, **kw):
    '''Run one experiment point; log and swallow its exception so the
    remaining points still run. Returns True on success.'''
    try:
        fn(*a, **kw)
        return True
    except Exception:
        log("POINT FAILED:\n" + traceback.format_exc())
        return False


# -- per-process caches (workers are forked; each builds once) ------------

_CACHE = {}


def get_setup(d, p, num_rounds=None):
    '''(circuit DEM, d2s map, ground truth, pattern tables) for a standard
    d-round window, cached per process.'''
    import pickle
    from src import utils
    from src.ground_truth import build_ground_truth
    from src.predecoders_unknown import get_tables
    key = ("std", d, p)
    if key not in _CACHE:
        circ = utils.generate_stim_circuit(distance=d, error_rate=p,
                                           num_rounds=d)
        dem = circ.detector_error_model(decompose_errors=True)
        with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                            "detectors_to_syndromes_map.pkl"), "rb") as f:
            d2s = pickle.load(f)
        _CACHE[key] = (dem, d2s, build_ground_truth(d, d), get_tables(d))
    return _CACHE[key]


def sample_windows(d, p, seed, n):
    '''Sample n standard windows: (syn (n,R,ns), obs, errs).'''
    from src import utils
    dem, d2s, gt, tables = get_setup(d, p)
    sampler = dem.compile_sampler(seed=seed)
    det, obs, errs = sampler.sample(shots=n, return_errors=True)
    syn = utils.generate_syndromes_array(det, d2s, d, d + 1)
    return syn.reshape(n, d + 1, -1), obs, errs, det


def chunk_plan(num_shots, target_chunks):
    size = max(100, -(-num_shots // max(1, target_chunks)))
    n = -(-num_shots // size)
    return size, n


def chunk_shots(i, size, n_chunks, total):
    return size if i < n_chunks - 1 else total - size * (n_chunks - 1)
