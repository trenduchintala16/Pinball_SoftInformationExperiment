"""Phase 9 shared helpers: paths, atomic JSON, logging."""
import json, os, sys, time
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ART = os.environ.get("PHASE9_ART") or os.path.join(ROOT, "artifacts", "phase9")
CACHE = os.environ.get("PHASE9_CACHE") or os.path.join(ROOT, "cache", "phase9")   # per-shot arrays (gitignored)
for p in (os.path.join(ROOT, "real_soft"), ROOT):
    if p not in sys.path: sys.path.insert(0, p)

def _conv(o):
    if isinstance(o, (np.floating, np.integer, np.bool_)): return o.item()
    if isinstance(o, np.ndarray): return o.tolist()
    raise TypeError(type(o))

def atomic_json(fn, obj):
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = fn + f".tmp.{os.getpid()}"
    with open(tmp, "w") as f: json.dump(obj, f, indent=1, default=_conv)
    os.replace(tmp, fn)

def atomic_npz(fn, **arrays):
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = fn + f".tmp.{os.getpid()}.npz"
    np.savez_compressed(tmp, **arrays); os.replace(tmp, fn)

def log(*a):
    print(time.strftime("[%H:%M:%S]"), *a, flush=True)
