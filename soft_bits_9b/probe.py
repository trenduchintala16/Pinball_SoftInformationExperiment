"""Timing probe (no results kept): seconds per chunk for one worker call."""
import sys, time, numpy as np, sweep9b as S
d, q = int(sys.argv[1]), float(sys.argv[2]); n = int(sys.argv[3])
S.setup(d, q, [0.0, 0.5, 0.85]); t = time.time(); S._matchers(); t1 = time.time()
import cProfile, pstats
pr = cProfile.Profile(); pr.enable(); i, c = S.worker({"i": 0, "n": n, "seed": 1, "control": False}); pr.disable()
print(f"d={d} q={q}: build {t1 - t:.1f}s, {1e3 * (time.time() - t1) / n:.2f} ms/shot")
pstats.Stats(pr).sort_stats("cumulative").print_stats(14)
