'''
Phase 10, A4 latency: mean predecoding latency of upstream Promatch per bucket (k = number of injected
faults), from the upstream bucket runs used in A3 (cache/phase10/up_d*_p1e-4). Blocks with more than 10
flags only; 4 ns per cycle. Shows why the probability-weighted mean (about 41 ns on upstream's serial clock,
25 ns on its 4-pipeline clock) does not reach the paper's 68.2 / 70.0 ns: the per-bucket mean passes
through 68 to 70 ns only for buckets that carry almost no probability.
Writes artifacts/phase10/gates/a4_latency_by_bucket.json.
'''
import glob
import json
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
out = {}
for d in (11, 13):
    folder = path.join(REPO, "cache", "phase10", f"up_d{d}_p1e-4")
    prob = {}
    for fn in sorted(glob.glob(path.join(folder, "buckets_seed*.txt"))):
        for line in open(fn):
            t = line.split()
            if len(t) >= 2:
                prob[int(t[0])] = float(t[1])
    S = {}
    for fn in sorted(glob.glob(path.join(folder, "shots_seed*.txt"))):
        with open(fn) as f:
            for line in f:
                if not line.endswith("\n"):
                    continue
                parts = line.split("|")
                if len(parts) != 3:
                    continue
                t = parts[0].split()
                k, hw, cyc, cycp = int(t[0]), int(t[1]), int(t[3]), int(t[4])
                if hw <= 10:
                    continue
                a = S.setdefault(k, [0, 0, 0])
                a[0] += 1
                a[1] += cyc
                a[2] += cycp
    ks = sorted(S)
    rows = [{"k": k, "probability_of_bucket": prob.get(k), "blocks_above_10_flags": S[k][0],
             "mean_ns_serial_clock": 4 * S[k][1] / S[k][0], "mean_ns_parallel_clock": 4 * S[k][2] / S[k][0]}
            for k in ks]
    ser = np.array([r["mean_ns_serial_clock"] for r in rows])
    par = np.array([r["mean_ns_parallel_clock"] for r in rows])
    target = 68.2 if d == 11 else 70.0
    out[f"d{d}"] = {"paper_mean_ns": target, "by_bucket": rows,
                    "first_k_with_serial_mean_at_or_above_paper": int(ks[int(np.argmax(ser >= target))]) if (ser >= target).any() else None,
                    "first_k_with_parallel_mean_at_or_above_paper": int(ks[int(np.argmax(par >= target))]) if (par >= target).any() else None,
                    "unweighted_mean_over_all_simulated_buckets_serial": float(ser.mean()),
                    "unweighted_mean_over_all_simulated_buckets_parallel": float(par.mean()),
                    "k_range": [ks[0], ks[-1]]}
    for r in rows:
        if r["probability_of_bucket"] is not None and r["k"] in (out[f"d{d}"]["first_k_with_serial_mean_at_or_above_paper"],
                                                              out[f"d{d}"]["first_k_with_parallel_mean_at_or_above_paper"]):
            pass
json.dump(out, open(path.join(REPO, "artifacts", "phase10", "gates", "a4_latency_by_bucket.json"), "w"), indent=1)
for d, v in out.items():
    print(d, {k: v[k] for k in v if k != "by_bucket"})
    for r in v["by_bucket"]:
        print("  ", r["k"], r["probability_of_bucket"], r["blocks_above_10_flags"], round(r["mean_ns_serial_clock"], 1), round(r["mean_ns_parallel_clock"], 1))
