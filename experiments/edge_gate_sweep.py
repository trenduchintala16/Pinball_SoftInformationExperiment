'''
Phase 2, Part A follow-up: confidence gate on the EDGE primitive.

The edge primitive fires on a single isolated flag. Part A's autopsy
shows misreads are involved in a large share of mismatched edge firings,
and the flag-confidence histograms separate, so this sweep gates the
edge primitive: it fires on a flag at detector site (r, a), r < d, only
if the flag's readout looks confident, |z[r, a]| > z_threshold (the
final, data-derived detector round is never gated). Everything else is
upstream Pinball (DetailedPinball, pytest-verified equivalent).

Reports coverage, L1 accuracy and wrong-window rate per (d, p, f_hard,
z_threshold) on identical samples and identical analog readouts.

Usage: python3 edge_gate_sweep.py
Outputs JSON per (d, p) into ../artifacts/edge_gate/.
'''

import argparse
import json
import pickle
import time
from math import floor
from multiprocessing import Pool
from os import cpu_count, makedirs, path
import sys

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '../')))

import numpy as np

from src import utils
from src.ground_truth import build_ground_truth
from src.instrumented_detail import DetailedPinball
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))

F_HARDS = [0.0, 0.3, 0.6]
Z_THRESHOLDS = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]

DEFAULT_SHOTS = {3: 400_000, 5: 1_000_000, 7: 2_000_000}


class Args:
    def __init__(self, distance, error_rate, num_shots, primitive, seed):
        self.distance = distance
        self.error_rate = error_rate
        self.num_shots = num_shots
        self.primitive = primitive  # "edge" or "bulk"
        self.seed = seed


def sim(args: Args):
    d = args.distance
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    nf, nt = len(F_HARDS), len(Z_THRESHOLDS)

    circuit = utils.generate_stim_circuit(distance=d,
                                          error_rate=args.error_rate,
                                          num_rounds=d)
    dem = circuit.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=args.seed)
    rng = np.random.default_rng(args.seed + 1)
    mu = mu_for_error_rate(args.error_rate)

    with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        d2s = pickle.load(f)
    gt = build_ground_truth(d, d)

    kw = ("edge_z_threshold" if args.primitive == "edge"
          else "bulk_z_threshold")
    decoders = [[DetailedPinball(d, R, **{kw: z})
                 for z in Z_THRESHOLDS] for _ in F_HARDS]

    n_windows = 0
    n_complex = np.zeros((nf, nt), dtype=np.int64)
    n_wrong = np.zeros((nf, nt), dtype=np.int64)

    chunk = max(64, min(2000, 20_000_000 // max(gt.num_errors, 1)))
    remaining = args.num_shots
    while remaining > 0:
        n = min(chunk, remaining)
        remaining -= n
        det, obs, errs = sampler.sample(shots=n, return_errors=True)
        syn = utils.generate_syndromes_array(det, d2s, d, R).reshape(n, R, -1)

        for s in range(n):
            n_windows += 1
            window = syn[s]
            if not np.any(window):
                continue
            obs_flip = bool(obs[s][0])
            misread = gt.misread_measurements(np.flatnonzero(errs[s]))

            for fi, fh in enumerate(F_HARDS):
                _, absz = sample_confidences(rng, d, num_syn, misread, mu,
                                             f_hard=fh)
                for ti, dec in enumerate(decoders[fi]):
                    dec.set_absz(absz)
                    dec.reset_log()
                    corr, cx = dec.decode_batch(window.copy())
                    if cx:
                        n_complex[fi, ti] += 1
                    elif dec.is_logical_error(None, corr, obs_flip):
                        n_wrong[fi, ti] += 1

    return n_windows, n_complex, n_wrong


def run_point(d, p, num_shots, primitive, num_threads, outdir):
    t0 = time.time()
    build_ground_truth(d, d)

    per = floor(num_shots / num_threads)
    ss = np.random.SeedSequence(abs(hash((primitive, d, p))) % (2 ** 32))
    seeds = ss.generate_state(num_threads)
    thread_args = [Args(d, p, per + (num_shots % num_threads
                                     if t == num_threads - 1 else 0),
                        primitive, int(seeds[t]))
                   for t in range(num_threads)]

    with Pool(num_threads) as pool:
        results = pool.map(sim, thread_args)

    n = sum(r[0] for r in results)
    cx = np.sum([r[1] for r in results], axis=0)
    wr = np.sum([r[2] for r in results], axis=0)
    runtime = time.time() - t0

    out = {"distance": d, "error_rate": p, "num_shots": int(n),
           "primitive": primitive,
           "runtime_seconds": round(runtime, 1),
           "f_hards": F_HARDS, "z_thresholds": Z_THRESHOLDS, "rescue": {}}
    for fi, fh in enumerate(F_HARDS):
        simple = n - cx[fi]
        out["rescue"][str(fh)] = {
            "coverage_pct": (100.0 * simple / n).tolist(),
            "l1_accuracy_pct": (100.0 * (1 - wr[fi] /
                                         np.maximum(simple, 1))).tolist(),
            "wrong_rate": (wr[fi] / n).tolist(),
            "n_wrong": wr[fi].tolist(), "n_complex": cx[fi].tolist(),
        }

    makedirs(outdir, exist_ok=True)
    with open(path.join(outdir, f"d={d}_e={p:.4f}.json"), "w") as f:
        json.dump(out, f, indent=2)

    r0 = out["rescue"]["0.0"]
    print(f"d={d} p={p} [{primitive}]: shots={n}, {runtime:.0f}s | z=0: cov "
          f"{r0['coverage_pct'][0]:.2f}% wrong {r0['n_wrong'][0]}")
    for fi, fh in enumerate(F_HARDS):
        rr = out["rescue"][str(fh)]
        wbest = min(range(len(Z_THRESHOLDS)),
                    key=lambda i: (rr['n_wrong'][i]
                                   if r0['coverage_pct'][0] -
                                   rr['coverage_pct'][i] <= 2.0 else 1 << 60))
        print(f"   f_hard={fh}: best z={Z_THRESHOLDS[wbest]}: cov "
              f"{rr['coverage_pct'][wbest]:.2f}% wrong {rr['n_wrong'][wbest]}"
              f" (from {r0['n_wrong'][0] if fi == 0 else rr['n_wrong'][0]})")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--distances", nargs="*", type=int,
                        default=[3, 5, 7])
    parser.add_argument("-e", "--error_rates", nargs="*", type=float,
                        default=[5e-4, 1e-3])
    parser.add_argument("-n", "--num_shots", type=int, default=None)
    parser.add_argument("--primitive", choices=["edge", "bulk"],
                        default="edge")
    parser.add_argument("-o", "--output_dir", default=None)
    args = parser.parse_args()
    if args.output_dir is None:
        args.output_dir = path.join(REPO_ROOT, "artifacts",
                                    f"{args.primitive}_gate")

    num_threads = cpu_count() - 1
    print(f"cpu_count() = {cpu_count()}, using {num_threads} workers")
    t0 = time.time()
    for d in args.distances:
        for p in args.error_rates:
            shots = args.num_shots or DEFAULT_SHOTS[d]
            run_point(d, p, shots, args.primitive, num_threads,
                      args.output_dir)
    print(f"\nTotal edge-gate sweep runtime: {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
