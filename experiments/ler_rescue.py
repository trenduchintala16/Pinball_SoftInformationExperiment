'''
Phase 2, Part B end-to-end check: logical error rate of Pinball+MWPM vs
PinballSoftRescue+MWPM on paired samples. Rescue is only acceptable if
LER does not get worse.

Usage:
    python3 ler_rescue.py -d 3 5 7 -e 0.0005 0.001 -t 0.01 --f_hard 0.0
Outputs JSON per (d, p, f_hard) into ../artifacts/ler_rescue/.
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
import pymatching

from src import utils
from src.ground_truth import build_ground_truth
from src.predecoders import Pinball
from src.predecoders_rescue import PinballSoftRescue
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))


class Args:
    def __init__(self, distance, error_rate, num_shots, threshold, f_hard,
                 seed):
        self.distance = distance
        self.error_rate = error_rate
        self.num_shots = num_shots
        self.threshold = threshold
        self.f_hard = f_hard
        self.seed = seed


def sim(args: Args):
    d = args.distance
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)

    circuit = utils.generate_stim_circuit(distance=d,
                                          error_rate=args.error_rate,
                                          num_rounds=d)
    dem = circuit.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=args.seed)
    mwpm = pymatching.Matching(dem)
    rng = np.random.default_rng(args.seed + 1)
    mu = mu_for_error_rate(args.error_rate)

    with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        d2s = pickle.load(f)
    gt = build_ground_truth(d, d)

    hard = Pinball(d, R)
    resc = PinballSoftRescue(d, R, rescue_threshold=args.threshold)

    n_windows = n_zero = 0
    err_hard = err_resc = err_mwpm = 0
    l1_hard = l1_resc = 0
    rescued_windows = 0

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
                n_zero += 1
                l1_hard += 1
                l1_resc += 1
                continue
            obs_flip = bool(obs[s][0])

            mwpm_pred = None

            def l2():
                nonlocal mwpm_pred
                if mwpm_pred is None:
                    mwpm_pred = bool(mwpm.decode(det[s])[0])
                return mwpm_pred

            if l2() != obs_flip:
                err_mwpm += 1

            corr, cx = hard.decode_batch(window.copy())
            if cx:
                if l2() != obs_flip:
                    err_hard += 1
            else:
                l1_hard += 1
                if hard.is_logical_error(None, corr, obs_flip):
                    err_hard += 1

            misread = gt.misread_measurements(np.flatnonzero(errs[s]))
            conf, _ = sample_confidences(rng, d, num_syn, misread, mu,
                                         f_hard=args.f_hard)
            resc.set_confidences(conf)
            resc.reset_log()
            corr, cx = resc.decode_batch(window.copy())
            if resc.rescues:
                rescued_windows += 1
            if cx:
                if l2() != obs_flip:
                    err_resc += 1
            else:
                l1_resc += 1
                if resc.is_logical_error(None, corr, obs_flip):
                    err_resc += 1

    return (n_windows, err_hard, err_resc, err_mwpm, l1_hard, l1_resc,
            rescued_windows)


def run_point(d, p, num_shots, threshold, f_hard, num_threads, outdir):
    t0 = time.time()
    build_ground_truth(d, d)

    per = floor(num_shots / num_threads)
    ss = np.random.SeedSequence(abs(hash(("lrsc", d, p, f_hard))) % (2 ** 32))
    seeds = ss.generate_state(num_threads)
    thread_args = [Args(d, p, per + (num_shots % num_threads
                                     if t == num_threads - 1 else 0),
                        threshold, f_hard, int(seeds[t]))
                   for t in range(num_threads)]

    with Pool(num_threads) as pool:
        results = pool.map(sim, thread_args)

    tot = [sum(r[i] for r in results) for i in range(7)]
    n, e_h, e_r, e_m, l1_h, l1_r, resc_w = tot
    runtime = time.time() - t0

    out = {
        "distance": d, "error_rate": p, "threshold": threshold,
        "f_hard": f_hard, "num_shots": n,
        "runtime_seconds": round(runtime, 1),
        "ler_pinball_mwpm": e_h / n, "ler_rescue_mwpm": e_r / n,
        "ler_mwpm_only": e_m / n,
        "errors_pinball": e_h, "errors_rescue": e_r, "errors_mwpm": e_m,
        "coverage_pinball_pct": 100.0 * l1_h / n,
        "coverage_rescue_pct": 100.0 * l1_r / n,
        "rescued_window_frac": resc_w / n,
    }
    makedirs(outdir, exist_ok=True)
    with open(path.join(outdir, f"d={d}_e={p:.4f}_fh={f_hard}.json"),
              "w") as f:
        json.dump(out, f, indent=2)

    print(f"d={d} p={p} t={threshold} fh={f_hard}: shots={n}, {runtime:.0f}s"
          f" | LER Pinball={out['ler_pinball_mwpm']:.3e} ({e_h}), "
          f"Rescue={out['ler_rescue_mwpm']:.3e} ({e_r}), "
          f"MWPM={out['ler_mwpm_only']:.3e} ({e_m}) | coverage "
          f"{out['coverage_pinball_pct']:.2f}% -> "
          f"{out['coverage_rescue_pct']:.2f}%")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--distances", nargs="*", type=int,
                        default=[3, 5, 7])
    parser.add_argument("-e", "--error_rates", nargs="*", type=float,
                        default=[5e-4, 1e-3])
    parser.add_argument("-n", "--num_shots", type=int, default=1_000_000)
    parser.add_argument("-t", "--threshold", type=float, required=True)
    parser.add_argument("--f_hard", type=float, default=0.0)
    parser.add_argument("-o", "--output_dir",
                        default=path.join(REPO_ROOT, "artifacts",
                                          "ler_rescue"))
    args = parser.parse_args()

    num_threads = cpu_count() - 1
    print(f"cpu_count() = {cpu_count()}, using {num_threads} workers")
    t0 = time.time()
    for d in args.distances:
        for p in args.error_rates:
            run_point(d, p, args.num_shots, args.threshold, args.f_hard,
                      num_threads, args.output_dir)
    print(f"\nTotal rescue-LER runtime: {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
