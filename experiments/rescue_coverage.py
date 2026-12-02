'''
Phase 2, Part B: coverage/accuracy sweep of PinballSoftRescue.

For each (d, p), each f_hard and each rescue threshold, on identical
samples: coverage (paper definition), L1 accuracy, wrong-window rate,
bandwidth reduction vs no predecoder (defined as 1 / forwarded_fraction,
i.e. assuming a forwarded window costs full syndrome transmission and a
locally resolved one costs none), rescues fired, and the fraction of
rescues whose hypothesized misread was real per ground truth.

Efficiency: the standard Pinball pass is run once per shot; stage R is
re-run per (f_hard, threshold) on a copy of the cheap residual.

Usage: python3 rescue_coverage.py                # full grid
Outputs JSON per (d, p) into ../artifacts/rescue/.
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
from src.predecoders_rescue import PinballSoftRescue
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))

F_HARDS = [0.0, 0.3, 0.6]
# rescue fires when conf-of-misread > threshold; 0.5 disables stage R
# (conf <= 0.5 almost surely), 0 fires on any borderline whiff
THRESHOLDS = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5]

DEFAULT_SHOTS = {5: 500_000, 7: 500_000, 9: 300_000, 11: 200_000,
                 15: 100_000}


class Args:
    def __init__(self, distance, error_rate, num_shots, seed):
        self.distance = distance
        self.error_rate = error_rate
        self.num_shots = num_shots
        self.seed = seed


def sim(args: Args):
    d = args.distance
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    nf, nt = len(F_HARDS), len(THRESHOLDS)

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

    base = PinballSoftRescue(d, R, rescue_threshold=1.0)  # standard pass
    rescuers = [[PinballSoftRescue(d, R, rescue_threshold=t)
                 for t in THRESHOLDS] for _ in F_HARDS]

    n_windows = 0
    n_complex = np.zeros((nf, nt), dtype=np.int64)
    n_wrong = np.zeros((nf, nt), dtype=np.int64)
    n_rescues = np.zeros((nf, nt), dtype=np.int64)
    n_rescues_true = np.zeros((nf, nt), dtype=np.int64)
    n_complex_base = 0
    n_wrong_base = 0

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

            # one standard pass, shared by every (f_hard, threshold)
            base_corr, base_cx = base.decode_batch(window)  # mutates window
            base_wrong = (not base_cx) and \
                base.is_logical_error(None, base_corr, obs_flip)
            n_complex_base += bool(base_cx)
            n_wrong_base += base_wrong

            if not base_cx:
                # no residual: rescue can change nothing
                if base_wrong:
                    n_wrong += 1  # adds to every (f_hard, threshold) cell
                continue

            fired_ids = np.flatnonzero(errs[s])
            misread = gt.misread_measurements(fired_ids)

            for fi, fh in enumerate(F_HARDS):
                conf, _ = sample_confidences(rng, d, num_syn, misread, mu,
                                             f_hard=fh)
                for ti, dec in enumerate(rescuers[fi]):
                    resid = window.copy()
                    corr = base_corr.copy()
                    dec.set_confidences(conf)
                    dec.reset_log()
                    dec._stage_r(resid, corr)
                    for shape, sites, hyps, _ in dec.rescues:
                        n_rescues[fi, ti] += 1
                        if any((a, t) in misread for (a, t) in hyps):
                            n_rescues_true[fi, ti] += 1
                    if np.any(resid):
                        n_complex[fi, ti] += 1
                    elif dec.is_logical_error(None, corr, obs_flip):
                        n_wrong[fi, ti] += 1

    return (n_windows, n_complex_base, n_wrong_base, n_complex, n_wrong,
            n_rescues, n_rescues_true)


def run_point(d, p, num_shots, num_threads, outdir):
    t0 = time.time()
    build_ground_truth(d, d)

    per = floor(num_shots / num_threads)
    ss = np.random.SeedSequence(abs(hash(("rescue", d, p))) % (2 ** 32))
    seeds = ss.generate_state(num_threads)
    thread_args = [Args(d, p, per + (num_shots % num_threads
                                     if t == num_threads - 1 else 0),
                        int(seeds[t]))
                   for t in range(num_threads)]

    with Pool(num_threads) as pool:
        results = pool.map(sim, thread_args)

    n = sum(r[0] for r in results)
    cx_base = sum(r[1] for r in results)
    wr_base = sum(r[2] for r in results)
    cx = np.sum([r[3] for r in results], axis=0)
    wr = np.sum([r[4] for r in results], axis=0)
    rs = np.sum([r[5] for r in results], axis=0)
    rs_true = np.sum([r[6] for r in results], axis=0)
    runtime = time.time() - t0

    def stats(n_complex, n_wrong):
        simple = n - n_complex
        cov = 100.0 * simple / n
        acc = 100.0 * (1 - n_wrong / max(simple, 1))
        bw = n / max(n_complex, 1)  # bandwidth reduction vs no predecoder
        return cov, acc, n_wrong / n, bw

    cov0, acc0, wrate0, bw0 = stats(cx_base, wr_base)
    out = {
        "distance": d, "error_rate": p, "num_shots": int(n),
        "runtime_seconds": round(runtime, 1),
        "f_hards": F_HARDS, "thresholds": THRESHOLDS,
        "upstream": {"coverage_pct": cov0, "l1_accuracy_pct": acc0,
                     "wrong_rate": wrate0, "bandwidth_reduction": bw0,
                     "n_wrong": int(wr_base), "n_complex": int(cx_base)},
        "rescue": {},
    }
    for fi, fh in enumerate(F_HARDS):
        rows = []
        for ti, t in enumerate(THRESHOLDS):
            cov, acc, wrate, bw = stats(int(cx[fi, ti]), int(wr[fi, ti]))
            rows.append({
                "threshold": t, "coverage_pct": cov, "l1_accuracy_pct": acc,
                "wrong_rate": wrate, "bandwidth_reduction": bw,
                "n_wrong": int(wr[fi, ti]), "n_complex": int(cx[fi, ti]),
                "rescues_per_window": float(rs[fi, ti]) / n,
                "rescue_true_frac": (float(rs_true[fi, ti]) /
                                     max(float(rs[fi, ti]), 1.0)),
            })
        out["rescue"][str(fh)] = rows

    makedirs(outdir, exist_ok=True)
    with open(path.join(outdir, f"d={d}_e={p:.4f}.json"), "w") as f:
        json.dump(out, f, indent=2)

    best = max(out["rescue"]["0.0"][1:-1],
               key=lambda r: r["coverage_pct"]
               if r["wrong_rate"] <= max(wrate0 * 1.1, wrate0 + 2 / n)
               else -1)
    print(f"d={d} p={p}: shots={n}, {runtime:.0f}s | upstream cov "
          f"{cov0:.2f}% acc {acc0:.4f}% wrong {wr_base} bw {bw0:.2f}x")
    print(f"   f_hard=0 best-safe t={best['threshold']}: cov "
          f"{best['coverage_pct']:.2f}% wrong {best['n_wrong']} bw "
          f"{best['bandwidth_reduction']:.2f}x, rescues/win "
          f"{best['rescues_per_window']:.4f} "
          f"(true {100*best['rescue_true_frac']:.1f}%)")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--distances", nargs="*", type=int,
                        default=[5, 7, 9, 11, 15])
    parser.add_argument("-e", "--error_rates", nargs="*", type=float,
                        default=[5e-4, 1e-3, 2e-3])
    parser.add_argument("-n", "--num_shots", type=int, default=None)
    parser.add_argument("-o", "--output_dir",
                        default=path.join(REPO_ROOT, "artifacts", "rescue"))
    args = parser.parse_args()

    num_threads = cpu_count() - 1
    print(f"cpu_count() = {cpu_count()}, using {num_threads} workers; "
          f"f_hard {F_HARDS}, thresholds {THRESHOLDS}")
    t0 = time.time()
    for d in args.distances:
        for p in args.error_rates:
            shots = args.num_shots or DEFAULT_SHOTS[d]
            run_point(d, p, shots, num_threads, args.output_dir)
    print(f"\nTotal rescue sweep runtime: {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
