'''
Phase 2, Part A: autopsy of Pinball's wrong windows.

For every wrong window (all syndromes cleared, is_logical_error true)
under upstream-equivalent DetailedPinball, every primitive firing is
audited against the sampled DEM errors touching its consumed detector
sites:

- a firing is MISMATCHED if those errors' classes are not the class the
  primitive is designed for (timelike -> pure_meas/timelike_benign,
  space_bulk -> spacelike, space_edge -> boundary, spacetime ->
  spacetime, hook -> hook); untouched firings count as mismatched
  ("unattributed": the pattern was assembled by earlier clears);
- a firing INVOLVES A MISREAD if any PURE_MEAS error touches its
  consumed sites;
- wrong windows are attributed to the primitive types with mismatched
  firings, and within each, the share where a misread was involved.

Additionally, for the edge primitive, the confidence-of-misread of the
consumed flag's readout is histogrammed separately for matched (boundary
-caused) and mismatched edge firings, at f_hard in {0, 0.3, 0.6}, over
all windows (capped per worker) -- this decides whether an edge gate can
work at all.

Usage: python3 wrong_window_census.py            # full grid
Outputs JSON per (d, p) into ../artifacts/wrong_census/.
'''

import argparse
import json
import pickle
import time
from collections import Counter
from math import floor
from multiprocessing import Pool
from os import cpu_count, makedirs, path
import sys

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '../')))

import numpy as np

from src import utils
from src.ground_truth import (build_ground_truth, CLASS_NAMES, PURE_MEAS,
                              TIMELIKE_BENIGN, SPACELIKE, BOUNDARY,
                              SPACETIME, HOOK)
from src.instrumented_detail import DetailedPinball
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))

F_HARDS = [0.0, 0.3, 0.6]
CONF_BINS = np.concatenate(([0.0], np.logspace(-14, np.log10(0.5), 29),
                            [0.51]))

EXPECTED = {
    "timelike": {PURE_MEAS, TIMELIKE_BENIGN},
    "space_bulk": {SPACELIKE},
    "space_edge": {BOUNDARY},
    "spacetime": {SPACETIME},
    "hook": {HOOK},
}

# shots per (d, p): sized for ~300 wrong windows where phase-1 rates
# allow, else capped (see RESULTS.md)
DEFAULT_SHOTS = {
    (3, 2e-4): 2_000_000, (3, 5e-4): 400_000, (3, 1e-3): 100_000,
    (5, 2e-4): 30_000_000, (5, 5e-4): 8_000_000, (5, 1e-3): 1_000_000,
    (7, 2e-4): 30_000_000, (7, 5e-4): 40_000_000, (7, 1e-3): 25_000_000,
}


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
    dec = DetailedPinball(d, R)

    n_windows = 0
    n_wrong = 0
    n_forwarded = 0
    # window-level attribution
    wrong_with_mismatch = Counter()           # ptype -> windows
    wrong_with_mismatch_misread = Counter()   # ptype -> windows (misread)
    wrong_any_misread = 0
    wrong_mismatch_sets = Counter()           # sorted mismatched ptypes
    # firing-level, in wrong windows only
    mism_firings = Counter()
    mism_firings_misread = Counter()
    # edge confidence histograms over ALL windows (capped)
    edge_hist = {fi: {"matched": np.zeros(len(CONF_BINS) - 1, dtype=np.int64),
                      "mismatched": np.zeros(len(CONF_BINS) - 1,
                                             dtype=np.int64)}
                 for fi in range(len(F_HARDS))}
    edge_sampled = 0
    EDGE_CAP = 30000  # edge firings audited per worker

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

            dec.reset_log()
            corrections, batch_complex = dec.decode_batch(window)
            if batch_complex:
                n_forwarded += 1
                continue

            wrong = dec.is_logical_error(None, corrections, bool(obs[s][0]))
            audit_edge = edge_sampled < EDGE_CAP and dec.firings
            if not wrong and not audit_edge:
                continue

            fired_ids = set(np.flatnonzero(errs[s]))
            misread = gt.misread_measurements(fired_ids)
            confs = None
            if audit_edge or wrong:
                confs = [sample_confidences(rng, d, num_syn, misread, mu,
                                            f_hard=fh)[0]
                         for fh in F_HARDS]

            # --- edge audit over all (capped) windows ---
            if audit_edge:
                for ptype, consumed, _ in dec.firings:
                    if ptype != "space_edge":
                        continue
                    (r, a), = consumed
                    if r >= d:
                        continue  # final data-derived round: no readout
                    touching = gt.errors_touching(fired_ids, consumed)
                    classes = {gt.err_class[e] for e in touching}
                    ok = classes <= EXPECTED[ptype] and bool(classes)
                    key = "matched" if ok else "mismatched"
                    for fi in range(len(F_HARDS)):
                        c = confs[fi][r, a]
                        b = np.searchsorted(CONF_BINS, c, side="right") - 1
                        edge_hist[fi][key][min(b, len(CONF_BINS) - 2)] += 1
                    edge_sampled += 1

            if not wrong:
                continue
            n_wrong += 1

            # --- wrong-window autopsy ---
            mismatched_types = set()
            misread_types = set()
            for ptype, consumed, _ in dec.firings:
                touching = gt.errors_touching(fired_ids, consumed)
                classes = {gt.err_class[e] for e in touching}
                mismatch = not classes or not (classes <= EXPECTED[ptype])
                inv_misread = any(gt.err_class[e] == PURE_MEAS
                                  for e in touching)
                if mismatch:
                    mism_firings[ptype] += 1
                    mismatched_types.add(ptype)
                    if inv_misread:
                        mism_firings_misread[ptype] += 1
                        misread_types.add(ptype)
            for t in mismatched_types:
                wrong_with_mismatch[t] += 1
            for t in misread_types:
                wrong_with_mismatch_misread[t] += 1
            if misread_types:
                wrong_any_misread += 1
            wrong_mismatch_sets["+".join(sorted(mismatched_types))
                                or "none"] += 1

    return (n_windows, n_wrong, n_forwarded, wrong_with_mismatch,
            wrong_with_mismatch_misread, wrong_any_misread,
            wrong_mismatch_sets, mism_firings, mism_firings_misread,
            {fi: {k: v for k, v in h.items()} for fi, h in edge_hist.items()})


def run_point(d, p, num_shots, num_threads, outdir):
    t0 = time.time()
    build_ground_truth(d, d)

    per = floor(num_shots / num_threads)
    ss = np.random.SeedSequence(abs(hash(("wwc", d, p))) % (2 ** 32))
    seeds = ss.generate_state(num_threads)
    thread_args = [Args(d, p, per + (num_shots % num_threads
                                     if t == num_threads - 1 else 0),
                        int(seeds[t]))
                   for t in range(num_threads)]

    with Pool(num_threads) as pool:
        results = pool.map(sim, thread_args)

    n_windows = sum(r[0] for r in results)
    n_wrong = sum(r[1] for r in results)
    n_fwd = sum(r[2] for r in results)
    agg = [Counter() for _ in range(5)]
    wrong_any_misread = sum(r[5] for r in results)
    for r in results:
        agg[0].update(r[3])
        agg[1].update(r[4])
        agg[2].update(r[6])
        agg[3].update(r[7])
        agg[4].update(r[8])
    hist = {fi: {"matched": np.zeros(len(CONF_BINS) - 1, dtype=np.int64),
                 "mismatched": np.zeros(len(CONF_BINS) - 1, dtype=np.int64)}
            for fi in range(len(F_HARDS))}
    for r in results:
        for fi, h in r[9].items():
            hist[fi]["matched"] += h["matched"]
            hist[fi]["mismatched"] += h["mismatched"]

    runtime = time.time() - t0
    out = {
        "distance": d, "error_rate": p, "num_shots": n_windows,
        "runtime_seconds": round(runtime, 1),
        "n_wrong": n_wrong,
        "wrong_rate": n_wrong / n_windows,
        "forwarded_rate": n_fwd / n_windows,
        "wrong_windows_with_mismatched_primitive": dict(agg[0]),
        "wrong_windows_with_misread_involved": dict(agg[1]),
        "wrong_windows_any_misread": wrong_any_misread,
        "wrong_mismatch_sets": dict(agg[2].most_common()),
        "mismatched_firings": dict(agg[3]),
        "mismatched_firings_with_misread": dict(agg[4]),
        "f_hards": F_HARDS,
        "conf_bins": CONF_BINS.tolist(),
        "edge_conf_hist": {str(F_HARDS[fi]):
                           {k: v.tolist() for k, v in hist[fi].items()}
                           for fi in range(len(F_HARDS))},
    }
    makedirs(outdir, exist_ok=True)
    with open(path.join(outdir, f"d={d}_e={p:.4f}.json"), "w") as f:
        json.dump(out, f, indent=2)

    share = (wrong_any_misread / n_wrong) if n_wrong else 0.0
    print(f"d={d} p={p}: shots={n_windows}, {runtime:.0f}s | wrong={n_wrong}"
          f" | misread involved in {100*share:.1f}% of wrong windows")
    print(f"   windows w/ mismatched primitive: {dict(agg[0])}")
    print(f"   ...of which misread-involved:    {dict(agg[1])}")
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-d", "--distances", nargs="*", type=int,
                        default=[3, 5, 7])
    parser.add_argument("-e", "--error_rates", nargs="*", type=float,
                        default=[2e-4, 5e-4, 1e-3])
    parser.add_argument("-n", "--num_shots", type=int, default=None,
                        help="override the per-point defaults")
    parser.add_argument("-o", "--output_dir",
                        default=path.join(REPO_ROOT, "artifacts",
                                          "wrong_census"))
    args = parser.parse_args()

    num_threads = cpu_count() - 1
    print(f"cpu_count() = {cpu_count()}, using {num_threads} workers")
    t0 = time.time()
    for d in args.distances:
        for p in args.error_rates:
            shots = args.num_shots or DEFAULT_SHOTS.get((d, p), 1_000_000)
            run_point(d, p, shots, num_threads, args.output_dir)
    print(f"\nTotal wrong-window census runtime: {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
