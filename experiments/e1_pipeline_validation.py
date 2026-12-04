'''
Phase 4, E1: measurement-level pipeline validation at scale.

(a) Perfect readout: m2d detectors and observables equal Stim's detector
    sampler on the readout-noise-free circuit, seed for seed (d = 7, 11;
    many seeds).
(b) Drop-in check: T1 = infinity, no excitation, symmetric Gaussian noise
    calibrated to 5p, boxcar D0. Upstream Pinball coverage and wrong-window
    rate vs the phase-2 DEM pipeline (dem.compile_sampler), d = 7 (1M
    shots) and d = 11 (300k), p = 1e-3. Pass criterion: coverage
    |z| < 3 (two-sample), wrong-window counts consistent (|z| < 3 on the
    Poisson difference). Stage R(0.001) coverage is reported for both
    pipelines for information. The two are NOT expected to agree: the DEM
    pipeline's synthetic confidence treats reset and ancilla faults with a
    time-like footprint as low-confidence misreads (phase-1 limitation),
    while the trace pipeline only flags genuine readout errors.

Usage: python3 e1_pipeline_validation.py [-n7 1000000] [-n11 300000]
'''

import argparse
import time
from os import path

import numpy as np

import phase4_common as C

LIBKEY = ("si1000", 1e-3, None, 0.0)


def seed_worker(args):
    d, p, seed, n = args["d"], args["p"], args["seed"], args["n"]
    P = C.get_pipeline(d, p)
    out = P.sample(n, seed, None)
    det2, obs2 = P.clean.compile_detector_sampler(seed=seed).sample(
        n, separate_observables=True)
    pp = out["per"]["perfect"]
    return {"n": np.array(n),
            "equal_shots": np.array(int(np.sum(np.all(pp["dets"] == det2, 1)
                                               & (pp["obs"] == obs2[:, 0]))))}


def dem_vs_trace_worker(args):
    from src import utils
    from src.ground_truth import build_ground_truth
    from src.measurement_pipeline import LibraryReadout
    from src.predecoders import Pinball
    from src.predecoders_rescue import PinballSoftRescue
    from src.soft_readout import mu_for_error_rate, sample_confidences
    d, p, seed, n = args["d"], args["p"], args["seed"], args["n"]
    R = d + 1
    P = C.get_pipeline(d, p)
    lib, _ = C.get_lib(LIBKEY)
    out = P.sample(n, seed, LibraryReadout(lib, ("D0",)), ("D0",))
    pd = out["per"]["D0"]
    key = ("dem", d, p)
    if key not in C._CACHE:
        circ = utils.generate_stim_circuit(d, p, d)
        C._CACHE[key] = (circ.detector_error_model(decompose_errors=True),
                         build_ground_truth(d, d))
    dem, gt = C._CACHE[key]
    det, obs, errs = dem.compile_sampler(seed=seed).sample(
        n, return_errors=True)
    syn_dem = P.syndromes(det)
    rng = np.random.default_rng(seed + 1)
    mu = mu_for_error_rate(p)
    up = Pinball(d, R)
    rs = PinballSoftRescue(d, R, rescue_threshold=C.T_RESCUE)
    ns = (d + 1) * ((d - 1) // 2)
    c = {"n": np.array(n), "cx": np.zeros(2, np.int64),
         "wr": np.zeros(2, np.int64), "cxR": np.zeros(2, np.int64),
         "wrR": np.zeros(2, np.int64),
         "misreads_trace": np.array(int(pd["misread"].sum())),
         "readouts_trace": np.array(int(pd["misread"].size))}
    for which, syn, ob in ((0, syn_dem, obs[:, 0]), (1, pd["syn"], pd["obs"])):
        for s in range(n):
            w = syn[s]
            if not w.any():
                continue
            resid = w.copy()
            corr, _ = up.decode_batch(resid)
            f = bool(ob[s])
            if not resid.any():
                e = up.is_logical_error(None, corr, f)
                c["wr"][which] += e
                c["wrR"][which] += e
                continue
            c["cx"][which] += 1
            if which == 0:
                mis = gt.misread_measurements(np.flatnonzero(errs[s]))
                conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=0.0)
            else:
                conf = pd["conf_x"][s]
            r2, c2 = resid.copy(), corr.copy()
            rs.set_confidences(conf)
            rs.reset_log()
            rs._stage_r(r2, c2)
            if r2.any():
                c["cxR"][which] += 1
            elif up.is_logical_error(None, c2, f):
                c["wrR"][which] += 1
    return c


def run_seed_check(d, p, n_seeds, n, outdir):
    fn = path.join(outdir, f"seed_equality_d={d}.json")
    if path.exists(fn):
        return
    t0 = time.time()
    counts, done, _, _ = C.run_chunks(
        seed_worker, lambda i: {"d": d, "p": p, "seed": 1000 + i, "n": n},
        n_seeds, None, {"x": 1}, label=f"E1a d={d}")
    res = {"d": d, "p": p, "n_seeds": n_seeds, "shots_per_seed": n,
           "n_shots": int(counts["n"]),
           "equal_shots": int(counts["equal_shots"]),
           "pass": int(counts["equal_shots"]) == int(counts["n"]),
           "runtime_s": round(time.time() - t0, 1)}
    C.atomic_write_json(fn, res)
    C.log(f"E1a d={d}: {res['equal_shots']}/{res['n_shots']} shots equal "
          f"-> pass={res['pass']}")


def run_dem_check(d, p, shots, chunk, outdir):
    fn = path.join(outdir, f"dem_vs_trace_d={d}.json")
    if path.exists(fn):
        return
    t0 = time.time()
    C.get_lib(LIBKEY)
    C.get_pipeline(d, p)
    n_chunks = -(-shots // chunk)

    def mk(i):
        return {"d": d, "p": p, "seed": C.stable_seed("E1b", d, p, i),
                "n": chunk if i < n_chunks - 1 else shots - chunk *
                (n_chunks - 1)}
    ck = path.join(C.CKPT, f"E1b_d={d}.json")
    import os
    os.makedirs(C.CKPT, exist_ok=True)
    counts, done, stopped, _ = C.run_chunks(
        dem_vs_trace_worker, mk, n_chunks, ck,
        {"d": d, "p": p, "shots": shots, "chunk": chunk},
        deadline_s=1800, label=f"E1b d={d}")
    n = int(counts["n"])
    cx, wr = counts["cx"], counts["wr"]
    cov = 1 - cx / n
    se = np.sqrt(cov[0] * (1 - cov[0]) / n + cov[1] * (1 - cov[1]) / n)
    z_cov = float((cov[1] - cov[0]) / se) if se > 0 else 0.0
    z_wr = float((wr[1] - wr[0]) / np.sqrt(max(wr[0] + wr[1], 1)))
    covR = 1 - counts["cxR"] / n
    res = {"d": d, "p": p, "n_shots": n, "scaled_down": bool(stopped),
           "dem": {"coverage_pct": 100 * cov[0], "n_wrong": int(wr[0]),
                   "R_coverage_pct_syn_f0": 100 * covR[0],
                   "R_n_wrong": int(counts["wrR"][0])},
           "trace_T1inf_D0": {"coverage_pct": 100 * cov[1],
                              "n_wrong": int(wr[1]),
                              "R_coverage_pct": 100 * covR[1],
                              "R_n_wrong": int(counts["wrR"][1]),
                              "misread_rate":
                                  int(counts["misreads_trace"])
                                  / int(counts["readouts_trace"])},
           "z_coverage": z_cov, "z_wrong": z_wr,
           "pass": abs(z_cov) < 3 and abs(z_wr) < 3,
           "note": "independent samples (DEM and measurement samplers "
                   "consume randomness differently), so the test is "
                   "two-sample, not paired",
           "runtime_s": round(time.time() - t0, 1)}
    C.atomic_write_json(fn, res)
    C.log(f"E1b d={d}: cov DEM {100*cov[0]:.3f}% vs trace {100*cov[1]:.3f}%"
          f" (z={z_cov:.2f}); wrong {wr[0]} vs {wr[1]} (z={z_wr:.2f}); "
          f"R: {100*covR[0]:.2f}% [syn f=0] vs {100*covR[1]:.2f}% "
          f"[trace T1=inf, D0] -> pass={res['pass']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[7, 11])
    ap.add_argument("-n7", type=int, default=1_000_000)
    ap.add_argument("-n11", type=int, default=300_000)
    ap.add_argument("--seed_shots", type=int, default=20_000)
    ap.add_argument("--n_seeds", type=int, default=50)
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E1"))
    a = ap.parse_args()
    p = 1e-3
    for d in a.distances:
        C.guarded(run_seed_check, d, p, a.n_seeds, a.seed_shots, a.outdir)
    for d in a.distances:
        shots = a.n7 if d <= 7 else a.n11
        chunk = 5000 if d <= 7 else 2000
        C.guarded(run_dem_check, d, p, shots, min(chunk, shots), a.outdir)


if __name__ == "__main__":
    main()
