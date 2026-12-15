'''
Phase 6, Test A: readout-ratio sweep.

SI1000 at gate error p with the readout flip rescaled to eta * p
(src/readout_scaled.py; eta = 5 is stock SI1000 and reproduces the phase
1-3 DEM pipeline bit for bit). Per (d, p, eta):
  - upstream Pinball coverage / forwarded fraction / wrong windows
  - forwarded-window census: single-pattern-plus-misread share and the
    misread-oracle ceiling (un-flip true misreads, restricted, k <= 3,
    correct logical class), as phase 3 D1 (census capped per point; the
    cap is recorded)
  - stage R at matched FPR in {1%, 3%} x f_hard in {0, 0.5}: coverage,
    gain, traffic, rescues/window, true-rescue fraction, new wrong
    windows vs upstream on paired samples
  - at d = 7 only: paired MWPM-only vs Pinball+MWPM logical error rate
Shots: 500k / 200k / 100k at d = 7 / 11 / 15. One JSON per point in
artifacts/phase6/testA/; existing JSONs are skipped (resumable).

Usage:
  python3 phase6_testA.py                 # the whole grid
  python3 phase6_testA.py --safety d p eta t_fpr f_hard shots minutes
'''

import argparse
import json
import os
import pickle
import sys
import time
from math import floor
from multiprocessing import Pool
from os import path

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '..')))

import numpy as np

from src import utils
from src.ground_truth import build_ground_truth
from src.instrumented_detail import DetailedPinball
from src.predecoders import Pinball
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import get_tables
from src.forwarded_census import ForwardedCensus, WINDOW_CLASSES
from src.readout_scaled import (generate_scaled_circuit,
                                mu_for_readout_error, threshold_for_fpr,
                                pure_meas_dem_probs)
from src.soft_readout import sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
OUT = path.join(REPO_ROOT, "artifacts", "phase6", "testA")

GRID = ([(1e-3, e) for e in (1, 5, 10, 20)]
        + [(5e-4, e) for e in (5, 10, 20, 40)]
        + [(2e-4, e) for e in (5, 25, 50)])
DS = (7, 11, 15)
SHOTS = {7: 500_000, 11: 200_000, 15: 100_000}
FPRS = (0.01, 0.03)
F_HARDS = (0.0, 0.5)
CENSUS_CAP_TOTAL = 24_000      # censused forwarded windows per point
LER_TARGET_ERRORS = 200
LER_CAP = 5_000_000
# sized for budget: 200-error target reachable at p = 1e-3; at lower p the
# cap binds and the LER rows are reported with their raw error counts
LER_SHOTS = {1e-3: 2_000_000, 5e-4: 3_000_000, 2e-4: 1_500_000}


def _load_maps(d):
    with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        return pickle.load(f)


def sweep_worker(args):
    d, p, eta, seed, n, census_cap = (args["d"], args["p"], args["eta"],
                                      args["seed"], args["n"],
                                      args["census_cap"])
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    circ = generate_scaled_circuit(d, p, eta, d)
    dem = circ.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=seed)
    rng = np.random.default_rng(seed + 1)
    d2s = _load_maps(d)
    gt = build_ground_truth(d, d)
    tables = get_tables(d)
    cen = ForwardedCensus(d, tables, gt)
    up = Pinball(d, R)
    dp = DetailedPinball(d, R)
    mu = mu_for_readout_error(eta * p)
    thresholds = {f: threshold_for_fpr(mu, f) for f in FPRS}
    rescuers = {f: PinballSoftRescue(d, R, rescue_threshold=thresholds[f])
                for f in FPRS}

    arms = [(fh, f) for fh in F_HARDS for f in FPRS]
    c = {"n": 0, "n_fwd": 0, "wrong_up": 0,
         "census_n": 0, "census_label": np.zeros(len(WINDOW_CLASSES),
                                                 np.int64),
         "oracle_rec": 0,  # restricted k<=3, correct class
         "arm_resolved": {a: 0 for a in arms},
         "arm_wrong_new": {a: 0 for a in arms},
         "arm_rescues": {a: 0 for a in arms},
         "arm_true": {a: 0 for a in arms}}

    chunk = max(64, min(2000, 20_000_000 // max(gt.num_errors, 1)))
    remaining = n
    while remaining > 0:
        m = min(chunk, remaining)
        remaining -= m
        det, obs, errs = sampler.sample(shots=m, return_errors=True)
        syn = utils.generate_syndromes_array(det, d2s, d, R).reshape(
            m, R, -1)
        for s in range(m):
            c["n"] += 1
            w = syn[s]
            obs_flip = bool(obs[s][0])
            if not np.any(w):
                continue
            resid = w.copy()
            corr, cx = up.decode_batch(resid)
            if not cx:
                c["wrong_up"] += up.is_logical_error(None, corr, obs_flip)
                continue
            c["n_fwd"] += 1
            eids = np.flatnonzero(errs[s])
            mis = gt.misread_measurements(eids)
            if c["census_n"] < census_cap:
                c["census_n"] += 1
                dp.reset_log()
                work = w.copy()
                dcorr, _ = dp.decode_batch(work)
                rec = cen.window(work, eids, mis, dp.firings, dcorr,
                                 obs_flip)
                c["census_label"][
                    WINDOW_CLASSES.index(rec["window_label"])] += 1
                msz, okc = rec["oracle_restricted"]
                if msz is not None and okc:
                    c["oracle_rec"] += 1
            for fh in F_HARDS:
                conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
                for f in FPRS:
                    r2 = resid.copy()
                    k2 = corr.copy()
                    resc = rescuers[f]
                    resc.set_confidences(conf)
                    resc.reset_log()
                    resc._stage_r(r2, k2)
                    a = (fh, f)
                    nr = len(resc.rescues)
                    c["arm_rescues"][a] += nr
                    c["arm_true"][a] += sum(
                        any((aa, tt) in mis for (aa, tt) in h)
                        for _, _, h, _ in resc.rescues)
                    if not np.any(r2):
                        c["arm_resolved"][a] += 1
                        if resc.is_logical_error(None, k2, obs_flip):
                            c["arm_wrong_new"][a] += 1
    return c


def ler_worker(args):
    import pymatching
    d, p, eta, seed, n = (args["d"], args["p"], args["eta"], args["seed"],
                          args["n"])
    R = d + 1
    circ = generate_scaled_circuit(d, p, eta, d)
    dem = circ.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=seed)
    matching = pymatching.Matching.from_detector_error_model(dem)
    d2s = _load_maps(d)
    up = Pinball(d, R)
    out = {"n": 0, "err_mwpm": 0, "err_pin": 0, "fwd": 0}
    chunk = 20000
    remaining = n
    while remaining > 0:
        m = min(chunk, remaining)
        remaining -= m
        det, obs, _ = sampler.sample(shots=m)
        pred = matching.decode_batch(det)[:, 0].astype(bool)
        syn = utils.generate_syndromes_array(det, d2s, d, R).reshape(
            m, R, -1)
        for s in range(m):
            out["n"] += 1
            o = bool(obs[s][0])
            out["err_mwpm"] += int(pred[s] != o)
            w = syn[s]
            if not np.any(w):
                out["err_pin"] += int(o)  # empty window: no correction
                continue
            corr, cx = up.decode_batch(w.copy())
            if cx:
                out["fwd"] += 1
                out["err_pin"] += int(pred[s] != o)
            else:
                out["err_pin"] += int(up.is_logical_error(None, corr, o))
    return out


def _pool_run(fn, d, p, eta, shots, workers, extra=None):
    per = floor(shots / workers)
    ss = np.random.SeedSequence(abs(hash(("p6A", d, p, eta))) % (2 ** 32))
    seeds = ss.generate_state(workers)
    argv = []
    for t in range(workers):
        a = {"d": d, "p": p, "eta": eta, "seed": int(seeds[t]),
             "n": per + (shots % workers if t == workers - 1 else 0)}
        if extra:
            a.update(extra)
        argv.append(a)
    with Pool(workers) as pool:
        return pool.map(fn, argv)


def run_point(d, p, eta, workers):
    fn = path.join(OUT, f"d={d}_p={p:g}_eta={eta}.json")
    if path.exists(fn):
        print(f"skip {fn} (exists)", flush=True)
        return json.load(open(fn))
    t0 = time.time()
    shots = SHOTS[d]
    cap = max(200, CENSUS_CAP_TOTAL // workers)
    res = _pool_run(sweep_worker, d, p, eta, shots, workers,
                    {"census_cap": cap})

    gt = build_ground_truth(d, d)
    dem = generate_scaled_circuit(d, p, eta, d).detector_error_model(
        decompose_errors=True)
    pm_mean, pm_min, pm_max, pm_n = pure_meas_dem_probs(dem, gt)
    mu = mu_for_readout_error(eta * p)

    n = sum(r["n"] for r in res)
    nf = sum(r["n_fwd"] for r in res)
    cn = sum(r["census_n"] for r in res)
    lab = np.sum([r["census_label"] for r in res], axis=0)
    orec = sum(r["oracle_rec"] for r in res)
    cov_up = 100.0 * (n - nf) / n
    out = {
        "d": d, "p": p, "eta": eta, "readout_error": eta * p,
        "num_shots": n, "runtime_seconds": round(time.time() - t0, 1),
        "mu": mu,
        "thresholds": {str(f): threshold_for_fpr(mu, f) for f in FPRS},
        "pure_meas_dem_prob": {"mean": pm_mean, "min": pm_min,
                               "max": pm_max, "count": pm_n},
        "upstream": {"coverage_pct": cov_up,
                     "forwarded_frac": nf / n,
                     "n_forwarded": nf,
                     "n_wrong": int(sum(r["wrong_up"] for r in res)),
                     "bandwidth_reduction": n / max(nf, 1)},
        "census": {"n_censused": cn, "capped": cn < nf,
                   "window_label_fracs": {
                       wl: float(lab[i]) / max(cn, 1)
                       for i, wl in enumerate(WINDOW_CLASSES)},
                   "single_P_plus_misread_frac":
                       float(lab[WINDOW_CLASSES.index(
                           "single_P_plus_misread")]) / max(cn, 1),
                   "oracle_recoverable_frac": orec / max(cn, 1),
                   "oracle_coverage_ceiling_pct":
                       cov_up + 100.0 * (nf / n) * (orec / max(cn, 1))},
        "rescue": {}}
    for fh in F_HARDS:
        for f in FPRS:
            a = (fh, f)
            rs = sum(r["arm_resolved"][a] for r in res)
            wn = sum(r["arm_wrong_new"][a] for r in res)
            rc = sum(r["arm_rescues"][a] for r in res)
            tr = sum(r["arm_true"][a] for r in res)
            nf2 = nf - rs
            z = 1.96
            ph = wn / n
            up95 = (ph + z * z / (2 * n) + z * np.sqrt(
                ph * (1 - ph) / n + z * z / (4 * n * n))) / (1 + z * z / n)
            out["rescue"][f"fh={fh}_fpr={f}"] = {
                "coverage_pct": 100.0 * (n - nf2) / n,
                "gain_pp": 100.0 * rs / n,
                "bandwidth_reduction": n / max(nf2, 1),
                "rescues_per_window": rc / n,
                "true_rescue_frac": tr / max(rc, 1),
                "new_wrong_vs_upstream": int(wn),
                "new_wrong_rate": wn / n,
                "new_wrong_upper95": float(up95)}
    os.makedirs(OUT, exist_ok=True)
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, fn)
    r0 = out["rescue"]["fh=0.5_fpr=0.03"]
    print(f"[{time.strftime('%H:%M:%S')}] d={d} p={p:g} eta={eta}: "
          f"cov {cov_up:.2f}% orc_frac {orec / max(cn, 1):.3f} "
          f"R(3%,fh.5) +{r0['gain_pp']:.2f}pp true {r0['true_rescue_frac']:.2f} "
          f"wrong+{r0['new_wrong_vs_upstream']} ({out['runtime_seconds']}s)",
          flush=True)
    return out


def run_ler_point(p, eta, workers):
    d = 7
    fn = path.join(OUT, f"ler_d={d}_p={p:g}_eta={eta}.json")
    if path.exists(fn):
        print(f"skip {fn} (exists)", flush=True)
        return
    t0 = time.time()
    shots = min(LER_SHOTS[p], LER_CAP)
    res = _pool_run(ler_worker, d, p, eta, shots, workers)
    n = sum(r["n"] for r in res)
    em = sum(r["err_mwpm"] for r in res)
    ep = sum(r["err_pin"] for r in res)
    out = {"d": d, "p": p, "eta": eta, "num_shots": n,
           "runtime_seconds": round(time.time() - t0, 1),
           "mwpm_only_ler": em / n, "mwpm_errors": int(em),
           "pinball_mwpm_ler": ep / n, "pinball_errors": int(ep),
           "pinball_fwd_frac": sum(r["fwd"] for r in res) / n,
           "excess_pct": 100.0 * (ep - em) / max(em, 1)}
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, fn)
    print(f"[{time.strftime('%H:%M:%S')}] LER d=7 p={p:g} eta={eta}: "
          f"mwpm {em / n:.3g} ({em}) pin {ep / n:.3g} ({ep}) "
          f"excess {out['excess_pct']:.0f}% ({out['runtime_seconds']}s)",
          flush=True)


def safety_run(d, p, eta, fpr, f_hard, shots, minutes, workers):
    '''Paired upstream-vs-R run; chunked by worker rounds with a deadline.'''
    fn = path.join(OUT, f"safety_d={d}_p={p:g}_eta={eta}.json")
    t0 = time.time()
    done = {"n": 0, "n_fwd": 0, "wrong_up": 0, "resolved": 0, "wrong_new": 0,
            "rescues": 0, "true": 0}
    rounds = 0
    per_round = workers * 50_000
    while done["n"] < shots and (time.time() - t0) < minutes * 60:
        rounds += 1
        m = min(per_round, shots - done["n"])
        res = _pool_run(safety_worker, d, p, eta, m, workers,
                        {"fpr": fpr, "f_hard": f_hard, "round": rounds})
        for r in res:
            for k in done:
                done[k] += r[k]
        print(f"  safety progress: {done['n']:,} shots, new wrong "
              f"{done['wrong_new']}", flush=True)
    n = done["n"]
    z = 1.96
    ph = done["wrong_new"] / n
    up95 = (ph + z * z / (2 * n) + z * np.sqrt(
        ph * (1 - ph) / n + z * z / (4 * n * n))) / (1 + z * z / n)
    out = {"d": d, "p": p, "eta": eta, "fpr": fpr, "f_hard": f_hard,
           "num_shots": n, "runtime_seconds": round(time.time() - t0, 1),
           **{k: int(v) for k, v in done.items()},
           "new_wrong_rate": ph, "new_wrong_upper95": float(up95),
           "true_rescue_frac": done["true"] / max(done["rescues"], 1)}
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, fn)
    print(f"safety done: {json.dumps(out)}", flush=True)


def safety_worker(args):
    d, p, eta, seed, n = (args["d"], args["p"], args["eta"], args["seed"],
                          args["n"])
    fpr, fh, rnd = args["fpr"], args["f_hard"], args["round"]
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    circ = generate_scaled_circuit(d, p, eta, d)
    dem = circ.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=seed * 1000 + rnd)
    rng = np.random.default_rng(seed * 1000 + rnd + 1)
    d2s = _load_maps(d)
    gt = build_ground_truth(d, d)
    up = Pinball(d, R)
    mu = mu_for_readout_error(eta * p)
    resc = PinballSoftRescue(d, R,
                             rescue_threshold=threshold_for_fpr(mu, fpr))
    c = {"n": 0, "n_fwd": 0, "wrong_up": 0, "resolved": 0, "wrong_new": 0,
         "rescues": 0, "true": 0}
    chunk = max(64, min(2000, 20_000_000 // max(gt.num_errors, 1)))
    remaining = n
    while remaining > 0:
        m = min(chunk, remaining)
        remaining -= m
        det, obs, errs = sampler.sample(shots=m, return_errors=True)
        syn = utils.generate_syndromes_array(det, d2s, d, R).reshape(
            m, R, -1)
        for s in range(m):
            c["n"] += 1
            w = syn[s]
            if not np.any(w):
                continue
            obs_flip = bool(obs[s][0])
            resid = w.copy()
            corr, cx = up.decode_batch(resid)
            if not cx:
                c["wrong_up"] += up.is_logical_error(None, corr, obs_flip)
                continue
            c["n_fwd"] += 1
            mis = gt.misread_measurements(np.flatnonzero(errs[s]))
            conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
            resc.set_confidences(conf)
            resc.reset_log()
            resc._stage_r(resid, corr)
            nr = len(resc.rescues)
            c["rescues"] += nr
            c["true"] += sum(any((aa, tt) in mis for (aa, tt) in h)
                             for _, _, h, _ in resc.rescues)
            if not np.any(resid):
                c["resolved"] += 1
                if resc.is_logical_error(None, corr, obs_flip):
                    c["wrong_new"] += 1
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("PHASE6_WORKERS", 44)))
    ap.add_argument("--distances", nargs="*", type=int, default=list(DS))
    ap.add_argument("--smoke", action="store_true")
    ap.add_argument("--safety", nargs=7, type=float, default=None,
                    metavar=("d", "p", "eta", "fpr", "f_hard", "shots",
                             "minutes"))
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.nice(10)

    if a.safety:
        d, p, eta, fpr, fh, shots, minutes = a.safety
        safety_run(int(d), p, int(eta), fpr, fh, int(shots), minutes,
                   a.workers)
        return

    if a.smoke:
        global SHOTS, LER_SHOTS, CENSUS_CAP_TOTAL
        SHOTS = {7: 20_000, 11: 5_000, 15: 2_000}
        LER_SHOTS = {1e-3: 50_000, 5e-4: 50_000, 2e-4: 50_000}
        run_point(7, 1e-3, 5, a.workers)
        run_point(15, 5e-4, 20, a.workers)
        run_ler_point(1e-3, 5, a.workers)
        return

    t0 = time.time()
    # validation points first (eta = 5, p = 1e-3, d = 7 and 11)
    order = sorted({(d, p, eta) for d in a.distances for (p, eta) in GRID},
                   key=lambda x: (x[2] != 5 or x[1] != 1e-3, x[0]))
    for d, p, eta in order:
        run_point(d, p, eta, a.workers)
    for (p, eta) in GRID:
        run_ler_point(p, eta, a.workers)
    print(f"Test A total: {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
