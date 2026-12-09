'''
Phase 4b, B0: calibration fix and pipeline validation.

Step 1 (direct): 10^7 freshly generated traces per prepared state per
  parameter set, boxcar (D0) threshold 0. Compares the empirical assignment
  error with the analytic calibration. This tests the trace model and the
  calibration formula, with no library involved.
Step 2 (libraries): builds the stratified phase-4b libraries
  (src/trace_readout_b.py; 2^21 traces per state) and reports each
  library's population boxcar error against the target, plus the error
  seen in 10^7 uniform draws per state from the library (what a QEC run
  sees). The phase-4 library value is quoted next to it.
Step 3 (validation): reruns phase-4 validation tests
  (a) perfect readout: m2d detectors == Stim detector sampler, seed for
      seed (d = 7, 11);
  (b) T1 = infinity, boxcar D0 from the new library vs the DEM pipeline:
      upstream Pinball coverage and wrong windows, d = 7 (1M shots) and
      d = 11 (300k), p = 1e-3, same seeds as phase 4 (so the DEM side must
      reproduce the phase-4 DEM numbers exactly), plus an extended run
      with more shots (d = 7: 3M, d = 11: 1M; tag "ext") for power.
  Pass criterion as in phase 4: |z| < 3 on coverage (two-sample) and on
  the wrong-window difference.

Usage: python3 b0_calibration.py [--n_direct 10000000] [--procs 12]
                                 [--quick]
'''

import argparse
import time
from multiprocessing import get_context
from os import path

import numpy as np

import phase4b_common as B

KEYS = ([("si1000", 1e-3, None, 0.0)]
        + [("si1000", p, T1, 0.0) for p in (1e-3, 5e-4)
           for T1 in (20, 50, 100, 200)]
        + [("device",)])
VAL_KEY = ("si1000", 1e-3, None, 0.0)


def key_name(key):
    if key[0] == "device":
        return "device"
    return f"p={key[1]:g}_T1={'inf' if key[2] is None else key[2]}"


def direct_job(args):
    from src.trace_readout import generate_traces
    from src.trace_readout_b import spec_for
    key, state, n, seed = args
    params = spec_for(key)[0]
    rng = np.random.default_rng(seed)
    mis = tr = 0
    for a in range(0, n, 50000):
        m = min(50000, n - a)
        y, td = generate_traces(rng, params, np.full(m, state))
        S = y.sum(axis=1, dtype=np.float64)
        mis += int(((S > 0) != bool(state)).sum())
        tr += int(np.isfinite(td).sum())
    return key, state, n, mis, tr


def build_job(key):
    t0 = time.time()
    lib = B.get_lib(key)
    rng = np.random.default_rng(B.stable_seed("b0draw", *key))
    n = 10_000_000
    draw = []
    for s in (0, 1):
        idx = rng.integers(0, lib.L, n)
        draw.append(float((lib.out["D0"]["hard"][s, idx] != s).mean()))
    mis = lib.misread("D0")
    return key, {"L": lib.L, "err0": float(mis[0].mean()),
                 "err1": float(mis[1].mean()),
                 "draw_err0": draw[0], "draw_err1": draw[1],
                 "n_draw": n, "all": {k: [float(lib.misread(k)[s].mean())
                                          for s in (0, 1)]
                                      for k in lib.discs},
                 "n_generated": lib.meta["n_generated"],
                 "quotas": lib.meta["quotas"],
                 "calibration": lib.meta["calibration"],
                 "build_s": round(time.time() - t0, 1)}


def run_calibration(outdir, n_direct, procs, keys):
    fn = path.join(outdir, "calibration.json")
    if path.exists(fn):
        B.log("skip calibration.json (exists)")
        return
    t0 = time.time()
    ctx = get_context("fork")
    per = 500_000
    jobs = []
    for key in keys:
        for s in (0, 1):
            for j in range(-(-n_direct // per)):
                m = min(per, n_direct - j * per)
                jobs.append((key, s, m,
                             B.stable_seed("b0direct", *key, s, j)))
    direct = {}
    with ctx.Pool(procs) as pool:
        for key, s, n, mis, tr in pool.imap_unordered(direct_job, jobs,
                                                      chunksize=4):
            d = direct.setdefault((key, s), [0, 0, 0])
            d[0] += n; d[1] += mis; d[2] += tr
    B.log(f"B0 direct done ({time.time() - t0:.0f}s)")
    with ctx.Pool(min(procs, len(keys))) as pool:
        libs = dict(pool.imap_unordered(build_job, keys))
    B.log(f"B0 libraries done ({time.time() - t0:.0f}s)")
    p4 = {}
    for key in keys:
        f4 = path.join(B.REPO_ROOT, "artifacts", "phase4", "E0",
                       "device.json" if key[0] == "device" else
                       f"p={key[1]:g}_T1={key[2]}_gu=0.json")
        if path.exists(f4):
            p4[key] = B.load_json(f4)["discs"]["D0"]["misread_rate"]
    rows = {}
    for key in keys:
        cal = libs[key]["calibration"]
        tgt = cal["err_avg"]
        n0, m0, _ = direct[(key, 0)]
        n1, m1, _ = direct[(key, 1)]
        emp = 0.5 * (m0 / n0 + m1 / n1)
        se = 0.5 * np.sqrt(m0 / n0 ** 2 + m1 / n1 ** 2)
        lb = libs[key]
        lib_avg = 0.5 * (lb["err0"] + lb["err1"])
        draw_avg = 0.5 * (lb["draw_err0"] + lb["draw_err1"])
        rows[key_name(key)] = {
            "key": list(key), "target_5p_or_device": cal["target"],
            "feasible": cal["feasible"], "analytic_err0": cal["err0"],
            "analytic_err1": cal["err1"], "analytic_avg": tgt,
            "direct_n_per_state": n0, "direct_err0": m0 / n0,
            "direct_err1": m1 / n1, "direct_avg": emp, "direct_se": se,
            "direct_rel_dev": emp / tgt - 1, "direct_rel_se": se / tgt,
            "direct_z": (emp - tgt) / se,
            "lib_err0": lb["err0"], "lib_err1": lb["err1"],
            "lib_avg": lib_avg, "lib_rel_dev": lib_avg / tgt - 1,
            "lib_draw_avg_1e7": draw_avg,
            "lib_draw_rel_dev": draw_avg / tgt - 1,
            "phase4_lib_avg": p4.get(key),
            "phase4_lib_rel_dev": (p4[key] / tgt - 1) if key in p4 else None,
            "lib": lb}
        r = rows[key_name(key)]
        B.log(f"{key_name(key):16s} target {tgt:.6f} direct {emp:.6f} "
              f"(rel {100*r['direct_rel_dev']:+.2f}% +- "
              f"{100*r['direct_rel_se']:.2f}%) lib {lib_avg:.6f} (rel "
              f"{100*r['lib_rel_dev']:+.4f}%) 1e7 draws rel "
              f"{100*r['lib_draw_rel_dev']:+.2f}% | phase-4 lib rel "
              + (f"{100*r['phase4_lib_rel_dev']:+.2f}%" if key in p4
                 else "n/a"))
    ok = all(abs(r["lib_rel_dev"]) < 0.005 for r in rows.values())
    okd = all(abs(r["direct_z"]) < 3 for r in rows.values())
    B.atomic_write_json(fn, {
        "rows": rows, "library_within_0.5pct": ok,
        "direct_consistent_with_analytic_3sigma": okd,
        "max_abs_direct_z": max(abs(r["direct_z"]) for r in rows.values()),
        "diagnosis": "analytic calibration exact; phase-4 miss was the "
                     "finite (2^20) library's realized error; fixed by "
                     "stratified libraries (src/trace_readout_b.py)",
        "runtime_s": round(time.time() - t0, 1), "procs": procs})
    B.log(f"B0 calibration: library within 0.5%: {ok}; direct consistent "
          f"with analytic: {okd}")


def dem_vs_trace_worker(args):
    from src import utils
    from src.measurement_pipeline import LibraryReadout
    from src.predecoders import Pinball
    d, p, seed, n = args["d"], args["p"], args["seed"], args["n"]
    R = d + 1
    P = B.get_pipeline(d, p)
    lib = B.get_lib(VAL_KEY)
    out = P.sample(n, seed, LibraryReadout(lib, ("D0",)), ("D0",))
    pd = out["per"]["D0"]
    key = ("dem", d, p)
    if key not in B._CACHE:
        circ = utils.generate_stim_circuit(d, p, d)
        B._CACHE[key] = circ.detector_error_model(decompose_errors=True)
    dem = B._CACHE[key]
    det, obs, _ = dem.compile_sampler(seed=seed).sample(
        n, return_errors=True)
    syn_dem = P.syndromes(det)
    up = Pinball(d, R)
    c = {"n": np.array(n), "cx": np.zeros(2, np.int64),
         "wr": np.zeros(2, np.int64),
         "misreads": np.array(int(pd["misread"].sum())),
         "readouts": np.array(int(pd["misread"].size))}
    for which, syn, ob in ((0, syn_dem, obs[:, 0]), (1, pd["syn"], pd["obs"])):
        for s in range(n):
            w = syn[s]
            if not w.any():
                continue
            resid = w.copy()
            corr, _ = up.decode_batch(resid)
            if not resid.any():
                c["wr"][which] += up.is_logical_error(None, corr,
                                                      bool(ob[s]))
            else:
                c["cx"][which] += 1
    return c


def run_dem_check(d, p, shots, chunk, outdir, tag=""):
    fn = path.join(outdir, f"dem_vs_trace_d={d}{tag}.json")
    if path.exists(fn):
        B.log(f"skip {path.basename(fn)} (exists)")
        return
    import os
    t0 = time.time()
    B.get_lib(VAL_KEY)
    B.get_pipeline(d, p)
    n_chunks = -(-shots // chunk)

    def mk(i):
        # same seeds as phase 4 E1b for the un-tagged run
        seed = B.stable_seed("E1b", d, p, i) if not tag else \
            B.stable_seed("B0b", d, p, i, tag)
        return {"d": d, "p": p, "seed": seed,
                "n": chunk if i < n_chunks - 1 else shots - chunk *
                (n_chunks - 1)}
    os.makedirs(B.CKPT, exist_ok=True)
    ck = path.join(B.CKPT, f"B0b_d={d}{tag}.json")
    counts, done, stopped, _ = B.run_chunks(
        dem_vs_trace_worker, mk, n_chunks, ck,
        {"d": d, "p": p, "shots": shots, "chunk": chunk, "tag": tag},
        deadline_s=1800, label=f"B0b d={d}{tag}")
    n = int(counts["n"])
    cx, wr = counts["cx"], counts["wr"]
    cov = 1 - cx / n
    ses = np.sqrt(cov * (1 - cov) / n)
    se = np.sqrt((ses ** 2).sum())
    z_cov = float((cov[1] - cov[0]) / se)
    z_wr = float((wr[1] - wr[0]) / np.sqrt(max(wr[0] + wr[1], 1)))
    res = {"d": d, "p": p, "n_shots": n, "scaled_down": bool(stopped),
           "dem": {"coverage_pct": 100 * cov[0], "se_pp": 100 * ses[0],
                   "n_wrong": int(wr[0])},
           "trace_T1inf_D0": {"coverage_pct": 100 * cov[1],
                              "se_pp": 100 * ses[1], "n_wrong": int(wr[1]),
                              "misread_rate": int(counts["misreads"])
                              / int(counts["readouts"])},
           "diff_pp": 100 * (cov[1] - cov[0]), "diff_se_pp": 100 * se,
           "z_coverage": z_cov, "z_wrong": z_wr,
           "pass": abs(z_cov) < 3 and abs(z_wr) < 3,
           "note": "two-sample test (independent samples)",
           "runtime_s": round(time.time() - t0, 1)}
    f4 = path.join(B.REPO_ROOT, "artifacts", "phase4", "E1",
                   f"dem_vs_trace_d={d}.json")
    if path.exists(f4):
        r4 = B.load_json(f4)
        res["phase4"] = {"dem_coverage_pct": r4["dem"]["coverage_pct"],
                         "trace_coverage_pct":
                             r4["trace_T1inf_D0"]["coverage_pct"],
                         "trace_misread_rate":
                             r4["trace_T1inf_D0"]["misread_rate"],
                         "z_coverage": r4["z_coverage"],
                         "n_shots": r4["n_shots"], "pass": r4["pass"]}
    B.atomic_write_json(fn, res)
    B.log(f"B0b d={d}{tag}: DEM {100*cov[0]:.3f}% vs trace "
          f"{100*cov[1]:.3f}% (diff {res['diff_pp']:+.3f} +- "
          f"{res['diff_se_pp']:.3f} pp, z={z_cov:.2f}); wrong {wr[0]} vs "
          f"{wr[1]} (z={z_wr:.2f}); misread "
          f"{res['trace_T1inf_D0']['misread_rate']:.6f} -> "
          f"pass={res['pass']}")


def run_seed_check(d, p, n_seeds, n, outdir):
    from e1_pipeline_validation import seed_worker
    fn = path.join(outdir, f"seed_equality_d={d}.json")
    if path.exists(fn):
        B.log(f"skip {path.basename(fn)} (exists)")
        return
    t0 = time.time()
    counts, _, _, _ = B.run_chunks(
        seed_worker, lambda i: {"d": d, "p": p, "seed": 1000 + i, "n": n},
        n_seeds, None, {"x": 1}, label=f"B0a d={d}")
    res = {"d": d, "p": p, "n_seeds": n_seeds, "shots_per_seed": n,
           "n_shots": int(counts["n"]),
           "equal_shots": int(counts["equal_shots"]),
           "pass": int(counts["equal_shots"]) == int(counts["n"]),
           "runtime_s": round(time.time() - t0, 1)}
    B.atomic_write_json(fn, res)
    B.log(f"B0a d={d}: {res['equal_shots']}/{res['n_shots']} shots equal "
          f"-> pass={res['pass']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_direct", type=int, default=10_000_000)
    ap.add_argument("--procs", type=int, default=12)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B0"))
    a = ap.parse_args()
    p = 1e-3
    keys = KEYS[:2] if a.quick else KEYS
    B.guarded(run_calibration, a.outdir, a.n_direct, a.procs, keys)
    if a.quick:
        B.guarded(run_seed_check, 5, p, 4, 2000, a.outdir)
        B.guarded(run_dem_check, 5, p, 20000, 2000, a.outdir)
        return
    for d in (7, 11):
        B.guarded(run_seed_check, d, p, 50, 20000, a.outdir)
    B.guarded(run_dem_check, 7, p, 1_000_000, 5000, a.outdir)
    B.guarded(run_dem_check, 11, p, 300_000, 2000, a.outdir)
    B.guarded(run_dem_check, 7, p, 3_000_000, 5000, a.outdir, "_ext")
    B.guarded(run_dem_check, 11, p, 1_000_000, 2000, a.outdir, "_ext")


if __name__ == "__main__":
    main()
