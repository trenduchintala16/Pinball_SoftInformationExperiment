'''
Phase 3, D5: calibrated rerun of the best stage-U point (and of stage R
at t = 0.001 as its matched control) at d = 11 and d = 15, p = 1e-3.

Readout model calibrated as in phase-2 Part C (experiments/
calibrated_rerun.py; Ali et al., arXiv:2403.00706): eps_RO = 1.2%,
f_hard = 0.5 (placeholder), mu_cal = -ndtri(eps_RO * (1 - f_hard)) ~ 2.512.
The same samples are also decoded with the invented model
(mu = -ndtri(5p)) at f_hard = 0 (optimistic) and f_hard = 0.6, so the
calibrated retention ratio is measured on paired samples. The oracle
ceiling (restricted, k <= 3) is reported on the same samples.

Usage:
  python3 calibrated_unknown.py                    # D5
  python3 calibrated_unknown.py -d 5 -n 20000 -o <dir>   # smoke
'''

import argparse
import time
from os import path

import numpy as np
from scipy.special import ndtri

import phase3_common as C
from select_best_u import load_or_select
from src.forwarded_census import ForwardedCensus
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import PinballUnknown
from src.soft_readout import mu_for_error_rate, sample_confidences

EPS_RO = 0.012
F_HARD_CAL = 0.5
MU_CAL = float(-ndtri(EPS_RO * (1.0 - F_HARD_CAL)))
SHOTS = {11: 2_000_000, 15: 1_000_000}
MODELS = [("cal", None, F_HARD_CAL), ("inv_fh0", "inv", 0.0),
          ("inv_fh0.6", "inv", 0.6)]
VARIANTS = ["upstream"] + [f"{st}_{m}" for m, _, _ in MODELS
                           for st in ("R", "U")]


def worker(args):
    d, p, seed, n, cfg = args
    dem, d2s, gt, tables = C.get_setup(d, p)
    R = d + 1
    ns = tables.ns
    syn, obs, errs, _ = C.sample_windows(d, p, seed, n)
    rng = np.random.default_rng(seed + 1)
    mu_inv = mu_for_error_rate(p)
    up = PinballSoftRescue(d, R, rescue_threshold=1.0)
    rr = PinballSoftRescue(d, R, rescue_threshold=0.001)
    uu = PinballUnknown(d, R, u_threshold=cfg["u_threshold"],
                        k_max=cfg["k_max"], use_R=cfg["use_R"],
                        tiebreak=cfg["tiebreak"], rescue_threshold=0.001)
    cen = ForwardedCensus(d, tables, gt)
    left = [i * d for i in range(d)]
    nV = len(VARIANTS)
    c = {"n_shots": np.array(n), "cx": np.zeros(nV, np.int64),
         "wrong": np.zeros(nV, np.int64),
         "u_applied": np.zeros(nV, np.int64),
         "u_true": np.zeros(nV, np.int64),
         "oracle_r_correct": np.zeros(4, np.int64)}
    for s in range(n):
        w = syn[s]
        if not np.any(w):
            continue
        obs_flip = bool(obs[s][0])
        work = w.copy()
        bc, bcx = up.decode_batch(work)
        if not bcx:
            c["wrong"] += up.is_logical_error(None, bc, obs_flip)
            continue
        c["cx"][0] += 1
        mis = gt.misread_measurements(np.flatnonzero(errs[s]))
        flags = [int(x) for x in np.flatnonzero(work)]
        tc = int(obs_flip) ^ int(np.bitwise_xor.reduce(bc[left]))
        m, ok = cen.oracle(flags, mis, R, d, True, tc)
        if m is not None and ok:
            c["oracle_r_correct"][m] += 1
        for name, kind, fh in MODELS:
            mu = MU_CAL if kind is None else mu_inv
            conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
            iR = VARIANTS.index(f"R_{name}")
            resid, corr = work.copy(), bc.copy()
            rr.set_confidences(conf)
            rr.reset_log()
            rr._stage_r(resid, corr)
            if np.any(resid):
                c["cx"][iR] += 1
            elif rr.is_logical_error(None, corr, obs_flip):
                c["wrong"][iR] += 1
            iU = VARIANTS.index(f"U_{name}")
            uu.set_confidences(conf)
            uu.set_true_misreads(mis)
            uu.reset_log()
            ucorr, ucx = uu.decode_batch(w.copy())
            for e in uu.u_log:
                if e.get("status") == "applied":
                    c["u_applied"][iU] += 1
                    c["u_true"][iU] += e["all_true"]
            if ucx:
                c["cx"][iU] += 1
            elif uu.is_logical_error(None, ucorr, obs_flip):
                c["wrong"][iU] += 1
    return c


def run_point(d, p, shots, outdir):
    fn = path.join(outdir, f"d={d}_e={p:.4f}.json")
    if path.exists(fn):
        C.log(f"D5 d={d}: exists, skipping")
        return
    cfg = load_or_select()
    cfg_run = {k: cfg[k] for k in ("u_threshold", "k_max", "use_R",
                                   "tiebreak")}
    size, nch = C.chunk_plan(shots, 4 * C.n_workers())
    meta = {"exp": "calibrated_unknown", "d": d, "p": p, "shots": shots,
            "chunk": size, "cfg": cfg_run}
    ck = path.join(outdir, "_partial", f"d={d}_e={p:.4f}.json")

    def mk(i):
        return (d, p, C.stable_seed("D5", d, p, i),
                C.chunk_shots(i, size, nch, shots), cfg_run)

    C.log(f"D5 d={d} p={p}: {shots} shots, U config {cfg_run}, "
          f"mu_cal={MU_CAL:.3f}, f_hard_cal={F_HARD_CAL}")
    t0 = time.time()
    cnt, done, _, _ = C.run_chunks(worker, mk, nch, ck, meta, label="D5")
    n = int(cnt["n_shots"])
    f = int(cnt["cx"][0])
    out = {"experiment": "D5_calibrated_unknown", "distance": d,
           "error_rate": p, "num_shots": n,
           "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(), "U_config": cfg, "R_threshold": 0.001,
           "eps_RO": EPS_RO, "f_hard_cal": F_HARD_CAL, "mu_cal": MU_CAL,
           "mu_invented": float(mu_for_error_rate(p)), "variants": {},
           "oracle_restricted_ceiling_pct": {
               f"k<={k}": 100.0 * (1 - (f - float(np.sum(
                   cnt["oracle_r_correct"][1:k + 1]))) / n)
               for k in (1, 2, 3)}}
    for i, v in enumerate(VARIANTS):
        cx, wr = int(cnt["cx"][i]), int(cnt["wrong"][i])
        out["variants"][v] = {
            "coverage_pct": 100.0 * (n - cx) / n, "n_complex": cx,
            "n_wrong": wr, "wrong_rate_upper95": C.wilson_upper(wr, n),
            "bandwidth_reduction": n / max(cx, 1),
            "u_applied": int(cnt["u_applied"][i]),
            "u_true_frac": int(cnt["u_true"][i]) /
            max(int(cnt["u_applied"][i]), 1)}
    C.atomic_write_json(fn, out)
    for v, r in out["variants"].items():
        C.log(f"D5 d={d} {v:12s}: cov {r['coverage_pct']:.2f}% wrong "
              f"{r['n_wrong']} bw {r['bandwidth_reduction']:.2f}x")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[11, 15])
    ap.add_argument("-e", "--error_rate", type=float, default=1e-3)
    ap.add_argument("-n", "--num_shots", type=int, default=None)
    ap.add_argument("-o", "--output_dir",
                    default=path.join(C.ART, "calibrated_unknown"))
    a = ap.parse_args()
    ok = True
    for d in a.distances:
        ok &= C.guarded(run_point, d, a.error_rate,
                        a.num_shots or SHOTS[d], a.output_dir)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
