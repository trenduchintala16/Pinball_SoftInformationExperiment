'''
Phase 6, Test B: belief propagation with hard vs soft readout priors.

B1: rotated surface code, X-basis memory, circuit-level noise = SI1000 at
    gate error p with readout flip eta * p (src/readout_scaled.py).
    Decoding problem: the DECOMPOSED detector error model restricted to the
    X-detector rows (the same DEM, mechanism ids and sampler used by every
    other phase; d2s metadata gives the X detector ids). Check matrix
    H[det, mech], observable row L[mech], priors = DEM probabilities.
    Second stage: MWPM (pymatching) on the same H and priors.
B2: bivariate bicycle code [[72, 12, 6]] (qldpc BBCode, orders {x:6, y:6},
    A = x^3 + y + y^2, B = y^3 + x + x^2), CIRCUIT-LEVEL memory-X
    experiment from qldpc.circuits.get_memory_experiment with
    SI1000NoiseModel(p), readout rescaled to eta * p; 6 rounds. The raw
    (non-decomposed) DEM is the BP hypergraph (252 detectors, ~2.7k
    mechanisms, hyperedges up to 6 detectors). Second stage: BP+OSD-0
    (ldpc BpOsdDecoder) with the same per-shot priors as its BP arm.
    A third arm runs the package's native soft-syndrome decoder
    (ldpc.SoftInfoBpDecoder, Raveendran et al., arXiv:2205.02341): the
    measurement-error columns are REMOVED from H and the syndrome is given
    as per-detector log-likelihood ratios instead (sign = hard detector,
    magnitude = min of the two involved readouts' |LLR|, the box-plus
    approximation). Same shots.

Arms (identical samples; only priors differ):
  hard         : DEM priors for every mechanism
  soft f=0.0   : per shot, each PURE-MEAS (time-like readout) mechanism's
                 prior is replaced by XOR(conf, p_rest), where conf is that
                 readout's confidence-of-misread from the synthetic Gaussian
                 model and p_rest deconvolves the non-readout share of the
                 merged DEM probability: p_rest = (p_mech - p_ro)/(1 - 2 p_ro),
                 p_ro = eta * p.
  soft f=0.5   : same with f_hard = 0.5 (half the misreads carry no signal)

BP: ldpc.BpDecoder, min-sum, ms_scaling_factor = 0.625, parallel schedule,
max_iter = 50; iteration caps {5, 10, 20, 50} are evaluated from the
recorded convergence iteration (BP stops at convergence, so the output at
any cap >= iter equals the final output).

convergence rate = share of shots whose BP output reproduces the syndrome
(the predecoder's coverage); wrong-converged = converged but the logical
outcome is wrong; second-stage rate = 1 - convergence rate.

Usage: python3 phase6_testB.py [--smoke]
JSONs: artifacts/phase6/testB/ (resumable).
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
import scipy.sparse as sp

from src.ground_truth import build_ground_truth, PURE_MEAS
from src.readout_scaled import (generate_scaled_circuit,
                                mu_for_readout_error, rescale_readout_noise)
from src.soft_readout import sample_confidences

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
OUT = path.join(REPO_ROOT, "artifacts", "phase6", "testB")

CAPS = (5, 10, 20, 50)
F_HARDS = (0.0, 0.5)
P = 1e-3
ETAS = (5, 20)
B1_SHOTS = {5: 400_000, 7: 1_000_000, 9: 200_000}
B2_SHOTS = 200_000
MS_SCALE = 0.625


def dem_matrices(dem, keep_dets=None):
    '''H (dets x mechs, csr uint8), L (obs x mechs), priors. keep_dets:
    restrict rows to these detector ids (mechs with no kept detector are
    dropped); returns (H, L, priors, kept_col_ids).'''
    rows, cols, lrows, lcols = [], [], [], []
    priors = []
    nobs = 0
    col = 0
    col_ids = []
    det_map = None
    if keep_dets is not None:
        det_map = {d: i for i, d in enumerate(sorted(keep_dets))}
    eid = -1
    for ins in dem.flattened():
        if ins.type != "error":
            continue
        eid += 1
        dets = [t.val for t in ins.targets_copy()
                if t.is_relative_detector_id()]
        obs = [t.val for t in ins.targets_copy()
               if t.is_logical_observable_id()]
        if det_map is not None:
            dets = [det_map[x] for x in dets if x in det_map]
            if not dets:
                continue
        # XOR semantics: a detector listed twice cancels
        dd = [x for x in set(dets) if dets.count(x) % 2 == 1]
        oo = [x for x in set(obs) if obs.count(x) % 2 == 1]
        for x in dd:
            rows.append(x)
            cols.append(col)
        for x in oo:
            lrows.append(x)
            lcols.append(col)
            nobs = max(nobs, x + 1)
        priors.append(ins.args_copy()[0])
        col_ids.append(eid)
        col += 1
    nr = (max(rows) + 1) if det_map is None else len(det_map)
    H = sp.csr_matrix((np.ones(len(rows), np.uint8), (rows, cols)),
                      shape=(nr, col), dtype=np.uint8)
    L = sp.csr_matrix((np.ones(len(lrows), np.uint8), (lrows, lcols)),
                      shape=(max(nobs, 1), col), dtype=np.uint8)
    return H, L, np.array(priors), np.array(col_ids)


def _xor(a, b):
    return a * (1 - b) + b * (1 - a)


def _per_cap_record():
    return {c: {"conv": 0, "wrongconv": 0, "iter_sum": 0, "e2e_err": 0}
            for c in CAPS}


def b1_worker(args):
    from ldpc import BpDecoder
    import pymatching
    d, eta, seed, n = args["d"], args["eta"], args["seed"], args["n"]
    p = P
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    circ = generate_scaled_circuit(d, p, eta, d)
    dem = circ.detector_error_model(decompose_errors=True)
    sampler = dem.compile_sampler(seed=seed)
    rng = np.random.default_rng(seed + 7)
    gt = build_ground_truth(d, d)
    with open(path.join(REPO_ROOT, "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        d2s = pickle.load(f)
    xdets = sorted(d2s.keys())
    H, L, priors, col_ids = dem_matrices(dem, keep_dets=set(xdets))
    Ld = np.asarray(L.todense())[0]
    p_ro = eta * p
    mu = mu_for_readout_error(p_ro)
    # PURE_MEAS columns and their (ancilla, round) sites
    pm_cols, pm_sites = [], []
    eid_to_col = {e: c for c, e in enumerate(col_ids)}
    for eid, cls in enumerate(gt.err_class):
        if cls == PURE_MEAS and eid in eid_to_col:
            (a, r), = gt.misread_measurements([eid])
            pm_cols.append(eid_to_col[eid])
            pm_sites.append((a, r))
    pm_cols = np.array(pm_cols)
    p_rest = (priors[pm_cols] - p_ro) / (1.0 - 2.0 * p_ro)
    p_rest = np.clip(p_rest, 1e-9, 0.5)

    arms = ["hard"] + [f"soft{fh}" for fh in F_HARDS]
    decoders = {a: BpDecoder(H, error_channel=list(priors), max_iter=CAPS[-1],
                             bp_method="minimum_sum",
                             ms_scaling_factor=MS_SCALE, schedule="parallel")
                for a in arms}
    wts = np.log((1 - priors) / priors)
    matching = pymatching.Matching.from_check_matrix(
        H, weights=wts, faults_matrix=L)

    c = {"n": 0,
         "arm": {a: _per_cap_record() for a in arms},
         "mwpm_err": 0}
    chunk = max(64, min(2000, 20_000_000 // max(gt.num_errors, 1)))
    remaining = n
    while remaining > 0:
        m = min(chunk, remaining)
        remaining -= m
        det, obs, errs = sampler.sample(shots=m, return_errors=True)
        sx = det[:, xdets].astype(np.uint8)
        mw = matching.decode_batch(sx)[:, 0].astype(bool)
        for s in range(m):
            c["n"] += 1
            o = bool(obs[s][0])
            mw_err = int(mw[s] != o)
            c["mwpm_err"] += mw_err
            mis = gt.misread_measurements(np.flatnonzero(errs[s]))
            syn = sx[s]
            for a in arms:
                dec = decoders[a]
                if a == "hard":
                    pass
                else:
                    fh = float(a[4:])
                    conf, _ = sample_confidences(rng, d, ns, mis, mu,
                                                 f_hard=fh)
                    ch = priors.copy()
                    cvals = np.array([conf[r, q] for (q, r) in pm_sites])
                    ch[pm_cols] = _xor(cvals, p_rest)
                    dec.update_channel_probs(ch)
                out = dec.decode(syn)
                conv = bool(dec.converge)
                iters = int(dec.iter)
                pred = bool((Ld @ out) % 2)
                bp_err = int(pred != o)
                for cap in CAPS:
                    rec = c["arm"][a][cap]
                    if conv and iters <= cap:
                        rec["conv"] += 1
                        rec["iter_sum"] += iters
                        rec["wrongconv"] += bp_err
                        rec["e2e_err"] += bp_err
                    else:
                        rec["e2e_err"] += mw_err
    return c


def _bb_setup(eta):
    import sympy
    from qldpc import codes
    from qldpc.circuits import get_memory_experiment, SI1000NoiseModel
    x, y = sympy.symbols('x y')
    code = codes.BBCode({x: 6, y: 6}, x**3 + y + y**2, y**3 + x + x**2)
    circ = get_memory_experiment(code, num_rounds=6,
                                 noise_model=SI1000NoiseModel(P))
    circ, _ = rescale_readout_noise(circ, eta * P)
    dem = circ.detector_error_model(decompose_errors=False)
    return circ, dem


def b2_worker(args):
    from ldpc import BpDecoder, BpOsdDecoder, SoftInfoBpDecoder
    eta, seed, n = args["eta"], args["seed"], args["n"]
    p = P
    circ, dem = _bb_setup(eta)
    sampler = dem.compile_sampler(seed=seed)
    rng = np.random.default_rng(seed + 7)
    H, L, priors, _ = dem_matrices(dem)
    Ld = np.asarray(L.todense())
    nchk = 36
    p_ro = eta * p
    mu = mu_for_readout_error(p_ro)
    # time-like (pure measurement) mechanisms: 2 dets, no obs, spacing nchk
    pm_cols, pm_sites = [], []
    Hc = H.tocsc()
    Lc = L.tocsc()
    nrounds = 0
    for col in range(H.shape[1]):
        dets = Hc.indices[Hc.indptr[col]:Hc.indptr[col + 1]]
        if (len(dets) == 2 and Lc.indptr[col] == Lc.indptr[col + 1]
                and dets[1] - dets[0] == nchk):
            lo = int(dets[0])
            r, q = divmod(lo, nchk)
            pm_cols.append(col)
            pm_sites.append((q, r))
            nrounds = max(nrounds, r + 1)
    pm_cols = np.array(pm_cols)
    pm_index = {int(c): i for i, c in enumerate(pm_cols)}
    p_rest = np.clip((priors[pm_cols] - p_ro) / (1.0 - 2.0 * p_ro),
                     1e-9, 0.5)

    arms = ["hard"] + [f"soft{fh}" for fh in F_HARDS]
    bp = {a: BpDecoder(H, error_channel=list(priors), max_iter=CAPS[-1],
                       bp_method="minimum_sum", ms_scaling_factor=MS_SCALE,
                       schedule="parallel") for a in arms}
    osd = {a: BpOsdDecoder(H, error_channel=list(priors), max_iter=CAPS[-1],
                           bp_method="minimum_sum",
                           ms_scaling_factor=MS_SCALE, schedule="parallel",
                           osd_method="OSD_0") for a in arms}
    # soft-syndrome arm: H without measurement columns, soft syndrome LLRs
    keep = np.setdiff1d(np.arange(H.shape[1]), pm_cols)
    Hs = H[:, keep]
    Ls = Ld[:, keep]
    prs = priors[keep]
    si_dec = SoftInfoBpDecoder(Hs, error_channel=list(prs),
                               max_iter=CAPS[-1],
                               ms_scaling_factor=MS_SCALE)
    # detector -> the two readout sites whose LLRs bound its softness
    # detector (q, r) = meas (q, r) xor meas (q, r-1); r = 0 has one reading;
    # the final round r = nrounds is data-derived (treated as reliable).
    c = {"n": 0, "arm": {a: _per_cap_record() for a in arms},
         "si": {"conv": 0, "wrongconv": 0, "e2e_err": 0},
         "osd_alone_err": 0}
    chunk = 1000
    remaining = n
    nde = H.shape[0]
    while remaining > 0:
        m = min(chunk, remaining)
        remaining -= m
        det, obs, errs = sampler.sample(shots=m, return_errors=True)
        det = det.astype(np.uint8)
        for s in range(m):
            c["n"] += 1
            o = obs[s].astype(np.uint8)
            e = errs[s].astype(np.uint8)
            mis_sites = {pm_sites[pm_index[i]]
                         for i in np.flatnonzero(e) if i in pm_index}
            syn = det[s]
            conf = {}
            for fh in F_HARDS:
                conf[fh], _ = sample_confidences(rng, nrounds, nchk,
                                                 mis_sites, mu, f_hard=fh)
            for a in arms:
                if a == "hard":
                    ch = priors
                else:
                    fh = float(a[4:])
                    cf = conf[fh]
                    cvals = np.array([cf[r, q] for (q, r) in pm_sites])
                    ch = priors.copy()
                    ch[pm_cols] = _xor(cvals, p_rest)
                    bp[a].update_channel_probs(ch)
                    osd[a].update_channel_probs(ch)
                dec = bp[a]
                out = dec.decode(syn)
                conv = bool(dec.converge)
                iters = int(dec.iter)
                pred = (Ld @ out) % 2
                bp_err = int(bool(np.any(pred != o)))
                need_osd = (not conv) or iters > CAPS[0] or a == "hard"
                osd_err = 0
                if need_osd:
                    out2 = osd[a].decode(syn)
                    pred2 = (Ld @ out2) % 2
                    osd_err = int(bool(np.any(pred2 != o)))
                if a == "hard":
                    c["osd_alone_err"] += osd_err
                for cap in CAPS:
                    rec = c["arm"][a][cap]
                    if conv and iters <= cap:
                        rec["conv"] += 1
                        rec["iter_sum"] += iters
                        rec["wrongconv"] += bp_err
                        rec["e2e_err"] += bp_err
                    else:
                        rec["e2e_err"] += osd_err
            # soft-syndrome arm (f_hard = 0 confidences)
            cf = conf[0.0]
            llr_m = np.full(nde, 25.0)
            for (q, r) in pm_sites:
                lo = r * nchk + q
                hi = lo + nchk
                z = np.log((1 - cf[r, q]) / max(cf[r, q], 1e-12))
                llr_m[lo] = min(llr_m[lo], z)
                llr_m[hi] = min(llr_m[hi], z)
            soft_syn = np.where(syn > 0, -llr_m, llr_m)
            out3 = si_dec.decode(soft_syn)
            pred3 = (Ls @ out3) % 2
            si_err = int(bool(np.any(pred3 != o)))
            conv3 = bool(si_dec.converge)
            c["si"]["conv"] += int(conv3)
            c["si"]["e2e_err"] += si_err
            if conv3:
                c["si"]["wrongconv"] += si_err
    return c


def merge(res, arms, extra_keys=()):
    out = {"n": sum(r["n"] for r in res)}
    out["arm"] = {}
    for a in arms:
        out["arm"][a] = {}
        for cap in CAPS:
            agg = {k: int(sum(r["arm"][a][cap][k] for r in res))
                   for k in ("conv", "wrongconv", "iter_sum", "e2e_err")}
            out["arm"][a][str(cap)] = agg
    for k in extra_keys:
        if isinstance(res[0][k], dict):
            out[k] = {kk: int(sum(r[k][kk] for r in res))
                      for kk in res[0][k]}
        else:
            out[k] = int(sum(r[k] for r in res))
    return out


def summarize_point(raw, label):
    n = raw["n"]
    tab = {}
    for a, caps in raw["arm"].items():
        tab[a] = {}
        for cap, v in caps.items():
            conv = v["conv"]
            tab[a][cap] = {
                "convergence_rate": conv / n,
                "second_stage_rate": 1.0 - conv / n,
                "wrong_converged_rate": v["wrongconv"] / n,
                "mean_iters_converged": v["iter_sum"] / max(conv, 1),
                "e2e_ler": v["e2e_err"] / n,
                "e2e_errors": v["e2e_err"]}
    print(f"[{time.strftime('%H:%M:%S')}] {label}: n={n}; cap=50: " +
          "; ".join(f"{a}: conv {tab[a]['50']['convergence_rate']:.3f} "
                    f"wc {raw['arm'][a]['50']['wrongconv']} "
                    f"e2e {tab[a]['50']['e2e_ler']:.2e}"
                    for a in raw["arm"]), flush=True)
    return tab


def _pool_run(fn, key, shots, workers, extra):
    per = floor(shots / workers)
    ss = np.random.SeedSequence(abs(hash(("p6B",) + key)) % (2 ** 32))
    seeds = ss.generate_state(workers)
    argv = []
    for t in range(workers):
        a = {"seed": int(seeds[t]),
             "n": per + (shots % workers if t == workers - 1 else 0)}
        a.update(extra)
        argv.append(a)
    with Pool(workers) as pool:
        return pool.map(fn, argv)


def run_b1(d, eta, shots, workers):
    fn = path.join(OUT, f"b1_d={d}_eta={eta}.json")
    if path.exists(fn):
        print(f"skip {fn}", flush=True)
        return
    t0 = time.time()
    res = _pool_run(b1_worker, ("b1", d, eta), shots, workers,
                    {"d": d, "eta": eta})
    arms = list(res[0]["arm"].keys())
    raw = merge(res, arms, extra_keys=("mwpm_err",))
    out = {"test": "B1", "code": f"rotated surface d={d}", "d": d, "p": P,
           "eta": eta, "num_shots": raw["n"],
           "runtime_seconds": round(time.time() - t0, 1),
           "mwpm_alone_ler": raw["mwpm_err"] / raw["n"],
           "mwpm_alone_errors": raw["mwpm_err"],
           "arms": summarize_point(raw, f"B1 d={d} eta={eta}"),
           "raw": raw}
    os.makedirs(OUT, exist_ok=True)
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, fn)


def run_b2(eta, shots, workers):
    fn = path.join(OUT, f"b2_bb72_eta={eta}.json")
    if path.exists(fn):
        print(f"skip {fn}", flush=True)
        return
    t0 = time.time()
    res = _pool_run(b2_worker, ("b2", eta), shots, workers, {"eta": eta})
    arms = list(res[0]["arm"].keys())
    raw = merge(res, arms, extra_keys=("osd_alone_err", "si"))
    n = raw["n"]
    out = {"test": "B2", "code": "BBCode [[72,12,6]] circuit-level",
           "p": P, "eta": eta, "num_shots": n,
           "runtime_seconds": round(time.time() - t0, 1),
           "osd_alone_ler": raw["osd_alone_err"] / n,
           "soft_syndrome_bp": {
               "convergence_rate": raw["si"]["conv"] / n,
               "wrong_converged_rate": raw["si"]["wrongconv"] / n,
               "e2e_ler_bp_only": raw["si"]["e2e_err"] / n},
           "arms": summarize_point(raw, f"B2 eta={eta}"),
           "raw": raw}
    os.makedirs(OUT, exist_ok=True)
    tmp = fn + ".tmp"
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
    os.replace(tmp, fn)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int,
                    default=int(os.environ.get("PHASE6_WORKERS", 44)))
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    os.nice(10)
    t0 = time.time()
    if a.smoke:
        run_b1(5, 5, 4000, 8)
        run_b2(5, 1500, 8)
        return
    for eta in ETAS:
        for d in (5, 7, 9):
            run_b1(d, eta, B1_SHOTS[d], a.workers)
    for eta in ETAS:
        run_b2(eta, B2_SHOTS, a.workers)
    print(f"Test B total: {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
