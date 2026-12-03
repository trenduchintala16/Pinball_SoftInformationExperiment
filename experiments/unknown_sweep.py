'''
Phase 3, D2: stage-U sweep (src/predecoders_unknown.py,
docs/unknown_stage.md).

Paired samples per (d, p). Per forwarded window, for each f_hard:
  * R-only at threshold t = u for every u in the grid (matched control);
  * stage U on (a) the upstream residual (use_R=False) and (b) the
    R(t=0.001) residual (use_R=True). ONE exhaustive search at the
    loosest u and k_enum (= 3 unless pruned) gives every
    (u, k_max, tiebreak) decision (decide(); equivalence with
    PinballUnknown.decode_batch is pytest-verified).
  * the oracle ceiling (independent of f_hard) on the same samples.

Pruning rule (task): if the projected time per (d, p, f_hard) point
exceeds 20 min, drop k_max=3 first (k_enum=2), then u=0.3. In this
shared-search design u=0.3 costs nothing extra (its candidates are a
subset of u=0.001's), so the second step saves no time. The hard backstop
is a per-(d, p) deadline (--deadline-min), recorded in the JSON.

Usage:
  python3 unknown_sweep.py                                # D2 grid
  python3 unknown_sweep.py -d 7 -n 5000000 -o .../unknown_sweep_d7x   # D2x
  python3 unknown_sweep.py -d 5 -e 0.001 -n 20000 -o <dir>             # smoke
Writes one JSON per (d, p, f_hard) (skips (d, p) if all three exist).
'''

import argparse
import time
from math import log2
from os import path

import numpy as np

import phase3_common as C
from src.forwarded_census import ForwardedCensus
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import decide, brute_cost, MAX_RESIDUAL_DEFAULT
from src.soft_readout import mu_for_error_rate, sample_confidences

F_HARDS = [0.0, 0.3, 0.6]
US = [0.3, 0.1, 0.03, 0.01, 0.003, 0.001]
KS = [1, 2, 3]
TBS = ["none", "confidence"]
R_T = 0.001                      # stage R threshold when use_R
LOCALITY = 2
SHOTS = {7: 500_000, 9: 300_000, 11: 200_000, 15: 100_000}
COST_BINS = 20                   # log2 bins of brute-force cost
CAND_BINS = 64


def _zeros(*shape):
    return np.zeros(shape, np.int64)


def worker(args):
    d, p, seed, n, k_enum = args
    dem, d2s, gt, tables = C.get_setup(d, p)
    R = d + 1
    ns = tables.ns
    syn, obs, errs, _ = C.sample_windows(d, p, seed, n)
    rng = np.random.default_rng(seed + 1)
    mu = mu_for_error_rate(p)
    base = PinballSoftRescue(d, R, rescue_threshold=1.0)
    rdecs = [PinballSoftRescue(d, R, rescue_threshold=u) for u in US]
    cen = ForwardedCensus(d, tables, gt, locality=LOCALITY)
    obsq = tables.obs_qubits
    left = [i * d for i in range(d)]
    near = tables.near_measurements(LOCALITY, R, d)

    nF, nU, nK, nT = len(F_HARDS), len(US), len(KS), len(TBS)
    sh = (nF, 2, nU, nK, nT)
    c = {"n_shots": np.array(n), "n_cx_up": np.array(0),
         "n_wrong_up": np.array(0),
         "r_cx": _zeros(nF, nU), "r_wrong": _zeros(nF, nU),
         "r_resc": _zeros(nF, nU), "r_resc_true": _zeros(nF, nU),
         "u_cx": _zeros(*sh), "u_wrong": _zeros(*sh),
         "u_applied": _zeros(*sh), "u_applied_wrong": _zeros(*sh),
         "u_true_all": _zeros(*sh), "u_exact": _zeros(*sh),
         "u_ambig": _zeros(*sh), "u_size": _zeros(*(sh + (4,))),
         "u_cost_sum": _zeros(*sh), "u_cost_max": _zeros(*sh),
         "u_cost_hist": _zeros(*(sh + (COST_BINS,))),
         "u_cand_sum": _zeros(*sh), "u_nsol_sum": _zeros(*sh),
         "u_searched": _zeros(nF, 2), "u_capped": _zeros(nF, 2),
         "u_pruned_checks": _zeros(nF, 2),
         "u_cand_hist": _zeros(nF, 2, CAND_BINS),
         "u_size0": _zeros(nF, 2),
         "oracle_r_size": _zeros(4), "oracle_r_correct": _zeros(4),
         "oracle_u_size": _zeros(4), "oracle_u_correct": _zeros(4)}

    def par(qs):
        return sum(q in obsq for q in qs) % 2

    for s in range(n):
        w = syn[s]
        if not np.any(w):
            continue
        obs_flip = bool(obs[s][0])
        work = w.copy()
        bcorr, bcx = base.decode_batch(work)
        if not bcx:
            wrong = base.is_logical_error(None, bcorr, obs_flip)
            c["n_wrong_up"] += wrong
            if wrong:
                c["r_wrong"] += 1
                c["u_wrong"] += 1
            continue
        c["n_cx_up"] += 1
        eids = np.flatnonzero(errs[s])
        mis = gt.misread_measurements(eids)
        par0 = int(np.bitwise_xor.reduce(bcorr[left]))
        true_class = int(obs_flip) ^ par0
        flags0 = [int(x) for x in np.flatnonzero(work)]

        # oracle (f_hard independent)
        for key, restricted in (("r", True), ("u", False)):
            m, ok = cen.oracle(flags0, mis, R, d, restricted, true_class)
            c[f"oracle_{key}_size"][0 if m is None else m] += 1
            if m is not None and ok:
                c[f"oracle_{key}_correct"][m] += 1
        mis_meas = {t * ns + a for (a, t) in mis if 0 <= t < d}

        for fi, fh in enumerate(F_HARDS):
            conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
            residR = corrR = None
            for ui, u in enumerate(US):
                dec = rdecs[ui]
                resid = work.copy()
                corr = bcorr.copy()
                dec.set_confidences(conf)
                dec.reset_log()
                dec._stage_r(resid, corr)
                for _, _, hyps, _ in dec.rescues:
                    c["r_resc"][fi, ui] += 1
                    if any(h in mis for h in hyps):
                        c["r_resc_true"][fi, ui] += 1
                rcx = bool(np.any(resid))
                if rcx:
                    c["r_cx"][fi, ui] += 1
                elif dec.is_logical_error(None, corr, obs_flip):
                    c["r_wrong"][fi, ui] += 1
                if u == R_T:
                    residR, corrR = resid, corr

            for ri, (resid, corr) in enumerate(((work, bcorr),
                                                (residR, corrR))):
                flags = [int(x) for x in np.flatnonzero(resid)]
                if not flags:   # stage R resolved it (ri == 1)
                    if dec.is_logical_error(None, corr, obs_flip):
                        c["u_wrong"][fi, ri] += 1
                    continue
                if len(flags) > MAX_RESIDUAL_DEFAULT:
                    c["u_capped"][fi, ri] += 1
                    c["u_cx"][fi, ri] += 1
                    continue
                parc = int(np.bitwise_xor.reduce(corr[left]))
                res = tables.search(flags, conf, min(US), k_enum, LOCALITY,
                                    R)
                c["u_searched"][fi, ri] += 1
                c["u_pruned_checks"][fi, ri] += res.pruned_checks
                c["u_cand_hist"][fi, ri, min(len(res.cand),
                                             CAND_BINS - 1)] += 1
                c["u_size0"][fi, ri] += any(x.size == 0
                                            for x in res.solutions)
                region = set()
                for f in flags:
                    region.update(near[f])
                true_local = {m for m in mis_meas if m in region}
                n_u = [int(np.count_nonzero(res.cand_conf > u)) for u in US]
                for ui, u in enumerate(US):
                    for ki, k in enumerate(KS):
                        if k > k_enum:
                            continue
                        if not res.solutions:
                            cost = brute_cost(n_u[ui], None, k)
                            for ti in range(nT):
                                idx = (fi, ri, ui, ki, ti)
                                c["u_cx"][idx] += 1
                                c["u_cost_sum"][idx] += cost
                                c["u_cost_max"][idx] = max(
                                    c["u_cost_max"][idx], cost)
                                c["u_cost_hist"][idx + (min(
                                    int(log2(cost)), COST_BINS - 1),)] += 1
                                c["u_cand_sum"][idx] += n_u[ui]
                            continue
                        for ti, tb in enumerate(TBS):
                            idx = (fi, ri, ui, ki, ti)
                            dd = decide(res, u, k, tb)
                            c["u_cost_sum"][idx] += dd.brute_cost
                            c["u_cost_max"][idx] = max(c["u_cost_max"][idx],
                                                       dd.brute_cost)
                            c["u_cost_hist"][idx + (min(
                                int(log2(dd.brute_cost)),
                                COST_BINS - 1),)] += 1
                            c["u_cand_sum"][idx] += dd.n_candidates
                            c["u_nsol_sum"][idx] += dd.n_min_solutions
                            if dd.status != "applied":
                                c["u_cx"][idx] += 1
                                c["u_ambig"][idx] += dd.status == "ambiguous"
                                continue
                            c["u_applied"][idx] += 1
                            c["u_size"][idx + (dd.min_size,)] += 1
                            S = set(dd.solution.meas)
                            c["u_true_all"][idx] += S <= mis_meas
                            c["u_exact"][idx] += S == true_local
                            if (parc ^ par(dd.correction)) != obs_flip:
                                c["u_wrong"][idx] += 1
                                c["u_applied_wrong"][idx] += 1
    return c


def rows_for_fhard(cnt, fi, k_enum):
    n = int(cnt["n_shots"])

    def stats(n_cx, n_wrong):
        simple = n - n_cx
        return {"coverage_pct": 100.0 * simple / n,
                "n_complex": int(n_cx), "n_wrong": int(n_wrong),
                "wrong_rate": n_wrong / n,
                "wrong_rate_upper95": C.wilson_upper(int(n_wrong), n),
                "l1_accuracy_pct": 100.0 * (1 - n_wrong / max(simple, 1)),
                "bandwidth_reduction": n / max(n_cx, 1)}

    up = stats(int(cnt["n_cx_up"]), int(cnt["n_wrong_up"]))
    r_rows = []
    for ui, u in enumerate(US):
        row = {"threshold": u}
        row.update(stats(cnt["r_cx"][fi, ui], cnt["r_wrong"][fi, ui]))
        rs = int(cnt["r_resc"][fi, ui])
        row["rescues_per_window"] = rs / n
        row["rescue_true_frac"] = int(cnt["r_resc_true"][fi, ui]) / max(rs, 1)
        r_rows.append(row)
    u_rows = []
    for ri, useR in enumerate((False, True)):
        for ui, u in enumerate(US):
            for ki, k in enumerate(KS):
                if k > k_enum:
                    continue
                for ti, tb in enumerate(TBS):
                    idx = (fi, ri, ui, ki, ti)
                    row = {"use_R": useR, "u_threshold": u, "k_max": k,
                           "tiebreak": tb}
                    row.update(stats(cnt["u_cx"][idx], cnt["u_wrong"][idx]))
                    ap = int(cnt["u_applied"][idx])
                    srch = int(cnt["u_searched"][fi, ri])
                    row.update({
                        "u_resolutions_per_window": ap / n,
                        "u_applied": ap,
                        "u_applied_wrong": int(cnt["u_applied_wrong"][idx]),
                        "u_true_frac": int(cnt["u_true_all"][idx]) /
                        max(ap, 1),
                        "u_exact_frac": int(cnt["u_exact"][idx]) / max(ap, 1),
                        "u_ambiguous_forwarded": int(cnt["u_ambig"][idx]),
                        "size_hist": [int(x) for x in cnt["u_size"][idx]],
                        "searched_windows": srch,
                        "mean_candidates": int(cnt["u_cand_sum"][idx]) /
                        max(srch, 1),
                        "mean_brute_cost": int(cnt["u_cost_sum"][idx]) /
                        max(srch, 1),
                        "max_brute_cost": int(cnt["u_cost_max"][idx]),
                        "cost_hist_log2": [int(x) for x in
                                           cnt["u_cost_hist"][idx]],
                        "mean_min_solutions":
                        int(cnt["u_nsol_sum"][idx]) / max(srch, 1),
                    })
                    u_rows.append(row)
    f = int(cnt["n_cx_up"])
    orc = {}
    for key, name in (("r", "restricted"), ("u", "unrestricted")):
        ok = cnt[f"oracle_{key}_correct"]
        orc[name] = {f"k<={k}": {
            "recoverable_correct_frac_of_forwarded":
            float(np.sum(ok[1:k + 1])) / max(f, 1),
            "coverage_ceiling_pct":
            100.0 * (1 - (f - float(np.sum(ok[1:k + 1]))) / n)}
            for k in (1, 2, 3)}
    extra = {"searched": cnt["u_searched"][fi].tolist(),
             "capped": cnt["u_capped"][fi].tolist(),
             "pruned_checks": cnt["u_pruned_checks"][fi].tolist(),
             "size0_solutions": cnt["u_size0"][fi].tolist(),
             "candidates_hist": cnt["u_cand_hist"][fi].tolist()}
    return up, r_rows, u_rows, orc, extra


def run_point(d, p, shots, outdir, deadline_min, prune_min):
    fns = [path.join(outdir, f"d={d}_e={p:.4f}_fh={fh}.json")
           for fh in F_HARDS]
    if all(path.exists(f) for f in fns):
        C.log(f"D2 d={d} p={p}: exists, skipping")
        return
    t0 = time.time()
    size, nch = C.chunk_plan(shots, 4 * C.n_workers())
    meta = {"exp": "unknown_sweep", "d": d, "p": p, "shots": shots,
            "chunk": size, "us": US, "ks": KS, "fh": F_HARDS}
    ck = path.join(outdir, "_partial", f"d={d}_e={p:.4f}.json")

    def mk(i, k_enum=3):
        return (d, p, C.stable_seed("D2", d, p, i),
                C.chunk_shots(i, size, nch, shots), k_enum)

    def first_wave(elapsed, n_done, cnt):
        proj = elapsed * nch / n_done / len(F_HARDS)  # per f_hard point
        C.log(f"D2 d={d} p={p}: first wave {elapsed:.0f}s, projected "
              f"{proj / 60:.1f} min per (d,p,f_hard) point")
        if proj > prune_min * 60:
            C.log(f"D2 d={d} p={p}: PRUNE k_max=3 (projected > "
                  f"{prune_min} min); u=0.3 retained (costs nothing in "
                  f"the shared search)")
            return {"k_enum": 2}
        return None

    C.log(f"D2 d={d} p={p}: {shots} shots in {nch} chunks")
    cnt, done, stopped, ov = C.run_chunks(
        worker, mk, nch, ck, meta, deadline_s=deadline_min * 60,
        label=f"D2 d={d} p={p}", on_first_wave=first_wave)
    k_enum = ov.get("k_enum", 3)
    runtime = time.time() - t0
    for fi, fh in enumerate(F_HARDS):
        up, r_rows, u_rows, orc, extra = rows_for_fhard(cnt, fi, k_enum)
        out = {"experiment": "D2_unknown_sweep", "distance": d,
               "error_rate": p, "f_hard": fh,
               "num_shots": int(cnt["n_shots"]), "requested_shots": shots,
               "stopped_by_deadline": stopped, "chunks": len(done),
               "runtime_seconds_dp": round(runtime, 1),
               "workers": C.n_workers(), "k_enum": k_enum,
               "pruned": ({"k_max=3": "dropped (projected time)"}
                          if k_enum < 3 else {}),
               "locality": LOCALITY, "max_residual": MAX_RESIDUAL_DEFAULT,
               "rescue_threshold_for_use_R": R_T,
               "confidence_model": "synthetic Gaussian, mu=-ndtri(5p) "
               "(optimistic; see src/soft_readout.py)",
               "upstream": up, "R_only": r_rows, "U": u_rows,
               "oracle": orc, "search": extra}
        C.atomic_write_json(fns[fi], out)
    # brief console summary at f_hard = 0 and 0.6
    for fi in (0, 2):
        up, r_rows, u_rows, orc, _ = rows_for_fhard(cnt, fi, k_enum)
        rr = next(r for r in r_rows if r["threshold"] == R_T)
        best = max((r for r in u_rows if r["n_wrong"] <= up["n_wrong"]),
                   key=lambda r: r["coverage_pct"], default=None)
        msg = (f"D2 d={d} p={p} fh={F_HARDS[fi]}: up cov "
               f"{up['coverage_pct']:.2f}% wrong {up['n_wrong']} | R(0.001) "
               f"{rr['coverage_pct']:.2f}% wrong {rr['n_wrong']}")
        if best:
            msg += (f" | best-safe U {best['coverage_pct']:.2f}% wrong "
                    f"{best['n_wrong']} (u={best['u_threshold']} "
                    f"k={best['k_max']} R={best['use_R']} "
                    f"tb={best['tiebreak']}, true "
                    f"{100 * best['u_true_frac']:.0f}%)")
        msg += (f" | oracle k<=3 ceiling "
                f"{orc['restricted']['k<=3']['coverage_ceiling_pct']:.2f}%")
        C.log(msg)
    C.log(f"D2 d={d} p={p} done in {runtime:.0f}s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[7, 9, 11, 15])
    ap.add_argument("-e", "--error_rates", nargs="*", type=float,
                    default=[5e-4, 1e-3])
    ap.add_argument("-n", "--num_shots", type=int, default=None)
    ap.add_argument("-o", "--output_dir",
                    default=path.join(C.ART, "unknown_sweep"))
    ap.add_argument("--deadline-min", type=float, default=90.0,
                    help="hard per-(d,p) backstop")
    ap.add_argument("--prune-min", type=float, default=20.0,
                    help="projected minutes per (d,p,f_hard) point that "
                    "triggers dropping k_max=3")
    a = ap.parse_args()
    ok = True
    for d in a.distances:
        for p in a.error_rates:
            ok &= C.guarded(run_point, d, p, a.num_shots or SHOTS[d],
                            a.output_dir, a.deadline_min, a.prune_min)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
