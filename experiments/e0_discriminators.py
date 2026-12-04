'''
Phase 4, E0: discriminator characterization (trace model only, no QEC).

For p in {5e-4, 1e-3} and T1 in {20, 50, 100, 200} us (plus T1 = inf
references, a Gamma_up sensitivity check at p = 1e-3, T1 = 50 us, and the
device-calibrated library used in E4), build the readout library:
10^6 (2^20) traces per prepared state, discriminator thresholds and lookup
tables fitted on a disjoint calibration set of 2^20 traces per state. The
libraries are cached under cache/phase4/ and reused by E1-E4.

Per point and discriminator it reports:
- assignment error per prepared state, misread rate (equal priors)
- decay- vs noise-induced share of misreads (excitation counts with decay
  as "transition-induced")
- effective f_hard: fraction of misreads with conf-of-misread <= t = 0.001
  (stage R fires only when conf > t), overall and per cause
- veto pass rate on CORRECT readouts: P(conf > t | correct). This is the
  other half of stage R's veto selectivity.
- herald precision and recall for transition events, herald recall on
  transition-induced misreads, herald false-alarm rate
- calibration curve: log-spaced bins of predicted conf vs empirical
  misread fraction
- library-vs-direct validation: 2^17 fresh traces per state through the
  same calibrated bank. Misread rate, f_hard and transition rate agree
  within statistical error.

Usage: python3 e0_discriminators.py [--n_lib 1048576] [--quick]
'''

import argparse
import time
from multiprocessing import get_context
from os import path

import numpy as np

import phase4_common as C

T = C.T_RESCUE
PS = [1e-3, 5e-4]
T1S = [50, 20, 100, 200]


def point_list(quick=False):
    pts = []
    for p in PS:
        for T1 in T1S + [None]:
            pts.append(("si1000", p, T1, 0.0))
    if not quick:
        # Gamma_up sensitivity (per us): 1/(5 ms) ~ 1% thermal population at
        # T1 = 50 us, and 1/(1 ms)
        pts += [("si1000", 1e-3, 50, 2e-4), ("si1000", 1e-3, 50, 1e-3)]
        pts.append(("device",))
    return pts


def point_name(key):
    if key[0] == "device":
        return "device"
    _, p, T1, gu = key
    return f"p={p:g}_T1={T1}_gu={gu:g}"


def calib_curve(conf, mis):
    edges = np.concatenate([[0.0], np.logspace(-7, np.log10(0.5), 29)])
    idx = np.clip(np.searchsorted(edges, conf, side="right") - 1, 0,
                  len(edges) - 2)
    rows = []
    for b in range(len(edges) - 1):
        m = idx == b
        nb = int(m.sum())
        if nb == 0:
            continue
        rows.append({"lo": float(edges[b]), "hi": float(edges[b + 1]),
                     "n": nb, "pred_mean": float(conf[m].mean()),
                     "emp_misread": float(mis[m].mean()),
                     "n_misread": int(mis[m].sum())})
    return rows


def disc_stats(lib, k):
    o = lib.out[k]
    st = {}
    hard = o["hard"]
    conf = o["conf"].astype(np.float64)
    her = o["herald"]
    tr = lib.trans
    mis = np.stack([hard[s] != s for s in (0, 1)])
    st["assign_err"] = {str(s): float(mis[s].mean()) for s in (0, 1)}
    st["misread_rate"] = float(mis.mean())
    M, TR, CF, HR = mis.ravel(), tr.ravel(), conf.ravel(), her.ravel()
    nm = int(M.sum())
    st["n_misreads"] = nm
    st["decay_share"] = float((M & TR).sum() / max(nm, 1))
    st["noise_share"] = 1.0 - st["decay_share"]
    hardm = M & (CF <= T)
    st["f_hard_eff"] = float(hardm.sum() / max(nm, 1))
    st["f_hard_eff_decay"] = float((hardm & TR).sum()
                                   / max((M & TR).sum(), 1))
    st["f_hard_eff_noise"] = float((hardm & ~TR).sum()
                                   / max((M & ~TR).sum(), 1))
    st["hard_misread_rate"] = float(hardm.mean())
    st["veto_pass_correct"] = float(((~M) & (CF > T)).sum()
                                    / max((~M).sum(), 1))
    st["veto_pass_misread"] = 1.0 - st["f_hard_eff"]
    st["sum_conf_over_misreads"] = float(CF.sum() / max(nm, 1))
    nh = int(HR.sum())
    st["herald_rate"] = float(HR.mean())
    st["herald_precision_trans"] = float((HR & TR).sum() / nh) if nh else None
    st["herald_recall_trans"] = float((HR & TR).sum() / max(TR.sum(), 1)) \
        if TR.any() else None
    st["herald_recall_trans_misread"] = float(
        (HR & TR & M).sum() / max((TR & M).sum(), 1)) if (TR & M).any() \
        else None
    st["herald_precision_misread"] = float((HR & M).sum() / nh) if nh \
        else None
    st["herald_false_alarm"] = float((HR & ~TR).sum() / max((~TR).sum(), 1))
    st["calibration_curve"] = calib_curve(CF, M)
    # misread vs decay time (state 1 only): where do decay misreads come from
    td = lib.t_trans[1]
    fin = np.isfinite(td)
    if fin.any():
        bins = np.linspace(0, lib.spec.params.T_RO, 22)
        bi = np.clip(np.digitize(td[fin], bins) - 1, 0, 20)
        m1 = mis[1][fin]
        h1 = (conf[1][fin] <= T) & m1
        st["by_decay_time"] = [
            {"t_lo": float(bins[b]), "t_hi": float(bins[b + 1]),
             "n": int((bi == b).sum()),
             "misread_frac": float(m1[bi == b].mean()) if (bi == b).any()
             else None,
             "hard_misread_frac": float(h1[bi == b].mean())
             if (bi == b).any() else None}
            for b in range(21)]
    return st


def validate_vs_direct(lib, n=1 << 17, seed=999):
    from src.discriminators import DiscriminatorBank
    from src.trace_readout import generate_traces
    spec = lib.spec
    bank = DiscriminatorBank(spec.params, discs=spec.discs,
                             herald_fa=spec.herald_fa)
    bank.calibrate(np.random.default_rng(spec.calib_seed),
                   spec.calib_n_per_state)
    rng = np.random.default_rng(seed)
    out = {}
    for s in (0, 1):
        y, td = generate_traces(rng, spec.params, np.full(n, s))
        res = bank.run(y)
        idx = rng.integers(0, lib.L, n)
        row = {"trans_direct": float(np.isfinite(td).mean()),
               "trans_lib": float(lib.trans[s, idx].mean())}
        for k in spec.discs:
            hd, _, cd, _ = res[k]
            hl = lib.out[k]["hard"][s, idx]
            cl = lib.out[k]["conf"][s, idx]
            md, ml = hd != s, hl != s
            row[k] = {"mis_direct": float(md.mean()),
                      "mis_lib": float(ml.mean()),
                      "z_mis": float((ml.mean() - md.mean()) /
                                     np.sqrt(max(md.mean() + ml.mean(),
                                                 1e-12) / n)),
                      "hardmis_direct": float((md & (cd <= T)).mean()),
                      "hardmis_lib": float((ml & (cl <= T)).mean())}
        out[str(s)] = row
    zs = [abs(out[s][k]["z_mis"]) for s in out for k in spec.discs]
    out["max_abs_z_misread"] = float(max(zs))
    return out


def run_point(args):
    key, n_lib, outdir = args
    import os
    fn = path.join(outdir, f"{point_name(key)}.json")
    if path.exists(fn):
        return fn, "exists"
    t0 = time.time()
    spec, cal = C.lib_spec(key)
    if n_lib != spec.n_per_state:
        spec.n_per_state = n_lib
        spec.calib_n_per_state = min(spec.calib_n_per_state, n_lib)
    from src.trace_readout import get_library
    lib = get_library(spec)
    p = spec.params
    res = {"key": list(key), "calibration": cal,
           "params": {"snr": p.snr, "T1_ns": p.T1, "gamma_up_per_ns":
                      p.gamma_up, "T_RO": p.T_RO, "dt": p.dt,
                      "tau_r": p.tau_r, "N": p.N,
                      "T1_over_TRO": p.T1 / p.T_RO},
           "n_per_state": lib.L, "library": lib.meta,
           "rescue_threshold": T, "discs": {}}
    for k in spec.discs:
        res["discs"][k] = disc_stats(lib, k)
    res["validation_vs_direct"] = validate_vs_direct(
        lib, n=min(1 << 17, n_lib))
    res["runtime_s"] = round(time.time() - t0, 1)
    res["pid"] = os.getpid()
    C.atomic_write_json(fn, res)
    return fn, f"{res['runtime_s']}s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n_lib", type=int, default=1 << 20)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--procs", type=int, default=8)
    ap.add_argument("-o", "--outdir", default=path.join(C.ART, "E0"))
    a = ap.parse_args()
    pts = point_list(a.quick)
    C.log(f"E0: {len(pts)} points, n_lib={a.n_lib}, procs={a.procs}")
    ctx = get_context("fork")
    with ctx.Pool(a.procs) as pool:
        for fn, msg in pool.imap_unordered(
                _guarded_point, [(k, a.n_lib, a.outdir) for k in pts]):
            C.log(f"E0 {fn}: {msg}")
    # one-line summary per point
    for k in pts:
        fn = path.join(a.outdir, f"{point_name(k)}.json")
        if not path.exists(fn):
            continue
        r = C.load_json(fn)
        C.log(f"{point_name(k)} snr={r['params']['snr']:.3f} feasible="
              f"{r['calibration']['feasible']} val max|z|="
              f"{r['validation_vs_direct']['max_abs_z_misread']:.2f}")
        for dk, s in r["discs"].items():
            C.log(f"   {dk:5s} mis={s['misread_rate']:.5f} decay="
                  f"{s['decay_share']:.3f} f_hard={s['f_hard_eff']:.3f} "
                  f"pass_correct={s['veto_pass_correct']:.3f} herald P/R="
                  f"{s['herald_precision_trans']}/{s['herald_recall_trans']}")


def _guarded_point(args):
    import traceback
    try:
        return run_point(args)
    except Exception:
        return (str(args[0]), "FAILED\n" + traceback.format_exc())


if __name__ == "__main__":
    main()
