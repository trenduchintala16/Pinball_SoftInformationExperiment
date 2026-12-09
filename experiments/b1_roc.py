'''
Phase 4b, B1: discriminator ROC and sanity checks (trace model only).

For every discriminator, T1 in {20, 50, 100, 200} us and p in
{5e-4, 1e-3} (plus the device library), on the stratified library
(2^21 = 2.1M traces per prepared state):

- hard-decision error per prepared state and overall;
- ROC of the flag "confidence-of-misread > t" (rule R) and of
  "confidence-of-misread > t, or herald" (rule HR, the brief's definition):
  TPR = flagged fraction of that discriminator's misreads, FPR = flagged
  fraction of its correct readouts; AUC; TPR at FPR in {1e-4, 1e-3, 1e-2}
  with binomial standard errors; the herald floor of rule HR;
- the error-reject ("Chow") curve: unflagged-misread rate per readout vs
  fraction of ALL readouts flagged. This is the plane in which the exact
  posterior (D2) is provably optimal;
- reliability curve and expected calibration error (ECE) of the
  confidence;
- the operating point phase 4 actually used (phase-4 confidence > 0.001,
  without and with herald): FPR, TPR, f_hard;
- sanity checks on D2: (i) lowest hard error (paired McNemar z against
  every other discriminator); (ii) Chow-curve dominance at matched flag
  rate; (iii) the brief's ROC comparison (TPR at matched FPR), reported
  with z-scores. See docs/phase4b_predictions.md, definition 5.

Usage: python3 b1_roc.py [--procs 10] [--quick]
'''

import argparse
import time
from multiprocessing import get_context
from os import path

import numpy as np

import phase4b_common as B
from b0_calibration import key_name

FPRS = (1e-4, 1e-3, 1e-2)
ROC_GRID = np.unique(np.concatenate([np.logspace(-5, 0, 61)]))
FLAG_GRID = np.logspace(-4, np.log10(0.5), 40)


def keys(quick=False):
    ks = [("si1000", p, T1, 0.0) for p in (1e-3, 5e-4)
          for T1 in (20, 50, 100, 200)] + [("device",)]
    return ks[1:2] if quick else ks


def roc_from_scores(score, mis, forced=None):
    '''Exact ROC from a score (higher = more suspicious). `forced` readouts
    are always flagged. Returns dict with the curve on ROC_GRID, AUC,
    TPR at FPRS, floor.'''
    cor = ~mis
    n_m, n_c = int(mis.sum()), int(cor.sum())
    if forced is None:
        forced = np.zeros(len(score), bool)
    f_c = int((forced & cor).sum())
    f_m = int((forced & mis).sum())
    rest = ~forced
    s_c = np.sort(score[rest & cor])
    s_m = np.sort(score[rest & mis])
    # distinct thresholds: for target FPR f, flag the k largest correct
    out = {"n_misread": n_m, "n_correct": n_c,
           "floor_fpr": f_c / n_c, "floor_tpr": f_m / max(n_m, 1)}

    def tpr_at(f):
        k = int(round(f * n_c)) - f_c
        if k < 0:
            return None, None
        if k == 0:
            t = np.inf
        elif k >= len(s_c):
            t = -np.inf
        else:
            t = s_c[len(s_c) - k - 1]   # flag score > t
        fc = len(s_c) - np.searchsorted(s_c, t, side="right")
        fm = len(s_m) - np.searchsorted(s_m, t, side="right")
        return (fm + f_m) / max(n_m, 1), (fc + f_c) / n_c

    curve = []
    for f in ROC_GRID:
        tp, fr = tpr_at(f)
        if tp is not None:
            curve.append([float(fr), float(tp)])
    out["curve"] = curve
    out["tpr_at"] = {}
    for f in FPRS:
        tp, fr = tpr_at(f)
        if tp is None:
            out["tpr_at"][f"{f:g}"] = None
        else:
            out["tpr_at"][f"{f:g}"] = {
                "tpr": float(tp), "fpr": float(fr),
                "se": float(np.sqrt(max(tp * (1 - tp), 1e-12) / max(n_m, 1)))}
    # AUC by rank statistic (ties count half); forced = top rank
    sc = np.where(forced, np.inf, score.astype(np.float64))
    order = np.argsort(sc, kind="stable")
    ranks = np.empty(len(sc))
    ss = sc[order]
    # average ranks for ties
    uniq, inv, cnts = np.unique(ss, return_inverse=True, return_counts=True)
    cum = np.cumsum(cnts)
    avg = cum - (cnts - 1) / 2.0
    ranks[order] = avg[inv]
    out["auc"] = float((ranks[mis].sum() - n_m * (n_m + 1) / 2.0)
                       / max(n_m * n_c, 1))
    return out


def chow_curve(score, mis):
    '''Unflagged-misread rate per readout at total flag fractions
    FLAG_GRID (flag the highest scores).'''
    n = len(score)
    # Ties are broken at random. (The first B1 run broke ties by array
    # order, which puts prepared state 0 first and so leaks the label for
    # coarse lookup-table scores: D0L, with 40 distinct values, then
    # appeared to beat D2 at T1 = 200 us. Scoring bug, fixed here.)
    tie = np.random.default_rng(20261209).random(n)
    order = np.lexsort((tie, -score.astype(np.float64)))
    cm = np.cumsum(mis[order])
    tot = int(mis.sum())
    rows = []
    for f in FLAG_GRID:
        k = int(round(f * n))
        fl = int(cm[k - 1]) if k > 0 else 0
        rows.append([float(k / n), float((tot - fl) / n), tot - fl])
    return rows


def reliability(conf, mis):
    edges = np.concatenate([[0.0], np.logspace(-7, np.log10(0.5), 29),
                            [1.0]])
    idx = np.clip(np.searchsorted(edges, conf, side="right") - 1, 0,
                  len(edges) - 2)
    n = np.bincount(idx, minlength=len(edges) - 1).astype(float)
    sp = np.bincount(idx, weights=conf, minlength=len(edges) - 1)
    sm = np.bincount(idx, weights=mis.astype(float),
                     minlength=len(edges) - 1)
    rows = []
    ece = 0.0
    for b in range(len(n)):
        if n[b] == 0:
            continue
        pm, em = sp[b] / n[b], sm[b] / n[b]
        ece += n[b] / len(conf) * abs(pm - em)
        rows.append({"lo": float(edges[b]), "hi": float(edges[b + 1]),
                     "n": int(n[b]), "pred_mean": float(pm),
                     "emp_misread": float(em), "n_misread": int(sm[b])})
    base = float(mis.mean())
    return rows, float(ece), float(ece / max(base, 1e-12))


def run_point(args):
    key, outdir = args
    fn = path.join(outdir, f"{key_name(key)}.json")
    if path.exists(fn):
        return fn, "exists"
    t0 = time.time()
    lib = B.get_lib(key)
    res = {"key": list(key), "n_per_state": lib.L,
           "library": {k: v for k, v in lib.meta.items() if k != "bank"},
           "bank": lib.meta["bank"], "discs": {}}
    M = {k: lib.misread(k) for k in lib.discs}
    tr = lib.trans.ravel()
    for k in lib.discs:
        o = lib.out[k]
        mis = M[k].ravel()
        conf = o["conf"].ravel().astype(np.float64)
        her = o["herald"].ravel()
        st = {"err0": float(M[k][0].mean()), "err1": float(M[k][1].mean()),
              "err": float(mis.mean()), "n_misreads": int(mis.sum()),
              "err_se": float(np.sqrt(mis.mean() / mis.size)),
              "decay_share": float((mis & tr).sum() / max(mis.sum(), 1)),
              "herald_rate": float(her.mean()),
              "n_distinct_conf": int(len(np.unique(o["conf"])))}
        st["roc_R"] = roc_from_scores(conf, mis)
        st["roc_HR"] = roc_from_scores(conf, mis, forced=her) \
            if her.any() else None
        st["chow"] = chow_curve(conf, mis)
        rel, ece, ece_rel = reliability(conf, mis)
        st["reliability"] = rel
        st["ece"] = ece
        st["ece_over_error_rate"] = ece_rel
        # phase-4 operating point
        c4 = o["conf_p4"].ravel()
        f4 = c4 > B.T_P4
        cor = ~mis
        st["phase4_point"] = {
            "t": B.T_P4,
            "R": {"fpr": float((f4 & cor).sum() / cor.sum()),
                  "tpr": float((f4 & mis).sum() / max(mis.sum(), 1)),
                  "f_hard": float((~f4 & mis).sum() / max(mis.sum(), 1)),
                  "flag_rate": float(f4.mean())},
            "HR": {"fpr": float(((f4 | her) & cor).sum() / cor.sum()),
                   "tpr": float(((f4 | her) & mis).sum()
                                / max(mis.sum(), 1)),
                   "flag_rate": float((f4 | her).mean())}}
        res["discs"][k] = st
    # sanity checks against D2
    chk = {}
    m2 = M["D2"].ravel()
    c2 = dict((round(r[0], 9), r) for r in res["discs"]["D2"]["chow"])
    for k in lib.discs:
        if k == "D2":
            continue
        mk = M[k].ravel()
        b = int((m2 & ~mk).sum())      # D2 wrong, k right
        c = int((mk & ~m2).sum())      # k wrong, D2 right
        z_err = (b - c) / np.sqrt(b + c) if b + c else 0.0
        worst_chow = 0.0
        worst_at = None
        for r in res["discs"][k]["chow"]:
            r2 = c2.get(round(r[0], 9))
            if r2 is None:
                continue
            # paired difference is unavailable from the curves; use the
            # conservative unpaired Poisson z
            z = (r2[2] - r[2]) / np.sqrt(max(r2[2] + r[2], 1))
            if z > worst_chow:
                worst_chow, worst_at = float(z), r[0]
        roc = {}
        for f in FPRS:
            a = res["discs"][k]["roc_R"]["tpr_at"][f"{f:g}"]
            d = res["discs"]["D2"]["roc_R"]["tpr_at"][f"{f:g}"]
            roc[f"{f:g}"] = {
                "tpr": a["tpr"], "tpr_D2": d["tpr"],
                "z_k_minus_D2": float((a["tpr"] - d["tpr"])
                                      / np.sqrt(a["se"] ** 2 + d["se"] ** 2))}
        chk[k] = {"D2_wrong_k_right": b, "k_wrong_D2_right": c,
                  "z_hard_error_D2_minus_k": float(z_err),
                  "hard_error_violation": bool(z_err > 3),
                  "chow_worst_z_D2_above_k": worst_chow,
                  "chow_worst_at_flag_rate": worst_at,
                  "chow_violation": bool(worst_chow > 3),
                  "roc_R_vs_D2": roc}
    res["d2_checks"] = chk
    res["d2_theorem_violations"] = [
        k for k, v in chk.items()
        if v["hard_error_violation"] or v["chow_violation"]]
    res["runtime_s"] = round(time.time() - t0, 1)
    B.atomic_write_json(fn, res)
    return fn, f"{res['runtime_s']}s"


def _guarded(args):
    import traceback
    try:
        return run_point(args)
    except Exception:
        return str(args[0]), "FAILED\n" + traceback.format_exc()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=9)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("-o", "--outdir", default=path.join(B.ART, "B1"))
    a = ap.parse_args()
    ks = keys(a.quick)
    ctx = get_context("fork")
    with ctx.Pool(min(a.procs, len(ks))) as pool:
        for fn, msg in pool.imap_unordered(_guarded,
                                           [(k, a.outdir) for k in ks]):
            B.log(f"B1 {fn}: {msg}")
    for k in ks:
        fn = path.join(a.outdir, f"{key_name(k)}.json")
        if not path.exists(fn):
            continue
        r = B.load_json(fn)
        B.log(f"{key_name(k)}  theorem violations: "
              f"{r['d2_theorem_violations']}")
        for dk, s in r["discs"].items():
            t = s["roc_R"]["tpr_at"]
            p4 = s["phase4_point"]["R"]
            B.log(f"   {dk:7s} err {100*s['err']:.4f}% auc "
                  f"{s['roc_R']['auc']:.4f} TPR@1e-4/1e-3/1e-2 "
                  f"{t['0.0001']['tpr']:.3f}/{t['0.001']['tpr']:.3f}/"
                  f"{t['0.01']['tpr']:.3f} | phase-4 point FPR "
                  f"{p4['fpr']:.3f} TPR {p4['tpr']:.3f} | ECE/err "
                  f"{s['ece_over_error_rate']:.3f}")


if __name__ == "__main__":
    main()
