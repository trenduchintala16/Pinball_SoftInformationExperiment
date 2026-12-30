'''
Phase 11 statistics from the stored joint error patterns.

A run file holds, for every timing condition, the count of every joint pattern "which decoders fail on this
block" (bit 0 = MWPM, bit i = design i; a block over time counts as a failure). All intervals are 95% paired
bootstrap intervals over blocks, done exactly by Poisson-resampling the pattern counts (as in phase 10).
Chunks with the confidence-bit rungs ("soft") and without ("hard") have their own bit lists; a design that
exists in both is pooled over both, a confidence design uses the soft chunks only.
'''

import json
from os import path

import numpy as np

from promatch_combined import pc_common as C

REPS = 4000
MIN_ERR = 200


def load(tag, d, p):
    fn = path.join(C.ART, tag, f"d{d}_p{p:g}.json")
    if not path.exists(fn):
        return None
    return json.load(open(fn))


def joint(r, names, cond="none", only=None):
    '''Joint failure patterns of the designs in `names` -> (codes (m,), counts (m,), blocks).
    Code bit i = names[i] fails. Pools hard and soft chunks when every name exists in both.'''
    parts = []
    blocks = 0
    for kind in ("hard", "soft"):
        nm = r.get("names_" + kind)
        if not nm or f"pat/{kind}/{cond}" not in r:
            continue
        if only and kind != only:
            continue
        if any(n not in nm for n in names):
            continue
        pat = r[f"pat/{kind}/{cond}"]
        v, c = np.asarray(pat["v"], dtype=np.int64), np.asarray(pat["c"], dtype=np.int64)
        code = np.zeros(len(v), np.int64)
        for i, n in enumerate(names):
            code |= ((v >> nm.index(n)) & 1) << i
        parts.append((code, c))
        blocks += r["shots_soft"] if kind == "soft" else r["shots"] - r["shots_soft"]
    if not parts:
        return None
    code = np.concatenate([x[0] for x in parts])
    cnt = np.concatenate([x[1] for x in parts])
    u, inv = np.unique(code, return_inverse=True)
    c = np.bincount(inv, weights=cnt, minlength=len(u)).astype(np.int64)
    keep = u != 0
    return u[keep], c[keep], blocks


def boot(J, k, reps=REPS, seed=1):
    '''-> (point (k,), samples (reps, k)) error counts of the k designs of a joint table.'''
    code, cnt, _ = J
    rng = np.random.default_rng(seed)
    b = rng.poisson(cnt[None, :].astype(float), size=(reps, len(cnt))) if len(cnt) else np.zeros((reps, 0))
    pt = np.array([int(cnt[((code >> i) & 1) == 1].sum()) for i in range(k)])
    bs = np.stack([b[:, ((code >> i) & 1) == 1].sum(1) for i in range(k)], axis=1)
    return pt, bs


def q95(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return None
    return [float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))]


def div(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b != 0, a / np.where(b != 0, b, 1), np.nan)


def design_stats(r, name, cond="none", base="base", only=None):
    '''One design against MWPM and against the baseline on the same blocks.'''
    J = joint(r, ["mwpm", base, name], cond, only)
    if J is None:
        return None
    pt, bs = boot(J, 3)
    M, B, X = (int(x) for x in pt)
    n = J[2]
    code, cnt, _ = J
    o = {"errors": X, "errors_mwpm": M, "errors_baseline": B, "blocks": int(n), "rate": X / n,
         "compare_ok": M >= MIN_ERR,
         "excess": X - M, "excess_ci95": q95(bs[:, 2] - bs[:, 0]),
         "wrong_where_mwpm_right": int(cnt[(code & 5) == 4].sum()),
         "right_where_mwpm_wrong": int(cnt[(code & 5) == 1].sum()),
         "ratio_to_mwpm": X / M if M else None,
         "ratio_to_mwpm_ci95": q95(div(bs[:, 2], bs[:, 0])) if M else None,
         "ratio_to_baseline": X / B if B else None,
         "ratio_to_baseline_ci95": q95(div(bs[:, 2], bs[:, 1])) if B else None,
         "minus_baseline": X - B, "minus_baseline_ci95": q95(bs[:, 2] - bs[:, 1])}
    if B - M > 0:
        o["excess_removed_vs_baseline"] = 1 - (X - M) / (B - M)
        o["excess_removed_vs_baseline_ci95"] = q95(1 - div(bs[:, 2] - bs[:, 0], bs[:, 1] - bs[:, 0]))
    else:
        o["excess_removed_vs_baseline"] = None
        o["excess_removed_vs_baseline_ci95"] = None
    return o


def pair_stats(r, a, ref, cond="none", only=None):
    '''Design a against design ref (and MWPM for the excess) on the same blocks.'''
    J = joint(r, ["mwpm", ref, a], cond, only)
    if J is None:
        return None
    pt, bs = boot(J, 3)
    M, R, A = (int(x) for x in pt)
    code, cnt, n = J
    o = {"errors": A, "errors_ref": R, "errors_mwpm": M, "blocks": int(n),
         "minus_ref": A - R, "minus_ref_ci95": q95(bs[:, 2] - bs[:, 1]),
         "ratio_to_ref": A / R if R else None, "ratio_to_ref_ci95": q95(div(bs[:, 2], bs[:, 1])) if R else None,
         "a_wrong_ref_right": int(cnt[(code & 6) == 4].sum()), "a_right_ref_wrong": int(cnt[(code & 6) == 2].sum())}
    if R - M > 0:
        o["excess_removed_vs_ref"] = 1 - (A - M) / (R - M)
        o["excess_removed_vs_ref_ci95"] = q95(1 - div(bs[:, 2] - bs[:, 0], bs[:, 1] - bs[:, 0]))
    return o


def sums(r, name):
    pre = f"s/{name}/"
    return {k[len(pre):]: v for k, v in r.items() if k.startswith(pre)}


def hist_stats(h, total=None):
    from promatch_study import pm_pool as PP
    return PP.hist_stats(h, total)
