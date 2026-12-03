'''
Phase 3, D1: forwarded-window census (src/forwarded_census.py).

For every window upstream Pinball forwards: residual weight, cluster and
window classes (lowest-order ground-truth explanation), and the oracle
answer (minimal number of TRUE misreads whose un-flipping makes the
residual decompose into P1-P5, k = 1, 2, 3; restricted to stage U's
candidate region + weight cap, and unrestricted; with correctness).

Usage:
  python3 forwarded_census.py                          # D1 grid
  python3 forwarded_census.py -d 5 -e 0.001 -n 20000 -o <dir>   # smoke
Writes one JSON per (d, p) into artifacts/phase3/forwarded_census/
(skips points whose JSON exists).
'''

import argparse
import time
from os import path

import numpy as np

import phase3_common as C
from src.forwarded_census import (ForwardedCensus, CLUSTER_CLASSES,
                                  WINDOW_CLASSES, OTHER_SUBLABELS)
from src.instrumented_detail import DetailedPinball
from src.predecoders import Pinball

SHOTS = {9: 300_000, 11: 200_000, 15: 100_000}
WBINS = 65  # residual weight histogram 0..63, last bin = >= 64
CBINS = 17


def worker(args):
    d, p, seed, n = args
    dem, d2s, gt, tables = C.get_setup(d, p)
    R = d + 1
    syn, obs, errs, _ = C.sample_windows(d, p, seed, n)
    cen = ForwardedCensus(d, tables, gt)
    up = Pinball(d, R)
    nW, nC = len(WINDOW_CLASSES), len(CLUSTER_CLASSES)
    c = {
        "n_shots": np.array(n), "n_forwarded": np.array(0),
        "n_wrong_upstream": np.array(0),
        "window_label": np.zeros(nW, np.int64),
        "cluster_label": np.zeros(nC, np.int64),
        "cluster_weight_sum": np.zeros(nC, np.int64),
        "weight_hist": np.zeros(WBINS, np.int64),
        "nclusters_hist": np.zeros(CBINS, np.int64),
        "weight_by_label": np.zeros((nW, WBINS), np.int64),
        # oracle min size: index 0 = not recoverable with <=3, else size
        "oracle_r_size": np.zeros(4, np.int64),
        "oracle_r_correct": np.zeros(4, np.int64),
        "oracle_u_size": np.zeros(4, np.int64),
        "oracle_u_correct": np.zeros(4, np.int64),
        "oracle_r_by_label": np.zeros((nW, 4), np.int64),
        "oracle_all": np.zeros(2, np.int64),  # [decomposes, correct]
        "size0_decomposes": np.array(0),
        "true_misreads_sum": np.array(0),
        "other_sub": np.zeros(len(OTHER_SUBLABELS), np.int64),
    }
    for s in range(n):
        w = syn[s]
        if not np.any(w):
            continue
        corr, cx = up.decode_batch(w.copy())
        if not cx:
            obs_flip = bool(obs[s][0])
            c["n_wrong_upstream"] += up.is_logical_error(None, corr,
                                                         obs_flip)
            continue
        c["n_forwarded"] += 1
        work = w.copy()
        dp = DetailedPinball(d, R)
        dp.reset_log()
        dcorr, _ = dp.decode_batch(work)
        eids = np.flatnonzero(errs[s])
        mis = gt.misread_measurements(eids)
        rec = cen.window(work, eids, mis, dp.firings, dcorr,
                         bool(obs[s][0]))
        wi = WINDOW_CLASSES.index(rec["window_label"])
        c["window_label"][wi] += 1
        for lab, cw in zip(rec["cluster_labels"], rec["cluster_weights"]):
            ci = CLUSTER_CLASSES.index(lab)
            c["cluster_label"][ci] += 1
            c["cluster_weight_sum"][ci] += cw
        for sl in rec["other_sublabels"]:
            c["other_sub"][OTHER_SUBLABELS.index(sl)] += 1
        wb = min(rec["weight"], WBINS - 1)
        c["weight_hist"][wb] += 1
        c["weight_by_label"][wi, wb] += 1
        c["nclusters_hist"][min(rec["n_clusters"], CBINS - 1)] += 1
        for key, (m, ok) in (("r", rec["oracle_restricted"]),
                             ("u", rec["oracle_unrestricted"])):
            idx = 0 if m is None else m
            c[f"oracle_{key}_size"][idx] += 1
            if m is not None and ok:
                c[f"oracle_{key}_correct"][idx] += 1
        mr = rec["oracle_restricted"][0]
        c["oracle_r_by_label"][wi, 0 if mr is None else mr] += 1
        dec_all, ok_all = rec["oracle_all"]
        c["oracle_all"][0] += dec_all
        c["oracle_all"][1] += ok_all
        c["size0_decomposes"] += rec["size0_decomposes"]
        c["true_misreads_sum"] += rec["n_true_misreads"]
    return c


def summarize(cnt):
    n = int(cnt["n_shots"])
    f = int(cnt["n_forwarded"])
    out = {"n_shots": n, "n_forwarded": f,
           "forwarded_frac": f / n, "upstream_coverage_pct":
           100.0 * (1 - f / n),
           "n_wrong_upstream": int(cnt["n_wrong_upstream"])}
    out["window_label_frac"] = {k: int(v) / max(f, 1) for k, v in
                                zip(WINDOW_CLASSES, cnt["window_label"])}
    tot_cl = int(np.sum(cnt["cluster_label"]))
    out["cluster_label_frac"] = {k: int(v) / max(tot_cl, 1) for k, v in
                                 zip(CLUSTER_CLASSES, cnt["cluster_label"])}
    out["other_cluster_breakdown_frac"] = {
        k: int(v) / max(tot_cl, 1) for k, v in
        zip(OTHER_SUBLABELS, cnt["other_sub"])}
    out["cluster_mean_weight"] = {
        k: int(s) / max(int(v), 1) for k, v, s in
        zip(CLUSTER_CLASSES, cnt["cluster_label"],
            cnt["cluster_weight_sum"])}
    wh = cnt["weight_hist"]
    out["weight_mean"] = float(np.dot(np.arange(len(wh)), wh) / max(f, 1))
    out["capped_frac"] = float(np.sum(wh[9:]) / max(f, 1))
    for key, name in (("r", "restricted"), ("u", "unrestricted")):
        sz, ok = cnt[f"oracle_{key}_size"], cnt[f"oracle_{key}_correct"]
        out[f"oracle_{name}"] = {
            f"k<={k}": {"recoverable_frac": float(np.sum(sz[1:k + 1])) /
                        max(f, 1),
                        "recoverable_correct_frac":
                        float(np.sum(ok[1:k + 1])) / max(f, 1),
                        "coverage_ceiling_pct":
                        100.0 * (1 - (f - float(np.sum(ok[1:k + 1]))) / n)}
            for k in (1, 2, 3)}
    out["oracle_all"] = {"decomposes_frac": int(cnt["oracle_all"][0]) /
                         max(f, 1), "correct_frac":
                         int(cnt["oracle_all"][1]) / max(f, 1)}
    out["oracle_restricted_k3_by_window_label"] = {
        k: float(np.sum(row[1:])) / max(int(np.sum(row)), 1)
        for k, row in zip(WINDOW_CLASSES, cnt["oracle_r_by_label"])}
    out["size0_decomposes"] = int(cnt["size0_decomposes"])
    out["mean_true_misreads_per_forwarded"] = \
        int(cnt["true_misreads_sum"]) / max(f, 1)
    return out


def run_point(d, p, shots, outdir):
    fn = path.join(outdir, f"d={d}_e={p:.4f}.json")
    if path.exists(fn):
        C.log(f"D1 d={d} p={p}: exists, skipping")
        return
    t0 = time.time()
    size, nch = C.chunk_plan(shots, 4 * C.n_workers())
    meta = {"exp": "forwarded_census", "d": d, "p": p, "shots": shots,
            "chunk": size}
    ck = path.join(outdir, "_partial", f"d={d}_e={p:.4f}.json")

    def mk(i):
        return (d, p, C.stable_seed("D1", d, p, i),
                C.chunk_shots(i, size, nch, shots))

    C.log(f"D1 d={d} p={p}: {shots} shots in {nch} chunks, "
          f"{C.n_workers()} workers")
    cnt, done, _, _ = C.run_chunks(worker, mk, nch, ck, meta,
                                   label=f"D1 d={d} p={p}")
    out = {"experiment": "D1_forwarded_census", "distance": d,
           "error_rate": p, "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(), "chunks": len(done),
           "window_classes": WINDOW_CLASSES,
           "cluster_classes": CLUSTER_CLASSES,
           "summary": summarize(cnt), "counts": C.counts_to_json(cnt)}
    C.atomic_write_json(fn, out)
    s = out["summary"]
    C.log(f"D1 d={d} p={p} done in {out['runtime_seconds']}s: fwd "
          f"{100 * s['forwarded_frac']:.2f}%; labels " +
          ", ".join(f"{k} {100 * v:.1f}%"
                    for k, v in s["window_label_frac"].items()) +
          f"; oracle(restricted, k<=3, correct) "
          f"{100 * s['oracle_restricted']['k<=3']['recoverable_correct_frac']:.1f}%"
          f"; capped {100 * s['capped_frac']:.2f}%")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distances", nargs="*", type=int,
                    default=[9, 11, 15])
    ap.add_argument("-e", "--error_rates", nargs="*", type=float,
                    default=[5e-4, 1e-3])
    ap.add_argument("-n", "--num_shots", type=int, default=None)
    ap.add_argument("-o", "--output_dir",
                    default=path.join(C.ART, "forwarded_census"))
    a = ap.parse_args()
    ok = True
    for d in a.distances:
        for p in a.error_rates:
            ok &= C.guarded(run_point, d, p, a.num_shots or SHOTS[d],
                            a.output_dir)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
