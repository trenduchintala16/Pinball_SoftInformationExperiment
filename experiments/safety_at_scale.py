'''
Phase 3, D3: safety at scale. d = 11, p = 1e-3, f_hard = 0.6, paired
samples: upstream Pinball vs stage R (t = 0.001) vs the best stage-U
configuration chosen from D2 (experiments/select_best_u.py). Runs until
the shot target (30 M) or the wall-clock cap (2 h), whichever comes first,
counting wrong windows (resolved locally AND logically wrong) so that the
95% upper bound on the wrong-window rate approaches ~1e-7.

Every wrong window is recorded (variant, chunk, shot, residual weight,
stage-U hypothesis and whether it was truly misread) for autopsy.

Usage:
  python3 safety_at_scale.py                      # D3
  python3 safety_at_scale.py -d 5 -n 20000 -o <dir> --hours 0.01   # smoke
Checkpoints every 5 min into <out>/_partial/; final JSON
<out>/d=<d>_e=<p>_fh=<f>.json (skipped if it exists; resumes from the
checkpoint otherwise).
'''

import argparse
import time
from os import path

import numpy as np

import phase3_common as C
from select_best_u import load_or_select
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import PinballUnknown
from src.soft_readout import mu_for_error_rate, sample_confidences

VARIANTS = ["upstream", "R", "U"]


def worker(args):
    d, p, fh, seed, n, cfg, chunk_id = args
    dem, d2s, gt, tables = C.get_setup(d, p)
    R = d + 1
    ns = tables.ns
    syn, obs, errs, _ = C.sample_windows(d, p, seed, n)
    rng = np.random.default_rng(seed + 1)
    mu = mu_for_error_rate(p)
    up = PinballSoftRescue(d, R, rescue_threshold=1.0)
    rr = PinballSoftRescue(d, R, rescue_threshold=0.001)
    uu = PinballUnknown(d, R, u_threshold=cfg["u_threshold"],
                        k_max=cfg["k_max"], use_R=cfg["use_R"],
                        tiebreak=cfg["tiebreak"], rescue_threshold=0.001)
    c = {"n_shots": np.array(n), "cx": np.zeros(3, np.int64),
         "wrong": np.zeros(3, np.int64), "u_applied": np.array(0),
         "u_true": np.array(0), "u_size": np.zeros(4, np.int64),
         "r_resc": np.array(0), "r_resc_true": np.array(0),
         "u_capped": np.array(0), "u_cost_max": np.array(0),
         "_wrong_records": []}
    for s in range(n):
        w = syn[s]
        if not np.any(w):
            continue
        obs_flip = bool(obs[s][0])
        work = w.copy()
        bc, bcx = up.decode_batch(work)
        if not bcx:
            if up.is_logical_error(None, bc, obs_flip):
                c["wrong"] += 1
                c["_wrong_records"].append(
                    {"variants": VARIANTS, "chunk": chunk_id, "shot": s,
                     "stage": "upstream"})
            continue
        c["cx"][0] += 1
        mis = gt.misread_measurements(np.flatnonzero(errs[s]))
        conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
        # R: replay stage R on the upstream residual
        resid, corr = work.copy(), bc.copy()
        rr.set_confidences(conf)
        rr.reset_log()
        rr._stage_r(resid, corr)
        for _, _, hyps, _ in rr.rescues:
            c["r_resc"] += 1
            c["r_resc_true"] += any(h in mis for h in hyps)
        if np.any(resid):
            c["cx"][1] += 1
        elif rr.is_logical_error(None, corr, obs_flip):
            c["wrong"][1] += 1
            c["_wrong_records"].append(
                {"variants": ["R"], "chunk": chunk_id, "shot": s,
                 "rescues": [(sh, list(map(list, hy)))
                             for sh, _, hy, _ in rr.rescues],
                 "rescue_true": [any(h in mis for h in hy)
                                 for _, _, hy, _ in rr.rescues]})
        # U: full decode (upstream [+R] + U)
        uu.set_confidences(conf)
        uu.set_true_misreads(mis)
        uu.reset_log()
        ucorr, ucx = uu.decode_batch(w.copy())
        for e in uu.u_log:
            c["u_capped"] += e["capped"]
            if e.get("brute_cost"):
                c["u_cost_max"] = max(int(c["u_cost_max"]), e["brute_cost"])
            if e.get("status") == "applied":
                c["u_applied"] += 1
                c["u_true"] += e["all_true"]
                c["u_size"][e["size"]] += 1
        if ucx:
            c["cx"][2] += 1
        elif uu.is_logical_error(None, ucorr, obs_flip):
            c["wrong"][2] += 1
            rec = {"variants": ["U"], "chunk": chunk_id, "shot": s,
                   "weight": int(np.count_nonzero(work)),
                   "R_rescues": len(uu.rescues)}
            if uu.u_log:
                e = uu.u_log[-1]
                rec.update({"S": e.get("S"), "S_all_true": e.get("all_true"),
                            "size": e.get("size"),
                            "n_min_solutions": e.get("n_min_solutions")})
            c["_wrong_records"].append(rec)
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distance", type=int, default=11)
    ap.add_argument("-e", "--error_rate", type=float, default=1e-3)
    ap.add_argument("--f_hard", type=float, default=0.6)
    ap.add_argument("-n", "--num_shots", type=int, default=30_000_000)
    ap.add_argument("--hours", type=float, default=2.0)
    ap.add_argument("--chunk", type=int, default=50_000)
    ap.add_argument("-o", "--output_dir",
                    default=path.join(C.ART, "safety_at_scale"))
    a = ap.parse_args()
    d, p, fh = a.distance, a.error_rate, a.f_hard
    fn = path.join(a.output_dir, f"d={d}_e={p:.4f}_fh={fh}.json")
    if path.exists(fn):
        C.log(f"D3: {fn} exists, skipping")
        return
    cfg = load_or_select()
    cfg_run = {k: cfg[k] for k in ("u_threshold", "k_max", "use_R",
                                   "tiebreak")}
    size = min(a.chunk, a.num_shots)
    nch = -(-a.num_shots // size)
    meta = {"exp": "safety_at_scale", "d": d, "p": p, "fh": fh,
            "shots": a.num_shots, "chunk": size, "cfg": cfg_run}
    ck = path.join(a.output_dir, "_partial", f"d={d}_e={p:.4f}_fh={fh}.json")

    def mk(i):
        return (d, p, fh, C.stable_seed("D3", d, p, fh, i),
                C.chunk_shots(i, size, nch, a.num_shots), cfg_run, i)

    C.log(f"D3 d={d} p={p} f_hard={fh}: up to {a.num_shots} shots / "
          f"{a.hours} h, U config {cfg_run} ({cfg.get('source')})")
    t0 = time.time()
    cnt, done, stopped, _ = C.run_chunks(
        worker, mk, nch, ck, meta, deadline_s=a.hours * 3600,
        ckpt_every_s=300, label="D3")
    n = int(cnt["n_shots"])
    out = {"experiment": "D3_safety_at_scale", "distance": d,
           "error_rate": p, "f_hard": fh, "num_shots": n,
           "requested_shots": a.num_shots, "hours_cap": a.hours,
           "stopped_by_deadline": stopped, "chunks": len(done),
           "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(), "U_config": cfg,
           "R_threshold": 0.001,
           "confidence_model": "synthetic Gaussian, f_hard as given",
           "variants": {}}
    for i, v in enumerate(VARIANTS):
        k = int(cnt["wrong"][i])
        out["variants"][v] = {
            "coverage_pct": 100.0 * (n - int(cnt["cx"][i])) / n,
            "n_complex": int(cnt["cx"][i]), "n_wrong": k,
            "wrong_rate": k / n,
            "wrong_rate_upper95_wilson": C.wilson_upper(k, n),
            "wrong_rate_rule_of_three": 3.0 / n if k == 0 else None,
            "bandwidth_reduction": n / max(int(cnt["cx"][i]), 1)}
    ua = int(cnt["u_applied"])
    out["U_detail"] = {"applied": ua, "true_frac": int(cnt["u_true"]) /
                       max(ua, 1), "size_hist": cnt["u_size"].tolist(),
                       "capped": int(cnt["u_capped"]),
                       "max_brute_cost": int(cnt["u_cost_max"])}
    rs = int(cnt["r_resc"])
    out["R_detail"] = {"rescues": rs,
                       "true_frac": int(cnt["r_resc_true"]) / max(rs, 1)}
    out["wrong_records"] = cnt["_wrong_records"]
    C.atomic_write_json(fn, out)
    for v, r in out["variants"].items():
        C.log(f"D3 {v:9s}: cov {r['coverage_pct']:.3f}%  wrong "
              f"{r['n_wrong']}  upper95 {r['wrong_rate_upper95_wilson']:.2e}")
    C.log(f"D3 done: {n} shots in {out['runtime_seconds']:.0f}s")


if __name__ == "__main__":
    main()
