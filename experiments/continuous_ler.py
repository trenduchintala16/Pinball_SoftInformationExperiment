'''
Phase 3, D4: continuous (multi-window) operation (src/sliding_windows.py).

d = 7, p = 1e-3, W = 5, f_hard = 0.6. Each task samples N continuous runs
(a W*d-round memory circuit) AND W*N isolated d-round windows, so the two
evaluations see the same number of logical windows. Variants, each with
an MWPM fallback for forwarded windows: upstream Pinball, stage R
(t = 0.001), best stage U (from D2). MWPM-only is the matched control
for both evaluations.

Per-logical-window LER:
  isolated:   errors / windows (phase-2 procedure on d-round circuits)
  continuous: 1 - (1 - errors/runs)^(1/W)
How the frame and the logical check are evaluated in continuous mode is
documented in src/sliding_windows.py (module docstring). A second, matched
continuous evaluation is also reported, "raw fallback": when any window
is forwarded, MWPM decodes the whole raw history and the predecoder's
frame is discarded. This bounds what is lost by splicing predecoder
corrections with a main decoder that never sees the resolved windows'
syndromes. Smoke diagnostics (d = 5 and 7) showed the spliced frame's
excess errors come entirely from such mixed runs: error chains that
straddle a window cut are half-resolved locally with the wrong pattern.

Usage:
  python3 continuous_ler.py                         # D4
  python3 continuous_ler.py -d 5 -n 20000 -o <dir> --hours 0.01   # smoke
'''

import argparse
import time
from os import path

import numpy as np

import phase3_common as C
from select_best_u import load_or_select
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import PinballUnknown
from src.sliding_windows import ContinuousMemory
from src.soft_readout import mu_for_error_rate, sample_confidences

VARIANTS = ["upstream", "R", "U"]
_CM = {}


def _cm(d, p, W):
    if (d, p, W) not in _CM:
        _CM[(d, p, W)] = ContinuousMemory(d, p, W)
    return _CM[(d, p, W)]


def _decoders(d, cfg, R):
    return {"upstream": PinballSoftRescue(d, R, rescue_threshold=1.0),
            "R": PinballSoftRescue(d, R, rescue_threshold=0.001),
            "U": PinballUnknown(d, R, u_threshold=cfg["u_threshold"],
                                k_max=cfg["k_max"], use_R=cfg["use_R"],
                                tiebreak=cfg["tiebreak"],
                                rescue_threshold=0.001)}


def worker(args):
    d, p, W, fh, seed, n, cfg = args
    cm = _cm(d, p, W)
    ns = cm.ns
    mu = mu_for_error_rate(p)
    rng = np.random.default_rng(seed + 1)
    by_len = {}
    for L in {r1 - r0 for (r0, r1) in cm.windows}:
        by_len[L] = _decoders(d, cfg, L)
    nV = len(VARIANTS)
    c = {"n_runs": np.array(n), "n_iso": np.array(n * W),
         "cont_err": np.zeros(nV, np.int64), "cont_err_mwpm": np.array(0),
         "cont_err_rawfallback": np.zeros(nV, np.int64),
         "cont_err_allresolved": np.zeros(nV, np.int64),
         "cont_err_mixed": np.zeros(nV, np.int64),
         "cont_runs_mixed": np.zeros(nV, np.int64),
         "cont_resolved": np.zeros((nV, W), np.int64),
         "cont_all_resolved": np.zeros(nV, np.int64),
         "iso_err": np.zeros(nV, np.int64), "iso_err_mwpm": np.array(0),
         "iso_resolved": np.zeros(nV, np.int64),
         "iso_l1_wrong": np.zeros(nV, np.int64)}

    # continuous runs
    det, obs, errs = cm.sampler(seed).sample(shots=n, return_errors=True)
    syn = cm.syndromes(det)
    for s in range(n):
        obs_flip = bool(obs[s][0])
        mw_full = bool(cm.mwpm.decode(det[s])[0])
        c["cont_err_mwpm"] += mw_full != obs_flip
        mis = cm.gt.misread_measurements(np.flatnonzero(errs[s]))
        conf, _ = sample_confidences(rng, W * d, ns, mis, mu, f_hard=fh)
        for vi, v in enumerate(VARIANTS):
            decs = {L: by_len[L][v] for L in by_len}
            pred, res = cm.decode_run(syn[s], det[s], decs, conf)
            err = pred != obs_flip
            c["cont_err"][vi] += err
            allres = all(res)
            c["cont_err_allresolved"][vi] += err and allres
            c["cont_err_mixed"][vi] += err and not allres
            c["cont_runs_mixed"][vi] += (not allres) and any(res)
            # matched bound: if anything is forwarded, MWPM gets the whole
            # raw history (no cross-window bandwidth saving)
            alt = pred if allres else mw_full
            c["cont_err_rawfallback"][vi] += alt != obs_flip
            c["cont_resolved"][vi] += np.array(res, dtype=np.int64)
            c["cont_all_resolved"][vi] += all(res)

    # isolated d-round windows (phase-2 procedure)
    dem, d2s, gt, tables = C.get_setup(d, p)
    import pymatching
    key = ("mwpm", d, p)
    if key not in _CM:
        _CM[key] = pymatching.Matching(dem)
    mw = _CM[key]
    syn1, obs1, errs1, det1 = C.sample_windows(d, p, seed + 7, n * W)
    iso = _decoders(d, cfg, d + 1)
    for s in range(n * W):
        obs_flip = bool(obs1[s][0])
        l2 = bool(mw.decode(det1[s])[0])
        c["iso_err_mwpm"] += l2 != obs_flip
        w = syn1[s]
        if not np.any(w):
            c["iso_resolved"] += 1
            continue
        mis = gt.misread_measurements(np.flatnonzero(errs1[s]))
        conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=fh)
        for vi, v in enumerate(VARIANTS):
            dec = iso[v]
            dec.set_confidences(conf)
            dec.reset_log()
            corr, cx = dec.decode_batch(w.copy())
            if cx:
                c["iso_err"][vi] += l2 != obs_flip
            else:
                c["iso_resolved"][vi] += 1
                wrong = dec.is_logical_error(None, corr, obs_flip)
                c["iso_err"][vi] += wrong
                c["iso_l1_wrong"][vi] += wrong
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distance", type=int, default=7)
    ap.add_argument("-e", "--error_rate", type=float, default=1e-3)
    ap.add_argument("-W", "--windows", type=int, default=5)
    ap.add_argument("--f_hard", type=float, default=0.6)
    ap.add_argument("-n", "--num_runs", type=int, default=2_000_000)
    ap.add_argument("--hours", type=float, default=1.0)
    ap.add_argument("--chunk", type=int, default=5_000)
    ap.add_argument("-o", "--output_dir",
                    default=path.join(C.ART, "continuous_ler"))
    a = ap.parse_args()
    d, p, W, fh = a.distance, a.error_rate, a.windows, a.f_hard
    fn = path.join(a.output_dir, f"d={d}_e={p:.4f}_W={W}_fh={fh}.json")
    if path.exists(fn):
        C.log(f"D4: {fn} exists, skipping")
        return
    cfg = load_or_select()
    cfg_run = {k: cfg[k] for k in ("u_threshold", "k_max", "use_R",
                                   "tiebreak")}
    size = min(a.chunk, a.num_runs)
    nch = -(-a.num_runs // size)
    meta = {"exp": "continuous_ler", "d": d, "p": p, "W": W, "fh": fh,
            "runs": a.num_runs, "chunk": size, "cfg": cfg_run}
    ck = path.join(a.output_dir, "_partial",
                   f"d={d}_e={p:.4f}_W={W}_fh={fh}.json")
    _cm(d, p, W)  # build geometry/GT cache once before forking

    def mk(i):
        return (d, p, W, fh, C.stable_seed("D4", d, p, W, fh, i),
                C.chunk_shots(i, size, nch, a.num_runs), cfg_run)

    C.log(f"D4 d={d} p={p} W={W} f_hard={fh}: up to {a.num_runs} runs / "
          f"{a.hours} h, U config {cfg_run}")
    t0 = time.time()
    cnt, done, stopped, _ = C.run_chunks(
        worker, mk, nch, ck, meta, deadline_s=a.hours * 3600,
        label="D4")
    n, ni = int(cnt["n_runs"]), int(cnt["n_iso"])

    def per_window(err, runs):
        P = err / runs
        return 1.0 - (1.0 - P) ** (1.0 / W)

    out = {"experiment": "D4_continuous_ler", "distance": d,
           "error_rate": p, "W": W, "f_hard": fh, "num_runs": n,
           "num_isolated_windows": ni, "requested_runs": a.num_runs,
           "hours_cap": a.hours, "stopped_by_deadline": stopped,
           "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(), "U_config": cfg,
           "frame_method": "see src/sliding_windows.py docstring",
           "mwpm_only": {
               "continuous_run_ler": int(cnt["cont_err_mwpm"]) / n,
               "continuous_per_window_ler":
               per_window(int(cnt["cont_err_mwpm"]), n),
               "isolated_per_window_ler": int(cnt["iso_err_mwpm"]) / ni,
               "errors_continuous": int(cnt["cont_err_mwpm"]),
               "errors_isolated": int(cnt["iso_err_mwpm"])},
           "variants": {}}
    for vi, v in enumerate(VARIANTS):
        ec, ei = int(cnt["cont_err"][vi]), int(cnt["iso_err"][vi])
        ea = int(cnt["cont_err_rawfallback"][vi])
        out["variants"][v] = {
            "continuous_run_ler": ec / n,
            "continuous_per_window_ler": per_window(ec, n),
            "continuous_rawfallback_per_window_ler": per_window(ea, n),
            "errors_continuous_rawfallback": ea,
            "errors_continuous_all_windows_resolved":
            int(cnt["cont_err_allresolved"][vi]),
            "errors_continuous_mixed_runs": int(cnt["cont_err_mixed"][vi]),
            "runs_mixed_resolved_and_forwarded_pct":
            100.0 * int(cnt["cont_runs_mixed"][vi]) / n,
            "isolated_per_window_ler": ei / ni,
            "errors_continuous": ec, "errors_isolated": ei,
            "continuous_coverage_by_window_pct":
            (100.0 * cnt["cont_resolved"][vi] / n).tolist(),
            "continuous_all_windows_resolved_pct":
            100.0 * int(cnt["cont_all_resolved"][vi]) / n,
            "isolated_coverage_pct":
            100.0 * int(cnt["iso_resolved"][vi]) / ni,
            "isolated_l1_wrong": int(cnt["iso_l1_wrong"][vi])}
    C.atomic_write_json(fn, out)
    m = out["mwpm_only"]
    C.log(f"D4 MWPM-only: per-window LER continuous "
          f"{m['continuous_per_window_ler']:.3e} ({m['errors_continuous']}) "
          f"isolated {m['isolated_per_window_ler']:.3e} "
          f"({m['errors_isolated']})")
    for v, r in out["variants"].items():
        C.log(f"D4 {v:9s}: per-window LER continuous "
              f"{r['continuous_per_window_ler']:.3e} "
              f"({r['errors_continuous']}; raw-fallback "
              f"{r['continuous_rawfallback_per_window_ler']:.3e}) isolated "
              f"{r['isolated_per_window_ler']:.3e} ({r['errors_isolated']})"
              f" | coverage cont {np.mean(r['continuous_coverage_by_window_pct']):.2f}%"
              f" iso {r['isolated_coverage_pct']:.2f}%")
    C.log(f"D4 done: {n} runs in {out['runtime_seconds']:.0f}s")


if __name__ == "__main__":
    main()
