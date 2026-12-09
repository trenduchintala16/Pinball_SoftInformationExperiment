'''
Phase 5, D7: seam control for continuous (multi-window) operation.

Phase 3 D4 found every predecoder about 3.6x worse than continuous MWPM
when W windows are chained with a spliced Pauli frame. It never ran the
control "MWPM, window by window, no predecoder". This script runs it,
together with the phase-3 arms, all on the same continuous runs
(d = 7, p = 1e-3, W = 5; src/sliding_windows.py is reused unchanged).

Arms (one predicted frame bit per run, compared with the run's observable):

  mwpm_continuous   one MWPM decode of the whole W*d-round history.
  up_spliced        phase-3 spliced frame: upstream Pinball per window;
                    resolved windows put their correction in the frame;
                    ALL forwarded windows are decoded JOINTLY by one MWPM
                    call on the full graph with resolved windows zeroed.
  up_rawfallback    as phase 3: if any window is forwarded, MWPM decodes
                    the whole raw history instead.
  win_closed        THE MISSING CONTROL. Each window is decoded on its
                    own: MWPM on the full graph with only that window's
                    X detectors set; the W predictions are XORed. A window
                    sees nothing of its neighbours and cannot match across
                    a cut ("closed cuts"), which is the information a
                    window-local predecoder has.
  win_open          extra control. Each window is decoded on its own
                    sub-graph in which every edge crossing a cut becomes
                    an edge to a time-boundary node (no observable
                    effect). This is the textbook non-overlapping windowed
                    decoder: a pattern cut in two is closed off at the cut
                    on both sides, consistently.

Per-logical-window LER = 1 - (1 - errors/runs)^(1/W), as in phase 3.

Usage:
  python3 seam_control.py                      # D7
  python3 seam_control.py -d 5 -n 20000        # smoke (set PHASE5_ART)
'''

import argparse
import time
from os import path

import numpy as np

import phase3_common as C
import phase5_common as P
from src.predecoders import Pinball
from src.sliding_windows import ContinuousMemory

ARMS = ["mwpm_continuous", "up_spliced", "up_rawfallback", "win_closed",
        "win_open"]
_CM = {}


def build_open_window_matchings(cm):
    '''One pymatching.Matching per window with open time cuts. Returns a
    list of (matching, det_ids) where det_ids are the window's X detectors
    in local node order; the extra last node is the time boundary.'''
    import pymatching
    edges = cm.mwpm.edges()
    out = []
    for dets in cm.window_xdets:
        local = {int(t): i for i, t in enumerate(dets)}
        T = len(dets)
        m = pymatching.Matching()
        n_cross = 0
        for u, v, a in edges:
            iu = local.get(u)
            iv = local.get(v) if v is not None else None
            kw = dict(fault_ids=set(a["fault_ids"]), weight=a["weight"],
                      error_probability=a["error_probability"],
                      merge_strategy="independent")
            if v is None:
                if iu is not None:
                    m.add_boundary_edge(iu, **kw)
            elif iu is not None and iv is not None:
                m.add_edge(iu, iv, **kw)
            elif iu is not None or iv is not None:
                assert not a["fault_ids"], "cut-crossing edge flips L"
                m.add_edge(iu if iu is not None else iv, T, **kw)
                n_cross += 1
        m.set_boundary_nodes({T})
        out.append((m, dets, n_cross))
    return out


def _cm(d, p, W):
    k = (d, p, W)
    if k not in _CM:
        cm = ContinuousMemory(d, p, W)
        _CM[k] = (cm, build_open_window_matchings(cm))
    return _CM[k]


def worker(args):
    d, p, W, seed, n = args
    cm, open_m = _cm(d, p, W)
    decs = {r1 - r0: Pinball(d, r1 - r0) for (r0, r1) in cm.windows}
    det, obs, _ = cm.sampler(seed).sample(shots=n)
    obs = obs[:, 0].astype(np.uint8)
    syn = cm.syndromes(det)
    nA = len(ARMS)
    pred = np.zeros((nA, n), dtype=np.uint8)
    pred[0] = cm.mwpm.decode_batch(det)[:, 0]
    # window-by-window MWPM, closed and open cuts
    for k, (m, dets, _) in enumerate(open_m):
        z = np.zeros(det.shape, dtype=np.uint8)
        z[:, dets] = det[:, dets]
        pred[3] ^= cm.mwpm.decode_batch(z)[:, 0]
        zl = np.zeros((n, len(dets) + 1), dtype=np.uint8)
        zl[:, :len(dets)] = det[:, dets]
        pred[4] ^= m.decode_batch(zl)[:, 0]
    c = {"n_runs": np.array(n), "err": np.zeros(nA, np.int64),
         "disc_vs_cont": np.zeros((nA, 2), np.int64),
         "disc_vs_spliced": np.zeros((nA, 2), np.int64),
         "resolved_by_window": np.zeros(W, np.int64),
         "all_resolved": np.array(0), "runs_mixed": np.array(0),
         "up_err_mixed": np.array(0), "up_err_allresolved": np.array(0),
         "up_err_allforwarded": np.array(0)}
    for s in range(n):
        pr, res = cm.decode_run(syn[s], det[s], decs, None)
        pred[1, s] = pr
        allres = all(res)
        pred[2, s] = pr if allres else pred[0, s]
        c["resolved_by_window"] += np.array(res, dtype=np.int64)
        c["all_resolved"] += allres
        mixed = (not allres) and any(res)
        c["runs_mixed"] += mixed
        e = pr != obs[s]
        c["up_err_mixed"] += e and mixed
        c["up_err_allresolved"] += e and allres
        c["up_err_allforwarded"] += e and not any(res)
    err = pred != obs[None, :]
    c["err"] += err.sum(axis=1)
    for a in range(nA):
        c["disc_vs_cont"][a] += ((err[a] & ~err[0]).sum(),
                                 (~err[a] & err[0]).sum())
        c["disc_vs_spliced"][a] += ((err[a] & ~err[1]).sum(),
                                    (~err[a] & err[1]).sum())
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", "--distance", type=int, default=7)
    ap.add_argument("-e", "--error_rate", type=float, default=1e-3)
    ap.add_argument("-W", "--windows", type=int, default=5)
    ap.add_argument("-n", "--num_runs", type=int, default=2_000_000)
    ap.add_argument("--hours", type=float, default=1.0)
    ap.add_argument("--chunk", type=int, default=5_000)
    a = ap.parse_args()
    d, p, W = a.distance, a.error_rate, a.windows
    fn = path.join(P.ART, P.EXP_DIR["D7"], f"d={d}_e={p:.4f}_W={W}.json")
    if path.exists(fn):
        C.log(f"D7: {fn} exists, skipping")
        return
    size = min(a.chunk, a.num_runs)
    nch = -(-a.num_runs // size)
    meta = {"exp": "D7", "d": d, "p": p, "W": W, "runs": a.num_runs,
            "chunk": size}
    ck = path.join(P.CKPT, P.EXP_DIR["D7"], f"d={d}_e={p:.4f}_W={W}.json")
    cm, open_m = _cm(d, p, W)

    def mk(i):
        return (d, p, W, C.stable_seed("P5-D7", d, p, W, i),
                C.chunk_shots(i, size, nch, a.num_runs))

    C.log(f"D7 d={d} p={p} W={W}: up to {a.num_runs} runs / {a.hours} h; "
          f"cut-crossing edges per window {[x[2] for x in open_m]}")
    t0 = time.time()
    cnt, done, stopped, _ = C.run_chunks(worker, mk, nch, ck, meta,
                                         deadline_s=a.hours * 3600,
                                         label="D7")
    n = int(cnt["n_runs"])

    def pw(e):
        return 1.0 - (1.0 - e / n) ** (1.0 / W)

    out = {"experiment": "D7", "name": "seam_control", "distance": d,
           "error_rate": p, "W": W, "num_runs": n,
           "requested_runs": a.num_runs,
           "stopped_by_deadline": bool(stopped),
           "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(),
           "cut_crossing_edges_per_window": [x[2] for x in open_m],
           "runs_all_resolved_pct": 100.0 * int(cnt["all_resolved"]) / n,
           "runs_mixed_pct": 100.0 * int(cnt["runs_mixed"]) / n,
           "coverage_by_window_pct":
           (100.0 * cnt["resolved_by_window"] / n).tolist(),
           "up_spliced_errors_in_mixed_runs": int(cnt["up_err_mixed"]),
           "up_spliced_errors_all_resolved":
           int(cnt["up_err_allresolved"]),
           "up_spliced_errors_all_forwarded":
           int(cnt["up_err_allforwarded"]),
           "arms": {}}
    e0 = int(cnt["err"][0])
    for i, arm in enumerate(ARMS):
        e = int(cnt["err"][i])
        b, c_ = (int(x) for x in cnt["disc_vs_cont"][i])
        b2, c2 = (int(x) for x in cnt["disc_vs_spliced"][i])
        out["arms"][arm] = {
            "errors": e, "run_ler": e / n, "per_window_ler": pw(e),
            "ratio_to_continuous_mwpm": (pw(e) / pw(e0)) if e0 else None,
            "discordant_vs_continuous": [b, c_],
            "sign_test_p_vs_continuous": P.sign_test(b, c_),
            "discordant_vs_up_spliced": [b2, c2],
            "sign_test_p_vs_up_spliced": P.sign_test(b2, c2)}
    C.atomic_write_json(fn, out)
    for arm, r in out["arms"].items():
        C.log(f"D7 {arm:16s}: per-window LER {r['per_window_ler']:.3e} "
              f"({r['errors']} errors), "
              f"x{r['ratio_to_continuous_mwpm']} vs continuous")
    C.log(f"D7 done: {n} runs in {out['runtime_seconds']:.0f}s")


if __name__ == "__main__":
    main()
