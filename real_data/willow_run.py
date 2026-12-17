"""Phase 7, C1-C5: Pinball-G on real Willow data and on the four synthetic rungs.

One JSON per (source, configuration) in artifacts/phase7/willow/<source>/<stem>.json, written atomically.
Resumable: existing JSONs are skipped. Usage:
    python willow_run.py --sources real,fit,si1000,uniform,syndrome --workers 24 [--distances 3,5,7] [--rounds ...]

For every configuration (d, patch, basis, rounds) and source:
  * Pinball-G rules are derived from the shipped SI1000 prior (and, for real data, also from Google's
    RL-tuned prior), in both detector conventions ('obs' = detectors connected to the logical observable,
    'all' = every detector);
  * blocks of d rounds; per-block coverage; share of runs fully resolved; wrong-resolved count;
  * for rounds 10, 13, 30: MWPM alone and Pinball-G + MWPM (whole-run fallback) on the same shots, with paired
    discordant counts; MWPM uses the same prior as the Pinball-G rules (for a rung also the rung's own DEM);
  * C4: residual-count distribution, spatial concentration, burst indicator, per-check counts,
    same-detector autocorrelation;
  * C5: burst-mask ceiling, with a shuffled-mask control.
"""
import argparse, os, sys, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from pinball_g import PinballG

W_BURST, Z_BURST = 7, 5.0
MAXLAG = 10
SYN_MAX_ROUNDS = 70


def geometry(G):
    """Index tables shared by the analyses: checks, data qubits, detector index per (check, layer)."""
    checks = sorted(set(G.check))
    ci = {c: i for i, c in enumerate(checks)}
    idx = np.full((len(checks), G.n_layers), -1, int)
    for k in range(G.n_det): idx[ci[G.check[k]], G.layer[k]] = k
    dq = sorted(set(q for c in checks for q in G.touch.get(c, ())))
    adj = [np.array([ci[c] for c in checks if q in G.touch.get(c, ())]) for q in dq]
    return checks, ci, idx, dq, adj


def burst_flags(det, idx, adj, chunk=10_000):
    """Burst indicator following arXiv:2611.21578 SM S6.3: for each data qubit, the detection count on its
    (up to 4) adjacent checks over a trailing 7-layer window, flagged when it exceeds its baseline by z > 5.
    Two definitions of z are returned (the paper does not write the formula out):
      'binomial'  : baseline = per-detector firing probability from the ensemble mean; variance = binomial,
                    summed over the window's detectors (the literal reading of "binomial z-score");
      'empirical' : mean and standard deviation of the window count itself over the ensemble of shots, per
                    data qubit and layer. This accounts for detections arriving in pairs, which makes the
                    count's variance about twice the binomial one.
    Each is (shots, n_dq, L) bool, False for u < 6."""
    shots = det.shape[0]; C, L = idx.shape
    p = det.mean(0)
    P = np.where(idx >= 0, p[np.maximum(idx, 0)], 0.0)              # (C, L)
    def win(a):                                                      # trailing window sum along last axis
        cs = np.cumsum(a, -1); out = cs.copy(); out[..., W_BURST:] = cs[..., W_BURST:] - cs[..., :-W_BURST]; return out
    mu = np.stack([win(P[a].sum(0)) for a in adj]); var = np.stack([win((P[a] * (1 - P[a])).sum(0)) for a in adj])
    N = np.zeros((shots, len(adj), L), np.int8)
    safe = np.maximum(idx, 0)
    for s0 in range(0, shots, chunk):
        X = det[s0:s0 + chunk][:, safe].astype(np.int16); X[:, idx < 0] = 0       # (n, C, L)
        for qi, a in enumerate(adj):
            N[s0:s0 + chunk, qi] = win(X[:, a].sum(1))
    out = {"binomial": N > (mu + Z_BURST * np.sqrt(np.maximum(var, 1e-12)))}
    m1 = N.mean(0, dtype=np.float64); m2 = (N.astype(np.float32) ** 2).mean(0, dtype=np.float64)
    sd = np.sqrt(np.maximum(m2 - m1 ** 2, 1e-12))
    out["empirical"] = N > (m1 + Z_BURST * sd)
    for f in out.values(): f[:, :, :W_BURST - 1] = False
    out["_variance_ratio_empirical_over_binomial"] = float(np.mean((sd ** 2)[:, W_BURST - 1:] / np.maximum(var[:, W_BURST - 1:], 1e-12)))
    return out


def dilate_back(F, w=W_BURST):
    """F[..., u] -> True at every layer t in [u-w+1, u] for a flagged u."""
    out = F.copy()
    for k in range(1, w): out[..., :-k] |= F[..., k:]
    return out


def run_lengths(F, cap=40):
    """Histogram of lengths of runs of consecutive True along the last axis."""
    Fi = F.reshape(-1, F.shape[-1]).astype(np.int8)
    pad = np.zeros((Fi.shape[0], 1), np.int8)
    d = np.diff(np.concatenate([pad, Fi, pad], 1), axis=1)
    st = np.nonzero(d == 1); en = np.nonzero(d == -1)
    ln = en[1] - st[1]
    return np.bincount(np.minimum(ln, cap), minlength=cap + 1).tolist()


def autocorr(det, idx):
    """Mean correlation coefficient between a check's detection events at layers t and t+lag, over bulk
    layers 1..L-2 and all checks, lags 1..MAXLAG. Ensemble means are removed per detector (so slow drift
    of the mean rate over rounds does not count as correlation)."""
    shots = det.shape[0]
    S = np.packbits(np.ascontiguousarray(det.T), axis=1)
    cnt = np.bitwise_count(S).sum(1).astype(float); p = cnt / shots
    C, L = idx.shape; out = {}
    for lag in range(1, MAXLAG + 1):
        if L - 2 - lag < 1: break
        A = idx[:, 1:L - 1 - lag].ravel(); B = idx[:, 1 + lag:L - 1].ravel()
        ok = (A >= 0) & (B >= 0); A, B = A[ok], B[ok]
        r = np.empty(len(A))
        for s0 in range(0, len(A), 2000):
            a, b = A[s0:s0 + 2000], B[s0:s0 + 2000]
            j = np.bitwise_count(S[a] & S[b]).sum(1) / shots
            r[s0:s0 + 2000] = (j - p[a] * p[b]) / np.sqrt(p[a] * (1 - p[a]) * p[b] * (1 - p[b]) + 1e-30)
        out[str(lag)] = {"mean": float(r.mean()), "n_pairs": int(len(r)), "sd_over_pairs": float(r.std())}
    return out


def analyse(det, obs, circ, dems, d, rounds, do_ler, do_extra, rng):
    """dems: dict prior name -> (dem for Pinball-G rules, dict of mwpm name -> dem). Returns result dict."""
    import pymatching
    shots = det.shape[0]
    out = {"shots": shots, "n_detectors": int(det.shape[1]), "detection_fraction": float(det.mean())}
    first = True; geo = None; flagged = None
    for prior, (rule_dem, mw_dems) in dems.items():
        mw = {}
        if do_ler:
            for name, dm in mw_dems.items():
                pr = pymatching.Matching.from_detector_error_model(dm).decode_batch(np.ascontiguousarray(det, dtype=np.uint8))[:, 0].astype(bool)
                mw[name] = pr
        for conv in ("obs", "all"):
            G = PinballG(circ, rule_dem, conv)
            if geo is None:
                geo = geometry(G); checks, ci, idx, dq, adj = geo
                out["n_layers"] = G.n_layers; out["n_checks"] = len(checks); out["n_data_qubits"] = len(dq)
                lay_mean = np.array([det[:, G.layer == t].mean() for t in range(G.n_layers)])
                out["detection_fraction_by_layer"] = np.round(lay_mean, 5).tolist()
            pred, res = G.run(det)
            unres = G.blocks_unresolved(res, d, rounds)                   # (shots, nb)
            nb = unres.shape[1]; full = ~unres.any(1)
            e = {"n_blocks": int(shots * nb), "n_blocks_resolved": int((~unres).sum()), "blocks_per_run": nb,
                 "resolved_by_block_index": (~unres).sum(0).tolist() if nb <= 12 else None,
                 "n_blocks_resolved_first": int((~unres[:, 0]).sum()), "n_blocks_resolved_last": int((~unres[:, -1]).sum()),
                 "n_runs_resolved": int(full.sum()), "n_wrong_resolved": int((full & (pred != obs)).sum()),
                 "stages": G.total_stages, "stages_by_class": dict(G.n_stages)}
            if rounds <= 13: e["rules"] = G.summary()
            if do_ler:
                e["ler"] = {}
                for name, pr in mw.items():
                    em = pr != obs; ec = np.where(full, pred, pr) != obs
                    e["ler"][name] = {"mwpm_errors": int(em.sum()), "pg_mwpm_errors": int(ec.sum()),
                                      "discordant_pg_wrong_mwpm_right": int((ec & ~em).sum()), "discordant_pg_right_mwpm_wrong": int((~ec & em).sum()),
                                      "resolved_runs_mwpm_errors": int((full & em).sum()),
                                      "resolved_runs_pg_disagrees_mwpm": int((full & (pred != pr)).sum())}
            if do_extra and prior == "si1000":
                x = {}
                # ---- residual flag count per forwarded block
                bl = G.block_of_layer(d, rounds)[G.layer]
                cnt = np.stack([res[:, bl == b].sum(1) for b in range(nb)], 1)          # (shots, nb)
                fw = cnt[unres]
                x["residual_count_hist"] = np.bincount(np.minimum(fw, 30), minlength=31).tolist()
                x["raw_count_in_forwarded_hist"] = np.bincount(np.minimum(np.stack([det[:, (bl == b) & G.use].sum(1) for b in range(nb)], 1)[unres], 60), minlength=61).tolist()
                # ---- spatial concentration: best single data qubit's adjacent checks hold what share of the block's residual flags
                cres = np.zeros((shots, nb, len(checks)), np.int16)
                cidx = np.array([ci[c] for c in G.check])
                for b in range(nb):
                    sel = np.nonzero(bl == b)[0]
                    np.add.at(cres[:, b].T, cidx[sel], res[:, sel].T.astype(np.int16))
                best = np.zeros((shots, nb), np.int16)
                for a in adj: best = np.maximum(best, cres[:, :, a].sum(2))
                share = best[unres] / np.maximum(cnt[unres], 1)
                x["concentration"] = {"flags_total": int(cnt[unres].sum()), "flags_within_best_qubit": int(best[unres].sum()),
                                      "mean_share": float(share.mean()) if len(share) else None}
                for lo in (3, 5):
                    m = fw >= lo
                    x["concentration"][f"count_ge{lo}"] = {"n_blocks": int(m.sum()), "flags_total": int(fw[m].sum()), "flags_within_best_qubit": int(best[unres][m].sum()),
                                                           "share_ge_0.8": int((share[m] >= 0.8).sum())}
                # ---- per-check residual and raw counts (heterogeneity)
                x["checks"] = [list(map(float, c)) for c in checks]
                x["residual_by_check"] = np.bincount(cidx, weights=res.sum(0), minlength=len(checks)).astype(int).tolist()
                x["raw_by_check"] = np.bincount(cidx, weights=det.sum(0) * G.use, minlength=len(checks)).astype(int).tolist()
                x["layers_by_check"] = np.bincount(cidx, weights=G.use.astype(float), minlength=len(checks)).astype(int).tolist()
                # ---- bursts (all detectors, independent of convention) and C5
                if rounds >= 10:
                    if flagged is None:
                        flagged = burst_flags(det, idx, adj)
                        out["burst"] = {"variance_ratio_empirical_over_binomial": flagged.pop("_variance_ratio_empirical_over_binomial"),
                                        "data_qubits": [list(map(float, q)) for q in dq]}
                        lb = G.block_of_layer(d, rounds); pre = {}
                        for var, fl in flagged.items():
                            Fq = dilate_back(fl)                                         # (shots, n_dq, L) window layers
                            out["burst"][var] = {"n_flagged_qubit_layers": int(fl.sum()), "n_qubit_layers": int(shots * len(adj) * (G.n_layers - W_BURST + 1)),
                                                 "n_runs_with_burst": int(fl.any((1, 2)).sum()), "duration_hist": run_lengths(fl),
                                                 "flagged_by_data_qubit": fl.sum((0, 2)).tolist(), "flagged_by_layer": fl.sum((0, 1)).tolist()}
                            # mask: checks adjacent to a flagged data qubit, over the window layers
                            hit = np.nonzero(fl.any((1, 2)))[0]
                            maskc = np.zeros((len(hit), len(checks), G.n_layers), bool)
                            for qi, a in enumerate(adj):
                                f = Fq[hit, qi]                                          # (nhit, L)
                                if f.any(): maskc[:, a, :] |= f[:, None, :]
                            mask = np.zeros((len(hit), G.n_det), bool)
                            ok = idx >= 0; mask[:, idx[ok]] = maskc[:, ok]
                            burst_layer = Fq.any(1)                                      # (shots, L)
                            burst_block = np.stack([burst_layer[:, lb == b].any(1) for b in range(nb)], 1)
                            mb = np.stack([maskc[:, :, lb == b].any((1, 2)) for b in range(nb)], 1) if len(hit) else None
                            pre[var] = (hit, mask, burst_block, mb, rng.permutation(shots)[:len(hit)])
                            del Fq, maskc
                        flagged = True
                    x["c5"] = {}
                    for var, (hit, mask, burst_block, mb, tgt) in pre.items():
                        bb = burst_block & unres
                        c5 = {"n_forwarded_blocks": int(unres.sum()), "n_forwarded_blocks_with_burst": int(bb.sum()),
                              "n_blocks_with_burst": int(burst_block.sum()), "n_resolved_blocks_with_burst": int((burst_block & ~unres).sum())}
                        if len(hit):
                            p2, r2 = G.run(det[hit] & ~mask)
                            u2 = G.blocks_unresolved(r2, d, rounds)
                            c5["n_rescued_blocks"] = int((bb[hit] & ~u2).sum())
                            c5["n_runs_with_burst_unresolved"] = int((~full[hit]).sum())
                            newly = ~full[hit] & ~u2.any(1)
                            c5["n_runs_rescued"] = int(newly.sum()); c5["n_runs_rescued_wrong_vs_obs"] = int((newly & (p2 != obs[hit])).sum())
                            if do_ler:
                                c5["n_runs_rescued_disagree_mwpm"] = int((newly & (p2 != mw["si1000"][hit])).sum())
                                c5["n_runs_rescued_mwpm_wrong_vs_obs"] = int((newly & (mw["si1000"][hit] != obs[hit])).sum())
                            # control: the same masks applied to other (random) shots
                            _, r3 = G.run(det[tgt] & ~mask); u3 = G.blocks_unresolved(r3, d, rounds)
                            c5["control_n_forwarded_blocks_under_mask"] = int((unres[tgt] & mb).sum())
                            c5["control_n_rescued_blocks"] = int((unres[tgt] & mb & ~u3).sum())
                        else:
                            c5.update({"n_rescued_blocks": 0, "n_runs_rescued": 0, "control_n_forwarded_blocks_under_mask": 0, "control_n_rescued_blocks": 0})
                        x["c5"][var] = c5
                e["extra"] = x
            out[f"{prior}|{conv}"] = e
            del res
    if do_extra and rounds >= 13: out["autocorr"] = autocorr(det, idx)
    return out


def task(args):
    source, d, patch, basis, rounds = args
    fn = os.path.join(ART, "willow", source, stem(d, patch, basis, rounds) + ".json")
    if os.path.exists(fn): return (args, "skip", 0.0)
    t0 = time.time()
    try:
        circ = load_circuit(d, patch, basis, rounds)
        si = load_dem(d, patch, basis, rounds, "si1000")
        do_ler = rounds in ROUNDS_LER
        rng = np.random.default_rng(stable_seed("c5", source, d, patch, basis, rounds))
        if source == "real":
            det, obs = load_real(d, patch, basis, rounds)
            rl = load_dem(d, patch, basis, rounds, "rl")
            dems = {"si1000": (si, {"si1000": si}), "rl": (rl, {"rl": rl})}
        else:
            det, obs, rdem = sample_rung(source, d, patch, basis, rounds)
            dems = {"si1000": (si, {"si1000": si, "matched": rdem})}
        out = analyse(det, obs, circ, dems, d, rounds, do_ler, True, rng)
        out.update({"source": source, "d": d, "patch": patch, "basis": basis, "rounds": rounds, "seconds": time.time() - t0})
        if source == "real" and do_ler:
            # cross-check against the benchmark's stored results: per-shot outcomes for the SI1000 prior,
            # the CSV row for the RL prior (no per-shot outcomes are stored for it)
            try:
                z = np.load(os.path.join(BENCH, "results", "willow_real", "outcomes", f"mwpm_d{d}_{basis}_{patch}.outcomes.npz"))
                st = np.unpackbits(z[f"d{d}|{basis}|{patch}|r{rounds}|mwpm|n50000"])[:50000].astype(bool)
                out["stored_mwpm_errors_si1000"] = int(st.sum())
            except Exception as ex:
                out["stored_mwpm_errors_si1000"] = None; out["stored_lookup_error_si1000"] = f"{type(ex).__name__}: {ex}"
            import csv
            out["stored_mwpm_errors_rl"] = None
            for row in csv.DictReader(open(os.path.join(BENCH, "results", "willow_real", "eval_all.csv"))):
                if (row["decoder"] == "mwpm-rl" and int(row["distance"]) == d and row["basis"] == basis and row["orientation"] == patch
                        and int(row["rounds"]) == rounds and int(row["shots"]) == 50000):
                    out["stored_mwpm_errors_rl"] = int(row["n_errors"])
        atomic_write_json(fn, out)
        return (args, "ok", time.time() - t0)
    except Exception:
        os.makedirs(os.path.join(ROOT, "logs", "phase7"), exist_ok=True)
        with open(os.path.join(ROOT, "logs", "phase7", "willow_errors.txt"), "a") as f:
            f.write(f"{args}\n{traceback.format_exc()}\n")
        return (args, "FAIL", time.time() - t0)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default="real,fit,si1000,uniform,syndrome")
    ap.add_argument("--distances", default="3,5,7"); ap.add_argument("--rounds", default=None)
    ap.add_argument("--workers", type=int, default=24); ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args()
    ds = [int(x) for x in a.distances.split(",")]; rs = None if a.rounds is None else [int(x) for x in a.rounds.split(",")]
    cfgs = [c for c in all_configs() if c[0] in ds and (rs is None or c[3] in rs)]
    # the repository's syndrome-DEM estimator is quadratic in the number of DEM events (about 96 s at d = 7,
    # 30 rounds; hours at 250 rounds), so the syndrome rung is run for rounds <= SYN_MAX_ROUNDS only
    tasks = [(s,) + c for s in a.sources.split(",") for c in cfgs if not (s == "syndrome" and c[3] > SYN_MAX_ROUNDS)]
    tasks.sort(key=lambda t: (-t[1] ** 2 * t[4], t[0]))            # largest first, so the tail is short
    tasks = [t for t in tasks if not os.path.exists(os.path.join(ART, "willow", t[0], stem(*t[1:]) + ".json"))]
    if a.limit: tasks = tasks[:a.limit]
    log(f"{len(tasks)} tasks to run, {a.workers} workers")
    from multiprocessing import get_context
    done = 0; fails = 0; cpu = 0.0
    with get_context("spawn").Pool(a.workers, maxtasksperchild=8) as pool:
        for args, status, sec in pool.imap_unordered(task, tasks):
            done += 1; cpu += sec; fails += status == "FAIL"
            if status == "FAIL" or done % 20 == 0 or sec > 120:
                log(f"{done}/{len(tasks)} {status} {args} {sec:.0f}s  (cpu so far {cpu / 3600:.2f} core-h, fails {fails})")
    log(f"DONE {done} tasks, {fails} failures, {cpu / 3600:.2f} core-hours")
