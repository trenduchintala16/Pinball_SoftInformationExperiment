'''
Shared machinery for the phase-4b experiment scripts (B0-B6).

Reuses phase3_common (process pool with deadline, checkpoint, resume,
stable seeds, atomic JSON) and the phase-4 measurement-level pipeline
(src/measurement_pipeline.py, unchanged). Readouts come from the
recalibrated, stratified phase-4b libraries (src/trace_readout_b.py).

QEC worker (`qec_worker`). One chunk of shots for one (d, p, library).
Every discriminator sees the SAME true records and the SAME physical trace
per measurement (paired). Per discriminator: upstream Pinball on its hard
bits, readout statistics in context, optionally MWPM on the same detectors
and the phase-3 misread oracle on upstream-forwarded windows. Per
*configuration* (discriminator, flag rule): stage R on the upstream
residual, where a readout may be hypothesized as misread iff it is
flagged. A configuration is
    {"name", "disc", "t", "herald": bool, "score": "conf" | "conf_p4"}
and its flag is  score > t  [or herald]. Stage R itself is
src/predecoders_rescue.PinballSoftRescue, unchanged: the worker hands it
the 0/1 flag matrix as "confidence" with threshold 0.5.

Environment: PHASE4B_ART, PHASE4B_CKPT redirect outputs (smoke tests);
PHASE4B_NLIB shrinks libraries; PHASE3_WORKERS sets the pool size.
'''

import os
import sys
import time
from os import path

import numpy as np

sys.path.insert(0, path.dirname(__file__))
import phase3_common as C3   # noqa: E402,F401
from phase3_common import (REPO_ROOT, stable_seed, log, atomic_write_json,  # noqa: E402,F401
                           load_json, counts_to_json, wilson_upper,
                           run_chunks, guarded, n_workers)

ART = os.environ.get("PHASE4B_ART") or path.join(REPO_ROOT, "artifacts",
                                                 "phase4b")
CKPT = os.environ.get("PHASE4B_CKPT") or path.join(REPO_ROOT, "cache",
                                                   "phase4b", "ckpt")
QEC_DISCS = ("D0", "D1", "D3K4", "D3K8", "D2cK8", "D2cK16", "D2cK32", "D2")
HERALD_DISCS = ("D3K4", "D3K8", "D2cK8", "D2cK16", "D2cK32", "D2")
MAIN3 = ("D0", "D3K8", "D2")
R_SHAPES = ("R1", "R2", "R3", "R4", "R5")
T_P4 = 0.001
CHUNK = {5: 10000, 7: 5000, 11: 2000, 15: 1000}

_CACHE = {}


def t1_key(p, T1):
    return ("si1000", p, T1, 0.0)


def get_lib(key):
    from src.trace_readout_b import get_library_b
    k = ("lib",) + tuple(key)
    if k not in _CACHE:
        _CACHE[k] = get_library_b(tuple(key))
    return _CACHE[k]


def get_pipeline(d, p):
    from src.measurement_pipeline import MeasurementPipeline
    k = ("pipe", d, p)
    if k not in _CACHE:
        _CACHE[k] = MeasurementPipeline(d, p, frame="random")
    return _CACHE[k]


def get_census(d):
    from src.forwarded_census import ForwardedCensus
    from src.predecoders_unknown import get_tables
    k = ("census", d)
    if k not in _CACHE:
        _CACHE[k] = ForwardedCensus(d, get_tables(d), gt=None)
    return _CACHE[k]


def get_matcher(d, p):
    import pymatching
    k = ("mwpm", d, p)
    if k not in _CACHE:
        P = get_pipeline(d, p)
        dem = P.noisy.detector_error_model(decompose_errors=True)
        _CACHE[k] = pymatching.Matching.from_detector_error_model(dem)
    return _CACHE[k]


def make_configs(lib, discs, fprs, herald_fprs=(), p4=()):
    '''Matched-FPR configurations from a library. Rule R (conf only) at
    every fpr; rule HR (conf or herald) at herald_fprs where reachable;
    the phase-4 operating point (conf_p4 > 0.001) for discs in p4.'''
    from src.trace_readout_b import flag_threshold
    cfgs, notes = [], []
    for k in discs:
        for f in fprs:
            t, fr, tr, ok = flag_threshold(lib, k, f, False)
            cfgs.append({"name": f"{k}|R|{f:g}", "disc": k, "rule": "R",
                         "fpr_target": f, "t": t, "herald": False,
                         "score": "conf", "lib_fpr": fr, "lib_tpr": tr})
        for f in herald_fprs:
            if k not in HERALD_DISCS:
                continue
            t, fr, tr, ok = flag_threshold(lib, k, f, True)
            if not ok:
                notes.append(f"{k}|HR|{f:g} unreachable: herald floor "
                             f"{fr:.5f}")
                continue
            cfgs.append({"name": f"{k}|HR|{f:g}", "disc": k, "rule": "HR",
                         "fpr_target": f, "t": t, "herald": True,
                         "score": "conf", "lib_fpr": fr, "lib_tpr": tr})
    for k in p4:
        mis = lib.misread(k)
        fl = lib.out[k]["conf_p4"] > T_P4
        cfgs.append({"name": f"{k}|P4|t=0.001", "disc": k, "rule": "P4",
                     "fpr_target": None, "t": T_P4, "herald": False,
                     "score": "conf_p4",
                     "lib_fpr": float((fl & ~mis).sum() / (~mis).sum()),
                     "lib_tpr": float((fl & mis).sum() / mis.sum())})
    return cfgs, notes


def counts_template(nk, nc):
    z = lambda *s: np.zeros(s, np.int64)   # noqa: E731
    return {
        "n_shots": np.array(0),
        # per discriminator
        "up_complex": z(nk), "up_wrong": z(nk),
        "up_cov_gain_vs_D0": z(nk), "up_cov_loss_vs_D0": z(nk),
        "up_new_wrong_vs_D0": z(nk), "up_lost_wrong_vs_D0": z(nk),
        "x_readouts": z(nk), "x_state": z(nk, 2), "x_mis_state": z(nk, 2),
        "x_mis_trans": z(nk), "data_readouts": z(nk), "data_misreads": z(nk),
        "all_readouts": z(nk), "all_misreads": z(nk),
        "mwpm_err": z(nk), "mwpm_new_vs_D0": z(nk), "mwpm_lost_vs_D0": z(nk),
        "n_fwd_oracle": z(nk),
        "oracle_r_size": z(nk, 4), "oracle_r_correct": z(nk, 4),
        "oracle_u_size": z(nk, 4), "oracle_u_correct": z(nk, 4),
        # per configuration
        "complex": z(nc), "wrong": z(nc),
        "new_wrong_vs_self_up": z(nc), "lost_wrong_vs_self_up": z(nc),
        "new_wrong_vs_D0_up": z(nc), "lost_wrong_vs_D0_up": z(nc),
        "cov_gain_vs_D0_up": z(nc), "cov_loss_vs_D0_up": z(nc),
        "rescues": z(nc), "rescues_true": z(nc),
        "rescues_true_flagged": z(nc), "rescue_shapes": z(nc, len(R_SHAPES)),
        "win_rescued": z(nc), "win_rescued_all_true": z(nc),
        "win_rescued_wrong_all_true": z(nc),
        "win_rescued_wrong_mwpm_right": z(nc),
        "win_rescued_mwpm_wrong": z(nc),
        "above_oracle_r": z(nc), "above_oracle_u": z(nc),
        "x_flag_correct": z(nc), "x_flag_misread": z(nc),
        "x_correct": z(nc), "x_misread": z(nc),
    }


def qec_worker(args):
    from src.measurement_pipeline import LibraryReadout
    from src.predecoders import Pinball
    from src.predecoders_trace import (PinballHeraldRescue,
                                       observable_logical_error)
    d, p, n = args["d"], args["p"], args["n"]
    discs = tuple(args["discs"])
    cfgs = args.get("configs", [])
    do_oracle = args.get("oracle", False)
    do_mwpm = args.get("mwpm", False)
    P = get_pipeline(d, p)
    lib = get_lib(args["libkey"])
    out = P.sample(n, args["seed"], LibraryReadout(lib, discs), discs)
    nk, nc = len(discs), len(cfgs)
    R, T = d + 1, d
    c = counts_template(nk, nc)
    c["n_shots"] += n
    up = Pinball(d, R)
    dec = PinballHeraldRescue(d, R, rescue_threshold=0.25, use_herald=False)
    cen = get_census(d) if do_oracle else None
    i0 = discs.index("D0") if "D0" in discs else None
    obsq = [i * d for i in range(d)]
    xc = P.layout.xcols
    phys_x = out["phys"][:, xc]
    idx_x = out["idx"][:, xc]
    trans_x = out["trans_x"]

    mw = None
    if do_mwpm:
        m = get_matcher(d, p)
        mw = np.zeros((nk, n), bool)
    for ki, k in enumerate(discs):
        pd = out["per"][k]
        mx = pd["misread_x"]
        c["x_readouts"][ki] += mx.size
        for s in (0, 1):
            c["x_state"][ki, s] += int((phys_x == s).sum())
            c["x_mis_state"][ki, s] += int((mx & (phys_x == s)).sum())
        c["x_mis_trans"][ki] += int((mx & trans_x).sum())
        dm = pd["misread"][:, P.layout.data_cols]
        c["data_readouts"][ki] += dm.size
        c["data_misreads"][ki] += int(dm.sum())
        c["all_readouts"][ki] += pd["misread"].size
        c["all_misreads"][ki] += int(pd["misread"].sum())
        if do_mwpm:
            pred = m.decode_batch(pd["dets"])
            mw[ki] = pred[:, 0].astype(bool) != pd["obs"].astype(bool)
            c["mwpm_err"][ki] += int(mw[ki].sum())
    if do_mwpm and i0 is not None:
        c["mwpm_new_vs_D0"] += (mw & ~mw[i0]).sum(axis=1)
        c["mwpm_lost_vs_D0"] += (~mw & mw[i0]).sum(axis=1)

    # flag matrices per configuration (n, rounds, ns), float 0/1
    flags = []
    by_disc = {k: [] for k in discs}
    for ci, cf in enumerate(cfgs):
        k = cf["disc"]
        ki = discs.index(k)
        sc = lib.out[k][cf["score"]][phys_x, idx_x]
        F = sc > cf["t"]
        if cf["herald"]:
            F |= out["per"][k]["herald_x"]
        mx = out["per"][k]["misread_x"]
        c["x_flag_correct"][ci] += int((F & ~mx).sum())
        c["x_flag_misread"][ci] += int((F & mx).sum())
        c["x_correct"][ci] += int((~mx).sum())
        c["x_misread"][ci] += int(mx.sum())
        flags.append(F)
        by_disc[k].append(ci)
    any_flag = [F.reshape(n, -1).any(axis=1) for F in flags]

    for s in range(n):
        cache = {}
        ucov = np.zeros(nk, bool)
        uwr = np.zeros(nk, bool)
        ccov = np.zeros(nc, bool)
        cwr = np.zeros(nc, bool)
        for ki, k in enumerate(discs):
            pd = out["per"][k]
            w = pd["syn"][s]
            obs_flip = bool(pd["obs"][s])
            cis = by_disc[k]
            if not w.any():
                ucov[ki] = True
                ccov[cis] = True
                continue
            key = w.tobytes()
            if key not in cache:
                resid = w.copy()
                corr, _ = up.decode_batch(resid)
                cache[key] = (corr, resid)
            corr, resid = cache[key]
            if not resid.any():
                ucov[ki] = True
                uwr[ki] = observable_logical_error(d, corr, obs_flip)
                ccov[cis] = True
                cwr[cis] = uwr[ki]
                continue
            mx = pd["misread_x"][s]
            ok_r = ok_u = False
            if cen is not None:
                fl = [int(x) for x in np.flatnonzero(resid)]
                mis = {(int(a), int(tt)) for tt, a in zip(*np.nonzero(mx))}
                base_par = int(np.bitwise_xor.reduce(corr[obsq]))
                true_class = int(obs_flip) ^ base_par
                c["n_fwd_oracle"][ki] += 1
                for key2, restricted in (("r", True), ("u", False)):
                    msz, okc = cen.oracle(fl, mis, R, T, restricted,
                                          true_class)
                    idx = 0 if msz is None else msz
                    c[f"oracle_{key2}_size"][ki, idx] += 1
                    good = msz is not None and okc
                    if good:
                        c[f"oracle_{key2}_correct"][ki, idx] += 1
                    if restricted:
                        ok_r = good
                    else:
                        ok_u = good
            for ci in cis:
                if not any_flag[ci][s]:
                    continue
                F = flags[ci][s]
                r2, c2 = resid.copy(), corr.copy()
                dec.set_confidences(F)
                dec.reset_log()
                dec.run_stage(r2, c2)
                nres = len(dec.rescues)
                if nres == 0:
                    continue
                ntrue = ntf = 0
                for shape, _, hyps, _ in dec.rescues:
                    c["rescue_shapes"][ci, R_SHAPES.index(shape)] += 1
                    hv = [(a, tt) for (a, tt) in hyps if 0 <= tt < T]
                    if any(mx[tt, a] for (a, tt) in hv):
                        ntrue += 1
                    if any(mx[tt, a] and F[tt, a] for (a, tt) in hv):
                        ntf += 1
                c["rescues"][ci] += nres
                c["rescues_true"][ci] += ntrue
                c["rescues_true_flagged"][ci] += ntf
                if not r2.any():
                    ccov[ci] = True
                    cwr[ci] = observable_logical_error(d, c2, obs_flip)
                    c["win_rescued"][ci] += 1
                    all_true = ntrue == nres
                    c["win_rescued_all_true"][ci] += all_true
                    if cwr[ci] and all_true:
                        c["win_rescued_wrong_all_true"][ci] += 1
                    if mw is not None:
                        c["win_rescued_mwpm_wrong"][ci] += int(mw[ki, s])
                        if cwr[ci] and not mw[ki, s]:
                            c["win_rescued_wrong_mwpm_right"][ci] += 1
                    if cen is not None:
                        c["above_oracle_r"][ci] += not ok_r
                        c["above_oracle_u"][ci] += not ok_u
        c["up_complex"] += ~ucov
        c["up_wrong"] += uwr
        if i0 is not None:
            c["up_cov_gain_vs_D0"] += ucov & ~ucov[i0]
            c["up_cov_loss_vs_D0"] += ~ucov & ucov[i0]
            c["up_new_wrong_vs_D0"] += uwr & ~uwr[i0]
            c["up_lost_wrong_vs_D0"] += ~uwr & uwr[i0]
        if nc:
            c["complex"] += ~ccov
            c["wrong"] += cwr
            for ci, cf in enumerate(cfgs):
                ki = discs.index(cf["disc"])
                c["new_wrong_vs_self_up"][ci] += cwr[ci] and not uwr[ki]
                c["lost_wrong_vs_self_up"][ci] += uwr[ki] and not cwr[ci]
                if i0 is not None:
                    c["new_wrong_vs_D0_up"][ci] += cwr[ci] and not uwr[i0]
                    c["lost_wrong_vs_D0_up"][ci] += uwr[i0] and not cwr[ci]
                    c["cov_gain_vs_D0_up"][ci] += ccov[ci] and not ucov[i0]
                    c["cov_loss_vs_D0_up"][ci] += ucov[i0] and not ccov[ci]
    return c


def poisson_upper(k, conf=0.95):
    from scipy.stats import chi2
    return float(chi2.ppf(conf, 2 * (k + 1)) / 2.0)


def sign_test_p(new, lost):
    '''One-sided exact binomial p-value for new > lost.'''
    from scipy.stats import binom
    n = new + lost
    if n == 0:
        return 1.0
    return float(binom.sf(new - 1, n, 0.5))


def summarize(cnt, discs, cfgs, do_oracle, do_mwpm):
    n = int(cnt["n_shots"])
    out = {"n_shots": n, "discs": list(discs), "per_disc": {},
           "per_config": {}}
    se = lambda q: float(np.sqrt(max(q * (1 - q), 0) / max(n, 1)))  # noqa
    for ki, k in enumerate(discs):
        cx, w = int(cnt["up_complex"][ki]), int(cnt["up_wrong"][ki])
        g, l_ = int(cnt["up_cov_gain_vs_D0"][ki]), \
            int(cnt["up_cov_loss_vs_D0"][ki])
        st, ms = cnt["x_state"][ki], cnt["x_mis_state"][ki]
        e = {"up_coverage_pct": 100 * (1 - cx / n),
             "up_coverage_se_pp": 100 * se(cx / n),
             "up_n_complex": cx, "up_forwarded_frac": cx / n,
             "up_n_wrong": w, "up_wrong_rate": w / n,
             "up_wrong_rate_upper95": wilson_upper(w, n),
             "up_cov_vs_D0_pp": 100 * (g - l_) / n,
             "up_cov_vs_D0_se_pp": 100 * np.sqrt(g + l_) / n,
             "up_cov_vs_D0_z": (g - l_) / np.sqrt(g + l_) if g + l_ else 0.0,
             "up_new_wrong_vs_D0": int(cnt["up_new_wrong_vs_D0"][ki]),
             "up_lost_wrong_vs_D0": int(cnt["up_lost_wrong_vs_D0"][ki]),
             "x_misread_rate_state0": int(ms[0]) / max(int(st[0]), 1),
             "x_misread_rate_state1": int(ms[1]) / max(int(st[1]), 1),
             "x_misread_rate": int(ms.sum()) / max(int(st.sum()), 1),
             "x_n_misreads": int(ms.sum()),
             "x_occupancy_1": int(st[1]) / max(int(st.sum()), 1),
             "x_decay_share": int(cnt["x_mis_trans"][ki])
             / max(int(ms.sum()), 1),
             "data_misread_rate": int(cnt["data_misreads"][ki])
             / max(int(cnt["data_readouts"][ki]), 1),
             "all_misread_rate": int(cnt["all_misreads"][ki])
             / max(int(cnt["all_readouts"][ki]), 1)}
        if do_mwpm:
            me = int(cnt["mwpm_err"][ki])
            b, c_ = int(cnt["mwpm_new_vs_D0"][ki]), \
                int(cnt["mwpm_lost_vs_D0"][ki])
            e.update({"mwpm_n_err": me, "mwpm_ler": me / n,
                      "mwpm_ler_se": float(np.sqrt(max(me, 1)) / n),
                      "mwpm_new_vs_D0": b, "mwpm_lost_vs_D0": c_,
                      "mwpm_vs_D0_z": (b - c_) / np.sqrt(b + c_)
                      if b + c_ else 0.0})
        if do_oracle:
            nf = int(cnt["n_fwd_oracle"][ki])
            orc = {"n_forwarded": nf}
            for key2, name in (("r", "restricted"), ("u", "unrestricted")):
                ok = cnt[f"oracle_{key2}_correct"][ki]
                rec = int(np.sum(ok[1:4]))
                orc[name] = {"n_recoverable_correct": rec,
                             "coverage_ceiling_pct":
                                 100 * (1 - (cx - rec) / n)}
            e["oracle"] = orc
        out["per_disc"][k] = e
    for ci, cf in enumerate(cfgs):
        ki = discs.index(cf["disc"])
        ucx = int(cnt["up_complex"][ki])
        cx, w = int(cnt["complex"][ci]), int(cnt["wrong"][ci])
        r = int(cnt["rescues"][ci])
        wr_ = int(cnt["win_rescued"][ci])
        new = int(cnt["new_wrong_vs_self_up"][ci])
        lost = int(cnt["lost_wrong_vs_self_up"][ci])
        g, l_ = int(cnt["cov_gain_vs_D0_up"][ci]), \
            int(cnt["cov_loss_vs_D0_up"][ci])
        e = dict(cf)
        e.update({
            "coverage_pct": 100 * (1 - cx / n),
            "coverage_se_pp": 100 * se(cx / n),
            "gain_vs_self_up_pp": 100 * (ucx - cx) / n,
            "gain_vs_self_up_se_pp": 100 * np.sqrt(max(ucx - cx, 0)) / n,
            "gain_vs_D0_up_pp": 100 * (g - l_) / n,
            "gain_vs_D0_up_se_pp": 100 * np.sqrt(g + l_) / n,
            "gain_vs_D0_up_z": (g - l_) / np.sqrt(g + l_) if g + l_ else 0.0,
            "forwarded_frac": cx / n,
            "traffic_reduction_vs_self_up": ucx / max(cx, 1),
            "n_wrong": w, "wrong_rate": w / n,
            "new_wrong_vs_self_up": new, "lost_wrong_vs_self_up": lost,
            "new_wrong_rate_upper95": poisson_upper(new) / n,
            "new_wrong_sign_p": sign_test_p(new, lost),
            "new_wrong_vs_D0_up": int(cnt["new_wrong_vs_D0_up"][ci]),
            "lost_wrong_vs_D0_up": int(cnt["lost_wrong_vs_D0_up"][ci]),
            "rescues": r, "rescues_per_window": r / n,
            "rescue_true_frac": int(cnt["rescues_true"][ci]) / r
            if r else None,
            "rescue_true_flagged_frac":
                int(cnt["rescues_true_flagged"][ci]) / r if r else None,
            "rescue_shapes": dict(zip(R_SHAPES,
                                      cnt["rescue_shapes"][ci].tolist())),
            "windows_rescued": wr_,
            "windows_rescued_all_true_frac":
                int(cnt["win_rescued_all_true"][ci]) / wr_ if wr_ else None,
            "windows_rescued_wrong_all_true":
                int(cnt["win_rescued_wrong_all_true"][ci]),
            "ctx_fpr": int(cnt["x_flag_correct"][ci])
            / max(int(cnt["x_correct"][ci]), 1),
            "ctx_tpr": int(cnt["x_flag_misread"][ci])
            / max(int(cnt["x_misread"][ci]), 1)})
        if do_mwpm:
            e["windows_rescued_mwpm_wrong"] = \
                int(cnt["win_rescued_mwpm_wrong"][ci])
            e["windows_rescued_wrong_mwpm_right"] = \
                int(cnt["win_rescued_wrong_mwpm_right"][ci])
        if do_oracle:
            for key2, name in (("r", "restricted"), ("u", "unrestricted")):
                ab = int(cnt[f"above_oracle_{key2}"][ci])
                ceil = out["per_disc"][cf["disc"]]["oracle"][name][
                    "coverage_ceiling_pct"]
                e[f"above_oracle_{name}_windows"] = ab
                e[f"above_oracle_{name}_pp"] = 100 * ab / n
                e[f"coverage_minus_ceiling_{name}_pp"] = \
                    e["coverage_pct"] - ceil
        out["per_config"][cf["name"]] = e
    return out


def run_point(fn, d, p, libkey, discs, cfgs, shots, chunk=None,
              oracle=False, mwpm=False, deadline_s=900.0, seed_tag="",
              extra=None, ckpt_every_s=300):
    '''Run (or resume) one QEC point; write its JSON atomically. Skips if
    fn exists. The stim seed depends only on (d, p, chunk index, seed_tag):
    every library at the same (d, p, seed_tag) shares the true records.'''
    if path.exists(fn):
        log(f"skip {path.basename(fn)} (exists)")
        return load_json(fn)
    t0 = time.time()
    lib = get_lib(libkey)
    get_pipeline(d, p)
    if oracle:
        get_census(d)
    if mwpm:
        get_matcher(d, p)
    chunk = min(chunk or CHUNK[d], shots)
    n_chunks = -(-shots // chunk)
    label = path.splitext(path.basename(fn))[0]
    tag = path.basename(path.dirname(fn))

    def make_args(i):
        return {"d": d, "p": p, "libkey": libkey, "discs": discs,
                "configs": cfgs, "oracle": oracle, "mwpm": mwpm,
                "seed": stable_seed("p4b", d, p, i, seed_tag),
                "n": chunk if i < n_chunks - 1 else shots - chunk *
                (n_chunks - 1)}

    meta = {"label": label, "d": d, "p": p, "libkey": list(libkey),
            "discs": list(discs), "configs": cfgs, "shots": shots,
            "chunk": chunk, "oracle": oracle, "mwpm": mwpm,
            "seed_tag": seed_tag}
    meta = load_json_roundtrip(meta)
    os.makedirs(CKPT, exist_ok=True)
    ck = path.join(CKPT, f"{tag}_{label}.json")
    counts, done, stopped, _ = run_chunks(
        qec_worker, make_args, n_chunks, ck, meta, deadline_s=deadline_s,
        ckpt_every_s=ckpt_every_s, label=label)
    res = summarize(counts, discs, cfgs, oracle, mwpm)
    lm = {k: v for k, v in lib.meta.items() if k != "bank"}
    res.update({"meta": meta, "library": lm, "chunks_done": len(done),
                "n_chunks": n_chunks, "scaled_down": bool(stopped),
                "runtime_s": round(time.time() - t0, 1),
                "workers": n_workers(),
                "core_hours": round((time.time() - t0) * n_workers() / 3600,
                                    2),
                "raw_counts": counts_to_json(counts)})
    if extra:
        res.update(extra)
    if stopped:
        log(f"{label}: SCALED DOWN by deadline {deadline_s}s: "
            f"{res['n_shots']} of {shots} shots")
    atomic_write_json(fn, res)
    log(f"{label}: wrote {fn} ({res['n_shots']} shots, {res['runtime_s']}s)")
    return res


def load_json_roundtrip(obj):
    import json
    from phase3_common import _jsonable
    return json.loads(json.dumps(obj, default=_jsonable))


def fmt_point(res, discs=None, cfg_filter=None):
    lines = []
    for k, e in res["per_disc"].items():
        if discs and k not in discs:
            continue
        s = (f"  {k:7s} up {e['up_coverage_pct']:.2f}% wrong "
             f"{e['up_n_wrong']} mis {100*e['x_misread_rate']:.3f}%")
        if "mwpm_ler" in e:
            s += f" mwpm {e['mwpm_n_err']} ({e['mwpm_ler']:.2e})"
        if "oracle" in e:
            s += (" oracle r/u "
                  f"{e['oracle']['restricted']['coverage_ceiling_pct']:.2f}/"
                  f"{e['oracle']['unrestricted']['coverage_ceiling_pct']:.2f}")
        lines.append(s)
    for name, e in res["per_config"].items():
        if cfg_filter and not cfg_filter(e):
            continue
        tf = e["rescue_true_frac"]
        lines.append(
            f"    {name:22s} cov {e['coverage_pct']:.2f}% "
            f"(+{e['gain_vs_self_up_pp']:.2f}) new_wrong "
            f"{e['new_wrong_vs_self_up']} true "
            f"{'n/a' if tf is None else f'{100*tf:.0f}%'} ctx fpr "
            f"{e['ctx_fpr']:.2e} tpr {e['ctx_tpr']:.3f}"
            + (f" above_or_u {e['above_oracle_unrestricted_pp']:.2f}pp"
               if "above_oracle_unrestricted_pp" in e else ""))
    return "\n".join(lines)
