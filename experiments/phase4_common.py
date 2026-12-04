'''
Shared machinery for the phase-4 experiment scripts (E0-E5).

Reuses phase3_common (process pool with deadline, checkpoint and resume;
stable seeds; atomic JSON). Worker count comes from PHASE3_WORKERS
(run_phase4.sh sets it; default half the machine minus one).
PHASE4_ART redirects outputs (smoke tests).

QEC worker (`qec_worker`). One chunk of shots of the measurement-level
pipeline for one (d, p, readout library, frame). It evaluates every
discriminator on the SAME true records and the SAME library entries (one
physical trace per measurement, so the comparisons are paired). For each
discriminator it runs:
  up  upstream Pinball on that discriminator's hard bits
  R   stage R (PinballSoftRescue semantics) at threshold t on the residual
  HR  PinballHeraldRescue (conf > t OR herald) on the residual
It also records new and lost wrong windows against the same
discriminator's upstream and against D0 upstream, paired coverage gains
and losses against D0 upstream, rescue truth (whether the hypothesized
misread was real), per-readout statistics in the QEC context, and
optionally the phase-3 oracle (ForwardedCensus.oracle, true misreads of
that discriminator, k <= 3, restricted and unrestricted).
'''

import os
import sys
from os import path

import numpy as np

sys.path.insert(0, path.dirname(__file__))
import phase3_common as C3   # noqa: E402
from phase3_common import (REPO_ROOT, stable_seed, log, atomic_write_json,  # noqa: E402,F401
                           load_json, merge_counts, counts_to_json,
                           counts_from_json, wilson_upper, run_chunks,
                           guarded, n_workers, chunk_plan, chunk_shots)

ART = os.environ.get("PHASE4_ART") or path.join(REPO_ROOT, "artifacts",
                                                "phase4")
CKPT = os.environ.get("PHASE4_CKPT") or path.join(REPO_ROOT, "cache",
                                                  "phase4", "ckpt")
T_RESCUE = 0.001
PREDECODERS = ("up", "R", "HR")
R_SHAPES = ("R1", "R2", "R3", "R4", "R5")

_CACHE = {}


def lib_spec(key):
    '''key: ("si1000", p, T1_us or None, gamma_up_per_us) or ("device",)'''
    from src.trace_readout import si1000_spec, device_spec
    if key[0] == "si1000":
        _, p, T1, gu = key
        spec, cal = si1000_spec(p, T1, gamma_up_per_us=gu)
    elif key[0] == "device":
        spec, cal = device_spec()
    else:
        raise ValueError(key)
    nlib = os.environ.get("PHASE4_NLIB")   # smoke tests only
    if nlib:
        spec.n_per_state = int(nlib)
        spec.calib_n_per_state = int(nlib)
    return spec, cal


def get_lib(key):
    from src.trace_readout import get_library
    k = ("lib",) + tuple(key)
    if k not in _CACHE:
        spec, cal = lib_spec(key)
        _CACHE[k] = (get_library(spec), cal)
    return _CACHE[k]


def get_pipeline(d, p, frame="random"):
    from src.measurement_pipeline import MeasurementPipeline
    k = ("pipe", d, p, frame)
    if k not in _CACHE:
        _CACHE[k] = MeasurementPipeline(d, p, frame=frame)
    return _CACHE[k]


def get_census(d):
    from src.forwarded_census import ForwardedCensus
    from src.predecoders_unknown import get_tables
    k = ("census", d)
    if k not in _CACHE:
        _CACHE[k] = ForwardedCensus(d, get_tables(d), gt=None)
    return _CACHE[k]


def qec_counts_template(nk):
    z = lambda *s: np.zeros(s, np.int64)   # noqa: E731
    return {
        "n_shots": np.array(0),
        "complex": z(nk, 3), "wrong": z(nk, 3),
        "new_wrong_vs_self_up": z(nk, 3), "lost_wrong_vs_self_up": z(nk, 3),
        "new_wrong_vs_D0_up": z(nk, 3), "lost_wrong_vs_D0_up": z(nk, 3),
        "cov_gain_vs_D0_up": z(nk, 3), "cov_loss_vs_D0_up": z(nk, 3),
        "rescues": z(nk, 2), "rescues_true": z(nk, 2),
        "rescue_shapes": z(nk, 2, len(R_SHAPES)),
        # readout statistics in the QEC context (X-ancilla readouts)
        "x_readouts": z(nk), "x_phys1": z(nk), "x_misreads": z(nk),
        "x_misreads_trans": z(nk), "x_misreads_hard": z(nk),
        "x_correct_pass": z(nk), "x_heralds": z(nk),
        "x_herald_misread": z(nk), "x_herald_trans": z(nk),
        "x_trans": z(nk),
        "data_readouts": z(nk), "data_misreads": z(nk),
        # oracle on upstream-forwarded windows: size index 0 = none, 1..3
        "oracle_r_size": z(nk, 4), "oracle_r_correct": z(nk, 4),
        "oracle_u_size": z(nk, 4), "oracle_u_correct": z(nk, 4),
        "n_forwarded_oracle": z(nk),
    }


def qec_worker(args):
    '''args: dict(d, p, libkey, discs, frame, seed, n, oracle, t)'''
    from src.measurement_pipeline import LibraryReadout
    from src.predecoders import Pinball
    from src.predecoders_trace import (PinballHeraldRescue,
                                       observable_logical_error)
    d, p, n = args["d"], args["p"], args["n"]
    discs = tuple(args["discs"])
    t = args.get("t", T_RESCUE)
    do_oracle = args.get("oracle", False)
    P = get_pipeline(d, p, args.get("frame", "random"))
    lib, _ = get_lib(args["libkey"])
    ro = LibraryReadout(lib, discs)
    out = P.sample(n, args["seed"], ro, discs)
    nk = len(discs)
    R = d + 1
    T = d
    c = qec_counts_template(nk)
    c["n_shots"] += n
    up = Pinball(d, R)
    dec_r = PinballHeraldRescue(d, R, rescue_threshold=t, use_herald=False)
    dec_h = PinballHeraldRescue(d, R, rescue_threshold=t, use_herald=True)
    cen = get_census(d) if do_oracle else None
    i0 = discs.index("D0") if "D0" in discs else None
    obsq = [i * d for i in range(d)]

    # readout statistics (vectorized)
    trans_x = out["trans_x"]
    phys_x = P.x_view(out["phys"])
    for ki, k in enumerate(discs):
        pd = out["per"][k]
        m = pd["misread_x"]
        cf = pd["conf_x"]
        hr = pd["herald_x"]
        c["x_readouts"][ki] += m.size
        c["x_phys1"][ki] += int(phys_x.sum())
        c["x_misreads"][ki] += int(m.sum())
        c["x_misreads_trans"][ki] += int((m & trans_x).sum())
        c["x_misreads_hard"][ki] += int((m & (cf <= t)).sum())
        c["x_correct_pass"][ki] += int((~m & (cf > t)).sum())
        c["x_heralds"][ki] += int(hr.sum())
        c["x_herald_misread"][ki] += int((hr & m).sum())
        c["x_herald_trans"][ki] += int((hr & trans_x).sum())
        c["x_trans"][ki] += int(trans_x.sum())
        dm = pd["misread"][:, P.layout.data_cols]
        c["data_readouts"][ki] += dm.size
        c["data_misreads"][ki] += int(dm.sum())

    has_herald = [bool(np.any(out["per"][k]["herald_x"])) for k in discs]
    for s in range(n):
        cache = {}
        cov = np.zeros((nk, 3), bool)
        wr = np.zeros((nk, 3), bool)
        for ki, k in enumerate(discs):
            pd = out["per"][k]
            w = pd["syn"][s]
            obs_flip = bool(pd["obs"][s])
            if not w.any():
                cov[ki, :] = True
                continue
            key = w.tobytes()
            if key not in cache:
                resid = w.copy()
                corr, _ = up.decode_batch(resid)
                cache[key] = (corr, resid)
            corr, resid = cache[key]
            if not resid.any():
                cov[ki, :] = True
                wr[ki, :] = observable_logical_error(d, corr, obs_flip)
                continue
            # forwarded by upstream
            for pi, dec in ((1, dec_r), (2, dec_h)):
                if pi == 2 and not has_herald[ki]:
                    cov[ki, 2], wr[ki, 2] = cov[ki, 1], wr[ki, 1]
                    c["rescues"][ki, 1] += c_last[0]
                    c["rescues_true"][ki, 1] += c_last[1]
                    c["rescue_shapes"][ki, 1] += c_last[2]
                    continue
                r2, c2 = resid.copy(), corr.copy()
                dec.set_confidences(pd["conf_x"][s])
                dec.set_heralds(pd["herald_x"][s])
                dec.reset_log()
                dec.run_stage(r2, c2)
                ok = not r2.any()
                cov[ki, pi] = ok
                wr[ki, pi] = ok and observable_logical_error(d, c2,
                                                             obs_flip)
                mx = pd["misread_x"][s]
                nres, ntrue = 0, 0
                shp = np.zeros(len(R_SHAPES), np.int64)
                for shape, _, hyps, _ in dec.rescues:
                    nres += 1
                    shp[R_SHAPES.index(shape)] += 1
                    if any(0 <= tt < T and mx[tt, a] for (a, tt) in hyps):
                        ntrue += 1
                c["rescues"][ki, pi - 1] += nres
                c["rescues_true"][ki, pi - 1] += ntrue
                c["rescue_shapes"][ki, pi - 1] += shp
                if pi == 1:
                    c_last = (nres, ntrue, shp)
            if cen is not None:
                flags = [int(x) for x in np.flatnonzero(resid)]
                mx = pd["misread_x"][s]
                mis = {(int(a), int(tt)) for tt, a in zip(*np.nonzero(mx))}
                base_par = int(np.bitwise_xor.reduce(corr[obsq]))
                true_class = int(obs_flip) ^ base_par
                c["n_forwarded_oracle"][ki] += 1
                for key2, restricted in (("r", True), ("u", False)):
                    msz, okc = cen.oracle(flags, mis, R, T, restricted,
                                          true_class)
                    idx = 0 if msz is None else msz
                    c[f"oracle_{key2}_size"][ki, idx] += 1
                    if msz is not None and okc:
                        c[f"oracle_{key2}_correct"][ki, idx] += 1
        c["complex"] += ~cov
        c["wrong"] += wr
        up_w = wr[:, 0:1]
        c["new_wrong_vs_self_up"] += wr & ~up_w
        c["lost_wrong_vs_self_up"] += ~wr & up_w
        if i0 is not None:
            w0, c0 = wr[i0, 0], cov[i0, 0]
            c["new_wrong_vs_D0_up"] += wr & ~w0
            c["lost_wrong_vs_D0_up"] += ~wr & w0
            c["cov_gain_vs_D0_up"] += cov & ~c0
            c["cov_loss_vs_D0_up"] += ~cov & c0
    return c


def summarize_qec(cnt, discs, t=T_RESCUE):
    '''Rates and derived quantities from merged qec counts.'''
    n = int(cnt["n_shots"])
    out = {"n_shots": n, "discs": list(discs), "rescue_threshold": t,
           "per_disc": {}}
    for ki, k in enumerate(discs):
        dd = {}
        for pi, pn in enumerate(PREDECODERS):
            cx = int(cnt["complex"][ki, pi])
            w = int(cnt["wrong"][ki, pi])
            e = {"coverage_pct": 100.0 * (1 - cx / n),
                 "n_complex": cx, "n_wrong": w, "wrong_rate": w / n,
                 "wrong_rate_upper95": wilson_upper(w, n),
                 "bandwidth_reduction": n / max(cx, 1),
                 "new_wrong_vs_self_up":
                     int(cnt["new_wrong_vs_self_up"][ki, pi]),
                 "lost_wrong_vs_self_up":
                     int(cnt["lost_wrong_vs_self_up"][ki, pi]),
                 "new_wrong_vs_D0_up": int(cnt["new_wrong_vs_D0_up"][ki, pi]),
                 "lost_wrong_vs_D0_up":
                     int(cnt["lost_wrong_vs_D0_up"][ki, pi]),
                 "cov_gain_vs_D0_up": int(cnt["cov_gain_vs_D0_up"][ki, pi]),
                 "cov_loss_vs_D0_up": int(cnt["cov_loss_vs_D0_up"][ki, pi])}
            g, l_ = e["cov_gain_vs_D0_up"], e["cov_loss_vs_D0_up"]
            # McNemar-style paired z for coverage vs D0 upstream
            e["cov_vs_D0_up_pp"] = 100.0 * (g - l_) / n
            e["cov_vs_D0_up_z"] = (g - l_) / np.sqrt(g + l_) \
                if g + l_ > 0 else 0.0
            if pi > 0:
                r = int(cnt["rescues"][ki, pi - 1])
                rt = int(cnt["rescues_true"][ki, pi - 1])
                e.update({"rescues_per_window": r / n,
                          "rescue_true_frac": rt / r if r else None,
                          "rescue_shapes": dict(zip(
                              R_SHAPES, cnt["rescue_shapes"][ki, pi - 1]
                              .tolist()))})
            dd[pn] = e
        xr = int(cnt["x_readouts"][ki])
        xm = int(cnt["x_misreads"][ki])
        dd["readout_in_context"] = {
            "x_readouts": xr,
            "x_occupancy_1": int(cnt["x_phys1"][ki]) / max(xr, 1),
            "x_misread_rate": xm / max(xr, 1),
            "x_decay_share": int(cnt["x_misreads_trans"][ki]) / max(xm, 1),
            "x_f_hard_eff": int(cnt["x_misreads_hard"][ki]) / max(xm, 1),
            "x_veto_pass_correct": int(cnt["x_correct_pass"][ki])
            / max(xr - xm, 1),
            "x_herald_rate": int(cnt["x_heralds"][ki]) / max(xr, 1),
            "x_herald_precision_misread":
                int(cnt["x_herald_misread"][ki])
                / max(int(cnt["x_heralds"][ki]), 1),
            "x_herald_precision_trans":
                int(cnt["x_herald_trans"][ki])
                / max(int(cnt["x_heralds"][ki]), 1),
            "x_trans_rate": int(cnt["x_trans"][ki]) / max(xr, 1),
            "data_misread_rate": int(cnt["data_misreads"][ki])
            / max(int(cnt["data_readouts"][ki]), 1)}
        nf = int(cnt["n_forwarded_oracle"][ki])
        if nf:
            orc = {}
            fwd = int(cnt["complex"][ki, 0])
            for key2, name in (("r", "restricted"), ("u", "unrestricted")):
                ok = cnt[f"oracle_{key2}_correct"][ki]
                rec = float(np.sum(ok[1:4]))
                orc[name] = {
                    "recoverable_correct_frac_of_forwarded": rec / max(nf, 1),
                    "coverage_ceiling_pct": 100.0 * (1 - (fwd - rec) / n),
                    "k<=1_coverage_ceiling_pct":
                        100.0 * (1 - (fwd - float(ok[1])) / n)}
            dd["oracle"] = orc
        out["per_disc"][k] = dd
    return out


def run_qec_point(fn, d, p, libkey, discs, shots, chunk, frame="random",
                  oracle=False, deadline_s=900.0, seed_tag="",
                  extra_meta=None, ckpt_every_s=300):
    '''Run (or resume) one QEC point and write its JSON atomically.
    Skips if fn exists. The stim seed depends only on (d, p, frame, chunk,
    seed_tag), so every T1 / library at the same (d, p) shares the same
    true records (paired across T1 as well as across discriminators).'''
    if path.exists(fn):
        log(f"skip {path.basename(fn)} (exists)")
        return load_json(fn)
    import time
    t0 = time.time()
    get_lib(libkey)                   # build/load before forking
    get_pipeline(d, p, frame)
    if oracle:
        get_census(d)
    n_chunks = -(-shots // chunk)
    label = path.splitext(path.basename(fn))[0]

    def make_args(i):
        return {"d": d, "p": p, "libkey": libkey, "discs": discs,
                "frame": frame, "oracle": oracle,
                "seed": stable_seed("p4", d, p, frame, i, seed_tag),
                "n": chunk if i < n_chunks - 1 else shots - chunk *
                (n_chunks - 1)}

    meta = {"label": label, "d": d, "p": p, "libkey": list(libkey),
            "discs": list(discs), "shots": shots, "chunk": chunk,
            "frame": frame, "oracle": oracle, "seed_tag": seed_tag}
    os.makedirs(CKPT, exist_ok=True)
    ck = path.join(CKPT, f"{label}.json")
    counts, done, stopped, _ = run_chunks(
        qec_worker, make_args, n_chunks, ck, meta, deadline_s=deadline_s,
        ckpt_every_s=ckpt_every_s, label=label)
    _, cal = get_lib(libkey)
    lib, _ = get_lib(libkey)
    res = summarize_qec(counts, discs)
    res.update({"meta": meta, "calibration": cal,
                "library": lib.meta,
                "chunks_done": len(done), "n_chunks": n_chunks,
                "scaled_down": bool(stopped),
                "runtime_s": round(time.time() - t0, 1),
                "workers": n_workers(),
                "raw_counts": counts_to_json(counts)})
    if extra_meta:
        res.update(extra_meta)
    if stopped:
        log(f"{label}: SCALED DOWN by deadline {deadline_s}s: "
            f"{res['n_shots']} of {shots} shots")
    atomic_write_json(fn, res)
    log(f"{label}: wrote {fn} ({res['n_shots']} shots, "
        f"{res['runtime_s']}s)")
    return res


def fmt_point(res, discs=None):
    lines = []
    for k, dd in res["per_disc"].items():
        if discs and k not in discs:
            continue
        u, r, h = dd["up"], dd["R"], dd["HR"]
        ro = dd["readout_in_context"]
        lines.append(
            f"  {k:5s} cov up {u['coverage_pct']:.2f}% R {r['coverage_pct']:.2f}%"
            f" HR {h['coverage_pct']:.2f}% | wrong {u['n_wrong']}/"
            f"{r['n_wrong']}/{h['n_wrong']} (new R {r['new_wrong_vs_self_up']},"
            f" HR {h['new_wrong_vs_self_up']}) | mis {ro['x_misread_rate']:.4f}"
            f" decay {ro['x_decay_share']:.2f} fhard {ro['x_f_hard_eff']:.2f}"
            f" pass {ro['x_veto_pass_correct']:.3f}"
            + (f" | oracle {dd['oracle']['restricted']['coverage_ceiling_pct']:.2f}%"
               if "oracle" in dd else ""))
    return "\n".join(lines)
