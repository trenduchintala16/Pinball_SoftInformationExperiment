'''
Shared machinery for the phase-5 experiments (D1-D6; D7 is
seam_control.py).

One worker serves D1-D6. It samples windows, runs upstream Pinball once
per window, builds the residual analyses for two tracks

    up    upstream residual            (baseline: upstream Pinball + MWPM)
    syn   residual after Pinball + R   (baseline: Pinball + R + MWPM)
          R threshold 0.001, synthetic soft model, f_hard = 0.6

and fills the accumulators the experiment asks for:

    census  D1      pf  D2      ld  D3      hy  D4      cost  D6
    D5 = ld + hy + pf at one point with many shots.

D1-D4 and D6 use the same seeds and chunking, so they see the same
windows. All counts are integer arrays that merge by summation
(phase3_common.run_chunks; checkpoints live in cache/phase5/ckpt).
'''

import os
import sys
from os import path

import numpy as np
from scipy.stats import beta, binomtest

import phase3_common as C
from src.clusters import get_graph, NONE_DIST
from src.local_decoder import brute_ops
from src.predecoders_cluster import ClusterPinball, STRICT_MODES, \
    qualify_grid
from src.soft_readout import mu_for_error_rate, sample_confidences

REPO = C.REPO_ROOT
ART = os.environ.get("PHASE5_ART") or path.join(REPO, "artifacts", "phase5")
CKPT = path.join(REPO, "cache", "phase5", "ckpt",
                 "smoke" if os.environ.get("PHASE5_ART") else "main")

TRACKS = ("up", "syn")
F_HARD = 0.6
R_THRESHOLD = 0.001
KS = (2, 4, 6, 8)
GS = (2, 3, 4, 6)
LINKS = (2, 3)
MS = (0, 1, 2)
SIZE_BINS = ("1", "2", "3-4", "5-8", ">8")
COST_GS = (2, 3)
OPS_CAP = 1 << 14
CHUNK = 2000

EXP_DIR = {"D1": "cluster_census", "D2": "partial_forward",
           "D3": "local_decode", "D4": "hybrid", "D5": "safety_at_scale",
           "D6": "cost_model", "D7": "seam_control"}
EXP_ACC = {"D1": ("census",), "D2": ("pf",), "D3": ("ld",), "D4": ("hy",),
           "D5": ("ld", "hy", "pf"), "D6": ("cost",)}
GRID_D = (7, 9, 11, 15)
GRID_P = (5e-4, 1e-3)
GRID_SHOTS = {5: 20_000, 7: 500_000, 9: 300_000, 11: 200_000, 15: 100_000}


def size_bin(s):
    return 0 if s == 1 else 1 if s == 2 else 2 if s <= 4 else \
        3 if s <= 8 else 4


def point_file(exp, d, p):
    return path.join(ART, EXP_DIR[exp], f"d={d}_e={p:.4f}.json")


# -- statistics -------------------------------------------------------------

def cp_upper(k, n, conf=0.95):
    '''One-sided Clopper-Pearson upper bound on a rate (k=0 -> 3.0/n).'''
    if n == 0:
        return float("nan")
    if k >= n:
        return 1.0
    return float(beta.ppf(conf, k + 1, n - k))


def sign_test(b, c):
    '''Two-sided exact sign test p-value for discordant counts.'''
    b, c = int(b), int(c)
    if b + c == 0:
        return 1.0
    return float(binomtest(b, b + c, 0.5).pvalue)


# -- accumulators -----------------------------------------------------------

def _z(*shape):
    return np.zeros(shape, dtype=np.int64)


def new_counts(accs):
    c = {"n": _z()}
    nK, nG, nS, nL, nM = len(KS), len(GS), len(STRICT_MODES), len(LINKS), \
        len(MS)
    for t in TRACKS:
        c[f"{t}/n_fwd"] = _z()          # baseline forwards the window
        c[f"{t}/base_wrong"] = _z()     # baseline resolves it, wrongly
        c[f"{t}/err_base"] = _z()       # baseline + MWPM end-to-end error
        c[f"{t}/err_mwpm"] = _z()       # full-window MWPM error
        if "census" in accs:
            for L in LINKS:
                q = f"{t}/L{L}/"
                c[q + "n_flags"] = _z()
                c[q + "n_clusters"] = _z()
                c[q + "hist_ncl"] = _z(41)
                c[q + "hist_flags_win"] = _z(65)
                c[q + "hist_size"] = _z(65)
                c[q + "flags_sizebin"] = _z(5)
                c[q + "cl_sizebin"] = _z(5)
                c[q + "hist_text"] = _z(17)
                c[q + "hist_sext"] = _z(17)
                c[q + "hist_diam"] = _z(34)
                c[q + "hist_dother"] = _z(34)     # 33 = no other cluster
                c[q + "hist_dbdry"] = _z(17)
                c[q + "hist_tedge"] = _z(9)
                c[q + "iso_other"] = _z(nG)       # d_other > g
                c[q + "time_edge"] = _z(nG)       # t_edge < g
                c[q + "near_bdry"] = _z(nG)       # d_bdry <= g
                c[q + "iso_full"] = _z(nG)        # isolated incl. time rule
                c[q + "iso_full_sizebin"] = _z(5, nG)
                c[q + "ceiling"] = _z(2, nG, nK)  # [te on/off, g, k]
                c[q + "win_time_edge"] = _z(nG)   # >=1 time-edge cluster
                c[q + "win_not_iso"] = _z(nG)     # >=1 with d_other <= g
                c[q + "win_big"] = _z(nK)         # >=1 cluster over k
        if "pf" in accs:
            q = f"{t}/pf/"
            c[q + "bits"] = _z(nL, nM)
            c[q + "bits_addr"] = _z(nL, nM)
            c[q + "n_regions"] = _z(nL)
            c[q + "n_flags"] = _z()
            c[q + "contained"] = _z(nL, nM)
            c[q + "win_contained"] = _z(nL, nM)
            c[q + "err"] = _z(nL)
            c[q + "disc_mwpm"] = _z(nL, 2)     # [pf wrong & ref right, rev]
            c[q + "disc_base"] = _z(nL, 2)
            c[q + "disc_joint"] = _z(nL, 2)
            c[q + "changed_vs_whole"] = _z(nL)
            c[q + "changed_vs_joint"] = _z(nL)
            c[q + "err_joint"] = _z()
            c[q + "joint_disc_base"] = _z(2)
        if "ld" in accs:
            q = f"{t}/ld/"
            for k in ("res_new", "wrong_new", "b", "c", "agree_mwpm",
                      "agree_joint", "viol_clusters", "local_clusters"):
                c[q + k] = _z(nK, nG, nS, 2)
        if "hy" in accs:
            q = f"{t}/hy/"
            c[q + "bits"] = _z(nK, nG, nS, nM)
            c[q + "bits_addr"] = _z(nK, nG, nS, nM)
            c[q + "flaglist_bits"] = _z(nK, nG, nS)
            c[q + "n_fwd_clusters"] = _z(nK, nG, nS)
            c[q + "n_local_clusters"] = _z(nK, nG, nS)
            c[q + "win_resolved"] = _z(nK, nG, nS)
            c[q + "err"] = _z()
            c[q + "disc_base"] = _z(2)
            c[q + "disc_mwpm"] = _z(2)
        if "cost" in accs:
            q = f"{t}/cost/"
            c[q + "hist_ops"] = _z(nK, len(COST_GS), OPS_CAP + 1)
            c[q + "hist_ndec"] = _z(nK, len(COST_GS), 33)
            c[q + "dec_size"] = _z(nK, len(COST_GS), 9)
            c[q + "sum_ops"] = _z(nK, len(COST_GS))
            c[q + "win_any"] = _z(nK, len(COST_GS))
    return c


_BOPS = np.array([brute_ops(k) if k else 0 for k in range(9)])


def acc_census(c, t, wa):
    for L in LINKS:
        q = f"{t}/L{L}/"
        cl = wa.clusters(L)
        nf = len(wa.nodes)
        c[q + "n_flags"] += nf
        c[q + "n_clusters"] += len(cl)
        c[q + "hist_ncl"][min(len(cl), 40)] += 1
        c[q + "hist_flags_win"][min(nf, 64)] += 1
        for x in cl:
            sb = size_bin(x.size)
            c[q + "hist_size"][min(x.size, 64)] += 1
            c[q + "flags_sizebin"][sb] += x.size
            c[q + "cl_sizebin"][sb] += 1
            c[q + "hist_text"][min(x.t_extent, 16)] += 1
            c[q + "hist_sext"][min(x.s_extent, 16)] += 1
            c[q + "hist_diam"][min(x.diameter, 33)] += 1
            c[q + "hist_dother"][33 if x.d_other == NONE_DIST
                                 else min(x.d_other, 32)] += 1
            c[q + "hist_dbdry"][min(x.d_bdry, 16)] += 1
            c[q + "hist_tedge"][min(x.t_edge, 8)] += 1
            for gi, g in enumerate(GS):
                c[q + "iso_other"][gi] += x.d_other > g
                c[q + "time_edge"][gi] += x.is_time_edge(g)
                c[q + "near_bdry"][gi] += x.near_boundary(g)
                iso = x.is_isolated(g)
                c[q + "iso_full"][gi] += iso
                c[q + "iso_full_sizebin"][sb, gi] += iso
        _, E = qualify_grid(cl, KS, GS)
        # E[k, g, strict, te, cluster]; strict index 0 = no locality test
        allq = E[:, :, 0, :, :].all(axis=-1)          # [k, g, te]
        c[q + "ceiling"] += allq.transpose(2, 1, 0)
        for gi, g in enumerate(GS):
            c[q + "win_time_edge"][gi] += any(x.is_time_edge(g) for x in cl)
            c[q + "win_not_iso"][gi] += any(x.d_other <= g for x in cl)
        for ki, k in enumerate(KS):
            c[q + "win_big"][ki] += any(x.size > k for x in cl)


def acc_pf(c, t, wa, o, mw, base_pred):
    q = f"{t}/pf/"
    G = wa.G
    joint = wa.joint_pred()
    c[q + "n_flags"] += len(wa.nodes)
    je = joint != o
    be = base_pred != o
    c[q + "err_joint"] += je
    c[q + "joint_disc_base"] += (je and not be, be and not je)
    for li, L in enumerate(LINKS):
        cl = wa.clusters(L)
        pf = wa.independent_pred(L)
        e = pf != o
        c[q + "n_regions"][li] += len(cl)
        c[q + "err"][li] += e
        c[q + "disc_mwpm"][li] += (e and mw == o, (not e) and mw != o)
        c[q + "disc_base"][li] += (e and not be, be and not e)
        c[q + "disc_joint"][li] += (e and not je, je and not e)
        c[q + "changed_vs_whole"][li] += pf != base_pred
        c[q + "changed_vs_joint"][li] += pf != joint
        for mi, m in enumerate(MS):
            bits = sum(G.region_bits(x.nodes, m) for x in cl)
            c[q + "bits"][li, mi] += bits
            c[q + "bits_addr"][li, mi] += bits + G.addr_bits * len(cl)
            ok = [x.excursion <= m for x in cl]
            c[q + "contained"][li, mi] += sum(ok)
            c[q + "win_contained"][li, mi] += all(ok)


def acc_ld(c, t, wa, o, mw):
    q = f"{t}/ld/"
    cl = wa.clusters(2)
    Q, E = qualify_grid(cl, KS, GS)
    res = Q.all(axis=-1)                               # [k, g, s, te]
    pred = wa.independent_pred(2)
    wrong = pred != o
    c[q + "res_new"] += res
    if wrong:
        c[q + "wrong_new"] += res
        if mw == o:
            c[q + "b"] += res
    elif mw != o:
        c[q + "c"] += res
    if pred == mw:
        c[q + "agree_mwpm"] += res
    if pred == wa.joint_pred():
        c[q + "agree_joint"] += res
    c[q + "viol_clusters"] += (E & ~Q).sum(axis=-1)
    c[q + "local_clusters"] += Q.sum(axis=-1)


def acc_hy(c, t, wa, o, mw, base_pred):
    q = f"{t}/hy/"
    G = wa.G
    cl = wa.clusters(2)
    Q, _ = qualify_grid(cl, KS, GS)
    Qt = Q[:, :, :, 0, :]                              # time-edge rule on
    fwd = ~Qt                                          # [k, g, s, cluster]
    sizes = np.array([x.size for x in cl])
    c[q + "n_fwd_clusters"] += fwd.sum(axis=-1)
    c[q + "n_local_clusters"] += Qt.sum(axis=-1)
    c[q + "win_resolved"] += Qt.all(axis=-1)
    c[q + "flaglist_bits"] += (fwd * sizes).sum(axis=-1) * G.addr_bits
    for mi, m in enumerate(MS):
        rb = np.array([G.region_bits(x.nodes, m) for x in cl])
        c[q + "bits"][..., mi] += (fwd * rb).sum(axis=-1)
        c[q + "bits_addr"][..., mi] += (fwd * (rb + G.addr_bits)).sum(
            axis=-1)
    pred = wa.independent_pred(2)
    e, be = pred != o, base_pred != o
    c[q + "err"] += e
    c[q + "disc_base"] += (e and not be, be and not e)
    c[q + "disc_mwpm"] += (e and mw == o, (not e) and mw != o)


def acc_cost(c, t, wa):
    '''wa may be None (window with no residual): zero operations.'''
    q = f"{t}/cost/"
    if wa is None or not wa.forwarded_by_baseline:
        c[q + "hist_ops"][:, :, 0] += 1
        c[q + "hist_ndec"][:, :, 0] += 1
        return
    cl = wa.clusters(2)
    gi_all = [GS.index(g) for g in COST_GS]
    Q, _ = qualify_grid(cl, KS, GS)
    Qc = Q[:, gi_all, 0, 0, :]                        # non-strict, te on
    sizes = np.array([x.size for x in cl])
    ops1 = _BOPS[np.minimum(sizes, 8)]
    ops = (Qc * ops1).sum(axis=-1)
    nd = Qc.sum(axis=-1)
    for ki in range(len(KS)):
        for gj in range(len(COST_GS)):
            c[q + "hist_ops"][ki, gj, min(int(ops[ki, gj]), OPS_CAP)] += 1
            c[q + "hist_ndec"][ki, gj, min(int(nd[ki, gj]), 32)] += 1
            for s in sizes[Qc[ki, gj]]:
                c[q + "dec_size"][ki, gj, s] += 1
    c[q + "sum_ops"] += ops
    c[q + "win_any"] += nd > 0


# -- worker -----------------------------------------------------------------

_CP = {}


def get_cp(d, p):
    if (d, p) not in _CP:
        _CP[(d, p)] = ClusterPinball(d, p, rescue_threshold=R_THRESHOLD)
    return _CP[(d, p)]


def worker(args):
    accs, d, p, seed, n = args
    dem, d2s, gt, tables = C.get_setup(d, p)
    cp = get_cp(d, p)
    G = cp.G
    ns = G.ns
    mu = mu_for_error_rate(p)
    rng = np.random.default_rng(seed + 1)
    syn, obs, errs, det = C.sample_windows(d, p, seed, n)
    mwb = G.matching.decode_batch(det)[:, 0]
    c = new_counts(accs)
    c["n"] += n
    for s in range(n):
        o = int(obs[s][0])
        mw = int(mwb[s])
        mwe = mw != o
        w = syn[s]
        if not w.any():
            was = (None, None)
        else:
            up = cp.analyze(w)
            if up.forwarded_by_baseline:
                mis = gt.misread_measurements(np.flatnonzero(errs[s]))
                conf, _ = sample_confidences(rng, d, ns, mis, mu,
                                             f_hard=F_HARD)
                was = (up, cp.rescue(up, conf))
            else:
                was = (up, up)
        for t, wa in zip(TRACKS, was):
            c[f"{t}/err_mwpm"] += mwe
            fwd = wa is not None and wa.forwarded_by_baseline
            if not fwd:
                pin = 0 if wa is None else wa.pin
                c[f"{t}/base_wrong"] += pin != o
                c[f"{t}/err_base"] += pin != o
                if "cost" in accs:
                    acc_cost(c, t, wa)
                continue
            c[f"{t}/n_fwd"] += 1
            c[f"{t}/err_base"] += mwe
            if "census" in accs:
                acc_census(c, t, wa)
            if "pf" in accs:
                acc_pf(c, t, wa, o, mw, mw)
            if "ld" in accs:
                acc_ld(c, t, wa, o, mw)
            if "hy" in accs:
                acc_hy(c, t, wa, o, mw, mw)
            if "cost" in accs:
                acc_cost(c, t, wa)
    return c


def run_point(exp, d, p, shots, hours=None, seed_tag="P5", chunk=CHUNK,
              extra=None):
    '''Run one (d, p) point of experiment `exp`; skip if its JSON exists.'''
    import time
    fn = point_file(exp, d, p)
    if path.exists(fn):
        C.log(f"{exp} d={d} p={p}: {fn} exists, skipping")
        return
    accs = EXP_ACC[exp]
    size = min(chunk, shots)
    nch = -(-shots // size)
    meta = {"exp": exp, "d": d, "p": p, "shots": shots, "chunk": size,
            "seed_tag": seed_tag, "f_hard": F_HARD, "R": R_THRESHOLD}
    ck = path.join(CKPT, EXP_DIR[exp], f"d={d}_e={p:.4f}.json")
    get_graph(d, p)                 # build + cache before forking
    C.get_setup(d, p)

    def mk(i):
        return (accs, d, p, C.stable_seed(seed_tag, d, p, i),
                C.chunk_shots(i, size, nch, shots))

    C.log(f"{exp} d={d} p={p}: {shots} shots, {nch} chunks, "
          f"{C.n_workers()} workers"
          + (f", cap {hours} h" if hours else ""))
    t0 = time.time()
    cnt, done, stopped, _ = C.run_chunks(
        worker, mk, nch, ck, meta,
        deadline_s=None if hours is None else hours * 3600,
        label=f"{exp} d={d} p={p}")
    G = get_graph(d, p)
    out = {"experiment": exp, "name": EXP_DIR[exp], "distance": d,
           "error_rate": p, "requested_shots": shots,
           "num_shots": int(cnt["n"]), "chunks_done": len(done),
           "chunks_total": nch, "stopped_by_deadline": bool(stopped),
           "hours_cap": hours, "seed_tag": seed_tag, "chunk": size,
           "f_hard": F_HARD, "rescue_threshold": R_THRESHOLD,
           "runtime_seconds": round(time.time() - t0, 1),
           "workers": C.n_workers(),
           "window_bits": G.N, "addr_bits": G.addr_bits,
           "grid": {"KS": KS, "GS": GS, "LINKS": LINKS, "MS": MS,
                    "STRICT": ["none", "g", "g/2"], "TE": ["on", "off"],
                    "SIZE_BINS": SIZE_BINS, "COST_GS": COST_GS},
           "counts": finalize_counts(cnt)}
    if extra:
        out.update(extra)
    C.atomic_write_json(fn, out)
    nfw = int(cnt["up/n_fwd"])
    C.log(f"{exp} d={d} p={p}: done, {int(cnt['n'])} shots in "
          f"{out['runtime_seconds']:.0f}s, upstream forwards "
          f"{100 * nfw / max(1, int(cnt['n'])):.2f}%")


def finalize_counts(cnt):
    '''Raw counts for the JSON; the big operation histograms are reduced
    to sparse (value, count) pairs.'''
    out = {}
    for k, v in cnt.items():
        v = np.asarray(v)
        if k.endswith("hist_ops"):
            sp = {}
            for ki in range(v.shape[0]):
                for gj in range(v.shape[1]):
                    nz = np.flatnonzero(v[ki, gj])
                    sp[f"k={KS[ki]},g={COST_GS[gj]}"] = [
                        nz.tolist(), v[ki, gj][nz].tolist()]
            out[k] = sp
        else:
            out[k] = v.tolist()
    return out


def load_point(exp, d, p, art=None):
    fn = point_file(exp, d, p) if art is None else path.join(
        art, EXP_DIR[exp], f"d={d}_e={p:.4f}.json")
    if not path.exists(fn):
        return None
    j = C.load_json(fn)
    j["c"] = {k: (v if isinstance(v, dict) else np.array(v))
              for k, v in j["counts"].items()}
    return j


# -- derived quantities (used by the selection and by the summary) ----------

def ld_table(j, t="up"):
    '''Per-setting LocalDecode metrics from a D3/D5 JSON. Arrays are
    indexed [k, g, strict, te].'''
    c = j["c"]
    n = j["num_shots"]
    nf = int(c[f"{t}/n_fwd"])
    q = f"{t}/ld/"
    res = c[q + "res_new"]
    fwd = nf - res
    return {"n": n, "n_fwd": nf, "base_cov": 1 - nf / n,
            "cov": 1 - fwd / n, "gain": res / n, "fwd_frac": fwd / n,
            "traffic_reduction": np.where(fwd > 0, nf / np.maximum(fwd, 1),
                                          np.inf),
            "res_new": res, "wrong_new": c[q + "wrong_new"],
            "b": c[q + "b"], "c": c[q + "c"],
            "agree_mwpm": c[q + "agree_mwpm"] / np.maximum(res, 1),
            "agree_joint": c[q + "agree_joint"] / np.maximum(res, 1),
            "viol_clusters": c[q + "viol_clusters"],
            "local_clusters": c[q + "local_clusters"],
            "base_wrong": int(c[f"{t}/base_wrong"]),
            "err_base": int(c[f"{t}/err_base"]),
            "err_mwpm": int(c[f"{t}/err_mwpm"])}


def select_best(art=None, t="up"):
    '''Pre-registered D4 selection (docs/phase5_predictions.md).'''
    cons = [load_point("D3", d, p, art) for d in (7, 9) for p in GRID_P]
    cons = [j for j in cons if j is not None]
    cov_pt = load_point("D3", 15, 1e-3, art)
    note = []
    if cov_pt is None:
        cand = [load_point("D3", d, p, art) for d in (15, 11, 9, 7, 5)
                for p in (1e-3, 5e-4)]
        cand = [j for j in cand if j is not None]
        if not cand:
            return None
        cov_pt = cand[0]
        note.append(f"coverage taken at d={cov_pt['distance']} "
                    f"p={cov_pt['error_rate']} (d=15, p=1e-3 missing)")
    if len(cons) < 4:
        note.append(f"only {len(cons)} of 4 constraint points available")
    cov = ld_table(cov_pt, t)["cov"]
    nK, nG, nS = len(KS), len(GS), len(STRICT_MODES)
    ok = np.ones((nK, nG, nS), bool)
    net = np.zeros((nK, nG, nS))
    detail = []
    for j in cons:
        T = ld_table(j, t)
        for ki in range(nK):
            for gi in range(nG):
                for si in range(nS):
                    b, c_ = T["b"][ki, gi, si, 0], T["c"][ki, gi, si, 0]
                    if sign_test(b, c_) <= 0.05:
                        ok[ki, gi, si] = False
                    net[ki, gi, si] += b - c_
    order = sorted(((-cov[ki, gi, si, 0], GS[gi], KS[ki], si, ki, gi)
                    for ki in range(nK) for gi in range(nG)
                    for si in range(nS) if ok[ki, gi, si]))
    failed = not order
    if failed:
        order = sorted(((net[ki, gi, si], -cov[ki, gi, si, 0], GS[gi],
                         KS[ki], si, ki, gi)
                        for ki in range(nK) for gi in range(nG)
                        for si in range(nS)))
        ki, gi, si = order[0][-2], order[0][-1], order[0][-3]
        note.append("no setting passed; fallback = smallest summed b - c")
    else:
        _, _, _, si, ki, gi = order[0]
    for j in cons:
        T = ld_table(j, t)
        detail.append({"d": j["distance"], "p": j["error_rate"],
                       "b": int(T["b"][ki, gi, si, 0]),
                       "c": int(T["c"][ki, gi, si, 0]),
                       "wrong_new": int(T["wrong_new"][ki, gi, si, 0]),
                       "res_new": int(T["res_new"][ki, gi, si, 0])})
    # best m: smallest m with >= 99% of clusters contained at every point
    best_m, cont = 2, {}
    pts = [load_point("D2", d, p, art) for d in GRID_D + (5,)
           for p in GRID_P]
    pts = [j for j in pts if j is not None]
    if pts:
        worst = np.ones(len(MS))
        for j in pts:
            cc = j["c"]
            frac = cc[f"{t}/pf/contained"][0] / max(
                1, int(cc[f"{t}/pf/n_regions"][0]))
            worst = np.minimum(worst, frac)
        cont = {str(m): float(worst[i]) for i, m in enumerate(MS)}
        passing = [m for i, m in enumerate(MS) if worst[i] >= 0.99]
        best_m = passing[0] if passing else 2
        if not passing:
            note.append("no m reached 99% containment; m = 2 by rule")
    else:
        note.append("no D2 results; m = 2 by rule")
    return {"k": KS[ki], "g": GS[gi],
            "strict": ["none", "g", "g/2"][si], "ki": int(ki),
            "gi": int(gi), "si": int(si), "m": best_m,
            "mi": MS.index(best_m), "selection_failed": bool(failed),
            "n_passing": int(ok.sum()),
            "coverage_at_selection_point": float(cov[ki, gi, si, 0]),
            "coverage_point": [cov_pt["distance"], cov_pt["error_rate"]],
            "constraint_points": detail,
            "worst_containment_by_m": cont, "notes": note, "track": t}


def best_config(art=None):
    fn = path.join(art or ART, "best_config.json")
    if path.exists(fn):
        return C.load_json(fn)
    b = select_best(art)
    if b is not None:
        C.atomic_write_json(fn, b)
    return b
