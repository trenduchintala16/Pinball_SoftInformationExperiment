'''
Phase 10, Parts E and F (our regime; needs the true fault record, as in earlier phases).

Misread = an ancilla readout hit by an odd number of PURE_MEAS faults (src/ground_truth.py). Its "link" is
the time edge between the two detectors of that readout.

"Misread path" between two flags u and v that are not neighbours: u - m - v through an unflagged node m,
where one of the two links is the time edge of a readout that is marked (truly wrong for the oracle, low
confidence for Part F).

On the same shots (cap 10, blocks with more than 10 flags; all other blocks are plain MWPM):
  mwpm, base      MWPM and plain Promatch
  oracle          E2: an honorary neighbour edge u - v for every misread path (weight = the other link)
  oracle_plus     oracle, and a truly misread time edge between two flags gets a near-zero weight
                  (the ceiling for Part F, which changes both things)
  f0, f0.5, f0.85 Part F: one confidence bit per readout from src/soft_readout.py (Gaussian model, 1% false
                  alarms, model parameter f_hard = share of misreads drawn as confident); honorary edges for
                  low-confidence readouts, and low-confidence time edges get the posterior weight

  python pm_soft.py -d 11 -p 0.001 --minutes 20 --workers 46
'''

import argparse
import json
import os
import sys
from os import path

import numba
import numpy as np
from scipy.special import ndtr, ndtri

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_study import pm_core, pm_graph, pm_pool as PP   # noqa: E402
from promatch_study.pm_run import sub_csr   # noqa: E402

ART = path.join(REPO, "artifacts", "phase10", "soft")
FS = (0.0, 0.5, 0.85)
BITS = ["mwpm", "base", "oracle", "oracle_plus"] + [f"f{f:g}" for f in FS]
BIT = {k: i for i, k in enumerate(BITS)}
W_KNOWN = 1e-3
FALSE_ALARM = 0.01
ST = pm_core.ST


@numba.njit(cache=True)
def build_extra(fptr, fidx, mptr, mnode, mw, ns, N, nptr, nidx, nw, npar, honorary, override):
    '''Per-shot extra edges. mnode: lower node of each marked time edge (upper = lower + ns); mw: weight to
    use for that link. honorary: add u - v for misread paths; override: reweight a marked time edge whose
    two ends are both flagged. Returns CSR (xptr, xu, xv, xw, xpar).'''
    n = len(fptr) - 1
    cap = 16
    xu = np.zeros(cap, np.int32)
    xv = np.zeros(cap, np.int32)
    xw = np.zeros(cap, np.float64)
    xp = np.zeros(cap, np.uint8)
    xptr = np.zeros(n + 1, np.int64)
    isf = np.zeros(N, np.uint8)
    k = 0
    for s in range(n):
        start = k
        for i in range(fptr[s], fptr[s + 1]):
            isf[fidx[i]] = 1
        for j in range(mptr[s], mptr[s + 1]):
            a = mnode[j]
            b = a + ns
            if b >= N:
                continue
            # parity of the time edge itself
            pe = 0
            for q in range(nptr[a], nptr[a + 1]):
                if nidx[q] == b:
                    pe = npar[q]
                    break
            if isf[a] and isf[b]:
                if override:
                    cu, cv, cw, cp = a, b, mw[j], pe
                    dup = False
                    for t in range(start, k):
                        if xu[t] == cu and xv[t] == cv:
                            dup = True
                            if cw < xw[t]:
                                xw[t] = cw
                                xp[t] = cp
                    if not dup:
                        if k == len(xu):
                            xu = np.concatenate((xu, np.zeros(len(xu), np.int32)))
                            xv = np.concatenate((xv, np.zeros(len(xv), np.int32)))
                            xw = np.concatenate((xw, np.zeros(len(xw), np.float64)))
                            xp = np.concatenate((xp, np.zeros(len(xp), np.uint8)))
                        xu[k], xv[k], xw[k], xp[k] = cu, cv, cw, cp
                        k += 1
                continue
            if not honorary or isf[a] == isf[b]:
                continue
            u = a if isf[a] else b
            m = b if isf[a] else a
            for q in range(nptr[m], nptr[m + 1]):
                v = nidx[q]
                if v == u or not isf[v]:
                    continue
                nb = False
                for t in range(nptr[u], nptr[u + 1]):
                    if nidx[t] == v:
                        nb = True
                        break
                if nb:
                    continue
                cu, cv = (u, v) if u < v else (v, u)
                cw = mw[j] + nw[q]
                cp = pe ^ npar[q]
                dup = False
                for t in range(start, k):
                    if xu[t] == cu and xv[t] == cv:
                        dup = True
                        if cw < xw[t]:
                            xw[t] = cw
                            xp[t] = cp
                if not dup:
                    if k == len(xu):
                        xu = np.concatenate((xu, np.zeros(len(xu), np.int32)))
                        xv = np.concatenate((xv, np.zeros(len(xv), np.int32)))
                        xw = np.concatenate((xw, np.zeros(len(xw), np.float64)))
                        xp = np.concatenate((xp, np.zeros(len(xp), np.uint8)))
                    xu[k], xv[k], xw[k], xp[k] = cu, cv, cw, cp
                    k += 1
        for i in range(fptr[s], fptr[s + 1]):
            isf[fidx[i]] = 0
        xptr[s + 1] = k
    return xptr, xu[:k + 1], xv[:k + 1], xw[:k + 1], xp[:k + 1]


_S = {}


def setup(d, p):
    if (d, p) not in _S:
        from src.ground_truth import build_ground_truth, PURE_MEAS
        from src.soft_readout import mu_for_error_rate
        S = pm_graph.get_setup("our", d, p)
        core = pm_core.Core(S.G, key="group")
        gt = build_ground_truth(d, d)
        assert gt.num_errors == S.dem.num_errors, "ground truth and sampler disagree on the error list"
        pure = np.flatnonzero(gt.err_class == PURE_MEAS)
        ns = S.ns
        # lower node (round r, ancilla a) of the time edge of each PURE_MEAS fault
        node = np.array([gt.pure_meas_site[int(e)][1] * ns + gt.pure_meas_site[int(e)][0] for e in pure])
        mu = mu_for_error_rate(p)
        pm_ = ndtr(-mu)
        thr = mu + ndtri(FALSE_ALARM * (1 - pm_) + pm_)       # |z| below thr = "low confidence"
        soft_conf = ndtr(-thr - mu) / pm_                     # share of soft misreads that look confident
        # time-edge prior per lower node
        G = S.G
        prior = np.full(G.N, np.nan)
        look = G.edge_lookup()
        for a in range(G.N - ns):
            if (a, a + ns) in look:
                w = look[(a, a + ns)][0]
                prior[a] = 1 / (1 + np.exp(w))
        _S[(d, p)] = {"S": S, "core": core, "gt": gt, "pure": pure, "node": node, "mu": mu, "thr": thr,
                      "soft_conf": soft_conf, "prior": prior, "ns": ns}
    return _S[(d, p)]


def worker(args):
    from src.soft_readout import sample_confidences
    d, p, seed, n = args
    Z = setup(d, p)
    S, core, ns = Z["S"], Z["core"], Z["ns"]
    G = S.G
    N = G.N
    flags, obs, errs = S.sample(S.sampler(seed), n, errors=True)
    mw = G.matching.decode_batch(flags)[:, 0]
    fptr, fidx = pm_core.flags_to_csr(flags)
    nf = np.diff(fptr).astype(np.int64)
    eng = np.flatnonzero(nf > 10)
    mask = np.zeros(n, np.uint32)
    mwerr = mw != obs
    for k in BITS:
        mask |= mwerr.astype(np.uint32) << BIT[k]
    out = {"n": n, "engaged": int(len(eng))}
    if len(eng) == 0:
        out["patterns"] = PP.sparse_hist(mask[mask != 0])
        return out
    mask[eng] = mwerr[eng].astype(np.uint32) << BIT["mwpm"]
    o = obs[eng]
    ptr, ix = sub_csr(fptr, fidx, eng)
    # true misreads of the engaged shots (odd parity per readout)
    sub = errs[eng][:, Z["pure"]]
    rs, cs = np.nonzero(sub)
    key = rs.astype(np.int64) * N + Z["node"][cs]
    uk, cnt = np.unique(key, return_counts=True)
    uk = uk[cnt % 2 == 1]
    m_shot, m_node = uk // N, (uk % N).astype(np.int32)
    mptr = np.zeros(len(eng) + 1, np.int64)
    np.cumsum(np.bincount(m_shot, minlength=len(eng)), out=mptr[1:])
    gargs = (ns, N, G.nptr.astype(np.int32), G.nidx.astype(np.int32), G.nw, G.npar)
    known = np.full(len(m_node), W_KNOWN)
    x_or = build_extra(ptr, ix, mptr, m_node, known, *gargs, True, False)
    x_op = build_extra(ptr, ix, mptr, m_node, known, *gargs, True, True)

    def stats(tag, r, pred):
        mask[eng] |= (pred != o).astype(np.uint32) << BIT[tag]
        out[tag + "/steps"] = r["steps"].sum(0).astype(np.int64)
        out[tag + "/blocks_step3"] = int((r["steps"][:, 3] > 0).sum())
        out[tag + "/blocks_step4"] = int((r["steps"][:, 4:].sum(1) > 0).sum())
        out[tag + "/cycles"] = int(r["cycles"].sum())
        out[tag + "/sing0"] = int(r["stats"][:, ST["sing0"]].sum())
        out[tag + "/s4new"] = int(r["stats"][:, ST["s4new"]].sum())

    # E1: plain Promatch, with the oracle paths only observed
    r0 = core.run(ptr, ix, cap=10, extra=x_or, xmode=1)
    p0, _ = core.finish(r0)
    stats("base", r0, p0)
    st = r0["stats"]
    fail = (p0 != o) & (mw[eng] == o)
    out["e1/flags"] = int(nf[eng].sum())
    out["e1/flags_h"] = int(st[:, ST["flags_h"]].sum())
    out["e1/sing0"] = int(st[:, ST["sing0"]].sum())
    out["e1/sing0_h"] = int(st[:, ST["sing0_h"]].sum())
    out["e1/s4new"] = int(st[:, ST["s4new"]].sum())
    out["e1/s4new_h"] = int(st[:, ST["s4new_h"]].sum())
    out["e1/s3"] = int(r0["steps"][:, 3].sum())
    out["e1/s3_h"] = int(st[:, ST["s3_h"]].sum())
    out["e1/s4"] = int(r0["steps"][:, 4:].sum())
    out["e1/s4_h"] = int(st[:, ST["s4_h"]].sum())
    out["e1/blocks"] = int(len(eng))
    out["e1/blocks_h"] = int(st[:, ST["block_h"]].sum())
    out["e1/fail"] = int(fail.sum())
    out["e1/fail_block_h"] = int(st[fail, ST["block_h"]].sum())
    # failures in which a flag that was stranded, or matched by Step 3 or 4, had a misread path
    risky_h = (st[:, ST["sing0_h"]] + st[:, ST["s4new_h"]] + st[:, ST["s3_h"]] + st[:, ST["s4_h"]]) > 0
    risky = (st[:, ST["sing0"]] + st[:, ST["s4new"]] + r0["steps"][:, 3] + r0["steps"][:, 4:].sum(1)) > 0
    out["e1/fail_risky"] = int((fail & risky).sum())
    out["e1/fail_risky_h"] = int((fail & risky_h).sum())
    out["e1/blocks_risky"] = int(risky.sum())
    out["e1/blocks_risky_h"] = int(risky_h.sum())
    out["e1/misreads"] = int(len(m_node))
    # E2
    for tag, x in (("oracle", x_or), ("oracle_plus", x_op)):
        r = core.run(ptr, ix, cap=10, extra=x, xmode=2)
        pr, _ = core.finish(r)
        stats(tag, r, pr)
        out[tag + "/extra_edges"] = int(x[0][-1])
    # Part F: one confidence bit
    mis_sets = [set() for _ in range(len(eng))]
    for sh, nd in zip(m_shot.tolist(), m_node.tolist()):
        mis_sets[sh].add((nd % ns, nd // ns))
    for f in FS:
        tag = f"f{f:g}"
        rng = np.random.default_rng([seed, int(round(f * 100)), 77])
        fh = f + (1 - f) * Z["soft_conf"]                       # share of misreads that look confident
        lr = (1 - fh) / FALSE_ALARM
        lows = []
        n_low = n_low_mis = 0
        cnts = np.zeros(len(eng), np.int64)
        for i in range(len(eng)):
            conf, absz = sample_confidences(rng, d, ns, mis_sets[i], Z["mu"], f_hard=f)
            lo = np.flatnonzero(absz.reshape(-1) < Z["thr"])     # index = r * ns + a = lower node
            lows.append(lo)
            cnts[i] = len(lo)
            n_low += len(lo)
            if mis_sets[i]:
                mi = np.array([r_ * ns + a_ for (a_, r_) in mis_sets[i]])
                n_low_mis += int(np.isin(mi, lo).sum())
        lptr = np.zeros(len(eng) + 1, np.int64)
        np.cumsum(cnts, out=lptr[1:])
        lnode = np.concatenate(lows).astype(np.int32) if n_low else np.zeros(0, np.int32)
        pri = Z["prior"][lnode]
        q = pri * lr / (pri * lr + (1 - pri))
        lw = np.log((1 - q) / q)
        x = build_extra(ptr, ix, lptr, lnode, lw, *gargs, True, True)
        r = core.run(ptr, ix, cap=10, extra=x, xmode=2)
        pr, _ = core.finish(r)
        stats(tag, r, pr)
        out[tag + "/extra_edges"] = int(x[0][-1])
        out[tag + "/low_readouts"] = int(n_low)
        out[tag + "/low_and_misread"] = int(n_low_mis)
        out[tag + "/readouts"] = int(len(eng) * d * ns)
    out["patterns"] = PP.sparse_hist(mask[mask != 0])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-d", type=int, required=True)
    ap.add_argument("-p", type=float, required=True)
    ap.add_argument("--minutes", type=float, default=20)
    ap.add_argument("--workers", type=int, default=46)
    ap.add_argument("--target", type=int, default=1000)
    ap.add_argument("--chunk", type=int, default=4000)
    a = ap.parse_args()
    os.makedirs(ART, exist_ok=True)
    name = f"our_d{a.d}_p{a.p:g}"
    fn = path.join(ART, name + ".json")
    if path.exists(fn):
        print(name, "exists, skipping")
        return
    Z = setup(a.d, a.p)
    acc, nch, reason, secs = PP.pool_run(
        worker, lambda i: (a.d, a.p, PP.stable_seed("P10-soft", a.d, a.p, i), a.chunk), a.minutes, a.workers,
        done_fn=lambda acc: PP.pattern_errors(acc["patterns"], BIT["mwpm"]) >= a.target)
    n = int(acc["n"])
    out = {"d": a.d, "p": a.p, "shots": n, "stopped_by": reason, "seconds": round(secs, 1), "bits": BITS,
           "f_model": list(FS), "false_alarm": FALSE_ALARM, "w_known": W_KNOWN,
           "share_of_soft_misreads_that_look_confident": float(Z["soft_conf"]),
           "errors": {k: PP.pattern_errors(acc["patterns"], BIT[k]) for k in BITS}}
    for k, v in acc.items():
        if isinstance(v, dict):
            out[k] = {"v": v["v"].tolist(), "c": v["c"].tolist()}
        elif isinstance(v, np.ndarray):
            out[k] = v.tolist()
        else:
            out[k] = int(v)
    with open(fn + ".tmp", "w") as f:
        json.dump(out, f)
    os.replace(fn + ".tmp", fn)
    print(f"{name}: {n:,} shots in {secs:.0f}s ({reason}) errors {out['errors']}", flush=True)


if __name__ == "__main__":
    main()
