'''
Phase 11: shared pieces (designs, the per-block timing model, one chunk of blocks decoded by every design).

Everything that defines a decoder is imported from phase 10 (promatch_study/): the compiled Promatch loop
(pm_core.Core.run), the exact matcher (Core.finish = PyMatching on the leftover flags), the graph and the
Part D2 formula (pm_graph), the honorary-edge builder of Part F (pm_soft.build_extra), the weight tolerance
and perturbation of the supplementary pass (pm_extra.TOL, JITTER) and the timing constants
(summarize.TECH, WINDOW_NS, MATCH_NS_CAP10, PAIRINGS). Nothing there is modified.

A design is (pass style, cap, team size N, path lengths, confidence bit):
  style  "full"  Promatch, rescan after each match (phase 10 variant "full")
         "nr"    no rescan: every Step 2 candidate of a scan is applied, then a new scan (variant "no_rescan")
         "ss"    one scan only, then hand over whatever is left (variant "no_rescan", max_scans = 1)
  key    "T" 2-bit path table, "F" the phase 10 formula (key "est")
  conf   None, or the model parameter f_hard of phase 10 Part F (0.0 -> 29% of wrong readouts look
         confident, 0.85 -> 88.5%)
  team   copy 0 unperturbed, copy j = 1..7 with jitter 10% and seed j; the team of N is the first N copies;
         the referee keeps the lowest total weight, tolerance 1e-4, ties keep the earlier copy.

Timing (phase 10 model, applied per block): time = cycles / f + 456 ns * pairings(flags left) / 945 *
(250 MHz / f); a block above 960 ns is over time and counts as a logical error. A team's time is that of its
slowest copy.
'''

import sys
from collections import namedtuple
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
from promatch_study import pm_core, pm_graph, pm_pool as PP   # noqa: E402
from promatch_study.pm_run import sub_csr   # noqa: E402
from promatch_study.pm_extra import TOL, JITTER   # noqa: E402
from promatch_study.summarize import TECH, WINDOW_NS, MATCH_NS_CAP10, PAIRINGS   # noqa: E402

ART = path.join(REPO, "artifacts", "phase11")
FALSE_ALARM = 0.01            # phase 10 Part F
CLOCKS = [(name, f) for name, f in TECH]            # FPGA 250 MHz, SFQ 20 / 50 / 90 GHz
CONDS = ["none"] + [name for name, _ in CLOCKS]     # "none" = no time limit
STYLE_KW = {"full": {"variant": "full"}, "nr": {"variant": "no_rescan"},
            "ss": {"variant": "no_rescan", "max_scans": 1}}
STYLE_NAME = {"full": "full Promatch (rescan after each match)", "nr": "no rescan",
              "ss": "one scan only, then hand over"}
SCANS_RANK = {"ss": 0, "nr": 1, "full": 2}          # fewer scans = simpler hardware

Design = namedtuple("Design", "name style cap N key conf")


def D(name, style, cap, N=1, key="T", conf=None):
    return Design(name, style, cap, N, key, conf)


def pairings_table(kmax=400):
    '''pairings(k): ways to pair up k flags; an odd count takes the boundary as the extra partner.
    (k - 1)!! for even k, k!! for odd k; 0 for k = 0. Float, so large k overflows to inf harmlessly.'''
    t = np.zeros(kmax + 1)
    for k in range(1, kmax + 1):
        m = k if k % 2 == 0 else k + 1
        v = 1.0
        for q in range(m - 1, 0, -2):
            v *= q
        t[k] = v
    return t


PAIR = pairings_table()
assert all(PAIR[k] == v for k, v in PAIRINGS.items()), "pairings disagree with phase 10"


def matcher_ns(flags_left, f):
    return MATCH_NS_CAP10 * PAIR[np.minimum(flags_left, len(PAIR) - 1)] / PAIRINGS[10] * (250e6 / f)


def block_ns(cycles, flags_left, f):
    return np.asarray(cycles, dtype=np.float64) * (1e9 / f) + matcher_ns(flags_left, f)


def over_time(cycles, flags_left, f):
    return block_ns(cycles, flags_left, f) > WINDOW_NS + 1e-6


# -- per-process setup --------------------------------------------------------------------------------------

_S = {}


def setup(d, p, soft=False):
    k = (d, p)
    if k not in _S:
        S = pm_graph.get_setup("our", d, p)
        core = pm_core.Core(S.G, key="group")
        S.G.est_group()                     # fits the formula; also sets G.est_w
        core.set_key("est")
        core.set_key("group")
        _S[k] = {"S": S, "core": core, "ns": S.ns, "d": d, "p": p}
    Z = _S[k]
    if soft and "pure" not in Z:
        from scipy.special import ndtr, ndtri
        from src.ground_truth import build_ground_truth, PURE_MEAS
        from src.soft_readout import mu_for_error_rate
        S = Z["S"]
        G = S.G
        ns = S.ns
        gt = build_ground_truth(d, d)
        assert gt.num_errors == S.dem.num_errors, "ground truth and sampler disagree on the error list"
        pure = np.flatnonzero(gt.err_class == PURE_MEAS)
        node = np.array([gt.pure_meas_site[int(e)][1] * ns + gt.pure_meas_site[int(e)][0] for e in pure])
        mu = mu_for_error_rate(p)
        pm_ = ndtr(-mu)
        thr = mu + ndtri(FALSE_ALARM * (1 - pm_) + pm_)          # |z| below thr = "low confidence"
        soft_conf = ndtr(-thr - mu) / pm_                        # share of soft misreads that look confident
        prior = np.full(G.N, np.nan)
        look = G.edge_lookup()
        for a in range(G.N - ns):
            if (a, a + ns) in look:
                prior[a] = 1 / (1 + np.exp(look[(a, a + ns)][0]))
        Z.update(pure=pure, node=node, soft_conf=float(soft_conf), prior=prior,
                 gargs=(ns, G.N, G.nptr.astype(np.int32), G.nidx.astype(np.int32), G.nw, G.npar))
    return Z


def p_low_given_misread(Z, f_hard):
    '''Phase 10 model (src/soft_readout.sample_confidences): a misread is drawn as confident with probability
    f_hard (then it is "low confidence" as often as a correct readout, 1%), otherwise from the wrong-side
    tail, where it is low-confidence with probability 1 - soft_conf.'''
    return f_hard * FALSE_ALARM + (1 - f_hard) * (1 - Z["soft_conf"])


class Run:
    '''One copy of one design family on the engaged blocks of a chunk.'''
    __slots__ = ("pred", "wt", "cyc", "fa", "s3", "steps", "s3steps", "raw")


class Chunk:
    '''n blocks sampled once; every design is decoded on them. Runs are cached per (style, cap, copy, key,
    conf) so that designs sharing a copy do not pay for it twice.'''

    def __init__(self, d, p, seed, n, soft=False, keep_raw=False):
        Z = setup(d, p, soft)
        self.Z, self.d, self.p, self.seed, self.n = Z, d, p, seed, n
        S, self.core = Z["S"], Z["core"]
        self.G = G = S.G
        self.keep_raw = keep_raw
        smp = S.sampler(seed)
        if not soft:
            flags, obs, _ = S.sample(smp, n)
            self.mis = None
        else:
            fl, ob, ms, mn = [], [], [], []
            done = 0
            while done < n:
                m = min(4000, n - done)
                f_, o_, e_ = S.sample(smp, m, errors=True)
                sub = e_[:, Z["pure"]]
                rs, cs = np.nonzero(sub)
                key = rs.astype(np.int64) * G.N + Z["node"][cs]
                uk, cnt = np.unique(key, return_counts=True)
                uk = uk[cnt % 2 == 1]                      # a readout hit an odd number of times
                ms.append(uk // G.N + done)
                mn.append(uk % G.N)
                fl.append(f_)
                ob.append(o_)
                done += m
            flags, obs = np.concatenate(fl), np.concatenate(ob)
            self.mis = (np.concatenate(ms), np.concatenate(mn).astype(np.int32))   # sorted by shot
        mw, mww = G.matching.decode_batch(flags, return_weights=True)
        self.obs = obs
        self.mw, self.mww = mw[:, 0], mww
        self.mwerr = self.mw != obs
        self.fptr, self.fidx = pm_core.flags_to_csr(flags)
        self.nf = np.diff(self.fptr).astype(np.int64)
        self._eng, self._runs, self._extra = {}, {}, {}

    # -- engaged blocks of a cap ------------------------------------------------------------------------
    def engaged(self, cap):
        if cap not in self._eng:
            idx = np.flatnonzero(self.nf > cap)
            ptr, ix = sub_csr(self.fptr, self.fidx, idx)
            self._eng[cap] = (idx, ptr, ix)
        return self._eng[cap]

    # -- Part F extra edges for the engaged blocks of a cap ---------------------------------------------
    def extra(self, cap, f_hard):
        k = (cap, f_hard)
        if k in self._extra:
            return self._extra[k]
        from promatch_study.pm_soft import build_extra
        Z = self.Z
        idx, ptr, ix = self.engaged(cap)
        m = len(idx)
        R = self.d * Z["ns"]                              # readouts per block; index = round * ns + ancilla
        rng = np.random.default_rng([self.seed, int(round(f_hard * 100)), 77, cap])
        # misreads of the engaged blocks, as keys local_shot * R + readout
        ms, mn = self.mis
        loc = np.full(self.n, -1, np.int64)
        loc[idx] = np.arange(m)
        keep = (loc[ms] >= 0) & (mn < R)
        mis_keys = loc[ms[keep]] * R + mn[keep]
        # false alarms: every readout independently with probability 1%
        K = rng.binomial(m * R, FALSE_ALARM)
        low = rng.choice(m * R, size=K, replace=False, shuffle=False) if K else np.zeros(0, np.int64)
        low = np.setdiff1d(low, mis_keys)                 # misreads follow their own law
        q1 = p_low_given_misread(Z, f_hard)
        mis_low = mis_keys[rng.random(len(mis_keys)) < q1]
        low = np.sort(np.concatenate([low, mis_low]))
        lshot, lnode = low // R, (low % R).astype(np.int32)
        lptr = np.zeros(m + 1, np.int64)
        np.cumsum(np.bincount(lshot, minlength=m), out=lptr[1:])
        fh = f_hard + (1 - f_hard) * Z["soft_conf"]       # as in phase 10 (pm_soft.worker)
        lr = (1 - fh) / FALSE_ALARM
        pri = Z["prior"][lnode]
        q = pri * lr / (pri * lr + (1 - pri))
        lw = np.log((1 - q) / q)
        x = build_extra(ptr, ix, lptr, lnode, lw, *Z["gargs"], True, True)
        st = {"low": int(len(low)), "low_and_misread": int(len(mis_low)), "misreads": int(len(mis_keys)),
              "readouts": int(m * R), "extra_edges": int(x[0][-1])}
        self._extra[k] = (x, st)
        return self._extra[k]

    # -- one copy ---------------------------------------------------------------------------------------
    def run(self, style, cap, j, key="T", conf=None):
        k = (style, cap, j, key, conf)
        if k in self._runs:
            return self._runs[k]
        core = self.core
        idx, ptr, ix = self.engaged(cap)
        kw = dict(STYLE_KW[style])
        if j > 0:
            kw.update(jitter_eps=JITTER, jitter_seed=j)
        if conf is None and key == "F" and not self.keep_raw:
            # the key is read only in Step 3, so only blocks where the table run used Step 3 can differ
            base = self.run(style, cap, j, "T", None)
            s3 = np.flatnonzero(base.s3)
            if len(s3) == 0:
                self._runs[k] = base
                return base
            sp, si = sub_csr(ptr, ix, s3)
            core.set_key("est")
            r = core.run(sp, si, cap=cap, **kw)
            core.set_key("group")
            pr, wt = core.finish(r)
            out = Run()
            out.pred, out.wt, out.cyc, out.fa = base.pred.copy(), base.wt.copy(), base.cyc.copy(), base.fa.copy()
            out.pred[s3], out.wt[s3], out.cyc[s3], out.fa[s3] = pr, wt, r["cycles"], r["flags_after"]
            out.s3 = base.s3.copy()
            out.s3[s3] = r["steps"][:, 3] > 0
            out.steps = base.steps - base.s3steps + r["steps"].sum(0).astype(np.int64)
            out.s3steps = r["steps"][out.s3[s3]].sum(0).astype(np.int64)
            out.raw = None
            self._runs[k] = out
            return out
        if len(idx) == 0:
            out = Run()
            out.pred, out.wt = np.zeros(0, np.uint8), np.zeros(0)
            out.cyc, out.fa, out.s3 = np.zeros(0, np.int64), np.zeros(0, np.int32), np.zeros(0, bool)
            out.steps, out.s3steps, out.raw = np.zeros(6, np.int64), np.zeros(6, np.int64), None
            self._runs[k] = out
            return out
        if key == "F":
            core.set_key("est")
        if conf is not None:
            x, _ = self.extra(cap, conf)
            r = core.run(ptr, ix, cap=cap, extra=x, xmode=2, **kw)
        else:
            r = core.run(ptr, ix, cap=cap, **kw)
        if key == "F":
            core.set_key("group")
        pr, wt = core.finish(r)
        out = Run()
        out.pred, out.wt, out.cyc, out.fa = pr, wt, r["cycles"], r["flags_after"]
        out.s3 = r["steps"][:, 3] > 0
        out.steps = r["steps"].sum(0).astype(np.int64)
        out.s3steps = r["steps"][out.s3].sum(0).astype(np.int64)        # step counts of the Step 3 blocks
        out.raw = r if self.keep_raw else None
        self._runs[k] = out
        return out

    # -- a design: referee over its copies, timing ------------------------------------------------------
    def decide(self, dsg):
        '''-> dict with fail (n,) for no time limit, over-time masks per clock, and per-design sums.'''
        idx, _, _ = self.engaged(dsg.cap)
        runs = [self.run(dsg.style, dsg.cap, j, dsg.key, dsg.conf) for j in range(dsg.N)]
        r0 = runs[0]
        best_w, best_p = r0.wt.copy(), r0.pred.copy()
        nlow = np.ones(len(idx), np.int32)             # copies sharing the lowest weight
        lowdiff = np.zeros(len(idx), bool)             # ... with different answers
        differ = np.zeros(len(idx), bool)
        for rj in runs[1:]:
            better = rj.wt < best_w - TOL
            tie = np.abs(rj.wt - best_w) <= TOL
            lowdiff = np.where(better, False, lowdiff | (tie & (rj.pred != best_p)))
            nlow = np.where(better, 1, nlow + tie)
            differ |= np.abs(rj.wt - r0.wt) > TOL
            best_w = np.where(better, rj.wt, best_w)
            best_p = np.where(better, rj.pred, best_p)
        fail = self.mwerr.copy()
        fail[idx] = best_p != self.obs[idx]
        cyc = np.max([r.cyc for r in runs], axis=0) if len(idx) else np.zeros(0, np.int64)
        ot = {}
        for name, f in CLOCKS:
            o = over_time(0, self.nf, f)               # blocks at or below the cap: exact matcher only
            if len(idx):
                oe = np.zeros(len(idx), bool)
                for r in runs:
                    oe |= over_time(r.cyc, r.fa, f)
                o[idx] = oe
            ot[name] = o
        wm = self.mww[idx]
        s = {"engaged": len(idx),
             "weight_eq_mwpm": int((np.abs(best_w - wm) <= TOL).sum()),
             "weight_below_mwpm": int((best_w < wm - TOL).sum()),
             "winner_not_copy0": int((best_w < r0.wt - TOL).sum()),
             "some_copy_differs": int(differ.sum()),
             "lowest_shared": int((nlow >= 2).sum()),
             "lowest_shared_all": int((nlow == dsg.N).sum()),
             "lowest_shared_diff_answer": int(lowdiff.sum()),
             "differs_from_mwpm_outcome": int((best_p != self.mw[idx]).sum()),
             "cycles_copy0": int(r0.cyc.sum()), "flags_left_copy0": int(r0.fa.sum()),
             "left_above_cap_copy0": int((r0.fa > dsg.cap).sum()),
             "step3_blocks_copy0": int(r0.s3.sum())}
        for name, _ in CLOCKS:
            s["over_time/" + name] = int(ot[name].sum())
        return {"fail": fail, "ot": ot, "sums": s, "runs": runs, "idx": idx, "best_w": best_w,
                "best_p": best_p, "cyc_slowest": cyc}
