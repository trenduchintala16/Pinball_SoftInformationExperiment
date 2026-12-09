'''
Phase 4b discriminator bank. Extends src/discriminators.DiscriminatorBank
(unchanged) with:

D2cK{8,16,32}  the Bayesian model of D2 evaluated on K sub-window sums
               instead of raw samples. Observations: S_i = sum of the
               samples in sub-window i (variance n_i). Hypotheses: K + 2
               when Gamma_up = 0 (no transition from |1>, no transition
               from |0>, decay inside sub-window j for j = 0..K-1; with
               Gamma_up > 0 another K for excitation). The template of
               "decay inside sub-window j" is the prior-weighted mean of
               the exact templates over decay times in that sub-window, so
               the mixture inside a sub-window is replaced by its mean.
               Posterior, hard bit, confidence and herald exactly as D2.
               Cost: (K + 2) K multiply-accumulates per readout.

D3K{4,8}       same statistic, hard bit and herald as phase 4. Two
               confidences are produced:
                 conf_p4  the phase-4 256-bin equal-mass lookup table
                          (used only to report the phase-4 operating point)
                 conf     a lookup table with extra bin edges at the
                          quantiles of the calibration MISREADS' margins,
                          linearly interpolated in the margin between bin
                          medians. Equal-mass bins are 0.4% of all
                          readouts wide, so the phase-4 table cannot be
                          thresholded at a false-alarm rate of 1e-3 or
                          1e-4; the interpolated table can.

All thresholds and tables are fitted on the held-out calibration set, the
same traces the phase-4 bank uses (same seed, same chunking).
'''

import numpy as np
from scipy.special import logsumexp

from src.discriminators import DiscriminatorBank
from src.trace_readout import generate_traces

DISCS_B = ("D0", "D0L", "D1", "D3K4", "D3K8", "D2cK8", "D2cK16", "D2cK32",
           "D2f", "D2")


class InterpLUT:
    '''P(misread | margin) per (group, sign of margin), piecewise linear
    in the margin between bin medians. Bins: equal-mass quantiles of all
    calibration margins plus quantiles of the misreads' margins.'''

    def __init__(self, n_all=128, n_mis=96, min_count=200):
        self.n_all, self.n_mis, self.min_count = n_all, n_mis, min_count
        self.tables = {}

    def fit(self, margin, init, group):
        hard = margin > 0
        mis = hard != (init == 1)
        for g in np.unique(group):
            for sg in (0, 1):
                m = (group == g) & (hard == bool(sg))
                x, y = np.abs(margin[m]), mis[m]
                if len(x) < self.min_count:
                    self.tables[(int(g), sg)] = None
                    continue
                nb = max(1, min(self.n_all, len(x) // self.min_count))
                edges = list(np.quantile(x, np.linspace(0, 1, nb + 1)[1:-1]))
                if y.sum() >= 2 * self.min_count // 10:
                    nm = max(1, min(self.n_mis, int(y.sum()) // 20))
                    edges += list(np.quantile(x[y], np.linspace(0, 1, nm + 1)
                                              [1:-1]))
                edges = np.unique(np.array(edges))
                idx = np.searchsorted(edges, x, side="right")
                n = np.bincount(idx, minlength=len(edges) + 1).astype(float)
                n1 = np.bincount(idx, weights=y.astype(float),
                                 minlength=len(edges) + 1)
                keep = n > 0
                order = np.argsort(idx, kind="stable")
                xs = x[order]
                cum = np.concatenate([[0], np.cumsum(n)]).astype(int)
                med = np.array([np.median(xs[cum[b]:cum[b + 1]])
                                for b in range(len(n)) if n[b] > 0])
                prob = ((n1 + 0.5) / (n + 1.0))[keep]
                self.tables[(int(g), sg)] = (med, prob)
        return self

    def lookup(self, margin, group):
        out = np.empty(len(margin))
        hard = margin > 0
        ax = np.abs(margin)
        for g in np.unique(group):
            for sg in (0, 1):
                m = (group == g) & (hard == bool(sg))
                if not m.any():
                    continue
                t = self.tables.get((int(g), sg))
                if t is None:        # unseen cell: maximally uncertain
                    out[m] = 0.5
                    continue
                out[m] = np.interp(ax[m], t[0], t[1])
        return out

    def describe(self):
        return {f"{g}:{s}": (None if t is None else len(t[0]))
                for (g, s), t in self.tables.items()}


class DiscriminatorBankB(DiscriminatorBank):
    def __init__(self, params, discs=DISCS_B, herald_fa=1e-3):
        super().__init__(params, discs=discs, herald_fa=herald_fa)
        self.d2c = {}
        self.h_d2c = {}
        self.ilut_d3 = {}
        for k in self.discs:
            if k.startswith("D2cK"):
                self._build_d2c(int(k[4:]))

    # -- D2c -----------------------------------------------------------------
    def _build_d2c(self, K):
        p = self.p
        bounds, _ = self._blocks(K)
        n_i = np.diff(bounds).astype(float)
        U = self.d2_U                                 # (H, N) fine templates
        Ub = np.add.reduceat(U, bounds[:-1], axis=1)  # (H, K) block sums
        prior = np.exp(self.d2_bias
                       + 0.5 * p.snr ** 2 * np.sum(U ** 2, axis=1))
        tmpl, logw, inits, trans = [], [], [], []
        # which sample interval each fine transition hypothesis belongs to
        for init in (1, 0):
            m0 = (self.d2_init == init) & ~self.d2_trans
            tmpl.append(Ub[m0][0]); logw.append(np.log(prior[m0][0]))
            inits.append(init); trans.append(False)
            mt = np.flatnonzero((self.d2_init == init) & self.d2_trans)
            if len(mt) == 0:
                continue
            assert len(mt) == self.N
            for j in range(K):
                sel = mt[bounds[j]:bounds[j + 1]]
                w = prior[sel]
                tmpl.append((w[:, None] * Ub[sel]).sum(0) / w.sum())
                logw.append(np.log(w.sum()))
                inits.append(init); trans.append(True)
        T = np.array(tmpl)                            # (Hc, K), s = 1
        self.d2c[K] = {
            "bounds": bounds,
            "W": p.snr * T / n_i[None, :],            # MAC weights
            "bias": np.array(logw)
            - 0.5 * p.snr ** 2 * np.sum(T ** 2 / n_i[None, :], axis=1),
            "init": np.array(inits), "trans": np.array(trans)}

    def d2c_post(self, y, K):
        c = self.d2c[K]
        S = np.add.reduceat(y.astype(np.float64), c["bounds"][:-1], axis=1)
        L = S @ c["W"].T + c["bias"]
        lz = logsumexp(L, axis=1)
        l1 = logsumexp(np.where(c["init"][None, :] == 1, L, -np.inf), axis=1)
        l0 = logsumexp(np.where(c["init"][None, :] == 0, L, -np.inf), axis=1)
        if c["trans"].any():
            lt = logsumexp(np.where(c["trans"][None, :], L, -np.inf), axis=1)
            pt = np.exp(lt - lz)
        else:
            pt = np.zeros(len(y))
        return l1 - lz, l0 - lz, pt

    def d2c_run(self, y, K):
        lp1, lp0, pt = self.d2c_post(y, K)
        hard = (lp1 > lp0).astype(np.uint8)
        h = self.h_d2c.get(K, 0.5)
        return hard, np.exp(lp1), np.exp(np.minimum(lp1, lp0)), pt > h

    # -- D3 with the interpolated table ---------------------------------------
    def d3b(self, y, K):
        '''hard, p1, conf (interpolated), herald, conf_p4 (phase-4 LUT).'''
        C, pre, PK = self.d3_stats(y, K)
        H = self.H_d3.get(K, np.inf)
        herald = C > H
        margin = np.where(herald, pre, PK)
        hard = (margin > 0).astype(np.uint8)
        g = herald.astype(np.int8)
        p1, p0 = self.lut_d3[K].lookup(margin, g)
        conf_p4 = np.where(hard == 1, p0, p1)
        conf = self.ilut_d3[K].lookup(margin, g)
        return hard, p1, conf, herald, conf_p4

    # -- calibration -----------------------------------------------------------
    def calibrate(self, rng_seed, n_per_state, chunk=1 << 16):
        '''rng_seed: integer seed (not a Generator): the parent bank is
        calibrated first, then the same traces are regenerated for the new
        discriminators.'''
        parent = [k for k in self.discs if not k.startswith("D2cK")]
        saved = self.discs
        self.discs = tuple(parent)
        super().calibrate(np.random.default_rng(rng_seed), n_per_state,
                          chunk)
        self.discs = saved
        rng = np.random.default_rng(rng_seed)
        Ks_c = [int(k[4:]) for k in self.discs if k.startswith("D2cK")]
        Ks_3 = [int(k[3:]) for k in self.discs if k.startswith("D3K")]
        acc = {"init": [], "trans": []}
        for K in Ks_c:
            acc[f"pt{K}"] = []
        for K in Ks_3:
            acc[f"m{K}"] = []; acc[f"g{K}"] = []
        for state in (0, 1):
            for a in range(0, n_per_state, chunk):
                m = min(chunk, n_per_state - a)
                y, td = generate_traces(rng, self.p, np.full(m, state))
                acc["init"].append(np.full(m, state, np.int8))
                acc["trans"].append(np.isfinite(td))
                for K in Ks_c:
                    acc[f"pt{K}"].append(self.d2c_post(y, K)[2])
                for K in Ks_3:
                    C, pre, PK = self.d3_stats(y, K)
                    her = C > self.H_d3[K]
                    acc[f"m{K}"].append(np.where(her, pre, PK))
                    acc[f"g{K}"].append(her.astype(np.int8))
        init = np.concatenate(acc["init"])
        no_trans = ~np.concatenate(acc["trans"])
        for K in Ks_c:
            self.h_d2c[K] = self._fa_threshold(np.concatenate(acc[f"pt{K}"]),
                                               no_trans)
        for K in Ks_3:
            self.ilut_d3[K] = InterpLUT().fit(np.concatenate(acc[f"m{K}"]),
                                              init,
                                              np.concatenate(acc[f"g{K}"]))
        return self

    def describe(self):
        out = super().describe()
        out["h_d2c"] = {str(k): v for k, v in self.h_d2c.items()}
        out["ilut_d3"] = {str(k): v.describe()
                          for k, v in self.ilut_d3.items()}
        return out

    def run(self, y):
        '''dict disc -> (hard, p1, conf, herald[, conf_p4]).'''
        out = {}
        for k in self.discs:
            if k.startswith("D2cK"):
                out[k] = self.d2c_run(y, int(k[4:]))
            elif k.startswith("D3K"):
                out[k] = self.d3b(y, int(k[3:]))
            elif k == "D0":
                out[k] = self.d0(y)
            elif k == "D0L":
                out[k] = self.d0l(y)
            elif k == "D1":
                out[k] = self.d1(y)
            elif k == "D2":
                out[k] = self.d2(y)
            elif k == "D2f":
                out[k] = self.d2f(y)
            else:
                raise ValueError(k)
        return out
