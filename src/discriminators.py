'''
Readout discriminators for the trace model of src/trace_readout.py.

Every discriminator maps a batch of traces y (n, N) to
    hard   (n,) uint8   reported bit
    p1     (n,) float   P(initial state = 1 | trace) (equal state priors)
    conf   (n,) float   P(misread | trace) = 1 - P(initial == hard | trace),
                        computed without cancellation
    herald (n,) bool    "a transition happened during the readout"

D0  `boxcar`  uniform integration S = sum_k y_k, threshold 0. Confidence
              from the Gaussian likelihood ratio of S under the NO-decay
              model (LLR = 2 s G S / N). This is the phase 1-3 baseline:
              its confidence formula ignores decay.
D0L `boxcar+LUT` (extra, E0 only) the same S, but P(initial = 1 | S)
              from a lookup table measured on the calibration set. It
              separates "missing information" from "miscalibrated
              confidence".
D1  `matched` linear filter with weights equal to the difference of the
              no-decay mean traces (proportional to the ring-up g_k),
              threshold 0, Gaussian LLR = 2 s Z with Z = sum_k g_k y_k.
D2  `hmm`     exact Bayesian posterior under the generative model (known
              T1, Gamma_up, ring-up, noise). Because the resonator gives
              the observations memory, a two-state chain is not Markov in
              its emissions. The exact model is a chain over (qubit
              state, time since the transition), and with at most one
              transition its forward-backward sum collapses to a sum over
              2(N+1) paths (no transition, or a transition in sample
              interval j, placed at the interval midpoint). We evaluate
              that sum exactly as one matrix product per batch. Hard bit
              = argmax P(initial | y). Herald = P(transition | y) > h.
              This is the information-theoretic reference.
D2f `hmm2`    (extra, E0 only) the plain two-state forward-backward
              recursion: hidden state x_k in {0, 1} per sample,
              per-step transition probabilities 1 - exp(-dt/T1) and
              1 - exp(-dt Gamma_up), emission N(+-s g_k, 1). It ignores
              the resonator lag after a transition. This is what a
              streaming hardware HMM would compute.
D3  `cusum`   hardware-friendly change point detector. The window is
              split into K contiguous sub-windows (K = 4 or 8, D3K4 and
              D3K8). Sub-window sums S_i are weighted by the mean ring-up
              level w_i of that sub-window: a_i = w_i S_i. Prefix sums
              P_c = sum_{i<c} a_i give, for each boundary c, the score of
              "1 then 0 from sub-window c": 2 P_c - P_K. The change
              score is C = max_c (2 P_c - P_K) - |P_K|. (With
              Gamma_up > 0 the mirrored 0 -> 1 score is included.) The
              detector heralds when C > H and the change is
              sign-consistent (pre-change sum and post-change sum have
              opposite signs, in the physically allowed direction). If
              heralded, the initial state is read from the early
              sub-windows before the change (sign of P_c*). Otherwise it
              is read from the full weighted sum (sign of P_K).
              Confidence: lookup table on (herald, margin), where the
              margin is P_c* if heralded and P_K otherwise. The table is
              measured on the held-out calibration set.

Thresholds (D2 h, D3 H) and lookup tables are fitted on a calibration set
generated from a different seed than the evaluation traces (see
ReadoutLibrary.build). The herald threshold rule is pre-registered: the
smallest threshold whose false-alarm rate on calibration traces WITHOUT a
transition is <= herald_fa (default 1e-3).
'''

import numpy as np
from scipy.special import expit, logsumexp

from src.trace_readout import generate_traces, mean_unit, ringup


def _gauss_out(llr):
    '''hard, p1, conf from a log-likelihood ratio log P(y|1)/P(y|0).'''
    llr = np.asarray(llr, np.float64)
    hard = (llr > 0).astype(np.uint8)
    p1 = expit(llr)
    conf = expit(-np.abs(llr))
    return hard, p1, conf


class LUT:
    '''Quantile-binned P(initial = 1 | statistic), optionally per group.
    Laplace-smoothed counts (n1 + 0.5) / (n + 1). Equal numbers of
    calibration traces per state, so this is the equal-prior posterior.'''

    def __init__(self, max_bins=256, min_per_bin=1000):
        self.max_bins = max_bins
        self.min_per_bin = min_per_bin
        self.tables = {}

    def fit(self, stat, init, group=None):
        if group is None:
            group = np.zeros(len(stat), np.int8)
        for g in np.unique(group):
            m = group == g
            x, y = stat[m], init[m]
            nb = int(max(1, min(self.max_bins, len(x) // self.min_per_bin)))
            qs = np.quantile(x, np.linspace(0, 1, nb + 1)[1:-1])
            # a bin edge at 0 keeps the hard bit (sign of the statistic)
            # constant within every bin
            edges = np.unique(np.concatenate([qs, [0.0]]))
            idx = np.searchsorted(edges, x, side="right")
            n = np.bincount(idx, minlength=len(edges) + 1).astype(float)
            n1 = np.bincount(idx, weights=y.astype(float),
                             minlength=len(edges) + 1)
            n0 = n - n1
            self.tables[int(g)] = (edges, (n1 + 0.5) / (n + 1.0),
                                   (n0 + 0.5) / (n + 1.0), n)
        return self

    def lookup(self, stat, group=None):
        '''Returns (P1, P0) arrays. Unseen groups fall back to group 0.'''
        if group is None:
            group = np.zeros(len(stat), np.int8)
        p1 = np.empty(len(stat))
        p0 = np.empty(len(stat))
        for g in np.unique(group):
            m = group == g
            edges, t1, t0, _ = self.tables.get(int(g), self.tables[0])
            idx = np.searchsorted(edges, stat[m], side="right")
            p1[m] = t1[idx]
            p0[m] = t0[idx]
        return p1, p0

    def describe(self):
        return {str(g): {"n_bins": len(t[0]) + 1, "n_cal": int(t[3].sum())}
                for g, t in self.tables.items()}


class DiscriminatorBank:
    def __init__(self, params, discs=("D0", "D1", "D2", "D3K8"),
                 herald_fa=1e-3):
        self.p = params
        self.discs = tuple(discs)
        self.herald_fa = herald_fa
        self.g = ringup(params)
        self.G = self.g.sum()
        self.N = params.N
        self._build_d2_templates()
        self.h_d2 = None
        self.h_d2f = None
        self.H_d3 = {}
        self.lut_d3 = {}
        self.lut_d0 = None
        self._d3_blocks = {}

    # -- D2 templates -------------------------------------------------------
    def _build_d2_templates(self):
        p = self.p
        N, dt = self.N, p.dt
        mids = (np.arange(N) + 0.5) * dt
        inits, tds, logw, trans = [], [], [], []

        def add(init, rate):
            inits.append(init); tds.append(np.inf)
            trans.append(False)
            if rate > 0:
                logw.append(-rate * p.T_RO + np.log(0.5))
                j = np.arange(N)
                w = np.exp(-rate * j * dt) - np.exp(-rate * (j + 1) * dt)
                inits.extend([init] * N); tds.extend(list(mids))
                logw.extend(list(np.log(w) + np.log(0.5)))
                trans.extend([True] * N)
            else:
                logw.append(np.log(0.5))

        lam1 = 1.0 / p.T1 if np.isfinite(p.T1) else 0.0
        add(1, lam1)
        add(0, p.gamma_up)
        self.d2_init = np.array(inits)
        self.d2_trans = np.array(trans)
        U = mean_unit(p, self.d2_init, np.array(tds))
        self.d2_U = U                                   # (H, N)
        self.d2_bias = (np.array(logw)
                        - 0.5 * p.snr ** 2 * np.sum(U ** 2, axis=1))

    # -- individual discriminators ---------------------------------------
    def d0(self, y):
        S = y.sum(axis=1, dtype=np.float64)
        return _gauss_out(2.0 * self.p.snr * self.G * S / self.N) + \
            (np.zeros(len(y), bool),)

    def d0_stat(self, y):
        return y.sum(axis=1, dtype=np.float64)

    def d0l(self, y):
        S = self.d0_stat(y)
        p1, p0 = self.lut_d0.lookup(S)
        hard = (p1 > p0).astype(np.uint8)
        conf = np.where(hard == 1, p0, p1)
        return hard, p1, conf, np.zeros(len(y), bool)

    def d1(self, y):
        Z = y.astype(np.float64) @ self.g
        return _gauss_out(2.0 * self.p.snr * Z) + (np.zeros(len(y), bool),)

    def d2_post(self, y):
        L = self.p.snr * (y.astype(np.float64) @ self.d2_U.T) + self.d2_bias
        lz = logsumexp(L, axis=1)
        l1 = logsumexp(np.where(self.d2_init[None, :] == 1, L, -np.inf),
                       axis=1)
        l0 = logsumexp(np.where(self.d2_init[None, :] == 0, L, -np.inf),
                       axis=1)
        if self.d2_trans.any():
            lt = logsumexp(np.where(self.d2_trans[None, :], L, -np.inf),
                           axis=1)
            ptrans = np.exp(lt - lz)
        else:
            ptrans = np.zeros(len(y))
        return l1 - lz, l0 - lz, ptrans

    def d2(self, y):
        lp1, lp0, ptrans = self.d2_post(y)
        hard = (lp1 > lp0).astype(np.uint8)
        p1 = np.exp(lp1)
        conf = np.exp(np.minimum(lp1, lp0))
        h = self.h_d2 if self.h_d2 is not None else 0.5
        return hard, p1, conf, ptrans > h

    def d2f_post(self, y):
        p = self.p
        s = p.snr
        g = self.g
        a = 1.0 - np.exp(-p.dt / p.T1) if np.isfinite(p.T1) else 0.0
        b = 1.0 - np.exp(-p.dt * p.gamma_up) if p.gamma_up > 0 else 0.0
        # T[x, x']: x = 0, 1
        T = np.array([[1.0 - b, b], [a, 1.0 - a]])
        n, N = y.shape
        yy = y.astype(np.float64)
        # emission log-lik (common terms dropped), states (0, 1)
        e1 = s * yy * g[None, :] - 0.5 * (s * g[None, :]) ** 2
        e0 = -s * yy * g[None, :] - 0.5 * (s * g[None, :]) ** 2
        m = np.maximum(e0, e1)
        E0, E1 = np.exp(e0 - m), np.exp(e1 - m)
        pi = np.array([0.5, 0.5])
        # forward, scaled
        c = np.empty((n, N))
        prev = np.broadcast_to(pi, (n, 2))
        for k in range(N):
            pr = prev @ T
            cur = np.stack([pr[:, 0] * E0[:, k], pr[:, 1] * E1[:, k]], 1)
            c[:, k] = cur.sum(1)
            prev = cur / c[:, k:k + 1]
        # backward, scaled
        beta = np.ones((n, 2))
        for k in range(N - 1, 0, -1):
            v = np.stack([E0[:, k] * beta[:, 0], E1[:, k] * beta[:, 1]], 1)
            beta = (v @ T.T) / c[:, k:k + 1]
        v = np.stack([E0[:, 0] * beta[:, 0], E1[:, 0] * beta[:, 1]], 1)
        w = (v @ T.T) * pi[None, :]          # P(init = x, y) up to scale
        lw = np.log(np.maximum(w, 1e-300))
        lz = logsumexp(lw, axis=1)
        lp0, lp1 = lw[:, 0] - lz, lw[:, 1] - lz
        # P(no transition | y): constant paths over the virtual init step
        logZ = np.sum(np.log(c), axis=1)
        with np.errstate(divide="ignore"):
            l_all1 = np.log(0.5) + N * np.log(1.0 - a) + \
                np.sum(e1 - m, axis=1)
            l_all0 = np.log(0.5) + N * np.log(1.0 - b) + \
                np.sum(e0 - m, axis=1)
        pnot = np.exp(l_all1 - logZ) + np.exp(l_all0 - logZ)
        return lp1, lp0, np.clip(1.0 - pnot, 0.0, 1.0)

    def d2f(self, y):
        lp1, lp0, ptrans = self.d2f_post(y)
        hard = (lp1 > lp0).astype(np.uint8)
        h = self.h_d2f if self.h_d2f is not None else 0.5
        return hard, np.exp(lp1), np.exp(np.minimum(lp1, lp0)), ptrans > h

    def _blocks(self, K):
        if K not in self._d3_blocks:
            idx = np.array_split(np.arange(self.N), K)
            w = np.array([self.g[i].mean() for i in idx])
            bounds = np.array([i[0] for i in idx] + [self.N])
            self._d3_blocks[K] = (bounds, w)
        return self._d3_blocks[K]

    def d3_stats(self, y, K):
        bounds, w = self._blocks(K)
        cs = np.concatenate([np.zeros((len(y), 1)),
                             np.cumsum(y, axis=1, dtype=np.float64)], 1)
        S = cs[:, bounds[1:]] - cs[:, bounds[:-1]]       # (n, K)
        a = S * w[None, :]
        P = np.cumsum(a, axis=1)                          # P_1..P_K
        PK = P[:, -1]
        Pc = P[:, :-1]                                    # c = 1..K-1
        down = 2.0 * Pc - PK[:, None]                     # 1 then 0
        c_dn = np.argmax(down, axis=1)
        C_dn = down[np.arange(len(y)), c_dn] - np.abs(PK)
        pre_dn = Pc[np.arange(len(y)), c_dn]
        ok_dn = (pre_dn > 0) & (PK - pre_dn < 0)
        C = np.where(ok_dn, C_dn, 0.0)
        pre = pre_dn
        if self.p.gamma_up > 0:
            up = PK[:, None] - 2.0 * Pc
            c_up = np.argmax(up, axis=1)
            C_up = up[np.arange(len(y)), c_up] - np.abs(PK)
            pre_up = Pc[np.arange(len(y)), c_up]
            ok_up = (pre_up < 0) & (PK - pre_up > 0)
            C_up = np.where(ok_up, C_up, 0.0)
            take_up = C_up > C
            C = np.where(take_up, C_up, C)
            pre = np.where(take_up, pre_up, pre)
        return C, pre, PK

    def d3(self, y, K):
        C, pre, PK = self.d3_stats(y, K)
        H = self.H_d3.get(K, np.inf)
        herald = C > H
        margin = np.where(herald, pre, PK)
        hard = (margin > 0).astype(np.uint8)
        p1, p0 = self.lut_d3[K].lookup(margin, herald.astype(np.int8))
        conf = np.where(hard == 1, p0, p1)
        return hard, p1, conf, herald

    # -- calibration on held-out traces ----------------------------------
    def _fa_threshold(self, score, no_trans):
        x = score[no_trans]
        if len(x) == 0:
            return np.inf
        thr = float(np.quantile(x, 1.0 - self.herald_fa))
        return thr

    def calibrate(self, rng, n_per_state, chunk=1 << 16):
        ys_stats = {"init": [], "trans": [], "d2pt": [], "d2fpt": [],
                    "S": []}
        d3 = {K: {"C": [], "pre": [], "PK": []} for K in (4, 8)
              if f"D3K{K}" in self.discs}
        for state in (0, 1):
            for a in range(0, n_per_state, chunk):
                m = min(chunk, n_per_state - a)
                y, td = generate_traces(rng, self.p, np.full(m, state))
                ys_stats["init"].append(np.full(m, state, np.int8))
                ys_stats["trans"].append(np.isfinite(td))
                if "D2" in self.discs:
                    ys_stats["d2pt"].append(self.d2_post(y)[2])
                if "D2f" in self.discs:
                    ys_stats["d2fpt"].append(self.d2f_post(y)[2])
                if "D0L" in self.discs:
                    ys_stats["S"].append(self.d0_stat(y))
                for K in d3:
                    C, pre, PK = self.d3_stats(y, K)
                    d3[K]["C"].append(C); d3[K]["pre"].append(pre)
                    d3[K]["PK"].append(PK)
        init = np.concatenate(ys_stats["init"])
        trans = np.concatenate(ys_stats["trans"])
        no_trans = ~trans
        self.calib = {"n_per_state": n_per_state,
                      "n_trans": int(trans.sum())}
        if "D2" in self.discs:
            self.h_d2 = self._fa_threshold(np.concatenate(ys_stats["d2pt"]),
                                           no_trans)
        if "D2f" in self.discs:
            self.h_d2f = self._fa_threshold(
                np.concatenate(ys_stats["d2fpt"]), no_trans)
        if "D0L" in self.discs:
            self.lut_d0 = LUT().fit(np.concatenate(ys_stats["S"]), init)
        for K, st in d3.items():
            C = np.concatenate(st["C"])
            pre = np.concatenate(st["pre"])
            PK = np.concatenate(st["PK"])
            H = self._fa_threshold(C, no_trans)
            # a herald needs a strictly positive, sign-consistent score
            H = max(H, 0.0)
            self.H_d3[K] = H
            herald = C > H
            margin = np.where(herald, pre, PK)
            self.lut_d3[K] = LUT().fit(margin, init, herald.astype(np.int8))
        return self

    def describe(self):
        out = {"discs": list(self.discs), "herald_fa": self.herald_fa,
               "h_d2": self.h_d2, "h_d2f": self.h_d2f,
               "H_d3": {str(k): v for k, v in self.H_d3.items()},
               "lut_d3": {str(k): v.describe()
                          for k, v in self.lut_d3.items()}}
        if self.lut_d0 is not None:
            out["lut_d0"] = self.lut_d0.describe()
        if hasattr(self, "calib"):
            out["calib"] = self.calib
        return out

    def run(self, y):
        out = {}
        for k in self.discs:
            if k == "D0":
                out[k] = self.d0(y)
            elif k == "D0L":
                out[k] = self.d0l(y)
            elif k == "D1":
                out[k] = self.d1(y)
            elif k == "D2":
                out[k] = self.d2(y)
            elif k == "D2f":
                out[k] = self.d2f(y)
            elif k.startswith("D3K"):
                out[k] = self.d3(y, int(k[3:]))
            else:
                raise ValueError(k)
        return out
