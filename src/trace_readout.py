'''
Time-resolved dispersive readout trace model (phase 4).

Physical model
--------------
One readout is a projected 1D trace y_k, k = 0..N-1, sampled every dt over
an integration window T_RO (N = round(T_RO / dt)); sample k is taken at
t_k = (k + 1) dt. Units are chosen so the per-sample noise has std
sigma = 1, so the only amplitude parameter is the SNR s / sigma (called
`s` below).

Mean signal. The resonator field approaches +s for qubit state |1> and -s
for |0> with time constant tau_r = 1 / kappa, starting from 0 at t = 0:

    m(t) = c s (1 - exp(-t / tau_r)),   c = +1 for |1>, -1 for |0>.

If the qubit changes state at time t_d (decay 1 -> 0 or excitation
0 -> 1), the mean relaxes exponentially from its current value toward the
new target:

    m(t) = c' s + (m(t_d) - c' s) exp(-(t - t_d) / tau_r),   t > t_d.

Noise. y_k = m(t_k) + n_k with n_k i.i.d. N(0, sigma^2).

Dynamics. A qubit in |1> decays at time t_d ~ Exp(T1); a qubit in |0> is
excited at rate Gamma_up (default 0). **At most one transition per
readout** (approximation): after the first transition the qubit stays put.
The neglected second transition has probability ~ (T_RO / T1) *
(T_RO * Gamma_up) < 1e-5 for every parameter set used here.

The "true state" of a readout is the qubit state at t = 0, the state that
the syndrome-extraction circuit produced. A readout is *misread* when the
discriminator's hard bit differs from it. A misread is *decay-induced*
(excitation-induced) when a transition happened during the window, and
*noise-induced* otherwise.

Calibration
-----------
`calibrate_snr(target, ...)` chooses s so that the boxcar-integrated,
symmetric-threshold (threshold 0) assignment error, averaged over the two
prepared states with equal weight, equals `target` (5p for SI1000; 1.2 %
for the device-calibrated variant). The boxcar error is computed
semi-analytically: given the transition time, the integrated value is
Gaussian with known mean, so

    P(err | 1) = e^{-T/T1} Phi(-s G / sqrt N)
                 + int_0^T (1/T1) e^{-t/T1} Phi(-s U(t) / sqrt N) dt,

with G = sum_k g_k and U(t) = sum_k u_k(t), and likewise for |0> with
Gamma_up. As s grows, the noise-limited part vanishes but early decays
become certain misreads, so the error approaches a *decay floor* (and is
not monotone in s). If the target lies below the minimum achievable error
the calibration is **infeasible**. Pre-registered fallback
(docs/phase4_predictions.md): use the SNR calibrated at the same target
with T1 = infinity (the same amplifier chain, with decay added on top), and
report the resulting total error, which then exceeds the target.

Library
-------
Generating a trace for every simulated measurement is too slow, so
`ReadoutLibrary` precomputes, per parameter set, a large number of traces
per true state together with every discriminator's outputs (hard bit,
P(initial = 1 | trace), confidence-of-misread, herald) and the ground
truth (transition flag, transition time). Simulations then draw library
entries conditioned on the true bit. Entries are i.i.d., so a draw from the
library is a draw from the empirical distribution of the model
(validated in tests/test_phase4.py and in E0). The library is built from a
seed disjoint from the discriminator-calibration set (`calib_seed`).
'''

import hashlib
import json
import os
from dataclasses import dataclass, asdict, field
from os import path

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ndtr, ndtri

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
LIB_DIR = path.join(REPO_ROOT, "cache", "phase4")

T_RO_DEFAULT = 420.0   # ns
DT_DEFAULT = 4.0       # ns
TAU_R_DEFAULT = 25.0   # ns


@dataclass
class TraceParams:
    '''All times in ns. T1 = inf disables decay; gamma_up in 1/ns.'''
    snr: float                 # s / sigma
    T1: float = float("inf")
    gamma_up: float = 0.0
    T_RO: float = T_RO_DEFAULT
    dt: float = DT_DEFAULT
    tau_r: float = TAU_R_DEFAULT

    @property
    def N(self):
        return int(round(self.T_RO / self.dt))

    @property
    def t(self):
        return (np.arange(self.N) + 1.0) * self.dt

    def key(self):
        return asdict(self)


# -- mean templates ----------------------------------------------------------

def ringup(params):
    '''g_k = 1 - exp(-t_k / tau_r): unit-amplitude no-transition template.'''
    return 1.0 - np.exp(-params.t / params.tau_r)


def mean_unit(params, init, t_trans):
    '''
    Unit-amplitude (s = 1) mean traces.

    init: (n,) array of initial states in {0, 1}
    t_trans: (n,) transition times in ns (np.inf = no transition)
    Returns (n, N) float64.
    '''
    t = params.t[None, :]
    c0 = (2.0 * np.asarray(init, float) - 1.0)[:, None]
    td = np.asarray(t_trans, float)[:, None]
    pre = c0 * (1.0 - np.exp(-t / params.tau_r))
    finite = np.isfinite(td)
    td_f = np.where(finite, td, 0.0)
    m_td = c0 * (1.0 - np.exp(-td_f / params.tau_r))
    post = -c0 + (m_td + c0) * np.exp(-(t - td_f) / params.tau_r)
    return np.where(finite & (t > td_f), post, pre)


def sample_transitions(rng, params, init):
    '''Transition time per readout (np.inf if none inside the window).'''
    init = np.asarray(init)
    n = len(init)
    td = np.full(n, np.inf)
    one = init == 1
    if np.isfinite(params.T1):
        x = rng.exponential(params.T1, size=n)
        td = np.where(one & (x < params.T_RO), x, td)
    if params.gamma_up > 0:
        x = rng.exponential(1.0 / params.gamma_up, size=n)
        td = np.where(~one & (x < params.T_RO), x, td)
    return td


def generate_traces(rng, params, init, dtype=np.float32):
    '''Direct generation. Returns (traces (n, N), t_trans (n,)).'''
    init = np.asarray(init)
    td = sample_transitions(rng, params, init)
    y = params.snr * mean_unit(params, init, td)
    y += rng.standard_normal(y.shape)
    return y.astype(dtype), td


# -- boxcar calibration (semi-analytic) --------------------------------------

def _boxcar_error_terms(params, n_grid=4000):
    '''Return a function snr -> (P(err|0), P(err|1)) for boxcar integration
    and threshold 0. Integrates over the transition time on a fine grid.'''
    N = params.N
    G = ringup(params).sum()
    sq = np.sqrt(N)
    T = params.T_RO

    def trans_part(rate, init):
        if rate <= 0:
            return None
        # midpoint grid over [0, T)
        edges = np.linspace(0.0, T, n_grid + 1)
        mids = 0.5 * (edges[1:] + edges[:-1])
        w = np.exp(-rate * edges[:-1]) - np.exp(-rate * edges[1:])
        U = mean_unit(params, np.full(n_grid, init), mids).sum(axis=1)
        return w, U

    lam1 = 1.0 / params.T1 if np.isfinite(params.T1) else 0.0
    lam0 = params.gamma_up
    tp1 = trans_part(lam1, 1)
    tp0 = trans_part(lam0, 0)
    stay1 = np.exp(-lam1 * T)
    stay0 = np.exp(-lam0 * T)

    def f(snr):
        e_noise = ndtr(-snr * G / sq)
        p1 = stay1 * e_noise
        if tp1 is not None:
            w, U = tp1
            p1 += np.sum(w * ndtr(-snr * U / sq))      # bit 1 read as 0: S<0
        p0 = stay0 * e_noise
        if tp0 is not None:
            w, U = tp0
            p0 += np.sum(w * ndtr(snr * U / sq))       # bit 0 read as 1: S>0
        return float(p0), float(p1)

    return f


def boxcar_error(params):
    '''(P(err|0), P(err|1), average) for boxcar + threshold 0.'''
    p0, p1 = _boxcar_error_terms(params)(params.snr)
    return p0, p1, 0.5 * (p0 + p1)


def calibrate_snr(target, T1=float("inf"), gamma_up=0.0, T_RO=T_RO_DEFAULT,
                  dt=DT_DEFAULT, tau_r=TAU_R_DEFAULT):
    '''
    Choose s/sigma so that the state-averaged boxcar assignment error equals
    `target`. Returns a dict with the SNR, feasibility, the minimum
    achievable error and the decay floor (s -> infinity).
    '''
    base = TraceParams(snr=1.0, T1=T1, gamma_up=gamma_up, T_RO=T_RO, dt=dt,
                       tau_r=tau_r)
    f = _boxcar_error_terms(base)

    def avg(s):
        p0, p1 = f(s)
        return 0.5 * (p0 + p1)

    # infinity-T1 reference SNR (closed form): Phi(-s G / sqrt N) = target
    G = ringup(base).sum()
    snr_inf = float(-ndtri(target) * np.sqrt(base.N) / G)
    floor = avg(1e4)
    res = minimize_scalar(avg, bounds=(0.01, 60.0), method="bounded",
                          options={"xatol": 1e-6})
    s_min, e_min = float(res.x), float(res.fun)
    # the bounded search can land on a local plateau; check a grid too
    grid = np.linspace(0.02, 60.0, 3000)
    vals = np.array([avg(s) for s in grid])
    if vals.min() < e_min:
        s_min, e_min = float(grid[vals.argmin()]), float(vals.min())

    out = {"target": target, "T1": T1, "gamma_up": gamma_up, "T_RO": T_RO,
           "dt": dt, "tau_r": tau_r, "snr_inf": snr_inf,
           "decay_floor": floor, "min_error": e_min, "snr_at_min": s_min}
    if e_min < target:
        snr = brentq(lambda s: avg(s) - target, 1e-3, s_min, xtol=1e-10)
        out.update(feasible=True, snr=float(snr))
    else:
        out.update(feasible=False, snr=snr_inf)
    p0, p1 = f(out["snr"])
    out.update(err0=p0, err1=p1, err_avg=0.5 * (p0 + p1))
    return out


# -- library ----------------------------------------------------------------

DISCRIMINATORS = ("D0", "D0L", "D1", "D2", "D2f", "D3K4", "D3K8")
QEC_DISCRIMINATORS = ("D0", "D1", "D2", "D3K8")
LIB_FIELDS = ("hard", "p1", "conf", "herald")


@dataclass
class LibrarySpec:
    params: TraceParams
    n_per_state: int = 1 << 20
    seed: int = 12345
    calib_n_per_state: int = 1 << 20
    calib_seed: int = 54321
    discs: tuple = DISCRIMINATORS
    herald_fa: float = 1e-3      # herald false-alarm target (no-transition)
    label: str = ""

    def digest(self):
        d = asdict(self)
        d["discs"] = list(self.discs)
        s = json.dumps(d, sort_keys=True, default=str)
        return hashlib.sha1(s.encode()).hexdigest()[:12]


class ReadoutLibrary:
    '''
    Precomputed readouts for one parameter set.

    Arrays (index [true_state, entry]):
        trans  (2, L) bool     a transition happened inside the window
        t_trans(2, L) float32  its time (inf if none)
        out[disc][field] (2, L) for field in hard (uint8), p1 (float32),
                                conf (float32), herald (bool)
    conf = P(misread | trace) = 1 - P(initial state == hard bit | trace).
    '''

    def __init__(self, spec, arrays, meta):
        self.spec = spec
        self.trans = arrays["trans"]
        self.t_trans = arrays["t_trans"]
        self.out = {k: {f: arrays[f"{k}.{f}"] for f in LIB_FIELDS}
                    for k in spec.discs}
        self.meta = meta
        self.L = self.trans.shape[1]

    # stacked lookups (disc order fixed per call) ------------------------
    def stacked(self, field, discs):
        return np.stack([self.out[k][field] for k in discs])

    @staticmethod
    def build(spec, verbose=False):
        from src.discriminators import DiscriminatorBank
        p = spec.params
        bank = DiscriminatorBank(p, discs=spec.discs, herald_fa=spec.herald_fa)
        # held-out calibration set (thresholds, D3 lookup table)
        rng_c = np.random.default_rng(spec.calib_seed)
        bank.calibrate(rng_c, spec.calib_n_per_state)
        rng = np.random.default_rng(spec.seed)
        L = spec.n_per_state
        arrays = {"trans": np.zeros((2, L), bool),
                  "t_trans": np.zeros((2, L), np.float32)}
        for k in spec.discs:
            arrays[f"{k}.hard"] = np.zeros((2, L), np.uint8)
            arrays[f"{k}.p1"] = np.zeros((2, L), np.float32)
            arrays[f"{k}.conf"] = np.zeros((2, L), np.float32)
            arrays[f"{k}.herald"] = np.zeros((2, L), bool)
        chunk = 1 << 16
        for state in (0, 1):
            for a in range(0, L, chunk):
                b = min(L, a + chunk)
                y, td = generate_traces(rng, p, np.full(b - a, state))
                arrays["trans"][state, a:b] = np.isfinite(td)
                arrays["t_trans"][state, a:b] = td
                res = bank.run(y)
                for k in spec.discs:
                    hard, p1, conf, herald = res[k]
                    arrays[f"{k}.hard"][state, a:b] = hard
                    arrays[f"{k}.p1"][state, a:b] = p1
                    arrays[f"{k}.conf"][state, a:b] = conf
                    arrays[f"{k}.herald"][state, a:b] = herald
        meta = {"spec": json.loads(json.dumps(asdict(spec), default=str)),
                "bank": bank.describe()}
        return ReadoutLibrary(spec, arrays, meta)

    def save(self, fn):
        os.makedirs(path.dirname(fn), exist_ok=True)
        arrays = {"trans": self.trans, "t_trans": self.t_trans}
        for k, d in self.out.items():
            for f, v in d.items():
                arrays[f"{k}.{f}"] = v
        tmp = fn + f".tmp.{os.getpid()}.npz"
        np.savez(tmp, meta=json.dumps(self.meta), **arrays)
        os.replace(tmp, fn)

    @staticmethod
    def load(fn, spec):
        z = np.load(fn, allow_pickle=False)
        arrays = {k: z[k] for k in z.files if k != "meta"}
        return ReadoutLibrary(spec, arrays, json.loads(str(z["meta"])))


_LIB_MEM = {}


def get_library(spec, verbose=False):
    '''Build-or-load (disk cache under cache/phase4/, keyed by the spec
    digest) and per-process memo.'''
    key = spec.digest()
    if key in _LIB_MEM:
        return _LIB_MEM[key]
    fn = path.join(LIB_DIR, f"lib_{spec.label}_{key}.npz")
    if path.exists(fn):
        lib = ReadoutLibrary.load(fn, spec)
    else:
        lib = ReadoutLibrary.build(spec, verbose=verbose)
        lib.save(fn)
    _LIB_MEM[key] = lib
    return lib


# -- standard parameter sets --------------------------------------------------

def si1000_spec(p, T1_us, gamma_up_per_us=0.0, n_per_state=1 << 20,
                discs=DISCRIMINATORS, T_RO=T_RO_DEFAULT):
    '''Library spec calibrated to the SI1000 readout error 5p.
    T1_us = None or inf -> no decay.'''
    T1 = float("inf") if (T1_us is None or not np.isfinite(T1_us)) \
        else 1000.0 * T1_us
    gu = gamma_up_per_us / 1000.0
    cal = calibrate_snr(5 * p, T1=T1, gamma_up=gu, T_RO=T_RO)
    params = TraceParams(snr=cal["snr"], T1=T1, gamma_up=gu, T_RO=T_RO)
    seed = int(hashlib.sha1(f"lib|{p}|{T1_us}|{gamma_up_per_us}|{T_RO}"
                            .encode()).hexdigest()[:8], 16)
    spec = LibrarySpec(params=params, n_per_state=n_per_state, seed=seed,
                       calib_seed=seed ^ 0x5A5A5A5A, discs=tuple(discs),
                       label=f"p{p:g}_T1{T1_us}_gu{gamma_up_per_us:g}")
    return spec, cal


DEVICE_TOTAL_ERROR = 0.012   # Ali et al. arXiv:2403.00706, Appendix A
DEVICE_T1_US = 23.0


def device_spec(n_per_state=1 << 20, discs=DISCRIMINATORS):
    '''Device-calibrated variant (E4 only): total boxcar assignment error
    1.2 % at T1 = 23 us.'''
    T1 = 1000.0 * DEVICE_T1_US
    cal = calibrate_snr(DEVICE_TOTAL_ERROR, T1=T1)
    params = TraceParams(snr=cal["snr"], T1=T1)
    seed = int(hashlib.sha1(b"lib|device").hexdigest()[:8], 16)
    spec = LibrarySpec(params=params, n_per_state=n_per_state, seed=seed,
                       calib_seed=seed ^ 0x5A5A5A5A, discs=tuple(discs),
                       label="device")
    return spec, cal
