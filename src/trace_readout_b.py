'''
Phase 4b readout libraries: the calibration fix.

What was wrong in phase 4
-------------------------
`calibrate_snr` is exact (verified on 10^7 traces per state in
experiments/b0_calibration.py). The miss came from the library. The QEC
simulation never evaluates the analytic error; it draws readouts from a
finite library of 2^20 traces per state, so its effective boxcar error is
the library's *realized* error. With about 5,000 misreads per state that
realized error has a binomial scatter of 1.0-1.4% relative (one sigma), and
the T1 = infinity, p = 1e-3 library happened to land at 0.5126% (+2.5%,
2.6 sigma). The 13 phase-4 libraries scatter around their analytic targets
with both signs (-1.9% to +2.6%).

The fix
-------
The library is a *stratified* sample. For each prepared state the four
strata {no transition, transition} x {boxcar correct, boxcar misread} have
exactly known probabilities (the same semi-analytic integral the
calibration uses). The library holds round(L * P(stratum)) traces of each
stratum (largest-remainder rounding), each drawn i.i.d. from the model
conditional on its stratum (rejection from direct generation). A uniform
draw from the library is then a draw from the model with the stratum
weights exact to 1/L: the boxcar assignment error per state and the
transition rate equal their analytic values to within 5e-7 absolute.
Within a stratum everything is still Monte Carlo, so other discriminators'
error rates keep some sampling noise (reduced, since their errors are
strongly correlated with the boxcar's).

The library is also twice as large (2^21 traces per state) and carries the
phase-4b discriminators (src/discriminators_b.py). The discriminator
calibration set is unchanged (i.i.d., separate seed).

Libraries are cached in cache/phase4b/ (gitignored); cache/phase4/ is not
touched.
'''

import hashlib
import json
import os
from os import path

import numpy as np
from scipy.special import ndtr

from src.discriminators_b import DISCS_B, DiscriminatorBankB
from src.trace_readout import (REPO_ROOT, TraceParams, device_spec,
                               generate_traces, mean_unit, ringup,
                               si1000_spec)

LIB_DIR_B = os.environ.get("PHASE4B_LIBDIR") or path.join(
    REPO_ROOT, "cache", "phase4b")
N_LIB_DEFAULT = 1 << 21
N_CAL_DEFAULT = 1 << 20
FIELDS_B = ("hard", "conf", "herald")


def strata_probs(params, n_grid=4000):
    '''P[state][trans, d0_misread] (2, 2, 2), exact up to the transition-
    time quadrature.'''
    N, T = params.N, params.T_RO
    G = ringup(params).sum()
    sq = np.sqrt(N)
    out = np.zeros((2, 2, 2))
    lam = {1: 1.0 / params.T1 if np.isfinite(params.T1) else 0.0,
           0: params.gamma_up}
    for s in (0, 1):
        stay = np.exp(-lam[s] * T)
        e_noise = ndtr(-params.snr * G / sq)
        out[s, 0, 1] = stay * e_noise
        out[s, 0, 0] = stay * (1 - e_noise)
        if lam[s] > 0:
            edges = np.linspace(0.0, T, n_grid + 1)
            mids = 0.5 * (edges[1:] + edges[:-1])
            w = np.exp(-lam[s] * edges[:-1]) - np.exp(-lam[s] * edges[1:])
            U = mean_unit(params, np.full(n_grid, s), mids).sum(axis=1)
            sign = -1.0 if s == 1 else 1.0
            pm = np.sum(w * ndtr(sign * params.snr * U / sq))
            out[s, 1, 1] = pm
            out[s, 1, 0] = (1 - stay) - pm
    return out


def quotas(probs, L):
    '''Largest-remainder integer quotas summing to L.'''
    x = probs.ravel() * L
    q = np.floor(x).astype(np.int64)
    rem = L - q.sum()
    order = np.argsort(-(x - q))
    q[order[:rem]] += 1
    return q.reshape(probs.shape)


def spec_for(key):
    '''key: ("si1000", p, T1_us or None, gamma_up_per_us) or ("device",).
    Returns (params, cal, seed, calib_seed, label). SNR calibration and
    seeds are those of phase 4.'''
    if key[0] == "si1000":
        _, p, T1, gu = key
        spec, cal = si1000_spec(p, T1, gamma_up_per_us=gu)
    elif key[0] == "device":
        spec, cal = device_spec()
    else:
        raise ValueError(key)
    return spec.params, cal, spec.seed, spec.calib_seed, spec.label


class ReadoutLibraryB:
    '''Same interface as src/trace_readout.ReadoutLibrary for the fields
    the pipeline uses: .L, .trans, .t_trans, .out[disc][field].'''

    def __init__(self, arrays, meta):
        self.trans = arrays["trans"]
        self.t_trans = arrays["t_trans"]
        self.d0_stat = arrays.get("d0_stat")
        self.meta = meta
        self.discs = tuple(meta["discs"])
        self.out = {}
        for k in self.discs:
            self.out[k] = {f: arrays[f"{k}.{f}"] for f in FIELDS_B}
            if f"{k}.conf_p4" in arrays:
                self.out[k]["conf_p4"] = arrays[f"{k}.conf_p4"]
            else:
                self.out[k]["conf_p4"] = self.out[k]["conf"]
        self.L = self.trans.shape[1]

    def misread(self, k):
        return np.stack([self.out[k]["hard"][s] != s for s in (0, 1)])


def build_library_b(key, n_per_state=N_LIB_DEFAULT, n_cal=N_CAL_DEFAULT,
                    discs=DISCS_B, stratified=True, chunk=1 << 16):
    params, cal, seed, calib_seed, label = spec_for(key)
    bank = DiscriminatorBankB(params, discs=discs)
    bank.calibrate(calib_seed, n_cal)
    rng = np.random.default_rng([seed, 0x4B])
    L = n_per_state
    probs = strata_probs(params)
    arrays = {"trans": np.zeros((2, L), bool),
              "t_trans": np.zeros((2, L), np.float32),
              "d0_stat": np.zeros((2, L), np.float32)}
    for k in discs:
        arrays[f"{k}.hard"] = np.zeros((2, L), np.uint8)
        arrays[f"{k}.conf"] = np.zeros((2, L), np.float32)
        arrays[f"{k}.herald"] = np.zeros((2, L), bool)
        if k.startswith("D3K"):
            arrays[f"{k}.conf_p4"] = np.zeros((2, L), np.float32)
    n_generated = [0, 0]
    q_all = []
    for state in (0, 1):
        q = quotas(probs[state], L) if stratified else None
        q_all.append(None if q is None else q.tolist())
        filled = np.zeros((2, 2), np.int64)
        pos = 0
        while pos < L:
            y, td = generate_traces(rng, params, np.full(chunk, state))
            n_generated[state] += chunk
            tr = np.isfinite(td)
            S = y.sum(axis=1, dtype=np.float64)
            mis0 = (S > 0) != bool(state)
            if stratified:
                keep = np.zeros(chunk, bool)
                for a in (0, 1):
                    for b in (0, 1):
                        idx = np.flatnonzero((tr == bool(a)) &
                                             (mis0 == bool(b)))
                        take = idx[:max(0, q[a, b] - filled[a, b])]
                        keep[take] = True
                        filled[a, b] += len(take)
                sel = np.flatnonzero(keep)
            else:
                sel = np.arange(min(chunk, L - pos))
            if len(sel) == 0:
                continue
            res = bank.run(y[sel])
            sl = slice(pos, pos + len(sel))
            arrays["trans"][state, sl] = tr[sel]
            arrays["t_trans"][state, sl] = td[sel]
            arrays["d0_stat"][state, sl] = S[sel]
            for k in discs:
                r = res[k]
                arrays[f"{k}.hard"][state, sl] = r[0]
                arrays[f"{k}.conf"][state, sl] = r[2]
                arrays[f"{k}.herald"][state, sl] = r[3]
                if k.startswith("D3K"):
                    arrays[f"{k}.conf_p4"][state, sl] = r[4]
            pos += len(sel)
        perm = rng.permutation(L)
        for name, arr in arrays.items():
            arr[state] = arr[state][perm]
    meta = {"key": list(key), "label": label, "discs": list(discs),
            "params": {"snr": params.snr, "T1": params.T1,
                       "gamma_up": params.gamma_up, "T_RO": params.T_RO,
                       "dt": params.dt, "tau_r": params.tau_r},
            "calibration": cal, "n_per_state": L, "n_cal": n_cal,
            "stratified": stratified, "strata_probs": probs.tolist(),
            "quotas": q_all, "n_generated": n_generated,
            "seed": seed, "calib_seed": calib_seed,
            "bank": bank.describe()}
    return ReadoutLibraryB(arrays, json.loads(json.dumps(meta, default=str)))


def lib_filename(key, n_per_state, n_cal, discs, stratified):
    params, cal, seed, calib_seed, label = spec_for(key)
    s = json.dumps([list(key), params.key(), n_per_state, n_cal, list(discs),
                    stratified, seed, calib_seed], default=str)
    dg = hashlib.sha1(s.encode()).hexdigest()[:12]
    return path.join(LIB_DIR_B, f"libB_{label}_{dg}.npz")


_MEM = {}


def get_library_b(key, n_per_state=None, n_cal=None, discs=DISCS_B,
                  stratified=True):
    '''Build-or-load. PHASE4B_NLIB overrides the sizes (smoke tests).'''
    env = os.environ.get("PHASE4B_NLIB")
    if n_per_state is None:
        n_per_state = int(env) if env else N_LIB_DEFAULT
    if n_cal is None:
        n_cal = min(int(env), N_CAL_DEFAULT) if env else N_CAL_DEFAULT
    fn = lib_filename(key, n_per_state, n_cal, discs, stratified)
    if fn in _MEM:
        return _MEM[fn]
    if path.exists(fn):
        z = np.load(fn, allow_pickle=False)
        arrays = {k: z[k] for k in z.files if k != "meta"}
        lib = ReadoutLibraryB(arrays, json.loads(str(z["meta"])))
    else:
        lib = build_library_b(key, n_per_state, n_cal, discs, stratified)
        os.makedirs(LIB_DIR_B, exist_ok=True)
        arrays = {"trans": lib.trans, "t_trans": lib.t_trans,
                  "d0_stat": lib.d0_stat}
        for k in lib.discs:
            for f in FIELDS_B:
                arrays[f"{k}.{f}"] = lib.out[k][f]
            if k.startswith("D3K"):
                arrays[f"{k}.conf_p4"] = lib.out[k]["conf_p4"]
        tmp = fn + f".tmp.{os.getpid()}.npz"
        np.savez(tmp, meta=json.dumps(lib.meta), **arrays)
        os.replace(tmp, fn)
    _MEM[fn] = lib
    return lib


def flag_threshold(lib, disc, fpr, use_herald=False):
    '''Threshold t on conf such that the fraction of CORRECT readouts
    (pooled over both states) with (conf > t [or herald]) equals `fpr` as
    closely as the sample allows. Returns (t, realized_fpr, realized_tpr,
    reachable). With use_herald, unreachable when the herald alone exceeds
    the target.'''
    o = lib.out[disc]
    mis = lib.misread(disc).ravel()
    conf = o["conf"].ravel()
    her = o["herald"].ravel() if use_herald else np.zeros(mis.size, bool)
    cor = ~mis
    n_cor = int(cor.sum())
    n_target = int(round(fpr * n_cor))
    n_her = int((her & cor).sum())
    if n_her > n_target:
        return None, n_her / n_cor, None, False
    c = np.sort(conf[cor & ~her])[::-1]
    k = n_target - n_her            # flag the k largest
    if k <= 0:
        t = float(np.float32(c[0])) if len(c) else 1.0
    elif k >= len(c):
        t = -1.0
    else:
        t = float(c[k])             # conf > c[k] flags (at most) k entries
    flag = (conf > t) | her
    return (t, float((flag & cor).sum() / n_cor),
            float((flag & mis).sum() / max(mis.sum(), 1)), True)
