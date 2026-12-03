'''
Phase-3 tests: pattern tables, stage U equivalence and engineered
rescues, sweep/decision consistency, census bookkeeping, continuous
harness.
'''

import pickle
import sys
from os import path

import numpy as np
import pytest

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..")))

from src import utils
from src.predecoders import Pinball
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import (PatternTables, PinballUnknown, decide,
                                     SearchResult, Solution, brute_cost)
from src.ground_truth import build_ground_truth
from src.instrumented_detail import DetailedPinball
from src.forwarded_census import ForwardedCensus, WINDOW_CLASSES
from src.sliding_windows import build_d2s, build_ground_truth_rounds, \
    ContinuousMemory
from src.soft_readout import mu_for_error_rate, sample_confidences
from tests.test_softgate_equivalence import _sample_windows


def _H(d):
    '''X-stabilizer -> data qubits, from Clique._all_syndromes_clear.'''
    rows = []
    for row in range(d + 1):
        for col in range((d - 1) // 2):
            if row % 2 == 0:
                tl = d * (row - 1) + 1 + 2 * col
                bl = d * row + 1 + 2 * col
            else:
                tl = d * (row - 1) + 2 * col
                bl = d * row + 2 * col
            qs = []
            for q in (tl, tl + 1):
                if q >= 0:
                    qs.append(q)
            for q in (bl, bl + 1):
                if q < d * d:
                    qs.append(q)
            rows.append(set(qs))
    return rows


def _syndrome_of(H, qubits):
    s = set()
    for a, sup in enumerate(H):
        if sum(q in sup for q in qubits) % 2:
            s.add(a)
    return s


@pytest.mark.parametrize("d", [3, 5, 7, 9])
def test_pattern_corrections_have_matching_syndrome(d):
    '''Every P1-P4 correction's spatial syndrome equals its ancillas.'''
    T = PatternTables(d)
    H = _H(d)
    for pair, q in T.p1.items():
        assert _syndrome_of(H, (q,)) == set(pair)
    for (u, l), q in T.p3.items():
        assert _syndrome_of(H, (q,)) == {u, l}
    for (c, a), qs in T.p4.items():
        assert _syndrome_of(H, qs) == {c, a}
    for a, q in T.edge.items():
        assert _syndrome_of(H, (q,)) == {a}


def test_brute_cost():
    assert brute_cost(5, 1, 3) == 1 + 5
    assert brute_cost(5, None, 2) == 1 + 5 + 10
    assert brute_cost(0, None, 3) == 1


@pytest.mark.parametrize("d,p", [(3, 0.002), (5, 0.002), (5, 0.003),
                                 (7, 0.002)])
@pytest.mark.parametrize("use_R", [False, True])
def test_u_threshold_one_reproduces_baseline(d, p, use_R):
    '''u_threshold=1.0 must reproduce upstream (use_R=False) or R-only
    (use_R=True) bit for bit, through the real code path.'''
    num_shots = 300
    syndromes, _, _ = _sample_windows(d, p, num_shots, seed=777)
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    rng = np.random.default_rng(3)
    ref = Pinball(d, R) if not use_R else \
        PinballSoftRescue(d, R, rescue_threshold=0.001)
    unk = PinballUnknown(d, R, u_threshold=1.0, k_max=3, use_R=use_R,
                         rescue_threshold=0.001)
    searched = 0
    for s in range(num_shots):
        w = syndromes[s]
        if not np.any(w):
            continue
        conf = rng.random((d, num_syn)) * 0.5
        if use_R:
            ref.set_confidences(conf)
            ref.reset_log()
        unk.set_confidences(conf)
        unk.reset_log()
        rc, rx = ref.decode_batch(w.copy())
        uc, ux = unk.decode_batch(w.copy())
        assert np.array_equal(rc, uc)
        assert bool(rx) == bool(ux)
        for e in unk.u_log:
            assert e.get("status") != "applied"
            searched += 1
    assert searched > 0 or d == 3  # d=3: upstream never forwards


def _interior_diag_pair(T):
    nc = T.nc

    def is_edge(a):
        return a in T.edge

    pair = next(p for p in sorted(T.p1, key=sorted)
                if not any(is_edge(x) for x in p))
    a, b = sorted(pair)
    top, bottom = (a, b) if a // nc < b // nc else (b, a)
    return top, bottom, T.p1[pair]


def test_stage_u_resolves_engineered_r1_and_r3():
    d = 5
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    T = PatternTables(d)
    top, bottom, q = _interior_diag_pair(T)

    # R1: {bottom(2), top(3)}, misread top@2
    w = np.zeros((R, ns), dtype=np.uint8)
    w[2, bottom] = 1
    w[3, top] = 1
    conf = np.full((d, ns), 1e-9)
    conf[2, top] = 0.3
    unk = PinballUnknown(d, R, u_threshold=0.01, k_max=1)
    unk.set_confidences(conf)
    unk.set_true_misreads({(top, 2)})
    unk.reset_log()
    corr, cx = unk.decode_batch(w.copy())
    assert not cx and corr[q] == 1 and corr.sum() == 1
    assert unk.u_log[0]["S"] == [(top, 2)] and unk.u_log[0]["all_true"]

    # confident everywhere -> forwarded
    unk.set_confidences(np.full((d, ns), 1e-9))
    unk.reset_log()
    corr, cx = unk.decode_batch(w.copy())
    assert cx and unk.u_log[0]["status"] == "none"

    # R3: {a(1), a(3)}. Stage R needs BOTH a@1 and a@2 borderline. Stage U
    # explains it with ONE unknown plus a P5 (un-flipping a@1 leaves
    # {a(2), a(3)}, a time-like pair = the other misread, confident or
    # not), so for U the veto is an OR. Either way: no correction.
    a = 3
    w = np.zeros((R, ns), dtype=np.uint8)
    w[1, a] = 1
    w[3, a] = 1
    for c1, c2, expect_cx in ((0.3, 1e-9, False), (1e-9, 0.3, False),
                              (1e-9, 1e-9, True)):
        conf = np.full((d, ns), 1e-9)
        conf[1, a] = c1
        conf[2, a] = c2
        unk = PinballUnknown(d, R, u_threshold=0.01, k_max=1)
        unk.set_confidences(conf)
        unk.reset_log()
        corr, cx = unk.decode_batch(w.copy())
        assert bool(cx) == expect_cx
        if not expect_cx:
            assert corr.sum() == 0 and unk.u_log[0]["size"] == 1


def test_stage_u_resolves_two_r1_pairs_jointly():
    '''Two R1 pairs far apart: k_max=2 resolves the window (stage R would
    too); k_max=1 cannot (one S must explain the whole window).'''
    d = 9
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    T = PatternTables(d)
    nc = T.nc
    pairs = [p for p in sorted(T.p1, key=sorted)
             if not any(x in T.edge for x in p)]
    p1 = pairs[0]
    p2 = next(p for p in pairs
              if min(T.dist[x, y] for x in p for y in p1) > 6)
    w = np.zeros((R, ns), dtype=np.uint8)
    conf = np.full((d, ns), 1e-9)
    qs = []
    for pair, r in ((p1, 2), (p2, 5)):
        a, b = sorted(pair)
        top, bottom = (a, b) if a // nc < b // nc else (b, a)
        w[r, bottom] = 1
        w[r + 1, top] = 1
        conf[r, top] = 0.3
        qs.append(T.p1[pair])
    for k, expect_cx in ((1, True), (2, False)):
        unk = PinballUnknown(d, R, u_threshold=0.01, k_max=k)
        unk.set_confidences(conf)
        unk.reset_log()
        corr, cx = unk.decode_batch(w.copy())
        assert bool(cx) == expect_cx
        if not expect_cx:
            assert sorted(np.flatnonzero(corr)) == sorted(qs)


def test_decide_tiebreak_rules():
    cand = [1, 2, 3]
    cconf = np.array([0.2, 0.05, 0.4])
    sA = Solution((1,), 0.2, 0.2, {0: (5,)})
    sB = Solution((3,), 0.4, 0.4, {1: (7,)})
    sC = Solution((1, 2), 0.05, 0.01, {0: ()})
    res = SearchResult(cand, cconf, [sA, sB, sC], 0, 2, 3)
    # minimal size 1 has two solutions in different classes
    assert decide(res, 0.01, 3, "none").status == "ambiguous"
    dc = decide(res, 0.01, 3, "confidence")
    assert dc.status == "applied" and dc.solution is sB
    # at u=0.3 only sB is admissible -> applied regardless of tiebreak
    assert decide(res, 0.3, 3, "none").solution is sB
    # at u=0.5 nothing admissible
    assert decide(res, 0.5, 3, "none").status == "none"
    # same class -> applied, representative = most confident S
    sB2 = Solution((3,), 0.4, 0.4, {0: (9,)})
    res2 = SearchResult(cand, cconf, [sA, sB2], 0, 2, 3)
    assert decide(res2, 0.01, 3, "none").solution is sB2
    # a single S with two classes cannot be tie-broken
    sD = Solution((3,), 0.4, 0.4, {0: (), 1: (4,)})
    res3 = SearchResult(cand, cconf, [sD], 0, 2, 3)
    assert decide(res3, 0.01, 3, "confidence").status == "ambiguous"
    # cost accounting at u=0.01 (n=3 candidates, m=1)
    assert decide(res, 0.01, 3, "none").brute_cost == 1 + 3


@pytest.mark.parametrize("use_R", [False, True])
def test_shared_search_matches_class_for_every_setting(use_R):
    '''The sweep path (one search at u_min, k_enum=3, then decide per
    setting) must equal PinballUnknown.decode_batch for every setting.'''
    d, p = 5, 0.003
    R = d + 1
    ns = (d + 1) * ((d - 1) // 2)
    syndromes, _, errs = _sample_windows(d, p, 250, seed=31)
    gt = build_ground_truth(d, d)
    mu = mu_for_error_rate(p)
    rng = np.random.default_rng(8)
    T = PatternTables(d)
    us = [0.3, 0.01, 0.001]
    base = PinballSoftRescue(d, R, rescue_threshold=0.001 if use_R else 1.0)
    decs = {(u, k, tb): PinballUnknown(d, R, u_threshold=u, k_max=k,
                                        use_R=use_R, tiebreak=tb)
            for u in us for k in (1, 2, 3) for tb in ("none", "confidence")}
    n_applied = 0
    for s in range(250):
        w = syndromes[s]
        if not np.any(w):
            continue
        mis = gt.misread_measurements(np.flatnonzero(errs[s]))
        conf, _ = sample_confidences(rng, d, ns, mis, mu, f_hard=0.0)
        base.set_confidences(conf)
        base.reset_log()
        work = w.copy()
        bcorr, _ = base.decode_batch(work)
        flags = [int(x) for x in np.flatnonzero(work)]
        res = None
        if flags and len(flags) <= 8:
            res = T.search(flags, conf, min(us), 3, 2, R)
        for (u, k, tb), dec in decs.items():
            dec.set_confidences(conf)
            dec.reset_log()
            corr, cx = dec.decode_batch(w.copy())
            if res is None:
                assert np.array_equal(corr, bcorr)
                assert bool(cx) == bool(flags)
                continue
            dd = decide(res, u, k, tb)
            if dd.status == "applied":
                n_applied += 1
                exp = bcorr.copy()
                for q in dd.correction:
                    exp[q] ^= 1
                assert not cx and np.array_equal(corr, exp)
            else:
                assert cx and np.array_equal(corr, bcorr)
    assert n_applied > 0


@pytest.mark.parametrize("d", [3, 5, 7])
def test_build_d2s_regenerates_shipped_map(d):
    with open(path.join(path.dirname(__file__), "..", "metadata", f"d={d}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        ref = pickle.load(f)
    assert build_d2s(d, d) == ref


def test_coord_ground_truth_matches_shipped():
    gt_ref = build_ground_truth(5, 5)
    gt = build_ground_truth_rounds(5, 5)
    assert np.array_equal(gt.err_class, gt_ref.err_class)
    assert gt.pure_meas_site == gt_ref.pure_meas_site


class _AlwaysForward:
    def decode_batch(self, b):
        return np.zeros(1, dtype=np.uint8), True


def test_continuous_harness_limits():
    '''W=1 with upstream Pinball equals the phase-2 isolated procedure;
    a decoder that always forwards equals full-history MWPM.'''
    d, p = 5, 0.002
    cm1 = ContinuousMemory(d, p, 1)
    samp = cm1.sampler(5)
    det, obs, _ = samp.sample(400, return_errors=True)
    syn = cm1.syndromes(det)
    pin = Pinball(d, d + 1)
    for s in range(400):
        pred, res = cm1.decode_run(syn[s], det[s], {d + 1: pin})
        w = syn[s].copy()
        corr, cx = pin.decode_batch(w)
        if cx:
            ref = bool(cm1.mwpm.decode(det[s])[0])
        else:
            ref = bool(np.bitwise_xor.reduce(corr[[i * d for i in range(d)]]))
        assert pred == ref

    cm3 = ContinuousMemory(d, p, 3)
    det, obs, _ = cm3.sampler(6).sample(200, return_errors=True)
    syn = cm3.syndromes(det)
    af = _AlwaysForward()
    for s in range(200):
        if not np.any(syn[s]):
            continue
        pred, res = cm3.decode_run(syn[s], det[s], {d: af, d + 1: af})
        assert pred == bool(cm3.mwpm.decode(det[s])[0])
    assert len(cm3.windows) == 3 and cm3.windows[-1] == (2 * d, 3 * d + 1)


def test_census_bookkeeping():
    '''Clusters partition the residual flags; restricted oracle never
    beats unrestricted; the empty hypothesis never decomposes.'''
    d, p = 7, 0.002
    R = d + 1
    syndromes, obs, errs = _sample_windows(d, p, 400, seed=12)
    gt = build_ground_truth(d, d)
    T = PatternTables(d)
    cen = ForwardedCensus(d, T, gt)
    n_fwd = 0
    for s in range(400):
        w = syndromes[s].copy()
        if not np.any(w):
            continue
        dp = DetailedPinball(d, R)
        dp.reset_log()
        corr, cx = dp.decode_batch(w)
        if not cx:
            continue
        n_fwd += 1
        eids = np.flatnonzero(errs[s])
        rec = cen.window(w, eids, gt.misread_measurements(eids),
                         dp.firings, corr, bool(obs[s][0]))
        assert sum(rec["cluster_weights"]) == rec["weight"]
        assert rec["window_label"] in WINDOW_CLASSES
        assert not rec["size0_decomposes"]
        mr, _ = rec["oracle_restricted"]
        mu_, _ = rec["oracle_unrestricted"]
        if mr is not None:
            assert mu_ is not None and mu_ <= mr
    assert n_fwd > 10
