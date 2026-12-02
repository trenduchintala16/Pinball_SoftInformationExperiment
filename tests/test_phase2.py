'''
Phase-2 tests: f_hard knob, detailed instrumentation, soft rescue.
'''

import sys
from os import path

import numpy as np
import pytest

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..")))

from src.predecoders import Pinball
from src.soft_readout import mu_for_error_rate, sample_confidences
from src.instrumented_detail import DetailedPinball
from tests.test_softgate_equivalence import _sample_windows


def test_f_hard_zero_reproduces_phase1():
    '''f_hard=0 must give the bit-identical rng stream and outputs as the
    phase-1 call (no f_hard argument).'''
    mu = mu_for_error_rate(1e-3)
    misread = {(1, 2), (3, 0)}
    c1, z1 = sample_confidences(np.random.default_rng(7), 5, 4, misread, mu)
    c2, z2 = sample_confidences(np.random.default_rng(7), 5, 4, misread, mu,
                                f_hard=0.0)
    assert np.array_equal(c1, c2) and np.array_equal(z1, z2)


def test_f_hard_one_hides_misreads():
    '''With f_hard=1 every misread draws from the mirrored correct-side
    distribution: wrong-side sign, but |z| as confident as correct reads
    (no misread should sit near threshold systematically).'''
    rng = np.random.default_rng(11)
    mu = mu_for_error_rate(1e-3)
    misread = {(a, r) for a in range(4) for r in range(5)}
    conf, absz = sample_confidences(rng, 5, 4, misread, mu, f_hard=1.0)
    # all draws are now mirrored correct draws; typical |z| ~ mu
    assert np.median(absz) > 0.5 * mu
    assert np.all(conf <= 0.5)
    # and the confidence-of-misread is LOW (gate/rescue sees nothing)
    assert np.median(conf) < 1e-3


@pytest.mark.parametrize("d,p", [(3, 0.001), (5, 0.001), (7, 0.002)])
def test_detailed_pinball_matches_upstream(d, p):
    '''DetailedPinball (edge_z_threshold=0) must reproduce upstream
    Pinball bit for bit, and its firing log must account exactly for the
    final corrections (XOR of logged corrected qubits == corrections).'''
    num_shots = 400
    syndromes, _, _ = _sample_windows(d, p, num_shots, seed=4321)
    R = d + 1

    upstream = Pinball(d, R)
    for s in range(num_shots):
        window = syndromes[s]
        if not np.any(window):
            continue
        ref_corr, ref_cx = upstream.decode_batch(window.copy())

        det = DetailedPinball(d, R)
        det.reset_log()
        got_corr, got_cx = det.decode_batch(window.copy())
        assert np.array_equal(ref_corr, got_corr)
        assert bool(ref_cx) == bool(got_cx)

        acc = np.zeros(d * d, dtype=np.uint8)
        for _, _, corrected in det.firings:
            for q in corrected:
                acc[q] ^= 1
        assert np.array_equal(acc, got_corr)


from src.predecoders_rescue import PinballSoftRescue, build_adjacency
from src.ground_truth import build_ground_truth, PURE_MEAS, SPACELIKE


@pytest.mark.parametrize("d,p", [(3, 0.001), (5, 0.001), (7, 0.002)])
def test_rescue_threshold_one_matches_upstream(d, p):
    '''rescue_threshold=1.0 must reproduce upstream Pinball bit for bit,
    with confidences supplied.'''
    num_shots = 300
    syndromes, _, _ = _sample_windows(d, p, num_shots, seed=99)
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    upstream = Pinball(d, R)
    rng = np.random.default_rng(5)

    res = PinballSoftRescue(d, R, rescue_threshold=1.0)
    for s in range(num_shots):
        window = syndromes[s]
        if not np.any(window):
            continue
        ref_corr, ref_cx = upstream.decode_batch(window.copy())
        res.set_confidences(rng.random((d, num_syn)) * 0.5)
        res.reset_log()
        got_corr, got_cx = res.decode_batch(window.copy())
        assert np.array_equal(ref_corr, got_corr)
        assert bool(ref_cx) == bool(got_cx)
        assert res.rescues == []


def test_rescue_r1_engineered():
    '''A bulk space-like error whose upper flag was killed by a misread
    (R1 pattern) must be rescued: correct data qubit, window simple.'''
    d = 5
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    diag, _ = build_adjacency(d)
    nc = (d - 1) // 2

    # pick a diagonal pair (top, bottom) with NEITHER ancilla on the
    # lattice edge: the edge primitive would otherwise consume a flag
    # before stage R runs (a real limitation, noted in RESULTS.md)
    def is_edge(a):
        row, col = a // nc, a % nc
        return (row % 2 == 1 and col == 0) or \
               (row % 2 == 0 and col == nc - 1)

    pair = next(p for p in sorted(diag.keys(), key=sorted)
                if not any(is_edge(x) for x in p))
    a, b = sorted(pair)
    top, bottom = (a, b) if a // nc < b // nc else (b, a)
    qubit = diag[pair][0]

    # P1 at round 2 with top misread at round 2:
    # flags {bottom(2), top(3)}
    window = np.zeros((R, num_syn), dtype=np.uint8)
    window[2, bottom] = 1
    window[3, top] = 1

    conf = np.full((d, num_syn), 1e-9)
    conf[2, top] = 0.3  # the hypothesized misread looks borderline

    res = PinballSoftRescue(d, R, rescue_threshold=0.01)
    res.set_confidences(conf)
    res.reset_log()
    corr, cx = res.decode_batch(window.copy())
    assert not cx
    assert len(res.rescues) == 1 and res.rescues[0][0] == "R1"
    assert corr[qubit] == 1 and corr.sum() == 1

    # Same window with a confident readout everywhere: no rescue, complex
    res2 = PinballSoftRescue(d, R, rescue_threshold=0.01)
    res2.set_confidences(np.full((d, num_syn), 1e-9))
    res2.reset_log()
    corr2, cx2 = res2.decode_batch(window.copy())
    assert cx2 and len(res2.rescues) == 0


def test_rescue_r3_engineered():
    '''Two stacked misreads (R3 gap-timelike) are cleared with no
    correction when both readouts look borderline.'''
    d = 5
    R = d + 1
    num_syn = (d + 1) * ((d - 1) // 2)
    a = 3
    window = np.zeros((R, num_syn), dtype=np.uint8)
    window[1, a] = 1
    window[3, a] = 1

    conf = np.full((d, num_syn), 1e-9)
    conf[1, a] = 0.3
    conf[2, a] = 0.3

    res = PinballSoftRescue(d, R, rescue_threshold=0.01)
    res.set_confidences(conf)
    res.reset_log()
    corr, cx = res.decode_batch(window.copy())
    assert not cx
    assert len(res.rescues) == 1 and res.rescues[0][0] == "R3"
    assert corr.sum() == 0

    # Only one of the two misreads borderline -> no rescue (R3 needs AND)
    conf[2, a] = 1e-9
    res.set_confidences(conf)
    res.reset_log()
    window2 = np.zeros((R, num_syn), dtype=np.uint8)
    window2[1, a] = 1
    window2[3, a] = 1
    corr, cx = res.decode_batch(window2)
    assert cx and len(res.rescues) == 0
