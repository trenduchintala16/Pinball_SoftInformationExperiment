'''
Phase 4 tests: measurement-level pipeline, trace model, discriminators,
library sampling, and predecoder equivalences.

Run: python -m pytest tests/test_phase4.py -q
'''

import sys
from os import path

import numpy as np
import pytest
import stim

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '..')))

from src import utils
from src.discriminators import DiscriminatorBank
from src.measurement_pipeline import (MeasurementPipeline, LibraryReadout,
                                      SymmetricFlipReadout, Z_ANC,
                                      strip_readout_noise)
from src.predecoders import Pinball
from src.predecoders_rescue import build_adjacency
from src.predecoders_trace import (PinballHeraldRescue,
                                   observable_logical_error)
from src.trace_readout import (ReadoutLibrary, TraceParams, boxcar_error,
                               calibrate_snr, generate_traces, si1000_spec)


# -- Section A: circuit and pipeline -------------------------------------

@pytest.mark.parametrize("d", [3, 5, 7])
def test_strip_changes_only_readout_flips(d):
    noisy = utils.generate_stim_circuit(d, 1e-3, d)
    clean, changes = strip_readout_noise(noisy)
    assert sorted({c[1] for c in changes}) == ["MR", "MX"]
    assert all(c[2] == (5e-3,) for c in changes)
    # textual identity once the 5p argument is removed
    assert str(clean) == str(noisy).replace("MR(0.005)", "MR") \
        .replace("MX(0.005)", "MX")
    assert clean.num_detectors == noisy.num_detectors
    assert clean.num_measurements == noisy.num_measurements


@pytest.mark.parametrize("d", [5, 7])
def test_layout_detector_structure(d):
    P = MeasurementPipeline(d, 1e-3)
    L = P.layout
    for det, (r, a) in P.d2s.items():
        if r < d:
            exp = {L.xcols[r, a]} | ({L.xcols[r - 1, a]} if r > 0 else set())
            assert set(L.det_meas[det]) == exp


@pytest.mark.parametrize("d", [5, 7])
def test_perfect_readout_equals_detector_sampler(d):
    '''Readout model disabled: m2d detectors == Stim detector sampler on
    the readout-noise-free circuit, seed for seed.'''
    P = MeasurementPipeline(d, 1e-3)
    for seed in (1, 2, 3):
        out = P.sample(3000, seed, None)
        det2, obs2 = P.clean.compile_detector_sampler(seed=seed).sample(
            3000, separate_observables=True)
        pp = out["per"]["perfect"]
        assert np.array_equal(pp["dets"], det2)
        assert np.array_equal(pp["obs"], obs2[:, 0])


def test_vectorized_syndromes_match_utils():
    d = 7
    P = MeasurementPipeline(d, 1e-3)
    out = P.sample(2000, 5, None)
    pp = out["per"]["perfect"]
    ref = utils.generate_syndromes_array(pp["dets"], P.d2s, d, d + 1)
    assert np.array_equal(ref.reshape(2000, d + 1, -1), pp["syn"])


def test_frame_map_and_cancellation():
    d = 5
    P = MeasurementPipeline(d, 1e-3)
    L = P.layout
    nl = P.clean.without_noise()
    base = nl.compile_sampler(seed=1).sample(1)[0]
    xa = np.flatnonzero(L.meas_kind == 0)
    for j, q in enumerate(L.data_qubits):
        c = stim.Circuit()
        first = True
        for ins in nl:
            c.append(ins)
            if first and isinstance(ins, stim.CircuitInstruction) and \
                    ins.name == "RX":
                c.append(stim.CircuitInstruction("Z", [q]))
                first = False
        m = c.compile_sampler(seed=1).sample(1)[0]
        # X-ancilla outcomes are deterministic: the flip pattern is F[:, j]
        assert np.array_equal((m ^ base)[xa].astype(int),
                              L.frame[xa, j].astype(int))
    # the frame is XORed back: observed records = true XOR misreads
    lib = _t1inf_d0_lib()
    out = P.sample(500, 9, LibraryReadout(lib, ("D0",)))
    pd = out["per"]["D0"]
    assert np.array_equal(pd["observed"] ^ out["true"],
                          pd["misread"].astype(np.uint8))
    true, fb = out["true"], out["frame"]
    # steady state: X-ancilla readouts are ~50% |1> under the random frame
    occ = P.x_view(true ^ fb).mean()
    assert 0.45 < occ < 0.55
    assert P.x_view(true).mean() < 0.15


def test_symmetric_flip_readout_matches_noisy_circuit_rate():
    '''Classical 5p flips applied to clean records reproduce the noisy
    circuit's detector rate (sanity check on step 3 wiring).'''
    d, n = 5, 40000
    P = MeasurementPipeline(d, 1e-3, frame="fresh")
    out = P.sample(n, 11, SymmetricFlipReadout(5e-3))
    det_rate = out["per"]["flip"]["dets"].mean()
    det2 = P.noisy.compile_detector_sampler(seed=11).sample(n)
    ref = det2.mean()
    se = np.sqrt(ref / (n * det2.shape[1]))
    assert abs(det_rate - ref) < 6 * se + 2e-4


def test_pinball_logical_error_is_observable_based():
    d = 7
    pb = Pinball(d, d + 1)
    rng = np.random.default_rng(0)
    for _ in range(200):
        corr = rng.integers(0, 2, d * d).astype(np.uint8)
        flip = bool(rng.integers(0, 2))
        errs = rng.integers(0, 2, (d + 1, d * d)).astype(np.uint8)
        a = pb.is_logical_error(errs, corr, flip)
        b = pb.is_logical_error(None, corr, flip)
        assert a == b == observable_logical_error(d, corr, flip)


# -- Section B: trace model and calibration ------------------------------

def test_calibration_hits_target_and_mc_agrees():
    cal = calibrate_snr(5e-3, T1=50_000.0)
    assert cal["feasible"]
    assert abs(cal["err_avg"] - 5e-3) < 1e-9
    p = TraceParams(snr=cal["snr"], T1=50_000.0)
    rng = np.random.default_rng(3)
    n = 400_000
    errs = []
    for s in (0, 1):
        y, _ = generate_traces(rng, p, np.full(n, s))
        S = y.sum(1, dtype=np.float64)
        errs.append(np.mean((S > 0) != bool(s)))
    p0, p1, _ = boxcar_error(p)
    for e, ref in zip(errs, (p0, p1)):
        assert abs(e - ref) < 5 * np.sqrt(ref / n)


def test_infeasible_calibration_flagged():
    cal = calibrate_snr(5 * 5e-4, T1=20_000.0)
    assert not cal["feasible"]
    assert cal["min_error"] > 5 * 5e-4
    assert abs(cal["snr"] - cal["snr_inf"]) < 1e-12


def test_infinite_T1_d2_equals_d1():
    p = TraceParams(snr=0.27)
    bank = DiscriminatorBank(p, discs=("D1", "D2"))
    y, _ = generate_traces(np.random.default_rng(1), p, np.ones(5000, int))
    h1, p11, c1, _ = bank.d1(y)
    h2, p12, c2, _ = bank.d2(y)
    assert np.array_equal(h1, h2)
    assert np.allclose(c1, c2, rtol=1e-5, atol=1e-12)


def test_d2_posterior_calibrated():
    spec, _ = si1000_spec(1e-3, 50, n_per_state=1 << 15,
                          discs=("D2",))
    spec.calib_n_per_state = 1 << 15
    lib = ReadoutLibrary.build(spec)
    conf = lib.out["D2"]["conf"].ravel().astype(float)
    mis = np.concatenate([lib.out["D2"]["hard"][s] != s for s in (0, 1)])
    # expected misreads = sum of posteriors (calibration in the mean)
    assert abs(conf.sum() - mis.sum()) < 5 * np.sqrt(mis.sum()) + 5


def test_library_sampling_matches_direct_generation():
    '''Drawing from the library conditioned on the true bit reproduces
    direct generation (misread rate, transition rate, conf distribution).'''
    from scipy.stats import ks_2samp
    spec, _ = si1000_spec(1e-3, 50, n_per_state=1 << 17,
                          discs=("D0", "D2"))
    spec.calib_n_per_state = 1 << 15
    lib = ReadoutLibrary.build(spec)
    bank = DiscriminatorBank(spec.params, discs=("D0", "D2"))
    bank.calibrate(np.random.default_rng(spec.calib_seed),
                   spec.calib_n_per_state)
    rng = np.random.default_rng(77)
    n = 1 << 17
    phys = np.ones((1, n), np.uint8)
    ro = LibraryReadout(lib, ("D0", "D2"))
    idx, trans = ro.draw(phys, rng)
    y, td = generate_traces(rng, spec.params, np.ones(n, int))
    direct = bank.run(y)
    assert abs(trans.mean() - np.isfinite(td).mean()) < \
        5 * np.sqrt(trans.mean() / n)
    for k in ("D0", "D2"):
        hard, conf, _ = ro.outputs(k, phys, idx)
        m_lib = np.mean(hard != 1)
        m_dir = np.mean(direct[k][0] != 1)
        assert abs(m_lib - m_dir) < 5 * np.sqrt(2 * m_dir / n)
        assert ks_2samp(conf[0], direct[k][2]).pvalue > 1e-4


# -- Section D: predecoder equivalence -----------------------------------

def _t1inf_d0_lib():
    spec, _ = si1000_spec(1e-3, None, n_per_state=1 << 16, discs=("D0",))
    spec.calib_n_per_state = 1 << 12
    return ReadoutLibrary.build(spec)


def test_herald_rescue_off_reproduces_upstream():
    '''threshold = 1.0, herald off, D0 with T1 = infinity: identical to
    upstream Pinball on the same samples.'''
    d = 5
    lib = _t1inf_d0_lib()
    P = MeasurementPipeline(d, 2e-3)
    out = P.sample(3000, 21, LibraryReadout(lib, ("D0",)))
    pd = out["per"]["D0"]
    up = Pinball(d, d + 1)
    hr = PinballHeraldRescue(d, d + 1, rescue_threshold=1.0,
                             use_herald=False)
    for s in range(3000):
        hr.set_confidences(pd["conf_x"][s])
        hr.set_heralds(pd["herald_x"][s])
        c1, x1 = up.decode_batch(pd["syn"][s].copy())
        c2, x2 = hr.decode_batch(pd["syn"][s].copy())
        assert np.array_equal(c1, c2) and bool(x1) == bool(x2)
    assert hr.rescues == []


def test_herald_overrides_confidence():
    d = 7
    R = d + 1
    nc = (d - 1) // 2
    ns = (d + 1) * nc
    diag, _ = build_adjacency(d)
    # find an R1 pair: {bottom(t), top(t+1)}, bottom = larger row
    for key in diag:
        a, b = sorted(key)
        top, bottom = (a, b) if a // nc < b // nc else (b, a)
        w = np.zeros((R, ns), np.uint8)
        w[2, bottom] = 1
        w[3, top] = 1
        up = Pinball(d, R)
        res = w.copy()
        up.decode_batch(res)
        if np.array_equal(res, w):   # upstream leaves exactly the R1 pair
            break
    else:
        pytest.skip("no R1 pair survives upstream")
    conf = np.zeros((d, ns))
    her = np.zeros((d, ns), bool)
    hr = PinballHeraldRescue(d, R, rescue_threshold=0.001)
    hr.set_confidences(conf)
    hr.set_heralds(her)
    _, cx = hr.decode_batch(w.copy())
    assert cx and hr.rescues == []
    her[2, top] = True   # hypothesized misread top@t
    hr.reset_log()
    hr.set_heralds(her)
    _, cx = hr.decode_batch(w.copy())
    assert not cx and len(hr.rescues) == 1
    # same window, herald disabled -> stage R vetoes
    hr2 = PinballHeraldRescue(d, R, rescue_threshold=0.001,
                              use_herald=False)
    hr2.set_confidences(conf)
    hr2.set_heralds(her)
    _, cx = hr2.decode_batch(w.copy())
    assert cx


def test_t1inf_pipeline_matches_dem_pipeline_small():
    '''Small-scale version of E1(b): with T1 = inf, no excitation, and
    Gaussian noise calibrated to 5p, upstream coverage at d = 7 matches
    the phase-2 DEM pipeline within statistical error.'''
    d, p, n = 7, 1e-3, 20000
    lib = _t1inf_d0_lib()
    P = MeasurementPipeline(d, p)
    out = P.sample(n, 31, LibraryReadout(lib, ("D0",)))
    syn_new = out["per"]["D0"]["syn"]
    circ = utils.generate_stim_circuit(d, p, d)
    dem = circ.detector_error_model(decompose_errors=True)
    det, obs = dem.compile_sampler(seed=31).sample(n)[:2]
    syn_dem = P.syndromes(det)
    up = Pinball(d, d + 1)

    def cov(syn):
        fw = 0
        for s in range(n):
            w = syn[s].copy()
            if np.any(w):
                _, cx = up.decode_batch(w)
                fw += bool(cx)
        return 1 - fw / n

    c_new, c_dem = cov(syn_new), cov(syn_dem)
    se = np.sqrt(2 * c_dem * (1 - c_dem) / n)
    assert abs(c_new - c_dem) < 4 * se, (c_new, c_dem, se)
    # misread rate equals 5p
    m = out["per"]["D0"]["misread"].mean()
    assert abs(m - 5e-3) < 5 * np.sqrt(5e-3 / out["true"].size) + 2e-4
