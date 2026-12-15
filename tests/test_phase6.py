'''Phase 6 tests: readout rescaling, matched-FPR thresholds, DEM structure.'''

import numpy as np
import pytest
from scipy.special import ndtr, ndtri

import sys
from os import path
sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), '..')))

from src import utils
from src.readout_scaled import (generate_scaled_circuit, mu_for_readout_error,
                                rescale_readout_noise, threshold_for_fpr,
                                pure_meas_dem_probs)
from src.ground_truth import build_ground_truth, PURE_MEAS
from src.soft_readout import sample_confidences


def test_eta5_is_identity():
    d, p = 5, 1e-3
    base = utils.generate_stim_circuit(distance=d, error_rate=p, num_rounds=d)
    scaled = generate_scaled_circuit(d, p, 5, d)
    assert scaled == base


def test_dem_structure_eta_independent():
    d, p = 5, 1e-3
    base = utils.generate_stim_circuit(distance=d, error_rate=p,
                                       num_rounds=d).detector_error_model(
                                           decompose_errors=True)
    for eta in (1, 20):
        dem = generate_scaled_circuit(d, p, eta, d).detector_error_model(
            decompose_errors=True)
        be = [i for i in base.flattened() if i.type == "error"]
        de = [i for i in dem.flattened() if i.type == "error"]
        assert len(be) == len(de)
        for a, b in zip(be, de):
            assert a.targets_copy() == b.targets_copy()


def test_pure_meas_prob_scales_with_eta():
    d, p = 5, 1e-3
    gt = build_ground_truth(d, d)
    for eta, lo, hi in ((5, 6.5e-3, 8.5e-3), (20, 21e-3, 24e-3)):
        dem = generate_scaled_circuit(d, p, eta, d).detector_error_model(
            decompose_errors=True)
        mean, mn, mx, n = pure_meas_dem_probs(dem, gt)
        assert n > 0
        # merged edge ~ eta*p (readout) + ~2.5p (reset/ancilla share)
        assert lo < mean < hi, (eta, mean)


@pytest.mark.parametrize("fpr", [0.01, 0.03])
@pytest.mark.parametrize("f_hard", [0.0, 0.5])
def test_threshold_for_fpr_monte_carlo(fpr, f_hard):
    p_ro = 20 * 5e-4  # eta=20 at p=5e-4 -> 1% readout error
    mu = mu_for_readout_error(p_ro)
    t = threshold_for_fpr(mu, fpr)
    rng = np.random.default_rng(7)
    n_rounds, n_syn = 200, 500
    conf, _ = sample_confidences(rng, n_rounds, n_syn, set(), mu,
                                 f_hard=f_hard)
    measured = float(np.mean(conf > t))
    assert abs(measured - fpr) < 0.0012, (measured, fpr)


def test_misread_detection_rate_at_threshold():
    # sanity: at FPR 3% a fair share of misreads is flagged at f_hard=0,
    # about half that at f_hard=0.5
    p_ro = 0.01
    mu = mu_for_readout_error(p_ro)
    t = threshold_for_fpr(mu, 0.03)
    rng = np.random.default_rng(11)
    sites = {(a, r) for a in range(400) for r in range(50)}
    tpr = {}
    for fh in (0.0, 0.5):
        conf, _ = sample_confidences(rng, 50, 400, sites, mu, f_hard=fh)
        tpr[fh] = float(np.mean(conf > t))
    assert tpr[0.0] > 0.45
    assert 0.35 * tpr[0.0] < tpr[0.5] < 0.65 * tpr[0.0]
