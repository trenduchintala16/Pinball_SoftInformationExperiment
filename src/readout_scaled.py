'''
Phase 6 Test A: SI1000 with a rescaled readout-flip term.

SI1000 at gate error p sets the readout flip probability to 5p (qLDPC 0.2.6
qldpc/circuits/noise_model.py line 609, applied as the probability argument
of measurement instructions, lines 269-276 and 379-384). In the surface-code
memory-X circuit from src/utils.generate_stim_circuit these are exactly the
instructions `MR(5p)` (ancillas, every round) and `MX(5p)` (final data
readout) -- the same two instruction kinds that phase 4's
src/measurement_pipeline.strip_readout_noise identifies and removes.

`rescale_readout_noise` rewrites ONLY those probability arguments to a new
value eta * p; every other instruction (reset noise X_ERROR(2p)/Z_ERROR(2p),
gate noise DEPOLARIZE1(p/10)/DEPOLARIZE2(p), idle noise DEPOLARIZE1(p/10),
DEPOLARIZE1(2p)) is copied unchanged. At eta = 5 the output circuit equals
the input bit for bit (pytest), so eta = 5 IS the phase 1-3 pipeline.

The DEM instruction list and ordering do not depend on the probability
values (only on which channels exist, and eta * p > 0 always), so the
phase-1 GroundTruth table, the metadata detector/error maps, and the
phase-3 PatternTables apply unchanged at every eta; tests/test_phase6.py
verifies DEM structural equality explicitly.

Matched-FPR thresholds: under the synthetic Gaussian model (soft_readout),
a correct readout has z = mu + t, t ~ N(0,1) | t > -mu, and confidence of
misread conf = 1/(1 + exp(2 mu z)). The veto "flag iff conf > t" has
false-alarm rate (share of correct readouts flagged)
    FPR(t) = (Phi(zcut - mu) - Phi(-mu)) / (1 - Phi(-mu)),
    zcut = ln(1/t - 1) / (2 mu).
`threshold_for_fpr` inverts this analytically. f_hard does not change the
FPR (it alters misread draws only).
'''

import math

import stim
from scipy.special import ndtr, ndtri

from src import utils

READOUT_NOISY_OPS = ("MR", "MX", "M", "MZ", "MY", "MRX", "MRY", "MRZ")


def rescale_readout_noise(circuit, new_prob):
    '''Return (circuit', changes): measurement instructions that carry a
    flip-probability argument get the argument replaced by new_prob.
    changes: list of (path, name, old_args).'''
    changes = []

    def rec(c, prefix):
        out = stim.Circuit()
        for i, ins in enumerate(c):
            if isinstance(ins, stim.CircuitRepeatBlock):
                out.append(stim.CircuitRepeatBlock(
                    ins.repeat_count, rec(ins.body_copy(), prefix + (i,))))
            elif ins.name in READOUT_NOISY_OPS and ins.gate_args_copy():
                changes.append((prefix + (i,), ins.name,
                                tuple(ins.gate_args_copy())))
                out.append(stim.CircuitInstruction(
                    ins.name, ins.targets_copy(), [new_prob]))
            else:
                out.append(ins)
        return out

    return rec(circuit, ()), changes


def generate_scaled_circuit(distance, p, eta, num_rounds):
    '''SI1000 circuit at gate error p with readout flip set to eta * p.'''
    base = utils.generate_stim_circuit(distance=distance, error_rate=p,
                                       num_rounds=num_rounds)
    circ, changes = rescale_readout_noise(base, eta * p)
    assert changes, "no readout instructions found"
    return circ


def mu_for_readout_error(p_ro):
    '''Gaussian separation with Phi(-mu) = p_ro (the readout flip prob).'''
    assert 0.0 < p_ro < 0.5
    return float(-ndtri(p_ro))


def threshold_for_fpr(mu, fpr):
    '''Rescue/veto threshold t such that P(conf > t | correct) = fpr.'''
    pm = ndtr(-mu)
    zcut = float(ndtri(fpr * (1.0 - pm) + pm)) + mu
    assert zcut > 0.0, f"FPR {fpr} too small for mu {mu}"
    return 1.0 / (1.0 + math.exp(2.0 * mu * zcut))


def pure_meas_dem_probs(dem, gt):
    '''Probabilities of the PURE_MEAS (merged time-like) DEM mechanisms:
    the per-site misread-mechanism probability at this eta. Returns
    (mean, min, max, count).'''
    from src.ground_truth import PURE_MEAS
    probs = []
    # gt stores classes per error id, aligned with the dem used to build it;
    # read probabilities directly from this dem by index.
    flat = [ins for ins in dem.flattened() if ins.type == "error"]
    for eid, c in enumerate(gt.err_class):
        if c == PURE_MEAS:
            probs.append(flat[eid].args_copy()[0])
    if not probs:
        return (0.0, 0.0, 0.0, 0)
    return (sum(probs) / len(probs), min(probs), max(probs), len(probs))
