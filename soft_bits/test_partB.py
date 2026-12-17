"""pytest: phase 9 part B building blocks."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import partB as B

def test_gaussian_readout_rates_and_calibration():
    for f in (0.0, 0.5, 0.85):
        ro = B.GaussianFHardReadout(1e-3, f); rng = np.random.default_rng(0)
        phys = rng.integers(0, 2, 3_000_000).astype(np.uint8); z, _ = ro.draw(phys, rng)
        mis = ro.hard("G", phys, z) != phys
        assert abs(mis.mean() - 0.005) < 4 * np.sqrt(0.005 / len(z))
        p, _ = ro.soft("G", phys, z)
        assert abs(p.mean() - mis.mean()) < 2e-4                      # calibrated on average
        hi = p > 0.05; assert abs(p[hi].mean() - mis[hi].mean()) < 0.02  # and in the suspicious tail
        lo = p < 0.01; assert abs(p[lo].mean() - mis[lo].mean()) < 3e-4
        if f == 0: assert (np.abs(z[mis]) < ro.mu).mean() > 0.99
        s = ro.signed(phys, z); assert ((s > 0) == (ro.hard("G", phys, z) == 1)).all()

def test_trace_readout_matches_library_error():
    ro = B.TraceD0Readout(1e-3, 50); rng = np.random.default_rng(0)
    phys = rng.integers(0, 2, 2_000_000).astype(np.uint8); idx, tr = ro.draw(phys, rng)
    h = ro.hard("D0", phys, idx); assert abs((h != phys).mean() - 0.005) < 3e-4
    assert ((ro.signed(phys, idx) > 0) == (h == 1)).all()

def test_worker_control_and_consistency():
    """Constant-confidence soft decoding equals hard decoding (asserted inside the worker), the worker is
    deterministic, and with phi = 1 every shot with an error is reported."""
    B.setup(5, "gauss_f0.5", "mi")
    i, c = B.worker({"i": 0, "n": 3000, "seed": 5, "control": True, "phi": 1.0})
    i, c2 = B.worker({"i": 0, "n": 3000, "seed": 5, "control": False, "phi": 1.0})
    assert (c["rows"] == c2["rows"]).all() and c["n_fwd_up"] == c2["n_fwd_up"]
    assert c["n_fwd_R"] <= c["n_fwd_up"] < 0.05 * 3000 and c["n_soft_decoded"] == 3000
    assert abs(c["x_misreads"] / c["x_readouts"] - 0.005) < 6e-4
    assert c["cells|q1|all"].sum() == c["x_readouts"]
