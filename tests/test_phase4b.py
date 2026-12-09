'''
Phase 4b tests: stratified libraries (calibration fix), D2c, matched-FPR
thresholds, ROC helpers, and the phase-4b QEC worker.

Run: python -m pytest tests/test_phase4b.py -q
'''

import os
import sys
from os import path

import numpy as np
import pytest

ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, path.join(ROOT, "experiments"))
os.environ["PHASE4B_LIBDIR"] = path.join(ROOT, "cache", "phase4b_smoke",
                                         "pytest")
os.environ["PHASE4B_NLIB"] = str(1 << 16)

from src.discriminators_b import DiscriminatorBankB          # noqa: E402
from src.trace_readout import (TraceParams, boxcar_error,    # noqa: E402
                               generate_traces)
from src.trace_readout_b import (flag_threshold, get_library_b,  # noqa: E402
                                 quotas, spec_for, strata_probs)

KEY = ("si1000", 1e-3, 50, 0.0)


@pytest.fixture(scope="module")
def lib():
    return get_library_b(KEY)


@pytest.mark.parametrize("key", [KEY, ("si1000", 1e-3, None, 0.0),
                                 ("si1000", 1e-3, 20, 0.0), ("device",)])
def test_strata_probs_match_calibration(key):
    params = spec_for(key)[0]
    pr = strata_probs(params)
    assert np.allclose(pr.sum(axis=(1, 2)), 1.0, atol=1e-12)
    p0, p1, _ = boxcar_error(params)
    assert abs(pr[0, :, 1].sum() - p0) < 1e-12
    assert abs(pr[1, :, 1].sum() - p1) < 1e-12
    q = quotas(pr[1], 1 << 16)
    assert q.sum() == 1 << 16 and np.all(np.abs(q - pr[1] * (1 << 16)) < 1)


def test_library_boxcar_error_is_exact(lib):
    cal = lib.meta["calibration"]
    mis = lib.misread("D0")
    for s, target in ((0, cal["err0"]), (1, cal["err1"])):
        # stratified: off by at most one trace per stratum
        assert abs(mis[s].mean() - target) <= 2.0 / lib.L
    pr = np.array(lib.meta["strata_probs"])
    assert abs(lib.trans[1].mean() - pr[1, 1].sum()) <= 2.0 / lib.L
    # the stored boxcar statistic reproduces the D0 hard bit
    assert np.array_equal(lib.d0_stat > 0, lib.out["D0"]["hard"] == 1)


def test_stratum_conditional_is_unbiased(lib):
    '''Other discriminators stay consistent with an i.i.d. sample.'''
    params = spec_for(KEY)[0]
    bank = DiscriminatorBankB(params)
    bank.calibrate(spec_for(KEY)[3], 1 << 16)
    rng = np.random.default_rng(5)
    for s in (0, 1):
        y, _ = generate_traces(rng, params, np.full(1 << 16, s))
        r = bank.run(y)
        for k in ("D2", "D3K8", "D2cK8"):
            a = (r[k][0] != s).mean()
            b = lib.misread(k)[s].mean()
            se = np.sqrt((a + b + 1e-9) / (1 << 16))
            assert abs(a - b) < 4.5 * se, (k, s, a, b)


def test_d2c_with_single_sample_blocks_equals_d2():
    params = spec_for(KEY)[0]
    bank = DiscriminatorBankB(params, discs=("D2",))
    bank._build_d2c(params.N)
    rng = np.random.default_rng(1)
    y, _ = generate_traces(rng, params, rng.integers(0, 2, 4000))
    a = bank.d2_post(y)
    b = bank.d2c_post(y, params.N)
    for u, v in zip(a, b):
        assert np.allclose(u, v, atol=1e-8)


def test_d2c_hard_error_between_d2_and_d0(lib):
    e = {k: lib.misread(k).mean() for k in lib.discs}
    assert e["D2"] <= e["D2cK8"] + 3e-4
    assert e["D2cK8"] < e["D0"]


def test_flag_threshold_matches_fpr(lib):
    for k in ("D0", "D1", "D3K8", "D2cK16", "D2"):
        for f in (1e-3, 1e-2):
            t, fr, tr, ok = flag_threshold(lib, k, f)
            assert ok and abs(fr - f) <= max(0.02 * f, 2.0 / lib.L), (k, f, fr)
            mis = lib.misread(k)
            flag = lib.out[k]["conf"] > t
            assert abs((flag & ~mis).sum() / (~mis).sum() - fr) < 1e-12
    # herald floor above 1e-4 for a heralding discriminator
    t, fr, tr, ok = flag_threshold(lib, "D2", 1e-4, use_herald=True)
    assert not ok and fr > 1e-4


def test_roc_helpers():
    from b1_roc import chow_curve, roc_from_scores
    rng = np.random.default_rng(0)
    mis = rng.random(200000) < 0.01
    r = roc_from_scores(rng.random(200000), mis)
    assert abs(r["auc"] - 0.5) < 0.02
    assert abs(r["tpr_at"]["0.01"]["tpr"] - 0.01) < 0.01
    r = roc_from_scores(mis.astype(float) + 0.1 * rng.random(200000), mis)
    assert r["auc"] > 0.999 and r["tpr_at"]["0.0001"]["tpr"] == 1.0
    forced = mis & (rng.random(200000) < 0.5)
    r = roc_from_scores(rng.random(200000), mis, forced=forced)
    assert 0.45 < r["floor_tpr"] < 0.55 and r["floor_fpr"] == 0.0
    ch = chow_curve(mis.astype(float), mis)
    assert ch[-1][1] == 0.0


def _worker(configs, n=1500, seed=7, **kw):
    import phase4b_common as B
    args = {"d": 5, "p": 1e-3, "libkey": KEY, "discs": ("D0", "D2"),
            "configs": configs, "seed": seed, "n": n}
    args.update(kw)
    return B, B.qec_worker(args)


def test_worker_no_flags_equals_upstream():
    cfgs = [{"name": "a", "disc": "D0", "t": 2.0, "herald": False,
             "score": "conf"},
            {"name": "b", "disc": "D2", "t": 2.0, "herald": False,
             "score": "conf"}]
    B, c = _worker(cfgs)
    assert np.array_equal(c["complex"], c["up_complex"])
    assert np.array_equal(c["wrong"], c["up_wrong"])
    assert c["rescues"].sum() == 0 and c["x_flag_correct"].sum() == 0


def test_worker_matches_phase4_stage_r():
    '''Flag-matrix stage R == PinballHeraldRescue at a confidence
    threshold (the phase-4 implementation), window by window in total.'''
    from src.measurement_pipeline import LibraryReadout
    from src.predecoders import Pinball
    from src.predecoders_trace import PinballHeraldRescue
    t = 0.001
    cfgs = [{"name": "a", "disc": "D0", "t": t, "herald": False,
             "score": "conf"},
            {"name": "h", "disc": "D2", "t": t, "herald": True,
             "score": "conf"}]
    B, c = _worker(cfgs, n=1500, seed=11)
    P = B.get_pipeline(5, 1e-3)
    lib = B.get_lib(KEY)
    out = P.sample(1500, 11, LibraryReadout(lib, ("D0", "D2")), ("D0", "D2"))
    for ci, (k, use_h) in enumerate((("D0", False), ("D2", True))):
        up = Pinball(5, 6)
        dec = PinballHeraldRescue(5, 6, rescue_threshold=t, use_herald=use_h)
        cx = nres = 0
        pd = out["per"][k]
        for s in range(1500):
            w = pd["syn"][s].copy()
            if not w.any():
                continue
            corr, _ = up.decode_batch(w)
            if not w.any():
                continue
            dec.set_confidences(pd["conf_x"][s])
            dec.set_heralds(pd["herald_x"][s])
            dec.reset_log()
            dec.run_stage(w, corr)
            nres += len(dec.rescues)
            cx += bool(w.any())
        assert cx == c["complex"][ci]
        assert nres == c["rescues"][ci]
    assert c["rescues"].sum() > 0


def test_worker_mwpm_and_oracle_run():
    cfgs = [{"name": "a", "disc": "D2", "t": 0.05, "herald": False,
             "score": "conf"}]
    B, c = _worker(cfgs, n=600, seed=3, oracle=True, mwpm=True)
    res = B.summarize(c, ("D0", "D2"), cfgs, True, True)
    e = res["per_config"]["a"]
    assert e["coverage_pct"] >= res["per_disc"]["D2"]["up_coverage_pct"]
    assert e["above_oracle_unrestricted_windows"] <= e["windows_rescued"]
    assert res["per_disc"]["D0"]["mwpm_n_err"] >= 0
    assert c["n_fwd_oracle"][1] == c["up_complex"][1]
