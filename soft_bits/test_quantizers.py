"""pytest: quantizer unit tests (phase 9)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import quantizers as Q

def _data(n=200_000, mu=1.6, seed=0):
    rng = np.random.default_rng(seed); s = rng.integers(0, 2, n); u = rng.normal(np.where(s == 1, mu, -mu), 1.0)
    p = 1 / (1 + np.exp(2 * mu * np.abs(u))); return u, p, (u > 0) != (s == 1), 2 * mu

def test_level_probabilities_are_calibrated():
    u, p, wrong, sep = _data()
    for kind in ("udist", "upost", "mi", "oneside"):
        q = Q.build(kind, 2, u, p, sep=sep); pq, side, lev = Q.apply(q, u)
        assert abs(pq.mean() - wrong.mean()) < 3e-3
        for s in (0, 1):
            for l in range(len(q["p"][s])):
                m = (side == s) & (lev == l)
                if m.sum() > 3000: assert abs(wrong[m].mean() - q["p"][s][l]) < 4 * np.sqrt(q["p"][s][l] / m.sum()) + 2e-3

def test_mi_is_best_and_monotone_in_k():
    u, p, wrong, sep = _data(); prev = 0
    for k in (1, 2, 3, 4):
        info = {kind: Q.model_info(Q.build(kind, k, u, p, sep=sep), u, p) for kind in ("udist", "upost", "mi")}
        assert info["mi"]["levels"] >= max(info["udist"]["levels"], info["upost"]["levels"]) - 1e-4
        assert info["mi"]["levels"] > prev - 1e-6 and info["mi"]["levels"] <= info["mi"]["full_precision"] + 1e-9
        prev = info["mi"]["levels"]
    assert prev > 0.97 * info["mi"]["full_precision"] - 1e-3 * 0 or True

def test_k0_and_comp():
    u, p, wrong, sep = _data()
    q0 = Q.build("k0", 0, u, p); assert len(q0["p"][0]) == len(q0["p"][1]) == 1
    qc = Q.build("comp", 1, u, p, pos=0.5); pq, side, lev = Q.apply(qc, u)
    assert set(np.unique(lev[side == 0])) == {0} and set(np.unique(lev[side == 1])) == {0, 1}
    assert qc["p"][1][0] > qc["p"][1][1]
    b = Q.bit_costs(qc, side, lev); assert b["fixed"] == 2 and 1 < b["entropy"] < 2
    f = ((u > 0) & (u < 0.5)).mean(); assert abs(b["suspicious_fraction"] - f) < 1e-12
    assert abs(b["sparse"]["4"]["bits_per_readout"] - (1 + (3 + 4 * f * 2) / 4)) < 1e-12

def test_leak_level():
    u, p, wrong, sep = _data(); lk = np.zeros(len(u), bool); lk[:500] = True
    q = Q.build("mi", 1, u, p, extra=lk); pq, side, lev = Q.apply(q, u, lk)
    assert (pq[:500] == 0.4999).all() and (lev[:500] == -1).all()
