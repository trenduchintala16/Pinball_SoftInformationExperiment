"""Phase 7 validation of the Pinball-G generator: apply the automatic derivation to the standard Stim
rotated_memory_x circuit under SI1000 (p = 1e-3), d = 5 and 7, d rounds, and compare coverage and
wrong-window rate with upstream Pinball (src/predecoders.py) on the SAME shots."""
import os, pickle, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from pinball_g import PinballG
sys.path.insert(0, ROOT)
from src import utils, predecoders

def run(d, shots, p=1e-3, seed=7):
    circ = utils.generate_stim_circuit(d, p, d)
    dem = circ.detector_error_model(decompose_errors=True)
    det, obs, _ = dem.compile_sampler(seed=seed).sample(shots=shots)
    det = det.astype(bool); obs = obs[:, 0].astype(bool)
    with open(os.path.join(ROOT, "metadata", f"d={d}", "detectors_to_syndromes_map.pkl"), "rb") as f:
        d2s = pickle.load(f)
    out = {"d": d, "p": p, "shots": shots, "rounds": d}
    # upstream Pinball, per shot
    up = predecoders.Pinball(d, d + 1)
    nsyn = (d + 1) * ((d - 1) // 2)
    idx = np.array([[k, r, i] for k, (r, i) in d2s.items()])
    syn = np.zeros((shots, d + 1, nsyn), np.uint8)
    syn[:, idx[:, 1], idx[:, 2]] = det[:, idx[:, 0]]
    up_cov = np.zeros(shots, bool); up_wrong = np.zeros(shots, bool)
    for s in range(shots):
        corr, cplx = up.decode_batch(syn[s].copy())
        up_cov[s] = not cplx
        up_wrong[s] = up_cov[s] and up.is_logical_error(None, corr, obs[s])
    out["upstream"] = {"coverage": up_cov.mean(), "n_wrong": int(up_wrong.sum()), "wrong_rate_of_resolved": up_wrong.sum() / up_cov.sum()}
    for conv in ("obs", "all"):
        for name, kw in (("all_edges", {}),):
            G = PinballG(circ, dem, conv, **kw)
            pred, res = G.run(det)
            cov = ~res.any(1); wrong = cov & (pred != obs)
            e = {"coverage": cov.mean(), "n_wrong": int(wrong.sum()), "wrong_rate_of_resolved": wrong.sum() / cov.sum(), "summary": G.summary()}
            if conv == "obs":
                e["vs_upstream"] = {"both": int((cov & up_cov).sum()), "only_G": int((cov & ~up_cov).sum()), "only_upstream": int((~cov & up_cov).sum()), "neither": int((~cov & ~up_cov).sum()),
                                    "prediction_disagree_where_both": int((cov & up_cov & ((pred != obs) != up_wrong)).sum())}
            out[f"pinball_g_{conv}"] = e
    # restricted variant: only the edge templates upstream Pinball implements (time, adjacent space, adjacent
    # spacetime, 'hook' = non-adjacent consecutive-layer), to attribute any difference
    return out

if __name__ == "__main__":
    shots = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    for d in (5, 7):
        fn = os.path.join(ART, "validation", f"generator_d{d}.json")
        if os.path.exists(fn): print("exists", fn); continue
        o = run(d, shots); atomic_write_json(fn, o)
        print(d, "upstream", o["upstream"]); 
        for c in ("obs", "all"):
            e = o[f"pinball_g_{c}"]; print(c, e["coverage"], e["n_wrong"], e["wrong_rate_of_resolved"], e.get("vs_upstream")); print(json.dumps(e["summary"], indent=None))
