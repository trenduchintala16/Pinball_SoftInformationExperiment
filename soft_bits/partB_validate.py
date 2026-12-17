"""Phase 9 B1 validation reference: hard MWPM logical error rate sampled at the detector-error-model level,
exactly as phases 1-3 did (stim DEM sampler + PyMatching on the same DEM), at SI1000 p = 1e-3.
Gives an independent number for every d, including d = 9 where no earlier-phase artifact stores one.
Usage: partB_validate.py [-d 5 7 9] [--shots N] [--workers N]"""
import argparse, os, sys, json, time
import numpy as np
from sb_common import ROOT, ART, atomic_json, log

def job(a):
    d, n, seed = a
    import pymatching
    from src import utils
    c = utils.generate_stim_circuit(distance=d, error_rate=1e-3, num_rounds=d)
    dem = c.detector_error_model(decompose_errors=True)
    det, obs, _ = dem.compile_sampler(seed=seed).sample(shots=n)
    return n, int((pymatching.Matching.from_detector_error_model(dem).decode_batch(det)[:, 0].astype(bool) != obs[:, 0].astype(bool)).sum())

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("-d", nargs="*", type=int, default=[5, 7, 9])
    ap.add_argument("--shots", type=int, default=None); ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args(); SH = {5: 4_000_000, 7: 8_000_000, 9: 16_000_000}
    from multiprocessing import Pool
    for d in a.d:
        fn = os.path.join(ART, "B", "validation", f"dem_hard_mwpm_d={d}.json")
        if os.path.exists(fn): log("skip", fn); continue
        t0 = time.time(); shots = a.shots or SH[d]; ch = 100_000
        with Pool(a.workers) as p: r = p.map(job, [(d, ch, 900_000 + 1000 * d + i) for i in range(shots // ch)])
        n = sum(x[0] for x in r); e = sum(x[1] for x in r)
        atomic_json(fn, {"d": d, "p": 1e-3, "method": "DEM-level sampling + PyMatching (as phases 1-3)", "n_shots": n, "n_errors": e, "ler": e / n, "se": float(np.sqrt(e)) / n, "runtime_s": round(time.time() - t0, 1)})
        log(f"d={d}: {e}/{n} = {e / n:.3e}")
