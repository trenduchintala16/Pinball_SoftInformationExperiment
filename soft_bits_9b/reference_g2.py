"""Gate G2 reference: hard-decoding logical error rate at a raised readout error, built directly from Stim and
PyMatching with none of the phase 9 / 9b harness: the SI1000 circuit text with its measurement flip
arguments replaced, stim's own detector sampler (stim applies the readout flips itself), and a PyMatching
decoder made from that circuit's detector error model.
Usage: reference_g2.py [-d 5] [-q 0.03] [--shots 4000000] [--workers 16]"""
import argparse, os, sys, json, time
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, ROOT)

def circuit(d, q):
    import stim
    from src import utils
    txt = str(utils.generate_stim_circuit(distance=d, error_rate=1e-3, num_rounds=d))
    n_mr, n_mx = txt.count("MR(0.005)"), txt.count("MX(0.005)"); assert n_mr >= 2 and n_mx == 1, (n_mr, n_mx)
    out = stim.Circuit(txt.replace("MR(0.005)", f"MR({q!r})").replace("MX(0.005)", f"MX({q!r})"))
    assert sum(1 for l in str(out).splitlines() if l.strip().startswith(("MR(", "MX("))) == n_mr + n_mx
    return out

def job(a):
    d, q, n, seed = a
    import pymatching
    c = circuit(d, q); dem = c.detector_error_model(decompose_errors=True)
    det, obs = c.compile_detector_sampler(seed=seed).sample(n, separate_observables=True)
    pred = pymatching.Matching.from_detector_error_model(dem).decode_batch(det)[:, 0].astype(bool)
    return n, int((pred != obs[:, 0].astype(bool)).sum())

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("-d", type=int, default=5); ap.add_argument("-q", type=float, default=0.03)
    ap.add_argument("--shots", type=int, default=4_000_000); ap.add_argument("--workers", type=int, default=16); a = ap.parse_args()
    fn = os.path.join(ROOT, "artifacts", "phase9b", "gates", f"reference_stim_d={a.d}_q={a.q:g}.json")
    if os.path.exists(fn): print("skip", fn); sys.exit(0)
    from multiprocessing import Pool
    t0 = time.time(); ch = 100_000
    with Pool(a.workers) as p: r = p.map(job, [(a.d, a.q, ch, 9_100_000 + 1000 * a.d + i) for i in range(a.shots // ch)])
    n = sum(x[0] for x in r); e = sum(x[1] for x in r); os.makedirs(os.path.dirname(fn), exist_ok=True)
    json.dump({"d": a.d, "p": 1e-3, "readout_error": a.q, "method": "stim circuit text with MR/MX flip arguments replaced; stim detector sampler; PyMatching from the circuit DEM",
               "n_shots": n, "n_errors": e, "ler": e / n, "se": float(np.sqrt(e)) / n, "runtime_s": round(time.time() - t0, 1)}, open(fn, "w"), indent=1)
    print(f"reference d={a.d} q={a.q}: {e}/{n} = {e / n:.4e}")
