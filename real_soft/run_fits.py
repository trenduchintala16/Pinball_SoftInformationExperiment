"""Phase 8: fit and cache the per-qubit readout models for every group (run once; parallel over groups)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
from multiprocessing import Pool
def job(a):
    get_fits(*a); return a
if __name__ == "__main__":
    jobs = [(k, n) for k in ("ff", "s8", "s8r", "s9") for n, r in groups(k)]
    with Pool(8) as p:
        for a in p.imap_unordered(job, jobs): print("fitted", a, flush=True)
    # Refresh the stored-threshold fields exactly (cheap; rerunnable). A first pass used an approximate
    # threshold that was thrown off by shots whose hard bits do not match their soft values.
    for k, n in jobs:
        G = Group(k, n); f = get_fits(k, n); pth = os.path.join(FITS, f"{k}_{n}.json")
        for q in f:
            c, nd = stored_threshold(G.soft[q].real, G.hard[q]); fq = f[q]
            fq["threshold"], fq["n_hard_soft_disagree"] = c, nd
            fq["n_shots_with_disagreement"] = int(((G.soft[q].real > c) != G.hard[q]).any(1).sum())
            mu0, s0, mu1, s1 = fq["theta"]; fq["threshold_minus_midpoint_widths"] = float((c - (mu0 + mu1) / 2) / fq["width"])
            fq["band"] = {str(fp): band_for_fpr(fq["theta"], fq["w"], c, fp) for fp in FPRS}
        json.dump({str(q): v for q, v in f.items()}, open(pth, "w"), indent=1); print("refreshed", k, n, {q: f[q]["n_shots_with_disagreement"] for q in f if f[q]["n_shots_with_disagreement"]}, flush=True)
