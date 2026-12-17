"""Phase 8: per-group readout features for the error-correction runs.
For each group and qubit: 1-D mixture along the discriminating axis (model.py), matched-FPR flag bands,
and a 2-D three-component mixture for the off-axis (leakage-like) cluster. Fits are cached as JSON in
artifacts/phase8/fits/ so every later script is rerunnable without refitting."""
import json, os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from model import *
from scipy.stats import norm
from scipy.optimize import brentq
FITS = os.path.join(ART, "fits"); os.makedirs(FITS, exist_ok=True)
FPRS = (0.01, 0.03)

def stored_threshold(x, h):
    """Constant c maximising agreement between the stored hard bit and (Re z > c), found exactly by
    scanning every candidate threshold. Returns c and the number of readouts that still disagree."""
    x = np.asarray(x).ravel(); h = np.asarray(h).ravel().astype(np.int64)
    o = np.argsort(x, kind="stable"); xs = x[o]; hs = h[o]
    # threshold placed after sorted index i: agreement = #(h=0 among first i+1) + #(h=1 among the rest)
    c0 = np.cumsum(1 - hs); c1 = hs.sum() - np.cumsum(hs); agree = c0 + c1
    i = int(np.argmax(agree)); c = float((xs[i] + xs[min(i + 1, len(xs) - 1)]) / 2)
    return c, int(len(x) - agree[i])

def mismatched_shots(G, fits):
    """Shots in which, for any qubit, the stored hard bit is not the thresholded soft value."""
    bad = np.zeros(G.shots, bool)
    for q in G.soft: bad |= ((G.soft[q].real > fits[q]["threshold"]) != G.hard[q]).any(1)
    return bad

def band_for_fpr(th, w, c, fpr):
    """Half-width b (same units as x) of the band |x - c| < b that contains a share `fpr` of the
    correct readouts, taking correct readouts to be the two Gaussian cores on their own side of c."""
    mu0, s0, mu1, s1 = th; w0, w1 = w[0], w[1]
    own = w0 * norm.cdf((c - mu0) / s0) + w1 * norm.sf((c - mu1) / s1)
    f = lambda b: (w0 * (norm.cdf((c - mu0) / s0) - norm.cdf((c - b - mu0) / s0)) + w1 * (norm.sf((c - mu1) / s1) - norm.sf((c + b - mu1) / s1))) / own - fpr
    return float(brentq(f, 1e-6, 5 * max(s0, s1)))

def fit_qubit(z, h, seed=0, nmax=300_000, gmm=True):
    rng = np.random.default_rng(seed)
    zz = z.ravel(); hh = h.ravel()
    c, ndis = stored_threshold(zz.real, hh)
    if len(zz) > nmax:
        i = rng.choice(len(zz), nmax, replace=False); zs, hs = zz[i], hh[i]
    else: zs, hs = zz, hh
    x = zs.real.astype(float); y = zs.imag.astype(float)
    f = fit_unlabeled(x, np.median(x[hs == 0]), np.median(x[hs == 1]), 0.7 * x[hs == 0].std())
    mu0, s0, mu1, s1 = f["theta"]; sbar = (s0 + s1) / 2
    c0 = np.abs(x - mu0) < 1.5 * s0; c1 = np.abs(x - mu1) < 1.5 * s1
    rsd = lambda v: float(1.4826 * np.median(np.abs(v - np.median(v))))
    out = {"threshold": c, "n_hard_soft_disagree": ndis, "theta": list(map(float, f["theta"])), "w": list(map(float, f["w"])),
           "width": float(sbar), "separation_widths": float((mu1 - mu0) / sbar), "threshold_minus_midpoint_widths": float((c - (mu0 + mu1) / 2) / sbar),
           "across_centre": [float(np.median(y[c0])), float(np.median(y[c1]))], "across_width": [rsd(y[c0]), rsd(y[c1])],
           "band": {str(fp): band_for_fpr(f["theta"], f["w"], c, fp) for fp in FPRS}}
    if gmm:
        from sklearn.mixture import GaussianMixture
        X = np.stack([x, y], 1); sy = np.mean(out["across_width"]); yc = np.mean(out["across_centre"])
        best = None
        for dx, dy in ((mu1, yc - 3.5 * sy), (mu1, yc + 3.5 * sy), (mu0, yc - 3.5 * sy), (mu0, yc + 3.5 * sy), (mu1 + 3 * s1, yc), (mu0 - 3 * s0, yc)):
            init = np.array([[mu0, out["across_centre"][0]], [mu1, out["across_centre"][1]], [dx, dy]])
            g = GaussianMixture(3, means_init=init, weights_init=[0.495, 0.495, 0.01], max_iter=300, tol=1e-5, random_state=0).fit(X[:150_000])
            if best is None or g.lower_bound_ > best.lower_bound_: best = g
        g2 = GaussianMixture(2, means_init=best.means_init[:2], max_iter=300, random_state=0).fit(X[:150_000])
        k = int(np.argmin(best.weights_))
        m3 = best.means_[k]
        out["gmm3"] = {"weights": best.weights_.tolist(), "means": best.means_.tolist(), "covs": best.covariances_.tolist(), "third": k,
                       "third_along_from_c1_widths": float((m3[0] - mu1) / sbar), "third_across_from_axis_widths": float((m3[1] - yc) / sy),
                       "third_sd": np.sqrt(np.diag(best.covariances_[k])).tolist(),
                       "bic3": float(best.bic(X[:150_000])), "bic2": float(g2.bic(X[:150_000])), "n": 150_000}
    return out

def get_fits(key, name, G=None, gmm=True):
    p = os.path.join(FITS, f"{key}_{name}.json")
    if os.path.exists(p): return {int(k): v for k, v in json.load(open(p)).items()}
    G = G or Group(key, name)
    out = {q: fit_qubit(G.soft[q], G.hard[q], gmm=gmm and q in G.ancillas) for q in sorted(G.soft)}
    json.dump(out, open(p, "w"), indent=1)
    return out

def leak_posterior(z, fq):
    """Posterior of the third (smallest) component of the 2-D mixture; None if it is not an off-axis cluster."""
    g = fq["gmm3"]; X = xy(z).reshape(-1, 2); logp = []
    for w, m, c in zip(g["weights"], g["means"], g["covs"]):
        c = np.array(c); d = X - np.array(m); ic = np.linalg.inv(c)
        logp.append(np.log(w) - 0.5 * np.einsum("ni,ij,nj->n", d, ic, d) - 0.5 * np.log(np.linalg.det(c)))
    logp = np.array(logp); logp -= logp.max(0); p = np.exp(logp); p /= p.sum(0)
    return p[g["third"]].reshape(np.shape(z))

def is_leak_cluster(fq, min_w=2e-4):
    g = fq.get("gmm3")
    return bool(g and g["weights"][g["third"]] > min_w and abs(g["third_across_from_axis_widths"]) > 2.0 and g["weights"][g["third"]] < 0.2)

class Feat:
    """Per-group features. For each ancilla q (shots x rounds arrays):
    u = signed distance of Re z from the stored threshold in cluster widths; conf = |u|;
    flag[fpr] = readout inside the matched-FPR band; rU = responsibility of the between-cluster shoulder;
    leak = posterior of the off-axis cluster (zeros if the qubit has none);
    D[q] = detection events (shots x rounds, column t = detector whose newest readout is round t; -1 where none)."""
    def __init__(self, key, name, max_shots=None, fits_from=None, drop_mismatched=True):
        G = Group(key, name, max_shots); self.G = G; self.key, self.name, self.R = key, name, G.rounds
        self.fits = get_fits(*(fits_from or (key, name)), G=None if fits_from else (G if max_shots is None else None))
        bad = mismatched_shots(G, self.fits); self.n_mismatched_shots = int(bad.sum()); self.shots_before = G.shots
        self.mismatch_by_qubit = {q: int(((G.soft[q].real > self.fits[q]["threshold"]) != G.hard[q]).any(1).sum()) for q in G.soft}
        if drop_mismatched and bad.any():
            keep = ~bad
            G.soft = {q: v[keep] for q, v in G.soft.items()}; G.hard = {q: v[keep] for q, v in G.hard.items()}
            if G.decoder is not None: G.decoder = G.decoder[keep]
            if G.time is not None: G.time = G.time[keep]
            G.shots = int(keep.sum())
        self.keep = ~bad
        self.u, self.conf, self.flag, self.rU, self.leak, self.v, self.pw = {}, {}, {f: {} for f in FPRS}, {}, {}, {}, {}
        for q in G.ancillas + G.data_qubits:
            fq = self.fits[q]; x = G.soft[q].real.astype(np.float64); sb = fq["width"]
            self.u[q] = (x - fq["threshold"]) / sb; self.conf[q] = np.abs(self.u[q])
            for f in FPRS: self.flag[f][q] = np.abs(x - fq["threshold"]) < fq["band"][str(f)]
            self.rU[q] = resp(x.ravel(), fq["theta"], fq["w"])[2].reshape(x.shape)
            self.v[q] = (G.soft[q].imag.astype(np.float64) - np.mean(fq["across_centre"])) / np.mean(fq["across_width"])
            self.leak[q] = leak_posterior(G.soft[q], fq) if (q in G.ancillas and is_leak_cluster(fq)) else np.zeros(x.shape)
            # device-consistent posterior of the other state: two equal-width Gaussians whose midpoint is the stored threshold
            sep = fq["separation_widths"]; self.pw[q] = 1 / (1 + np.exp(self.conf[q] * sep))
        det, obs = G.detectors(); self.det, self.obs = det, obs[:, 0]
        self.src = G.detector_sources()
        self.D = {q: np.full((G.shots, G.rounds), -1, np.int8) for q in G.ancillas}
        self.didx = {q: np.full(G.rounds, -1, int) for q in G.ancillas}
        self.contains = {}                         # (q, t) -> detector indices containing that readout
        for k, s in enumerate(self.src):
            q = s[0][0]; t = max(c for _, c in s)
            self.D[q][:, t] = det[:, k]; self.didx[q][t] = k
            for qc in s: self.contains.setdefault(qc, []).append(k)
        # ancillas that enter at least one detector (qubit 44 in the 9-qubit run does not)
        self.det_anc = [q for q in G.ancillas if (self.didx[q] >= 0).any()]
