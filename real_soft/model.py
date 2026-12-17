"""Phase 8: one-dimensional readout mixture along the discriminating (real) axis.
Components: G0 = N(mu0, s0), G1 = N(mu1, s1), U = 'between' shoulder = uniform on [mu0, mu1]
convolved with a Gaussian of width (s0+s1)/2 (a state change at a uniformly distributed time
during a boxcar-integrated readout)."""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm

def pdf_g(x, mu, s): return norm.pdf(x, mu, s)
def pdf_u(x, mu0, mu1, s): return (norm.cdf((x - mu0) / s) - norm.cdf((x - mu1) / s)) / (mu1 - mu0)

def comps(x, th):
    mu0, s0, mu1, s1 = th
    return np.stack([pdf_g(x, mu0, s0), pdf_g(x, mu1, s1), pdf_u(x, mu0, mu1, (s0 + s1) / 2)])

def _sm(v):
    e = np.exp(v - v.max()); return e / e.sum()

def fit_labeled(x0, x1):
    """Prepared-0 shots x0 and prepared-1 shots x1 share the cluster shapes; each has its own weights
    over (G0, G1, U). Returns dict with theta, w_prep0, w_prep1, loglik."""
    def unpack(p):
        th = (p[0], np.exp(p[1]), p[2], np.exp(p[3])); return th, _sm(np.r_[0, p[4:6]]), _sm(np.r_[p[6:8], 0][[0, 2, 1]])
    def nll(p):
        th, wa, wb = unpack(p)
        if th[2] - th[0] < 0.1: return 1e12
        return -(np.log(wa @ comps(x0, th) + 1e-300).sum() + np.log(wb @ comps(x1, th) + 1e-300).sum())
    p0 = np.r_[np.median(x0), np.log(x0.std() * 0.8), np.median(x1), np.log(x0.std() * 0.8), -3, -3, -3, -3]
    best = None
    for meth in ("L-BFGS-B", "Nelder-Mead"):
        r = minimize(nll, p0 if best is None else best.x, method=meth, options={"maxiter": 20000, "maxfev": 40000})
        if best is None or r.fun < best.fun: best = r
    th, wa, wb = unpack(best.x)
    return {"theta": th, "w_prep0": wa, "w_prep1": wb, "nll": float(best.fun)}

def fit_unlabeled(x, mu0, mu1, s, n_iter=300):
    """Unlabeled data: weights over (G0, G1, U) and shapes by EM-like direct ML. Start from mu0, mu1, s."""
    def unpack(p): return (p[0], np.exp(p[1]), p[2], np.exp(p[3])), _sm(np.r_[0, p[4:6]])
    def nll(p):
        th, w = unpack(p)
        if th[2] - th[0] < 0.1: return 1e12
        return -np.log(w @ comps(x, th) + 1e-300).sum()
    p0 = np.r_[mu0, np.log(s), mu1, np.log(s), 0, -3]
    r = minimize(nll, p0, method="L-BFGS-B")
    r2 = minimize(nll, r.x, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-4, "fatol": 1e-3})
    if r2.fun < r.fun: r = r2
    th, w = unpack(r.x)
    return {"theta": th, "w": w, "nll": float(r.fun)}

def resp(x, th, w):
    """Responsibilities (3, n) of (G0, G1, U) for points x under weights w."""
    d = comps(x, th) * np.asarray(w)[:, None]
    return d / d.sum(0)
