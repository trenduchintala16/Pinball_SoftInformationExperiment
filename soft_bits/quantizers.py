"""Phase 9: confidence quantizers.

A readout is described by its hard bit h and its signed distance u from the decision threshold (in any fixed
unit; u > 0 means hard 1). A quantizer with k extra bits maps |u| to one of K = 2^k levels on each side of
the threshold by K - 1 comparators; level 0 is the least confident (closest to the threshold), level K - 1 the
most confident. Each (side, level) cell carries one misassignment probability, the mean of the model
probability p over the fitting readouts that fall in the cell. One-sided quantizers have levels on the hard-1
side only; every hard-0 readout is in a single cell.

Quantizer = dict(edges=[edges_side0, edges_side1] (ascending |u|), p=[p_side0, p_side1], kind, k).
"""
import numpy as np


def h2(p):
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))


def mi_edges(a, p, K, bin_width=None, amax=None, nbins=400):
    """Edges on a = |u| (K - 1 of them) maximising the mutual information between the level and the event
    'misassigned', where p is the model probability of that event for each readout. Exact dynamic programme
    over a fine histogram of a (minimises the conditional entropy, which is additive over levels)."""
    if K <= 1 or len(a) == 0: return np.zeros(0)
    amax = float(np.quantile(a, 0.9995)) if amax is None else amax
    grid = np.linspace(0, amax, nbins + 1)
    b = np.minimum(np.searchsorted(grid, a, side="right") - 1, nbins - 1)
    n = np.bincount(b, minlength=nbins).astype(float); s = np.bincount(b, weights=p, minlength=nbins)
    cn = np.r_[0, np.cumsum(n)]; cs = np.r_[0, np.cumsum(s)]
    N = cn[None, :] - cn[:, None]; S = cs[None, :] - cs[:, None]          # segment [i, j)
    with np.errstate(divide="ignore", invalid="ignore"):
        C = np.where(N > 0, N * h2(np.where(N > 0, S / np.maximum(N, 1e-300), 0.5)), 0.0)
    C[np.tril_indices(nbins + 1, -1)] = np.inf
    best = C[0].copy(); back = np.zeros((K, nbins + 1), int)
    for lev in range(1, K):
        tot = best[:, None] + C                                            # last segment starts at i
        back[lev] = np.argmin(tot, 0); best = tot[back[lev], np.arange(nbins + 1)]
    cuts = []; j = nbins
    for lev in range(K - 1, 0, -1):
        j = back[lev][j]; cuts.append(j)
    return np.unique(grid[np.array(cuts[::-1])])


def _cells(u, edges):
    side = (u > 0).astype(np.int8); a = np.abs(u)
    lev = np.where(side == 1, np.searchsorted(edges[1], a, side="right"), np.searchsorted(edges[0], a, side="right"))
    return side, lev.astype(np.int16)


def build(kind, k, u, p, sep=None, pos=None, extra=None):
    """Fit a quantizer on readouts (u, p). kinds:
      udist    uniform in distance: edges j * (sep / 2) / K, both sides (sep = cluster separation, same unit as u)
      upost    uniform in the plain-Gaussian posterior: p = 0.5 (1 - j / K), i.e. |u| = ln((1 - p) / p) / sep
      mi       mutual-information-optimal edges, each side separately
      oneside  mutual-information-optimal edges on the hard-1 side, one cell for hard 0
      comp     one comparator at `pos` above the threshold on the hard-1 side, one cell for hard 0 (k = 1)
      k0       no confidence: one cell per side
    `extra`: optional boolean mask of readouts that form their own overriding level (leakage); they are left
    out of every other cell and get probability 0.4999."""
    K = 2 ** k; u = np.asarray(u, float).ravel(); p = np.asarray(p, float).ravel()
    if extra is not None:
        keep = ~np.asarray(extra).ravel(); u, p = u[keep], p[keep]
    a = np.abs(u); s1 = u > 0
    if kind == "udist": e = np.arange(1, K) * (sep / 2) / K; edges = [e, e]
    elif kind == "upost":
        pj = 0.5 * (1 - np.arange(1, K) / K); e = np.log((1 - pj) / pj) / sep; edges = [e, e]
    elif kind == "mi": edges = [mi_edges(a[~s1], p[~s1], K), mi_edges(a[s1], p[s1], K)]
    elif kind == "oneside": edges = [np.zeros(0), mi_edges(a[s1], p[s1], K)]
    elif kind == "comp": edges = [np.zeros(0), np.array([float(pos)])]
    elif kind == "k0": edges = [np.zeros(0), np.zeros(0)]
    else: raise ValueError(kind)
    q = {"kind": kind, "k": k, "edges": [np.asarray(edges[0], float), np.asarray(edges[1], float)], "leak_level": extra is not None}
    side, lev = _cells(u, q["edges"]); q["p"] = []; q["n_fit"] = []
    for s in (0, 1):
        nl = len(q["edges"][s]) + 1; m = side == s
        n = np.bincount(lev[m], minlength=nl).astype(float); sm = np.bincount(lev[m], weights=p[m], minlength=nl)
        fallback = p[m].mean() if m.any() else 0.25
        q["p"].append(np.where(n > 0, sm / np.maximum(n, 1), fallback)); q["n_fit"].append(n)
    return q


def apply(q, u, extra=None):
    """-> (p per readout, side, level). Leak readouts (extra mask) get level -1 and p = 0.4999."""
    sh = np.shape(u); uu = np.asarray(u, float).ravel()
    side, lev = _cells(uu, q["edges"])
    p = np.where(side == 1, q["p"][1][np.minimum(lev, len(q["p"][1]) - 1)], q["p"][0][np.minimum(lev, len(q["p"][0]) - 1)])
    if extra is not None:
        ex = np.asarray(extra).ravel(); p = np.where(ex, 0.4999, p); lev = np.where(ex, -1, lev)
    return p.reshape(sh), side.reshape(sh), lev.reshape(sh)


def model_info(q, u, p, extra=None):
    """Model mutual information (bits per readout) between 'misassigned' and (a) the hard bit plus level,
    (b) the hard bit alone, (c) the full-precision value, on readouts (u, p)."""
    u = np.asarray(u, float).ravel(); p = np.asarray(p, float).ravel()
    pq, side, lev = apply(q, u, extra); pq = pq.ravel(); side = side.ravel()
    H = h2(p.mean())
    hard = sum((side == s).mean() * h2(p[side == s].mean()) for s in (0, 1) if (side == s).any())
    cell = {}
    key = side.astype(np.int64) * 1000 + lev.ravel() + 1
    for kk in np.unique(key):
        m = key == kk; cell[kk] = m.mean() * h2(p[m].mean())
    return {"levels": float(H - sum(cell.values())), "hard_bit_only": float(H - hard), "full_precision": float(H - h2(p).mean())}


def bit_costs(q, side, lev, frame_sizes=(4, 24, 48)):
    """Average bits per readout for readouts with cells (side, lev).
    fixed   : 1 + k.
    entropy : 1 + H(level | hard bit) (hard bit sent raw, level ideally compressed); also the joint entropy.
    sparse  : the hard bit always; per frame of N readouts (one round of N check qubits) a count field of
              ceil(log2(N + 1)) bits, then one record per readout that is not in the most-confident cell of its
              side: address ceil(log2 N) bits + level ceil(log2(L - 1)) bits, L = number of cells on that side
              (a side with one cell never produces a record; with a leak level L counts it)."""
    side = np.asarray(side).ravel(); lev = np.asarray(lev).ravel(); n = len(side); k = q["k"]
    out = {"fixed": 1 + k}
    Hc = 0.0; counts = {}
    for s in (0, 1):
        m = side == s
        if not m.any(): continue
        c = np.bincount(lev[m] + 1, minlength=len(q["p"][s]) + 1).astype(float); counts[s] = c
        pr = c[c > 0] / c.sum(); Hc += m.mean() * float(-(pr * np.log2(pr)).sum())
    j = np.concatenate([counts[s] for s in counts]); pj = j[j > 0] / j.sum()
    out["entropy"] = 1 + Hc; out["entropy_joint_hard_and_level"] = float(-(pj * np.log2(pj)).sum())
    susp = np.zeros(n, bool); lvl_bits = 0
    for s in (0, 1):
        L = len(q["p"][s]) + (1 if q.get("leak_level") else 0)
        if L <= 1: continue
        top = len(q["p"][s]) - 1
        susp |= (side == s) & (lev != top); lvl_bits = max(lvl_bits, int(np.ceil(np.log2(L - 1))) if L > 2 else 0)
    f = float(susp.mean()); out["suspicious_fraction"] = f; out["sparse_level_bits"] = lvl_bits; out["sparse"] = {}
    for N in frame_sizes:
        cnt = int(np.ceil(np.log2(N + 1))); addr = int(np.ceil(np.log2(N)))
        out["sparse"][str(N)] = {"count_bits": cnt, "address_bits": addr, "bits_per_readout": 1 + (cnt + N * f * (addr + lvl_bits)) / N,
                                 "extra_bits_per_readout": (cnt + N * f * (addr + lvl_bits)) / N}
    out["cell_fractions"] = {str(s): (counts[s] / n).tolist() for s in counts}   # index 0 = leak level
    return out
