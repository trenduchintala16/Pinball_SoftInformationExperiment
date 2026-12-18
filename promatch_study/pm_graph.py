'''
Phase 10: decoding graphs for the Promatch study.

Only the half of the decoding graph that can flip the logical observable is used (one check type):
  "our"    SI1000 memory-X circuit of the earlier phases (utils.generate_stim_circuit), X-check detectors;
           node index = round * ns + syndrome index, the layout upstream Pinball uses.
  "paper"  stim surface_code:rotated_memory_z with the same uniform noise p on every channel
           (data depolarization before each round, depolarization after every gate, reset flips,
           measurement flips), Z-check detectors; this is the circuit upstream Promatch builds.
  "dump"   the graph written by promatch_study/upstream/driver.cpp from the upstream code itself.

A PGraph holds the neighbour lists, the boundary edges, the all-pairs path table (weight, observable
parity, hop count; paths may pass through the boundary, as in upstream's path table), the 2-bit path groups
of the paper, the computed estimate of Part D2, and a PyMatching object restricted to the same nodes (the
"exact matcher" and the MWPM reference).
'''

import os
import pickle
import sys
from os import path

import numpy as np

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
CACHE = path.join(REPO, "cache", "phase10")


def _fw():
    import numba

    @numba.njit(cache=True, parallel=True)
    def fw(D, P, H):
        n = D.shape[0]
        for k in range(n):
            Dk = D[k]
            Pk = P[k]
            Hk = H[k]
            for i in numba.prange(n):
                dik = D[i, k]
                if dik == np.inf:
                    continue
                pik = P[i, k]
                hik = H[i, k]
                Di = D[i]
                for j in range(n):
                    v = dik + Dk[j]
                    if v < Di[j] - 1e-12:
                        Di[j] = v
                        P[i, j] = pik ^ Pk[j]
                        H[i, j] = hik + Hk[j]
        return D, P, H
    return fw


class PGraph:
    def __init__(self, N, eu, ev, ep, epar, bu, bp, bpar, coords=None, tag=None, path_override=None):
        '''eu, ev: interior edges (each once); ep probabilities; bu: nodes with a boundary edge.'''
        self.N = N
        self.tag = tag
        eu, ev = np.asarray(eu, np.int64), np.asarray(ev, np.int64)
        ep = np.asarray(ep, np.float64)
        epar = np.asarray(epar, np.uint8)
        self.eu, self.ev, self.ep, self.epar = eu, ev, ep, epar
        ew = np.log((1 - ep) / ep)
        self.ew = ew
        self.bw = np.full(N, np.inf)
        self.bp = np.zeros(N)
        self.bpar = np.zeros(N, np.uint8)
        bu = np.asarray(bu, np.int64)
        self.bw[bu] = np.log((1 - np.asarray(bp)) / np.asarray(bp))
        self.bp[bu] = bp
        self.bpar[bu] = bpar
        # CSR, neighbours ascending
        u2 = np.concatenate([eu, ev])
        v2 = np.concatenate([ev, eu])
        order = np.lexsort((v2, u2))
        self.nidx = v2[order].astype(np.int32)
        self.nw = np.concatenate([ew, ew])[order]
        self.np_ = np.concatenate([ep, ep])[order]
        self.npar = np.concatenate([epar, epar])[order]
        self.nptr = np.zeros(N + 1, np.int32)
        np.cumsum(np.bincount(u2, minlength=N), out=self.nptr[1:])
        # upstream vertex feature: mean probability of the incident edges (boundary edge included)
        s = np.bincount(u2, weights=np.concatenate([ep, ep]), minlength=N) + self.bp
        c = np.bincount(u2, minlength=N) + (self.bp > 0)
        self.feat = np.zeros(N + 1)
        self.feat[:N] = s / np.maximum(c, 1)
        self.feat[N] = self.bp[bu].mean() if len(bu) else 0.0
        self.coords = coords
        self.wbar = float(np.median(ew))
        self._paths(path_override)
        self._matching = None
        self._est = None

    # -- path table ---------------------------------------------------------------------------------------
    def _paths(self, override):
        N = self.N
        fn = None
        if self.tag:
            os.makedirs(CACHE, exist_ok=True)
            fn = path.join(CACHE, f"paths_{self.tag}.npz")
        if fn and path.exists(fn):
            z = np.load(fn)
            self.pw, self.ppar, self.phop = z["pw"], z["ppar"], z["phop"]
        else:
            D = np.full((N + 1, N + 1), np.inf)
            P = np.zeros((N + 1, N + 1), np.uint8)
            H = np.zeros((N + 1, N + 1), np.int32)
            np.fill_diagonal(D, 0.0)
            D[self.eu, self.ev] = self.ew
            D[self.ev, self.eu] = self.ew
            P[self.eu, self.ev] = self.epar
            P[self.ev, self.eu] = self.epar
            H[self.eu, self.ev] = 1
            H[self.ev, self.eu] = 1
            b = np.flatnonzero(np.isfinite(self.bw))
            D[b, N] = self.bw[b]
            D[N, b] = self.bw[b]
            P[b, N] = self.bpar[b]
            P[N, b] = self.bpar[b]
            H[b, N] = 1
            H[N, b] = 1
            D, P, H = _fw()(D, P, H)
            self.pw = D.astype(np.float32)
            self.ppar = P
            self.phop = np.minimum(H + 1, 254).astype(np.uint8)   # vertices on the path, like upstream
            if fn:
                tmp = fn + f".{os.getpid()}.tmp.npz"
                np.savez_compressed(tmp, pw=self.pw, ppar=self.ppar, phop=self.phop)
                os.replace(tmp, fn)
        if override is not None:
            self.phop = override["hops"]
            self.up_dist = override["dist"]
        # 2-bit path groups ("Promatch is not sensitive to the exact weight of the paths"): the paper does
        # not give the group limits; here they are 2.5, 3.5 and 4.5 typical edge weights.
        self.thr = self.wbar * np.array([2.5, 3.5, 4.5])
        self.pgroup = np.searchsorted(self.thr, self.pw, side="right").astype(np.uint8)

    def key(self, name):
        if name == "exact":
            return self.pw
        if name == "group":
            return self.pgroup.astype(np.float32)
        if name == "est":
            return self.est_group().astype(np.float32)
        if name == "hop":
            return self.phop.astype(np.float32)
        raise KeyError(name)

    # -- Part D2: computed estimate of the path group -----------------------------------------------------
    def est_group(self):
        '''Path group from (round offset, row/column offsets, distance to the boundary) only.
        direct  = a*S + b*T + c*min(S, T), S = lattice steps between the two checks, T = rounds apart
        to the boundary = e0 + e1 * (lattice steps to the nearest boundary of the right type)
        estimate = min(direct, boundary(u) + boundary(v)); the constants are least-squares fits to the
        true path weights, then the estimate is cut into the same four groups.'''
        if self._est is not None:
            return self._est
        N = self.N
        x, y, t = self.coords[:, 0], self.coords[:, 1], self.coords[:, 2]
        S = np.maximum(np.abs(x[:, None] - x[None, :]), np.abs(y[:, None] - y[None, :])) / 2.0
        T = np.abs(t[:, None] - t[None, :])
        M = np.minimum(S, T)
        # boundary distance in lattice steps: pick the axis along which the true boundary weight varies
        bw_true = self.pw[:N, N].astype(np.float64)
        best = None
        for ax in (x, y):
            hb = np.minimum(ax - ax.min(), ax.max() - ax) / 2.0
            A = np.stack([np.ones(N), hb], axis=1)
            coef, res, *_ = np.linalg.lstsq(A, bw_true, rcond=None)
            err = np.abs(A @ coef - bw_true).mean()
            if best is None or err < best[0]:
                best = (err, hb, coef)
        _, hb, ecoef = best
        estb = ecoef[0] + ecoef[1] * hb
        direct_true = self.pw[:N, :N].astype(np.float64)
        via_b = bw_true[:, None] + bw_true[None, :]
        mask = (direct_true < via_b - 1e-6) & (S + T > 0)
        A = np.stack([S[mask], T[mask], M[mask]], axis=1)
        coef, *_ = np.linalg.lstsq(A, direct_true[mask], rcond=None)
        direct = coef[0] * S + coef[1] * T + coef[2] * M
        est = np.minimum(direct, estb[:, None] + estb[None, :])
        full = np.zeros((N + 1, N + 1))
        full[:N, :N] = est
        full[:N, N] = estb
        full[N, :N] = estb
        self.est_coef = {"a_space": float(coef[0]), "b_time": float(coef[1]), "c_diag": float(coef[2]),
                         "e0": float(ecoef[0]), "e1": float(ecoef[1])}
        self.est_w = full
        self._est = np.searchsorted(self.thr, full, side="right").astype(np.uint8)
        return self._est

    # -- exact matcher / MWPM reference -------------------------------------------------------------------
    @property
    def matching(self):
        if self._matching is None:
            import pymatching
            m = pymatching.Matching()
            for u, v, w, p, par in zip(self.eu, self.ev, self.ew, self.ep, self.epar):
                m.add_edge(int(u), int(v), fault_ids={0} if par else set(), weight=float(w),
                           error_probability=float(p))
            for u in np.flatnonzero(np.isfinite(self.bw)):
                m.add_boundary_edge(int(u), fault_ids={0} if self.bpar[u] else set(),
                                    weight=float(self.bw[u]), error_probability=float(self.bp[u]))
            assert m.num_detectors == self.N, (m.num_detectors, self.N)
            self._matching = m
        return self._matching

    def edge_lookup(self):
        '''dict (u, v) -> (weight, parity) for both orientations.'''
        d = {}
        for u, v, w, par in zip(self.eu, self.ev, self.ew, self.epar):
            d[(int(u), int(v))] = (float(w), int(par))
            d[(int(v), int(u))] = (float(w), int(par))
        return d


# -- construction from stim circuits ----------------------------------------------------------------------

def paper_circuit(d, p, rounds=None):
    import stim
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=rounds or d,
                                  after_clifford_depolarization=p, before_round_data_depolarization=p,
                                  before_measure_flip_probability=p, after_reset_flip_probability=p)


def our_circuit(d, p):
    from src import utils
    return utils.generate_stim_circuit(distance=d, error_rate=p, num_rounds=d)


class Setup:
    '''Graph + sampler for one (regime, d, p).'''

    def __init__(self, regime, d, p):
        import pymatching
        self.regime, self.d, self.p = regime, d, p
        self.circuit = our_circuit(d, p) if regime == "our" else paper_circuit(d, p)
        self.dem = self.circuit.detector_error_model(decompose_errors=True)
        full = pymatching.Matching(self.dem)
        self.full_matching = full
        nd = self.dem.num_detectors
        co = self.circuit.get_detector_coordinates()
        edges = list(full.edges())
        if regime == "our":
            with open(path.join(REPO, "metadata", f"d={d}", "detectors_to_syndromes_map.pkl"), "rb") as f:
                d2s = pickle.load(f)
            self.ns = (d + 1) * ((d - 1) // 2)
            N = (d + 1) * self.ns
            det_of_node = np.zeros(N, np.int64)
            for det, (r, a) in d2s.items():
                det_of_node[r * self.ns + a] = det
            self.d2s = d2s
        else:
            # the component(s) of the graph that hold an observable-flipping edge
            parent = list(range(nd))

            def find(a):
                while parent[a] != a:
                    parent[a] = parent[parent[a]]
                    a = parent[a]
                return a
            for u, v, attr in edges:
                if v is not None:
                    parent[find(u)] = find(v)
            roots = {find(u) for u, v, attr in edges if attr["fault_ids"]}
            det_of_node = np.array([i for i in range(nd) if find(i) in roots], np.int64)
            N = len(det_of_node)
        node_of_det = np.full(nd, -1, np.int64)
        node_of_det[det_of_node] = np.arange(N)
        self.det_of_node, self.node_of_det, self.N = det_of_node, node_of_det, N
        eu, ev, ep, epar, bu, bp, bpar = [], [], [], [], [], [], []
        for u, v, attr in edges:
            nu = node_of_det[u]
            if v is None:
                if nu >= 0:
                    bu.append(nu), bp.append(attr["error_probability"]), bpar.append(1 if attr["fault_ids"] else 0)
                continue
            nv = node_of_det[v]
            assert (nu < 0) == (nv < 0), "edge joins the two check types"
            if nu < 0:
                continue
            eu.append(nu), ev.append(nv), ep.append(attr["error_probability"])
            epar.append(1 if attr["fault_ids"] else 0)
        coords = np.array([co[int(t)][:3] for t in det_of_node], float)
        self.G = PGraph(N, eu, ev, ep, epar, bu, bp, bpar, coords=coords, tag=f"{regime}_d{d}_p{p:.6f}")
        if regime == "our":
            assert np.array_equal(coords[:, 2].astype(int), np.repeat(np.arange(d + 1), self.ns))

    def sampler(self, seed):
        return self.dem.compile_sampler(seed=seed)

    def sample(self, sampler, n, errors=False):
        '''-> (flags bool (n, N), obs uint8 (n,), errs or None)'''
        det, obs, errs = sampler.sample(shots=n, return_errors=errors)
        return det[:, self.det_of_node], obs[:, 0].astype(np.uint8), (errs if errors else None)


_SETUPS = {}


def get_setup(regime, d, p):
    k = (regime, d, p)
    if k not in _SETUPS:
        _SETUPS[k] = Setup(regime, d, p)
    return _SETUPS[k]


def load_upstream_dump(folder):
    '''PGraph from the files written by `pm_driver dump`.'''
    with open(path.join(folder, "graph.txt")) as f:
        N, nobs = map(int, f.readline().split())
        feat = np.zeros(N + 1)
        coords = np.zeros((N, 3))
        eu, ev, ep, epar, bu, bp, bpar = [], [], [], [], [], [], []
        for line in f:
            t = line.split()
            if t[0] == "V":
                i = int(t[1])
                feat[N if i < 0 else i] = float(t[2])
                if i >= 0:
                    coords[i] = [float(t[3]), float(t[4]), float(t[5])]
            else:
                u, v, pr, par = int(t[1]), int(t[2]), float(t[3]), int(t[5])
                if v < 0:
                    bu.append(u), bp.append(pr), bpar.append(par)
                else:
                    eu.append(u), ev.append(v), ep.append(pr), epar.append(par)
    hops = np.fromfile(path.join(folder, "path_hops.u8"), np.uint8).reshape(N + 1, N + 1)
    dist = np.fromfile(path.join(folder, "path_dist.f64"), np.float64).reshape(N + 1, N + 1)
    G = PGraph(N, eu, ev, ep, epar, bu, bp, bpar, coords=coords, tag="dump_" + path.basename(folder),
               path_override={"hops": hops, "dist": dist})
    G.feat = feat        # upstream's own doubles, so that its "feature" test is reproduced bit for bit
    return G
