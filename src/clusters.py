'''
Phase 5: residual-flag clusters on the X-detector matching graph.

Every definition here is specified, with its limitation, in
docs/cluster_definitions.md (written before this file).

WindowGraph   geometry of one d-round window: hop distances, boundary
              distances, weighted distances, the PyMatching object.
find_clusters connected components of residual flags under hop <= g_link,
              with the per-cluster statistics used by D1-D6.
'''

import os
import pickle
from os import path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path

from src import utils

_REPO = path.abspath(path.join(path.dirname(__file__), ".."))
_CACHE = path.join(_REPO, "cache", "phase5")
NONE_DIST = 255          # "no other cluster" / unreachable


def address_bits(d):
    '''Per-region address overhead: 2*ceil(log2 d) + ceil(log2(d+1)).'''
    return 2 * int(np.ceil(np.log2(d))) + int(np.ceil(np.log2(d + 1)))


def _atomic_save(fn, **arrays):
    os.makedirs(path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp.{os.getpid()}.npz"
    np.savez_compressed(tmp, **arrays)
    os.replace(tmp, fn)


class WindowGraph:
    '''
    X-detector matching graph of one standard window (d rounds, d+1
    detector rounds) at physical error rate p.

    Node index n = round * ns + syndrome_index.

    Attributes:
        hop     (N, N) uint8  hop distance, boundary node excluded
        hop_b   (N,)   uint8  hop distance to the spatial boundary
        wdist   (N, N) float64 weighted distance, boundary excluded
        wb      (N,)   float64 weighted distance to the boundary
        wb_par  (N,)   uint8  observable parity of that boundary path
        det_of_node, node_of_det   node <-> DEM detector id
        rnd, xs, ys   per-node round and stim spatial coordinates
        matching      pymatching.Matching of the full DEM
    '''

    def __init__(self, distance, error_rate, use_cache=True):
        import pymatching
        d = distance
        self.d, self.p = d, error_rate
        self.R = d + 1
        self.ns = (d + 1) * ((d - 1) // 2)
        self.N = self.R * self.ns
        self.addr_bits = address_bits(d)

        circ = utils.generate_stim_circuit(d, error_rate, d)
        self.dem = circ.detector_error_model(decompose_errors=True)
        self.matching = pymatching.Matching(self.dem)
        self.num_detectors = self.dem.num_detectors
        with open(path.join(_REPO, "metadata", f"d={d}",
                            "detectors_to_syndromes_map.pkl"), "rb") as f:
            d2s = pickle.load(f)
        assert len(d2s) == self.N
        self.det_of_node = np.zeros(self.N, dtype=np.int64)
        self.node_of_det = np.full(self.num_detectors, -1, dtype=np.int64)
        for det, (r, a) in d2s.items():
            n = r * self.ns + a
            self.det_of_node[n] = det
            self.node_of_det[det] = n
        co = circ.get_detector_coordinates()
        self.rnd = np.repeat(np.arange(self.R), self.ns)
        self.xs = np.array([co[int(t)][0] for t in self.det_of_node])
        self.ys = np.array([co[int(t)][1] for t in self.det_of_node])
        assert np.array_equal(
            np.array([int(co[int(t)][2]) for t in self.det_of_node]),
            self.rnd)

        # -- edges of the X half ------------------------------------------
        iu, iv, iw = [], [], []
        self.b_weight = np.full(self.N, np.inf)
        self.b_obs = np.zeros(self.N, dtype=np.uint8)
        self.edge_w = {}
        for u, v, attr in self.matching.edges():
            nu = self.node_of_det[u]
            nv = self.node_of_det[v] if v is not None else -1
            if v is None:
                if nu < 0:
                    continue
                self.b_weight[nu] = attr["weight"]
                self.b_obs[nu] = 1 if attr["fault_ids"] else 0
                continue
            assert (nu < 0) == (nv < 0), "edge joins X and Z detectors"
            if nu < 0:
                continue
            assert not attr["fault_ids"], \
                "interior edge flips the observable"
            assert attr["weight"] >= 0
            iu.append(nu), iv.append(nv), iw.append(attr["weight"])
            self.edge_w[(int(nu), int(nv))] = attr["weight"]
            self.edge_w[(int(nv), int(nu))] = attr["weight"]
        self.n_edges = len(iu)
        self.has_b = np.isfinite(self.b_weight)

        hop_fn = path.join(_CACHE, f"hop_d={d}.npz")
        w_fn = path.join(_CACHE, f"wdist_d={d}_p={error_rate:.6f}.npz")
        if use_cache and path.exists(hop_fn):
            z = np.load(hop_fn)
            self.hop, self.hop_b = z["hop"], z["hop_b"]
        else:
            self.hop, self.hop_b = self._build_hop(iu, iv)
            if use_cache:
                _atomic_save(hop_fn, hop=self.hop, hop_b=self.hop_b)
        if use_cache and path.exists(w_fn):
            z = np.load(w_fn)
            self.wdist, self.wb, self.wb_par = (z["wdist"], z["wb"],
                                                z["wb_par"])
        else:
            self.wdist, self.wb, self.wb_par = self._build_weighted(
                iu, iv, iw)
            if use_cache:
                _atomic_save(w_fn, wdist=self.wdist, wb=self.wb,
                             wb_par=self.wb_par)
        assert self.hop.shape == (self.N, self.N)
        self._ball = {}

    # -- construction -----------------------------------------------------

    def _build_hop(self, iu, iv):
        N = self.N
        g = csr_matrix((np.ones(len(iu)), (iu, iv)), shape=(N, N))
        h = shortest_path(g, method="D", directed=False, unweighted=True)
        assert np.all(np.isfinite(h)), "X matching graph is disconnected"
        assert h.max() < NONE_DIST
        hop = h.astype(np.uint8)
        bn = np.flatnonzero(self.has_b)
        hop_b = (hop[:, bn].min(axis=1) + 1).astype(np.uint8)
        return hop, hop_b

    def _build_weighted(self, iu, iv, iw):
        N = self.N
        # tiny floor keeps zero-weight edges from being dropped as
        # "no edge" by the sparse representation
        w = np.maximum(np.array(iw, dtype=np.float64), 1e-12)
        g = csr_matrix((w, (iu, iv)), shape=(N, N))
        wd = shortest_path(g, method="D", directed=False)
        bn = np.flatnonzero(self.has_b)
        via = wd[:, bn] + self.b_weight[bn][None, :]
        k = via.argmin(axis=1)
        wb = via[np.arange(N), k]
        wb_par = self.b_obs[bn[k]]
        return wd, wb, wb_par.astype(np.uint8)

    # -- helpers ------------------------------------------------------------

    def ball(self, m):
        '''(N, N) bool: ball(m)[u, v] = hop(u, v) <= m.'''
        if m not in self._ball:
            self._ball[m] = self.hop <= m
        return self._ball[m]

    def nodes_of_syndrome(self, syndrome_batch):
        '''Residual node indices of a (R, ns) syndrome batch.'''
        return np.flatnonzero(np.asarray(syndrome_batch).reshape(-1))

    def detector_vector(self, nodes):
        z = np.zeros(self.num_detectors, dtype=np.uint8)
        z[self.det_of_node[nodes]] = 1
        return z

    def region_bits(self, nodes, m):
        '''Number of X detectors within hop m of any of `nodes`.'''
        if m == 0:
            return len(nodes)
        return int(np.count_nonzero(self.ball(m)[nodes].any(axis=0)))


_GRAPHS = {}


def get_graph(d, p):
    if (d, p) not in _GRAPHS:
        _GRAPHS[(d, p)] = WindowGraph(d, p)
    return _GRAPHS[(d, p)]


class Cluster:
    '''One cluster of residual flags and its statistics.'''
    __slots__ = ("nodes", "size", "t_min", "t_max", "t_extent", "s_extent",
                 "diameter", "d_other", "d_bdry", "t_edge",
                 "pred", "weight", "excursion")

    def __init__(self, G, nodes, d_other):
        self.nodes = nodes
        self.size = len(nodes)
        r = G.rnd[nodes]
        self.t_min, self.t_max = int(r.min()), int(r.max())
        self.t_extent = self.t_max - self.t_min
        x, y = G.xs[nodes], G.ys[nodes]
        self.s_extent = int(round(max(x.max() - x.min(),
                                      y.max() - y.min()) / 2))
        self.diameter = (int(G.hop[np.ix_(nodes, nodes)].max())
                         if self.size > 1 else 0)
        self.d_other = int(d_other)
        self.d_bdry = int(G.hop_b[nodes].min())
        self.t_edge = min(self.t_min, G.d - self.t_max)
        self.pred = self.weight = self.excursion = None   # local decode

    # the three tests of docs/cluster_definitions.md
    def is_time_edge(self, g):
        return self.t_edge < g

    def near_boundary(self, g):
        return self.d_bdry <= g

    def is_isolated(self, g, time_edge_rule=True):
        if self.d_other <= g:
            return False
        return not (time_edge_rule and self.t_edge < g)


def cluster_labels(G, nodes, g_link):
    '''Component label per flag under hop <= g_link.'''
    f = len(nodes)
    if f == 1:
        return np.zeros(1, dtype=np.int64), 1
    sub = G.hop[np.ix_(nodes, nodes)]
    ncomp, lab = connected_components(csr_matrix(sub <= g_link),
                                      directed=False)
    return lab, ncomp


def find_clusters(G, nodes, g_link=2):
    '''
    Clusters of the residual flags `nodes` (node indices, any order).
    Returns a list of Cluster, ordered by smallest node index.
    '''
    nodes = np.sort(np.asarray(nodes, dtype=np.int64))
    if len(nodes) == 0:
        return []
    lab, ncomp = cluster_labels(G, nodes, g_link)
    if ncomp == 1:
        return [Cluster(G, nodes, NONE_DIST)]
    sub = G.hop[np.ix_(nodes, nodes)]
    out = []
    for c in range(ncomp):
        inside = lab == c
        d_other = sub[np.ix_(inside, ~inside)].min()
        out.append(Cluster(G, nodes[inside], d_other))
    out.sort(key=lambda c: int(c.nodes[0]))
    return out
