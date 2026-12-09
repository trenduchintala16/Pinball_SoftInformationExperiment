'''
Phase 5: exact local decoding of one cluster.

LocalDecoder.decode   PyMatching on the full window graph with only the
                      cluster's flags set. Returns the predicted observable
                      flip, the total matching weight and the excursion
                      (largest hop distance from a detector on a matched
                      path to the nearest flag of the cluster).
brute_force           enumerate every way to pair the flags with each
                      other or with the boundary, on precomputed pairwise
                      weighted distances. Its operation count is the cost
                      model of D6.

Why the brute force is exact on this graph: a minimum-weight matching of
a flag set uses, for each pair, a shortest path that avoids the boundary,
or sends flags to the boundary one by one. "Pair via the boundary" is the
same as two boundary matches. Interior edges never flip the observable
(asserted in WindowGraph), so the predicted flip is the parity of the
boundary matches' boundary edges.
'''

import numpy as np

from src.clusters import WindowGraph

BRUTE_MAX = 8        # spec asks for <= 6; 8 is allowed for the cost table


class LocalDecoder:
    def __init__(self, G: WindowGraph):
        self.G = G
        self._z = np.zeros(G.num_detectors, dtype=np.uint8)

    def decode(self, nodes):
        '''Returns (pred, weight, excursion) for the flag set `nodes`.'''
        G = self.G
        dets = G.det_of_node[nodes]
        z = self._z
        z[dets] = 1
        try:
            edges = G.matching.decode_to_edges_array(z)
        finally:
            z[dets] = 0
        pred = 0
        weight = 0.0
        on_path = []
        for u, v in edges:
            if u < 0:
                u, v = v, u
            nu = int(G.node_of_det[u])
            on_path.append(nu)
            if v < 0:
                pred ^= int(G.b_obs[nu])
                weight += float(G.b_weight[nu])
            else:
                nv = int(G.node_of_det[v])
                on_path.append(nv)
                weight += G.edge_w[(nu, nv)]
        if on_path:
            exc = int(G.hop[np.ix_(on_path, nodes)].min(axis=1).max())
        else:
            exc = 0
        return pred, weight, exc

    def decode_cluster(self, c):
        '''Fill c.pred / c.weight / c.excursion (once).'''
        if c.pred is None:
            c.pred, c.weight, c.excursion = self.decode(c.nodes)
        return c

    def pairwise(self, nodes):
        '''(D, B, Bpar) tables the brute force needs for `nodes`.'''
        G = self.G
        return (G.wdist[np.ix_(nodes, nodes)], G.wb[nodes],
                G.wb_par[nodes])


def brute_force(D, B, Bpar):
    '''
    Minimum-weight assignment of k flags, each paired with another flag
    (cost D[i][j]) or with the boundary (cost B[i], observable parity
    Bpar[i]).

    Returns (weight, pred, ops, best_by_parity) where best_by_parity[q] is
    the minimum weight over assignments with predicted flip q (inf if
    none), and ops counts additions plus comparisons performed:
      one addition per partial assignment extended,
      one comparison per complete assignment.
    '''
    k = len(B)
    assert k <= BRUTE_MAX, "brute force limited to small clusters"
    best = [np.inf, np.inf]
    ops = 0

    def rec(free, w, par):
        nonlocal ops
        if not free:
            ops += 1                               # compare with best
            if w < best[par]:
                best[par] = w
            return
        i, rest = free[0], free[1:]
        ops += 1                                   # add boundary cost
        rec(rest, w + B[i], par ^ int(Bpar[i]))
        for t, j in enumerate(rest):
            ops += 1                               # add pair cost
            rec(rest[:t] + rest[t + 1:], w + D[i][j], par)

    rec(tuple(range(k)), 0.0, 0)
    pred = int(best[1] < best[0])
    return min(best), pred, ops, best


def n_assignments(k):
    '''Number of complete assignments = involutions of k elements.'''
    a, b = 1, 1                     # T(0), T(1)
    for n in range(2, k + 1):
        a, b = b, b + (n - 1) * a
    return b if k >= 1 else 1


def brute_ops(k):
    '''Closed-form operation count of brute_force for k flags
    (additions A(k) = 1 + A(k-1) + (k-1)(1 + A(k-2)), plus one comparison
    per complete assignment).'''
    if k == 0:
        return 1
    A = [0, 1]
    for n in range(2, k + 1):
        A.append(1 + A[n - 1] + (n - 1) * (1 + A[n - 2]))
    return A[k] + n_assignments(k)


def table_lookups(k):
    '''Distance-table entries read: k boundary + k(k-1)/2 pairwise.'''
    return k + k * (k - 1) // 2
