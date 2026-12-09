'''
Phase 5 mechanisms acting on the residual upstream Pinball leaves behind.

All of them keep Pinball's own corrections and touch only the residual
(docs/cluster_definitions.md):

  PartialForward(g_link, m)  every cluster is forwarded alone with a
                             margin; the room-temperature decoder decodes
                             each one independently.
  LocalDecode(k, g, strict)  every qualifying cluster is decoded locally;
                             if all qualify the window is resolved,
                             otherwise the whole unmodified window is
                             forwarded (all or nothing, like upstream).
  Hybrid(k, g, m)            qualifying clusters are decoded locally, the
                             others are partially forwarded.

ClusterPinball runs unmodified upstream Pinball (and, optionally, stage R
on its residual) and returns a WindowAnalysis that the mechanisms read.
'''

import numpy as np

from src.clusters import WindowGraph, find_clusters, get_graph
from src.local_decoder import LocalDecoder
from src.predecoders import Pinball
from src.predecoders_rescue import PinballSoftRescue

STRICT_MODES = (None, "g", "g/2")


def strict_radius(g, strict):
    '''Locality radius of a strict mode (None = no check).'''
    if strict is None:
        return None
    if strict == "g":
        return g
    if strict == "g/2":
        return g // 2
    raise ValueError(strict)


class WindowAnalysis:
    '''Pinball's result on one window plus lazily computed clusters.'''

    def __init__(self, G, local, corrections, residual_batch):
        self.G = G
        self._local = local
        self.corrections = corrections
        self.residual = residual_batch
        d = G.d
        self.pin = int(np.bitwise_xor.reduce(
            corrections[[i * d for i in range(d)]]))
        self.nodes = G.nodes_of_syndrome(residual_batch)
        self._clusters = {}
        self._joint = None

    @property
    def forwarded_by_baseline(self):
        return len(self.nodes) > 0

    def clusters(self, g_link=2):
        '''Clusters, each already decoded alone.'''
        if g_link not in self._clusters:
            cl = find_clusters(self.G, self.nodes, g_link)
            for c in cl:
                self._local.decode_cluster(c)
            self._clusters[g_link] = cl
        return self._clusters[g_link]

    def independent_pred(self, g_link=2):
        '''Pinball parity xor every cluster's independent decode.'''
        x = self.pin
        for c in self.clusters(g_link):
            x ^= c.pred
        return x

    def joint_pred(self):
        '''Pinball parity xor one MWPM decode of the whole residual.'''
        if self._joint is None:
            if len(self.nodes) == 0:
                self._joint = self.pin
            else:
                z = self.G.detector_vector(self.nodes)
                self._joint = self.pin ^ int(self.G.matching.decode(z)[0])
        return self._joint


class ClusterPinball:
    '''
    Upstream Pinball followed by cluster analysis of its residual.

    analyze(batch)            -> WindowAnalysis of the upstream residual
    analyze(batch, conf=...)  -> (upstream, after stage R) analyses; stage
                                 R is PinballSoftRescue._stage_r applied to
                                 a copy of the upstream residual, which is
                                 exactly what PinballSoftRescue.decode_batch
                                 does (tested).
    '''

    def __init__(self, distance, error_rate, rescue_threshold=0.001,
                 graph=None):
        self.d = distance
        self.G = graph if graph is not None else get_graph(distance,
                                                           error_rate)
        self.local = LocalDecoder(self.G)
        self.pinball = Pinball(distance, distance + 1)
        self.rescuer = PinballSoftRescue(distance, distance + 1,
                                         rescue_threshold=rescue_threshold)

    def analyze(self, syndrome_batch, conf=None):
        batch = np.array(syndrome_batch, dtype=np.uint8, copy=True)
        corr, _ = self.pinball.decode_batch(batch)
        up = WindowAnalysis(self.G, self.local, corr, batch)
        if conf is None:
            return up
        return up, self.rescue(up, conf)

    def rescue(self, up, conf):
        '''WindowAnalysis after stage R on a copy of `up`'s residual.'''
        if not up.forwarded_by_baseline:
            return up
        b2, c2 = up.residual.copy(), up.corrections.copy()
        r = self.rescuer
        if r.rescue_threshold < 0.5 and conf is not None:
            r.set_confidences(conf)
            r.reset_log()
            r._stage_r(b2, c2)
        return WindowAnalysis(self.G, self.local, c2, b2)

    def decode_window(self, syndrome_batch, mechanism):
        '''Convenience: (Outcome, WindowAnalysis) for one mechanism.'''
        wa = self.analyze(syndrome_batch)
        return mechanism.apply(wa), wa


class Outcome:
    '''
    resolved   True if nothing is sent to room temperature
    whole      True if the whole unmodified window is forwarded (then
               `pred` is None and the caller uses full-window MWPM)
    pred       predicted observable flip when not `whole`
    bits       detector bits sent; bits_addr adds the per-region address
    n_local / n_forwarded   clusters decoded locally / forwarded
    violations clusters refused by a strict variant
    '''
    __slots__ = ("resolved", "whole", "pred", "bits", "bits_addr",
                 "n_local", "n_forwarded", "violations")

    def __init__(self, resolved, whole, pred, bits=0, bits_addr=0,
                 n_local=0, n_forwarded=0, violations=0):
        self.resolved, self.whole, self.pred = resolved, whole, pred
        self.bits, self.bits_addr = bits, bits_addr
        self.n_local, self.n_forwarded = n_local, n_forwarded
        self.violations = violations


def _region_cost(G, clusters, m):
    bits = sum(G.region_bits(c.nodes, m) for c in clusters)
    return bits, bits + G.addr_bits * len(clusters)


class PartialForward:
    def __init__(self, g_link=2, m=1):
        self.g_link, self.m = g_link, m

    def apply(self, wa):
        cl = wa.clusters(self.g_link)
        if not cl:
            return Outcome(True, False, wa.pin)
        bits, bits_addr = _region_cost(wa.G, cl, self.m)
        return Outcome(False, False, wa.independent_pred(self.g_link),
                       bits, bits_addr, 0, len(cl))


class LocalDecode:
    def __init__(self, k, g, strict=None, time_edge_rule=True, g_link=2):
        assert strict in STRICT_MODES
        self.k, self.g, self.strict = k, g, strict
        self.time_edge_rule, self.g_link = time_edge_rule, g_link
        self.radius = strict_radius(g, strict)

    def eligible(self, c):
        '''Size and isolation tests (before the strict locality test).'''
        return c.size <= self.k and c.is_isolated(self.g,
                                                  self.time_edge_rule)

    def qualifies(self, c):
        if not self.eligible(c):
            return False
        return self.radius is None or c.excursion <= self.radius

    def apply(self, wa):
        cl = wa.clusters(self.g_link)
        if not cl:
            return Outcome(True, False, wa.pin)
        viol = sum(1 for c in cl
                   if self.eligible(c) and not self.qualifies(c))
        if all(self.qualifies(c) for c in cl):
            return Outcome(True, False, wa.independent_pred(self.g_link),
                           n_local=len(cl))
        N = wa.G.N
        return Outcome(False, True, None, N, N, 0, 0, viol)


class Hybrid:
    def __init__(self, k, g, m, strict=None, time_edge_rule=True,
                 g_link=2):
        self.local = LocalDecode(k, g, strict, time_edge_rule, g_link)
        self.m, self.g_link = m, g_link

    def apply(self, wa):
        cl = wa.clusters(self.g_link)
        if not cl:
            return Outcome(True, False, wa.pin)
        rest = [c for c in cl if not self.local.qualifies(c)]
        bits, bits_addr = _region_cost(wa.G, rest, self.m)
        return Outcome(not rest, False, wa.independent_pred(self.g_link),
                       bits, bits_addr, len(cl) - len(rest), len(rest))


# -- whole-grid evaluation (what the experiments use) ----------------------

def qualify_grid(clusters, KS, GS):
    '''
    Boolean array Q[k, g, strict, te, cluster]: does the cluster qualify
    for LocalDecode(KS[k], GS[g], STRICT_MODES[strict],
    time_edge_rule = (te == 0))? Also returns E (same shape, eligibility
    before the strict test). Equivalent to LocalDecode.qualifies (tested).
    '''
    size = np.array([c.size for c in clusters])
    d_other = np.array([c.d_other for c in clusters])
    t_edge = np.array([c.t_edge for c in clusters])
    exc = np.array([c.excursion for c in clusters])
    K = np.array(KS)[:, None, None, None, None]
    Gv = np.array(GS)
    G_ = Gv[None, :, None, None, None]
    ok_size = size[None, None, None, None, :] <= K
    ok_iso = d_other[None, None, None, None, :] > G_
    interior = t_edge[None, None, None, None, :] >= G_
    te = np.array([True, False])[None, None, None, :, None]
    ok_te = interior | ~te
    E = ok_size & ok_iso & ok_te
    rad = np.stack([np.full(len(Gv), 10 ** 6), Gv, Gv // 2], axis=1)
    ok_loc = exc[None, None, None, None, :] <= rad[None, :, :, None, None]
    E = np.broadcast_to(E, (len(KS), len(GS), len(STRICT_MODES), 2,
                            len(clusters)))
    return E & ok_loc, E
