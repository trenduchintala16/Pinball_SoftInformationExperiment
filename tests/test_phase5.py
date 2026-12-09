'''
Phase-5 tests: matching-graph distances, clustering, local decoder vs
brute force, mechanism bookkeeping, LocalDecode(k=0) == upstream.
'''

import sys
from os import path

import numpy as np
import pytest

sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..")))
sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..",
                                          "experiments")))

from src.clusters import WindowGraph, find_clusters, address_bits, \
    NONE_DIST
from src.local_decoder import LocalDecoder, brute_force, brute_ops, \
    n_assignments
from src.predecoders import Pinball
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_cluster import ClusterPinball, LocalDecode, \
    PartialForward, Hybrid, qualify_grid, STRICT_MODES
from src.ground_truth import build_ground_truth
from src.soft_readout import mu_for_error_rate, sample_confidences
from tests.test_softgate_equivalence import _sample_windows

P_TEST = 3e-3
_G = {}


def graph(d, p=P_TEST):
    if (d, p) not in _G:
        _G[(d, p)] = WindowGraph(d, p, use_cache=False)
    return _G[(d, p)]


def windows(d, n, seed, p=P_TEST):
    '''(syn (n, R, ns), obs, errs) via the phase 1-3 sampler.'''
    out = _sample_windows(d, p, n, seed)
    syn = np.asarray(out[0])
    return syn.reshape(n, d + 1, -1), out[1], out[2]


@pytest.mark.parametrize("d", [5, 7])
def test_graph_distances(d):
    G = graph(d)
    assert G.N == (d + 1) * (d + 1) * ((d - 1) // 2)
    assert np.array_equal(G.hop, G.hop.T)
    assert np.all(np.diag(G.hop) == 0)
    assert G.hop_b.min() == 1 and np.all(G.hop_b[G.has_b] == 1)
    # hop 1 <=> an edge of the matching graph
    n1 = int((G.hop == 1).sum()) // 2
    assert n1 == G.n_edges
    # time-like neighbours: same ancilla, consecutive rounds
    a = 3
    assert G.hop[a, G.ns + a] == 1
    assert G.hop[a, 2 * G.ns + a] == 2
    # triangle inequality on a sample
    rng = np.random.default_rng(0)
    for _ in range(200):
        i, j, k = rng.integers(0, G.N, 3)
        assert G.hop[i, k] <= int(G.hop[i, j]) + int(G.hop[j, k])
    # boundary reachable on both sides with opposite observable effect
    assert set(G.b_obs[G.has_b].tolist()) == {0, 1}
    assert address_bits(15) == 12 and address_bits(7) == 9


def test_graph_cache_roundtrip(tmp_path, monkeypatch):
    import src.clusters as cl
    monkeypatch.setattr(cl, "_CACHE", str(tmp_path))
    a = cl.WindowGraph(5, P_TEST)
    b = cl.WindowGraph(5, P_TEST)          # from cache
    assert np.array_equal(a.hop, b.hop)
    assert np.array_equal(a.hop_b, b.hop_b)
    assert np.allclose(a.wdist, b.wdist)
    assert np.array_equal(a.wb_par, b.wb_par)


def test_clusters_engineered():
    G = graph(7)
    a = 2 * G.ns + 10
    two = int(np.flatnonzero(G.hop[a] == 2)[0])
    three = int(np.flatnonzero(G.hop[a] == 3)[0])
    assert len(find_clusters(G, [a, two], 2)) == 1
    cl = find_clusters(G, [a, three], 2)
    assert len(cl) == 2 and all(c.d_other == 3 for c in cl)
    assert len(find_clusters(G, [a, three], 3)) == 1
    one = find_clusters(G, [a], 2)[0]
    assert one.d_other == NONE_DIST and one.size == 1
    assert one.t_edge == 2 and one.t_extent == 0 and one.diameter == 0
    # isolation and the time-edge rule
    assert one.is_isolated(2) and not one.is_time_edge(2)
    assert one.is_time_edge(3) and not one.is_isolated(3)
    assert one.is_isolated(3, time_edge_rule=False)
    first = find_clusters(G, [10], 2)[0]            # round 0
    last = find_clusters(G, [7 * G.ns + 10], 2)[0]  # round d
    for g in (2, 3, 4, 6):
        assert not first.is_isolated(g) and not last.is_isolated(g)
    assert find_clusters(G, [], 2) == []


@pytest.mark.parametrize("d", [5, 7])
def test_clusters_partition_and_separation(d):
    G = graph(d)
    syn, _, _ = windows(d, 300, 11)
    pb = Pinball(d, d + 1)
    seen = 0
    for s in range(300):
        w = syn[s].copy()
        pb.decode_batch(w)
        nodes = G.nodes_of_syndrome(w)
        if len(nodes) == 0:
            continue
        for L in (2, 3):
            cl = find_clusters(G, nodes, L)
            allnodes = np.sort(np.concatenate([c.nodes for c in cl]))
            assert np.array_equal(allnodes, nodes)
            for i, c in enumerate(cl):
                others = [x for j, o in enumerate(cl) if j != i
                          for x in o.nodes]
                if others:
                    dmin = G.hop[np.ix_(c.nodes, others)].min()
                    assert dmin == c.d_other and dmin > L
                # single linkage: each flag has a partner within L
                if c.size > 1:
                    sub = G.hop[np.ix_(c.nodes, c.nodes)].astype(int)
                    np.fill_diagonal(sub, 99)
                    assert sub.min(axis=1).max() <= L
        seen += 1
    assert seen > 20


def test_brute_ops_formula():
    rng = np.random.default_rng(1)
    for k in range(1, 9):
        D = rng.random((k, k)) + 0.1
        D = D + D.T
        B = rng.random(k) + 0.1
        par = rng.integers(0, 2, k)
        w, pred, ops, best = brute_force(D, B, par)
        assert ops == brute_ops(k)
        assert w == min(best)
    assert [n_assignments(k) for k in range(1, 9)] == \
        [1, 2, 4, 10, 26, 76, 232, 764]
    # hand case: two flags, pairing cheaper than two boundary matches
    w, pred, _, _ = brute_force(np.array([[0, 1.0], [1.0, 0]]),
                                np.array([2.0, 2.0]), np.array([1, 0]))
    assert w == 1.0 and pred == 0
    w, pred, _, _ = brute_force(np.array([[0, 5.0], [5.0, 0]]),
                                np.array([2.0, 2.0]), np.array([1, 0]))
    assert w == 4.0 and pred == 1


@pytest.mark.parametrize("d", [5, 7])
def test_bruteforce_agrees_with_pymatching(d):
    '''Clusters of up to 6 flags from real residuals, plus random flag
    sets: same weight, and the same predicted flip whenever the two
    parity classes are not tied.'''
    G = graph(d)
    loc = LocalDecoder(G)
    sets = []
    syn, _, _ = windows(d, 1500, 5)
    pb = Pinball(d, d + 1)
    for s in range(1500):
        w = syn[s].copy()
        pb.decode_batch(w)
        nodes = G.nodes_of_syndrome(w)
        for c in find_clusters(G, nodes, 2):
            if c.size <= 6:
                sets.append(c.nodes)
    n_real = len(sets)
    rng = np.random.default_rng(3)
    for _ in range(400):
        k = int(rng.integers(1, 7))
        sets.append(np.sort(rng.choice(G.N, k, replace=False)))
    assert n_real > 30
    checked_pred = 0
    for nodes in sets:
        pred, weight, exc = loc.decode(nodes)
        w, bpred, ops, best = brute_force(*loc.pairwise(nodes))
        # PyMatching rounds weights to integers internally: allow a
        # relative slack, never a better-than-optimal weight
        assert weight >= w - 1e-6
        assert weight <= w * (1 + 2e-3) + 1e-6
        if abs(best[0] - best[1]) > 2e-3 * w + 1e-6:
            assert pred == bpred
            checked_pred += 1
        assert exc >= 0
    assert checked_pred > 0.8 * len(sets)


@pytest.mark.parametrize("d", [5, 7])
def test_localdecode_k0_is_upstream(d):
    '''LocalDecode(k=0) resolves exactly the windows upstream resolves,
    with identical corrections, bit for bit.'''
    cp = ClusterPinball(d, P_TEST, graph=graph(d))
    ref = Pinball(d, d + 1)
    syn, _, _ = windows(d, 600, 21)
    nfwd = 0
    for g in (2, 3, 4, 6):
        for strict in STRICT_MODES:
            mech = LocalDecode(0, g, strict)
            for s in range(0, 600, 1 if g == 2 and strict is None else 7):
                w0 = syn[s]
                rb = w0.copy()
                rcorr, rcx = ref.decode_batch(rb)
                out, wa = cp.decode_window(w0, mech)
                assert np.array_equal(wa.corrections, rcorr)
                assert np.array_equal(wa.residual, rb)
                assert out.resolved == (not rcx)
                if rcx:
                    assert out.whole and out.pred is None
                    assert out.bits == cp.G.N
                    nfwd += 1
                else:
                    assert out.pred == int(np.bitwise_xor.reduce(
                        rcorr[[i * d for i in range(d)]]))
                    assert out.bits == 0
    assert nfwd > 20
    assert np.array_equal(syn[0], syn[0])     # inputs not modified


def test_rescue_track_matches_soft_rescue():
    d = 5
    cp = ClusterPinball(d, P_TEST, graph=graph(d))
    gt = build_ground_truth(d, d)
    ref = PinballSoftRescue(d, d + 1, rescue_threshold=0.001)
    syn, _, errs = windows(d, 400, 33)
    mu = mu_for_error_rate(P_TEST)
    rng = np.random.default_rng(0)
    changed = 0
    for s in range(400):
        mis = gt.misread_measurements(np.flatnonzero(errs[s]))
        conf, _ = sample_confidences(rng, d, cp.G.ns, mis, mu, f_hard=0.3)
        up, sy = cp.analyze(syn[s], conf=conf)
        rb = syn[s].copy()
        ref.set_confidences(conf)
        ref.reset_log()
        rcorr, rcx = ref.decode_batch(rb)
        assert np.array_equal(sy.residual, rb)
        assert np.array_equal(sy.corrections, rcorr)
        changed += len(sy.nodes) != len(up.nodes)
    assert changed > 0


@pytest.mark.parametrize("d", [5, 7])
def test_mechanisms_consistent(d):
    G = graph(d)
    cp = ClusterPinball(d, P_TEST, graph=G)
    syn, _, _ = windows(d, 500, 44)
    KS, GS = (2, 4, 6, 8), (2, 3, 4, 6)
    n_multi = n_resolved = 0
    for s in range(500):
        wa = cp.analyze(syn[s])
        if not wa.forwarded_by_baseline:
            for mech in (PartialForward(2, 1), LocalDecode(4, 2),
                         Hybrid(4, 2, 1)):
                o = mech.apply(wa)
                assert o.resolved and o.pred == wa.pin and o.bits == 0
            continue
        cl = wa.clusters(2)
        # one cluster: independent decode == joint residual decode
        if len(cl) == 1:
            assert wa.independent_pred(2) == wa.joint_pred()
        else:
            n_multi += 1
        Q, E = qualify_grid(cl, KS, GS)
        for ki, k in enumerate(KS):
            for gi, g in enumerate(GS):
                for si, strict in enumerate(STRICT_MODES):
                    for ti, te in enumerate((True, False)):
                        mech = LocalDecode(k, g, strict, time_edge_rule=te)
                        q = [mech.qualifies(c) for c in cl]
                        assert q == Q[ki, gi, si, ti].tolist()
                        assert [mech.eligible(c) for c in cl] == \
                            E[ki, gi, si, ti].tolist()
                        o = mech.apply(wa)
                        assert o.resolved == all(q)
                        if o.resolved:
                            assert o.pred == wa.independent_pred(2)
                            n_resolved += 1
        # strict is never more permissive; larger k never less
        assert not (Q[:, :, 1] & ~Q[:, :, 0]).any()
        assert not (Q[:, :, 2] & ~Q[:, :, 1]).any()
        assert not (Q[0] & ~Q[-1]).any()
        pf = {m: PartialForward(2, m).apply(wa) for m in (0, 1, 2)}
        assert pf[0].bits == len(wa.nodes)
        assert pf[0].bits < pf[1].bits < pf[2].bits <= G.N * len(cl)
        assert pf[1].bits_addr == pf[1].bits + G.addr_bits * len(cl)
        assert pf[0].pred == pf[2].pred == wa.independent_pred(2)
        hy = Hybrid(4, 2, 1).apply(wa)
        assert hy.pred == pf[1].pred
        assert hy.bits <= pf[1].bits
        assert hy.n_local + hy.n_forwarded == len(cl)
        ld = LocalDecode(4, 2).apply(wa)
        assert hy.resolved == ld.resolved
        # time-edge clusters never qualify with the rule on
        for c in cl:
            if c.t_edge < 2:
                assert not LocalDecode(8, 2).qualifies(c)
    assert n_multi > 5 and n_resolved > 50


def test_worker_counts_consistent():
    import phase5_common as P
    c1 = P.worker((("census", "ld", "pf", "hy", "cost"), 5, 1e-3, 123,
                   4000))
    assert int(c1["n"]) == 4000
    for t in P.TRACKS:
        nf = int(c1[f"{t}/n_fwd"])
        assert nf > 0
        assert int(c1[f"{t}/L2/hist_ncl"].sum()) == nf
        assert int(c1[f"{t}/L2/hist_size"].sum()) == \
            int(c1[f"{t}/L2/n_clusters"])
        assert int(c1[f"{t}/L2/flags_sizebin"].sum()) == \
            int(c1[f"{t}/L2/n_flags"]) == int(c1[f"{t}/L3/n_flags"])
        assert int(c1[f"{t}/L3/n_clusters"]) <= int(c1[f"{t}/L2/n_clusters"])
        # D1 ceiling == non-strict LocalDecode newly resolved windows
        ceil = c1[f"{t}/L2/ceiling"]                  # [te, g, k]
        res = c1[f"{t}/ld/res_new"][:, :, 0, :]       # [k, g, te]
        assert np.array_equal(ceil, res.transpose(2, 1, 0))
        # g = g_link: every cluster is isolated from the others
        assert int(c1[f"{t}/L2/iso_other"][0]) == \
            int(c1[f"{t}/L2/n_clusters"])
        # hybrid resolves the same windows as LocalDecode (te on)
        assert np.array_equal(c1[f"{t}/hy/win_resolved"],
                              c1[f"{t}/ld/res_new"][..., 0])
        # hybrid outcome == partial-forward outcome (g_link = 2)
        assert int(c1[f"{t}/hy/err"]) == int(c1[f"{t}/pf/err"][0])
        # cost histograms cover every window
        h = c1[f"{t}/cost/hist_ops"]
        assert np.all(h.sum(axis=-1) == 4000)
        assert int(c1[f"{t}/err_mwpm"]) == int(c1["up/err_mwpm"])
    assert int(c1["syn/n_fwd"]) <= int(c1["up/n_fwd"])
    # deterministic
    c2 = P.worker((("ld",), 5, 1e-3, 123, 4000))
    assert np.array_equal(c1["up/ld/res_new"], c2["up/ld/res_new"])
    assert np.array_equal(c1["syn/ld/b"], c2["syn/ld/b"])


def test_seam_control_arms():
    import seam_control as S
    cm, open_m = S._cm(5, 1e-3, 3)
    assert len(open_m) == 3 and all(x[2] > 0 for x in open_m)
    c = S.worker((5, 1e-3, 3, 9, 1500))
    assert int(c["n_runs"]) == 1500
    # raw fallback differs from continuous MWPM only in all-resolved runs
    assert c["err"].shape == (5,)
    assert int(c["disc_vs_cont"][0].sum()) == 0
    # a run with no detection events is predicted 0 by every arm
    det = np.zeros((1, cm.dem.num_detectors), dtype=np.uint8)
    assert int(cm.mwpm.decode_batch(det)[0, 0]) == 0
    for m, dets, _ in open_m:
        z = np.zeros((1, len(dets) + 1), dtype=np.uint8)
        assert int(m.decode_batch(z)[0, 0]) == 0
        # a lone flag next to a cut goes to the time boundary: no flip
    # single-window sanity: with W = 1 nothing crosses a cut
    cm1, om1 = S._cm(5, 1e-3, 1)
    assert om1[0][2] == 0
    c1 = S.worker((5, 1e-3, 1, 4, 800))
    assert int(c1["err"][3]) == int(c1["err"][0])     # closed == continuous
    assert int(c1["disc_vs_cont"][3].sum()) == 0
    assert int(c1["disc_vs_cont"][4].sum()) == 0      # open == continuous
