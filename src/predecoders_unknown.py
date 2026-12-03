'''
Stage U: unknown-assignment predecoding (definition: docs/unknown_stage.md).

After the standard Pinball stages (and optionally stage R), every ancilla
readout whose confidence-of-misread exceeds `u_threshold` is UNKNOWN.
Stage U searches for the smallest set S of nearby UNKNOWN readouts which,
if misread, makes the whole residual window decompose into disjoint
instances of the Pinball primitives P1-P5. If all minimal explanations
agree on the logical class of the correction, it applies one and clears
the window.

Contents
--------
PatternTables   pattern alphabet P1-P5 built from upstream index
                arithmetic, the decomposition check, and the
                candidate search (shared by stage U, the census oracle and
                the sweeps)
decide()        the decision rule applied to a search result for one
                (u_threshold, k_max, tiebreak) setting
PinballUnknown  the predecoder (subclass of PinballSoftRescue, so stage R
                is available via use_R)

Encoding: a detector site (round r, syndrome index a) is the int
r * num_syn + a. A measurement (ancilla a, measurement round t) is the int
t * num_syn + a; flipping it toggles detectors m and m + num_syn.
'''

from collections import deque
from itertools import combinations
from math import comb

import numpy as np

from src.predecoders_rescue import PinballSoftRescue, build_adjacency

MAX_RESIDUAL_DEFAULT = 8


class Solution:
    __slots__ = ("meas", "size", "minconf", "prodconf", "classes")

    def __init__(self, meas, minconf, prodconf, classes):
        self.meas = meas            # tuple of measurement ints, sorted
        self.size = len(meas)
        self.minconf = minconf      # min confidence over S (inf for S=())
        self.prodconf = prodconf    # product of confidences over S
        self.classes = classes      # {obs_parity: correction qubit tuple}


class SearchResult:
    __slots__ = ("cand", "cand_conf", "solutions", "pruned_checks", "nbad",
                 "k_enum")

    def __init__(self, cand, cand_conf, solutions, pruned_checks, nbad,
                 k_enum):
        self.cand = cand                # measurement ints, sorted (t, a)
        self.cand_conf = cand_conf      # np.ndarray, conf of each candidate
        self.solutions = solutions      # every solution with |S| <= k_enum
        self.pruned_checks = pruned_checks
        self.nbad = nbad
        self.k_enum = k_enum


class Decision:
    __slots__ = ("status", "solution", "correction", "min_size",
                 "n_min_solutions", "n_candidates", "brute_cost")

    def __init__(self, status, solution, correction, min_size,
                 n_min_solutions, n_candidates, brute_cost):
        # status: "none" (no solution), "applied", "ambiguous" (forwarded)
        self.status = status
        self.solution = solution
        self.correction = correction
        self.min_size = min_size
        self.n_min_solutions = n_min_solutions
        self.n_candidates = n_candidates
        self.brute_cost = brute_cost


def brute_cost(n, m, k_max):
    '''Subsets a brute-force increasing-size enumerator examines: all
    sizes 0..min(m, k_max) (m = minimal solution size, None if none).'''
    top = k_max if m is None else min(m, k_max)
    return sum(comb(n, s) for s in range(top + 1))


def decide(result, u, k_max, tiebreak):
    '''
    Apply the docs/unknown_stage.md section-4 rule to a SearchResult for
    one setting. Admissible solutions: every member's conf > u and
    |S| <= k_max. Because candidate sets are nested in u, this equals a
    fresh search at (u, k_max).
    '''
    n_u = int(np.count_nonzero(result.cand_conf > u))
    adm = [s for s in result.solutions
           if s.size <= k_max and s.minconf > u]
    if not adm:
        return Decision("none", None, None, None, 0, n_u,
                        brute_cost(n_u, None, k_max))
    m = min(s.size for s in adm)
    mins = [s for s in adm if s.size == m]
    cost = brute_cost(n_u, m, k_max)
    classes = set()
    for s in mins:
        classes.update(s.classes.keys())
    if len(classes) == 1:
        # all minimal explanations are logically equivalent; apply the
        # most confident one (same correction class either way, but the
        # applied S is then the likeliest true misread set)
        s0 = max(mins, key=lambda s: s.prodconf)
        return Decision("applied", s0, next(iter(s0.classes.values())), m,
                        len(mins), n_u, cost)
    if tiebreak == "confidence":
        best = max(mins, key=lambda s: s.prodconf)
        if len(best.classes) == 1:
            return Decision("applied", best,
                            next(iter(best.classes.values())), m, len(mins),
                            n_u, cost)
    return Decision("ambiguous", None, None, m, len(mins), n_u, cost)


class PatternTables:
    '''
    P1-P5 pattern alphabet for distance d, built from the same index
    arithmetic as the upstream primitives (verified against upstream and
    against the stabilizer syndrome of every correction in
    tests/test_phase3.py).
    '''

    def __init__(self, distance):
        d = distance
        self.d = d
        self.nr = d + 1
        self.nc = (d - 1) // 2
        self.ns = self.nr * self.nc
        nr, nc = self.nr, self.nc
        obsq = set(i * d for i in range(d))  # X observable: left column
        self.obs_qubits = obsq

        def ob(qs):
            return sum(q in obsq for q in qs) % 2

        diag, hook = build_adjacency(d)
        self.p1 = {pair: q for pair, (q,) in diag.items()}

        # P3 spacetime {upper(r-1), lower(r)}: upstream
        # _clear_spacetime_errors, center = lower at round r, neighbor =
        # upper in round r-1
        self.p3 = {}
        for i in range(nr):
            for j in range(nc):
                for trial in range(2):
                    if trial == 0:
                        pri, pci = i - 1, j + 1 - i % 2
                        dri, dci = i - 1, 2 * (j + 1) - i % 2
                    else:
                        pri, pci = i - 1, j - i % 2
                        dri, dci = i - 1, 2 * (j + 1) - i % 2 - 1
                    if not (0 <= pri < nr and 0 <= pci < nc):
                        continue
                    if not (0 <= dri < d and 0 <= dci < d):
                        continue
                    lower = i * nc + j
                    upper = pri * nc + pci
                    self.p3[(upper, lower)] = dri * d + dci

        # P4 hook {c(r-1), a(r)}
        self.p4 = {}
        for pair, qs in hook.items():
            c, a = sorted(pair)  # c has the lower index = upper row
            self.p4[(c, a)] = qs

        # P2 edge ancillas
        self.edge = {}
        for i in range(nr):
            if i % 2 == 1:
                self.edge[i * nc] = (i - 1) * d          # left column
            else:
                self.edge[i * nc + nc - 1] = i * d + d - 1  # right column
        self.edge_info = {a: ((q,), ob((q,))) for a, q in self.edge.items()}

        # partner specs per ancilla: (dr, b, qubits, obsbit)
        self.partners = [[] for _ in range(self.ns)]
        for pair, q in self.p1.items():
            a, b = tuple(pair)
            self.partners[a].append((0, b, (q,), ob((q,))))
            self.partners[b].append((0, a, (q,), ob((q,))))
        for (u, l), q in self.p3.items():
            self.partners[u].append((+1, l, (q,), ob((q,))))
            self.partners[l].append((-1, u, (q,), ob((q,))))
        for (c, a), qs in self.p4.items():
            self.partners[c].append((+1, a, qs, ob(qs)))
            self.partners[a].append((-1, c, qs, ob(qs)))
        for a in range(self.ns):
            self.partners[a].append((+1, a, (), 0))
            self.partners[a].append((-1, a, (), 0))
        for a in range(self.ns):
            keys = [(dr, b) for dr, b, _, _ in self.partners[a]]
            assert len(keys) == len(set(keys)), "ambiguous partner spec"

        # lattice distance on the diagonal-link (shared data qubit) graph
        adj = [[] for _ in range(self.ns)]
        for pair in self.p1:
            a, b = tuple(pair)
            adj[a].append(b)
            adj[b].append(a)
        self.dist = np.full((self.ns, self.ns), 10 ** 6, dtype=np.int64)
        for s in range(self.ns):
            self.dist[s, s] = 0
            dq = deque([s])
            while dq:
                x = dq.popleft()
                for y in adj[x]:
                    if self.dist[s, y] > self.dist[s, x] + 1:
                        self.dist[s, y] = self.dist[s, x] + 1
                        dq.append(y)

        self._nbr_cache = {}
        self._near_cache = {}

    # -- geometry caches ---------------------------------------------------

    def nbrs(self, R):
        '''Per detector int (window of R rounds): tuple of
        (partner_det, qubits, obsbit).'''
        if R not in self._nbr_cache:
            ns = self.ns
            out = []
            for r in range(R):
                for a in range(ns):
                    lst = []
                    for dr, b, qs, obit in self.partners[a]:
                        rr = r + dr
                        if 0 <= rr < R:
                            lst.append((rr * ns + b, qs, obit))
                    out.append(tuple(lst))
            self._nbr_cache[R] = out
        return self._nbr_cache[R]

    def near_measurements(self, locality, R, T):
        '''Per detector int: tuple of measurement ints (t, a) within
        `locality` lattice steps and 1 round (r-2 <= t <= r+1), restricted
        to measurements whose both detectors lie inside the window and
        whose conf row exists (t <= T-1, t+1 <= R-1).'''
        key = (locality, R, T)
        if key not in self._near_cache:
            ns = self.ns
            near_anc = [np.flatnonzero(self.dist[b] <= locality)
                        for b in range(ns)]
            tmax = min(T - 1, R - 2)
            out = []
            for r in range(R):
                ts = range(max(0, r - 2), min(tmax, r + 1) + 1)
                for b in range(ns):
                    out.append(tuple(t * ns + int(a) for t in ts
                                     for a in near_anc[b]))
            self._near_cache[key] = out
        return self._near_cache[key]

    # -- decomposition -----------------------------------------------------

    def decompose(self, flags, R):
        '''
        Enumerate partitions of the detector-int set `flags` into P1-P5
        instances. Returns {obs_parity: correction qubit tuple} with one
        representative per logical class reached (empty dict: no
        decomposition). Stops once both classes are seen.
        '''
        if not flags:
            return {0: ()}
        nb = self.nbrs(R)
        ns = self.ns
        edge = self.edge_info
        for f in flags:
            if (f % ns) in edge:
                continue
            for g, _, _ in nb[f]:
                if g in flags:
                    break
            else:
                return {}
        classes = {}

        def rec(rem, par, qs):
            if not rem:
                if par not in classes:
                    classes[par] = qs
                return len(classes) == 2
            f = min(rem)
            rest = rem - {f}
            e = edge.get(f % ns)
            if e is not None:
                if rec(rest, par ^ e[1], qs + e[0]):
                    return True
            for g, q, obit in nb[f]:
                if g in rest:
                    if rec(rest - {g}, par ^ obit, qs + q):
                        return True
            return False

        rec(frozenset(flags), 0, ())
        return classes

    # -- search ------------------------------------------------------------

    def search_candidates(self, flags, cand, cand_conf, k_enum, R):
        '''
        Exhaustive search over subsets S of the given candidate
        measurements, |S| <= k_enum, that make `flags` decompose. Exact
        bitmask pre-filter (docs/unknown_stage.md section 3). Returns a
        SearchResult with every solution (no early stop across sizes).
        '''
        ns = self.ns
        nb = self.nbrs(R)
        flagset = frozenset(flags)
        edge = self.edge_info

        bad = []
        for f in flags:
            if (f % ns) in edge:
                continue
            if not any(g in flagset for g, _, _ in nb[f]):
                bad.append(f)
        nbad = len(bad)
        reach_sets = [{f} | {g for g, _, _ in nb[f]} for f in bad]

        n = len(cand)
        d0 = [m for m in cand]
        d1 = [m + ns for m in cand]
        reach = []
        for i in range(n):
            mask = 0
            for bi, rs in enumerate(reach_sets):
                if d0[i] in rs or d1[i] in rs:
                    mask |= 1 << bi
            reach.append(mask)
        full = (1 << nbad) - 1
        maxpop = max((bin(x).count("1") for x in reach), default=0)

        sols = []
        checks = 0
        for s in range(0, k_enum + 1):
            if s > n:
                break
            if s * maxpop < nbad:
                continue
            for combo in combinations(range(n), s):
                mask = 0
                for i in combo:
                    mask |= reach[i]
                if mask != full:
                    continue
                checks += 1
                toggled = set(flagset)
                for i in combo:
                    toggled ^= {d0[i], d1[i]}
                cl = self.decompose(toggled, R)
                if cl:
                    confs = [float(cand_conf[i]) for i in combo]
                    sols.append(Solution(
                        tuple(cand[i] for i in combo),
                        min(confs) if confs else float("inf"),
                        float(np.prod(confs)) if confs else 1.0, cl))
        return SearchResult(list(cand), np.asarray(cand_conf, dtype=float),
                            sols, checks, nbad, k_enum)

    def gather_candidates(self, flags, conf, u_min, locality, R):
        '''Candidate measurements (sorted) with conf > u_min near any
        flag, and their confidences.'''
        T = conf.shape[0]
        near = self.near_measurements(locality, R, T)
        pos = set()
        for f in flags:
            pos.update(near[f])
        if not pos:
            return [], np.zeros(0)
        pos = np.fromiter(sorted(pos), dtype=np.int64)
        cvals = conf.ravel()[pos]
        keep = cvals > u_min
        return [int(x) for x in pos[keep]], cvals[keep]

    def search(self, flags, conf, u_min, k_enum, locality, R):
        cand, cconf = self.gather_candidates(flags, conf, u_min, locality, R)
        return self.search_candidates(flags, cand, cconf, k_enum, R)

    def meas_to_site(self, m):
        '''measurement int -> (syndrome_index, meas_round), the
        ground_truth.misread_measurements convention.'''
        t, a = divmod(int(m), self.ns)
        return (a, t)


_TABLE_CACHE = {}


def get_tables(distance):
    if distance not in _TABLE_CACHE:
        _TABLE_CACHE[distance] = PatternTables(distance)
    return _TABLE_CACHE[distance]


class PinballUnknown(PinballSoftRescue):
    '''
    Upstream Pinball [+ stage R] + stage U.

    Parameters:
        distance, batch_size: as upstream
        u_threshold (float): readouts with conf-of-misread > u_threshold
            are UNKNOWN. >= 0.5 disables stage U (bit-for-bit upstream /
            R-only, pytest-verified without a code shortcut).
        k_max (int): largest hypothesis size |S|
        locality (int): lattice-step radius for candidates
        use_R (bool): run stage R (at rescue_threshold) before stage U
        tiebreak ("none" | "confidence"): see docs/unknown_stage.md
        rescue_threshold (float): stage R threshold when use_R
        max_residual (int): windows with more residual flags are
            forwarded without search
    Instrumentation (per decode_batch, reset with reset_log()):
        self.u_log: list with one dict per searched/capped window
    '''

    def __init__(self, distance, batch_size, u_threshold=1.0, k_max=2,
                 locality=2, use_R=False, tiebreak="none",
                 rescue_threshold=0.001, max_residual=MAX_RESIDUAL_DEFAULT):
        super().__init__(distance, batch_size,
                         rescue_threshold=rescue_threshold if use_R else 1.0)
        assert tiebreak in ("none", "confidence")
        self.u_threshold = u_threshold
        self.k_max = k_max
        self.locality = locality
        self.use_R = use_R
        self.tiebreak = tiebreak
        self.max_residual = max_residual
        self.tables = get_tables(distance)
        self._true_misreads = None

    def reset_log(self):
        super().reset_log()
        self.u_log = []

    def set_true_misreads(self, misread_sites):
        '''Optional ground truth (set of (syndrome_index, meas_round)) used
        only for instrumentation (did the applied S match reality).'''
        self._true_misreads = misread_sites

    def decode_batch(self, syndrome_batch):
        corrections, _ = super().decode_batch(syndrome_batch)
        if self._conf is not None:
            self._stage_u(syndrome_batch, corrections)
        return corrections, np.any(syndrome_batch)

    def _stage_u(self, syndrome_batch, corrections):
        R = syndrome_batch.shape[0]
        flags = [int(x) for x in np.flatnonzero(syndrome_batch)]
        if not flags:
            return None
        entry = {"weight": len(flags), "capped": False}
        if len(flags) > self.max_residual:
            entry["capped"] = True
            self.u_log.append(entry)
            return None
        res = self.tables.search(flags, self._conf, self.u_threshold,
                                 self.k_max, self.locality, R)
        dec = decide(res, self.u_threshold, self.k_max, self.tiebreak)
        entry.update(status=dec.status, n_candidates=dec.n_candidates,
                     n_min_solutions=dec.n_min_solutions,
                     size=dec.min_size, brute_cost=dec.brute_cost,
                     pruned_checks=res.pruned_checks)
        if dec.status == "applied":
            for q in dec.correction:
                corrections[q] ^= 1
            syndrome_batch[...] = 0
            S = [self.tables.meas_to_site(m) for m in dec.solution.meas]
            entry["S"] = S
            if self._true_misreads is not None:
                entry["all_true"] = all(s in self._true_misreads for s in S)
        self.u_log.append(entry)
        return dec
