'''
Forwarded-window census (phase 3, experiment D1).

For a window that upstream Pinball forwards, explain the residual
(post-Pinball) syndrome in terms of the ground-truth sampled errors, and
ask an oracle whether un-flipping the true misreads would make it
decomposable.

Clusters
--------
Ground-truth *items* are (i) misread readouts, i.e. sites hit by an odd
number of PURE_MEAS errors (ground_truth.misread_measurements), with
footprint {a(t), a(t+1)}, and (ii) every other sampled error with a
non-empty X footprint ("data" items; TIMELIKE_BENIGN errors are data
faults and count here). Build a graph whose nodes are items and detector
sites: an item is linked to every detector in its footprint, and every
upstream primitive firing (from the instrumented DetailedPinball log)
links the detectors it consumed together. A *cluster* is a connected
component that contains at least one residual flag. This follows exactly
how upstream reached the residual: a residual flag's error, the partner
flags that upstream consumed by pairing them with other errors' flags,
those errors, and so on. Unrelated, correctly handled errors stay in
their own components.

Cluster classes (lowest-order explanation; M = misread items,
D = data items in the cluster):
    multi_misread          M >= 2
    single_P_plus_misread  M == 1, D == 1, and the cluster's residual is
                           exactly one flag pair with an R1-R5 shape
                           (stage R could resolve it)
    misread_multi          M == 1, D >= 2
    chain2 / chain3plus    M == 0 and some detector is shared by two data
                           items' footprints (a cancelled flag: a chain);
                           D == 2 / D >= 3
    collision              M == 0, D >= 2, no shared detector: the items
                           are linked only through upstream firings that
                           paired a flag of one pattern with a flag of
                           another, so neither pattern's primitive fired
    other                  everything else (M == 1 with D == 0 or a
                           non-R-shaped single pair; D == 1 with no
                           misread, i.e. a single error with a
                           non-primitive footprint)
A window's label is its single cluster's label, or "multi_cluster".

Oracle
------
With ground-truth knowledge of the misread set, search subsets S of the
TRUE misreads (|S| <= 3) whose un-flipping makes the residual decompose
into P1-P5 (PatternTables.search_candidates). Reported:
    restricted:   S drawn from true misreads in stage U's candidate region
                  (locality, +-1 round), windows over the residual-weight
                  cap excluded: the ceiling of stage U with perfect
                  confidence information
    unrestricted: any true misread in the window, no weight cap
For each, the minimal |S| (1, 2, 3 or none) and whether every minimal
explanation lands in the CORRECT logical class (decomposable is not the
same as right).
'''

import numpy as np

from src.ground_truth import PURE_MEAS, ZONLY
from src.predecoders_rescue import PinballSoftRescue
from src.predecoders_unknown import MAX_RESIDUAL_DEFAULT

CLUSTER_CLASSES = ["single_P_plus_misread", "collision", "chain2",
                   "chain3plus", "misread_multi", "multi_misread", "other"]
WINDOW_CLASSES = CLUSTER_CLASSES + ["multi_cluster"]
OTHER_SUBLABELS = ["M1D1_1flag", "M1D1_nonR", "M1D0", "M0D1", "rest"]


class _UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        p = self.p
        p.setdefault(x, x)
        root = x
        while p[root] != root:
            root = p[root]
        while p[x] != root:
            p[x], x = root, p[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


class ForwardedCensus:
    def __init__(self, distance, tables, gt, locality=2,
                 max_residual=MAX_RESIDUAL_DEFAULT, k_oracle=3):
        self.d = distance
        self.tables = tables
        self.gt = gt
        self.ns = tables.ns
        self.locality = locality
        self.max_residual = max_residual
        self.k_oracle = k_oracle
        # geometric R1-R5 matcher: stage R with a veto that always passes
        self._shape = PinballSoftRescue(distance, distance + 1,
                                        rescue_threshold=0.0)

    def _r_shape(self, f1, f2, T):
        ns = self.ns
        self._shape.set_confidences(np.full((T, ns), 0.5))
        m = self._shape._match(divmod(f1, ns), divmod(f2, ns))
        return None if m is None else m[0]

    # -- clusters ----------------------------------------------------------

    def clusters(self, residual_flags, error_ids, misread_sites, firings):
        '''Return list of clusters: dict(flags, misreads, data_eids,
        shared).'''
        ns = self.ns
        gt = self.gt
        uf = _UF()
        items = []  # (kind, key, footprint ints)
        for (a, t) in misread_sites:
            items.append(("M", (a, t), (t * ns + a, (t + 1) * ns + a)))
        for eid in error_ids:
            c = gt.err_class[eid]
            if c == PURE_MEAS or c == ZONLY:
                continue
            fp = tuple(r * ns + a for (r, a) in gt.err_xdets[eid])
            items.append(("D", int(eid), fp))
        for idx, (_, _, fp) in enumerate(items):
            for x in fp:
                uf.union(("i", idx), ("d", x))
        for _, consumed, _ in firings:
            ds = [r * ns + a for (r, a) in consumed]
            for x in ds[1:]:
                uf.union(("d", ds[0]), ("d", x))

        groups = {}
        for f in residual_flags:
            groups.setdefault(uf.find(("d", f)), {"flags": [], "M": [],
                                                  "D": [], "fps": []})
            groups[uf.find(("d", f))]["flags"].append(f)
        for idx, (kind, key, fp) in enumerate(items):
            root = uf.find(("i", idx))
            g = groups.get(root)
            if g is None:
                continue
            g[kind].append(key)
            if kind == "D":
                g["fps"].append(fp)
        out = []
        for g in groups.values():
            seen = {}
            shared = False
            for fp in g["fps"]:
                for x in fp:
                    if x in seen:
                        shared = True
                    seen[x] = 1
            out.append({"flags": sorted(g["flags"]), "misreads": g["M"],
                        "data_eids": g["D"], "shared": shared})
        return out

    @staticmethod
    def other_sublabel(cl):
        '''Finer split of "other" (recorded alongside, not a spec class):
        M1D1_1flag   one misread + one data error, one residual flag (the
                     moved partner flag was consumed by the edge primitive)
        M1D1_nonR    one misread + one data error, residual not one
                     R-shaped pair
        M1D0, M0D1, rest'''
        M, D = len(cl["misreads"]), len(cl["data_eids"])
        if M == 1 and D == 1:
            return "M1D1_1flag" if len(cl["flags"]) == 1 else "M1D1_nonR"
        if M == 1 and D == 0:
            return "M1D0"
        if M == 0 and D == 1:
            return "M0D1"
        return "rest"

    def classify_cluster(self, cl, T):
        M, D = len(cl["misreads"]), len(cl["data_eids"])
        if M >= 2:
            return "multi_misread"
        if M == 1:
            if D == 1 and len(cl["flags"]) == 2:
                if self._r_shape(cl["flags"][0], cl["flags"][1], T):
                    return "single_P_plus_misread"
                return "other"
            if D >= 2:
                return "misread_multi"
            return "other"
        if D >= 2:
            if cl["shared"]:
                return "chain2" if D == 2 else "chain3plus"
            return "collision"
        return "other"

    # -- oracle ------------------------------------------------------------

    def oracle(self, flags, misread_sites, R, T, restricted, true_class):
        '''Minimal |S| over subsets of true misreads (<= k_oracle) that
        make the residual decompose; whether all minimal explanations are
        in the true logical class. Returns (min_size or None, correct).'''
        ns = self.ns
        tmax = min(T - 1, R - 2)
        cand = sorted(t * ns + a for (a, t) in misread_sites
                      if 0 <= t <= tmax)
        if restricted:
            if len(flags) > self.max_residual:
                return None, False
            near = self.tables.near_measurements(self.locality, R, T)
            region = set()
            for f in flags:
                region.update(near[f])
            cand = [m for m in cand if m in region]
        res = self.tables.search_candidates(flags, cand,
                                            np.full(len(cand), 0.5),
                                            self.k_oracle, R)
        if not res.solutions:
            return None, False
        m = min(s.size for s in res.solutions)
        classes = set()
        for s in res.solutions:
            if s.size == m:
                classes.update(s.classes.keys())
        return m, classes == {true_class}

    def oracle_all(self, flags, misread_sites, R, T, true_class):
        '''Un-flip ALL true misreads of the window at once.'''
        ns = self.ns
        tmax = min(T - 1, R - 2)
        toggled = set(flags)
        for (a, t) in misread_sites:
            if 0 <= t <= tmax:
                toggled ^= {t * ns + a, (t + 1) * ns + a}
        cl = self.tables.decompose(toggled, R)
        if not cl:
            return False, False
        return True, set(cl.keys()) == {true_class}

    # -- one window --------------------------------------------------------

    def window(self, residual, error_ids, misread_sites, firings,
               base_corr, obs_flip):
        '''
        residual: post-upstream window (R x ns), non-empty.
        Returns a dict record for this forwarded window.
        '''
        R = residual.shape[0]
        T = R - 1
        flags = [int(x) for x in np.flatnonzero(residual)]
        base_par = int(np.bitwise_xor.reduce(
            base_corr[[i * self.d for i in range(self.d)]]))
        true_class = int(obs_flip) ^ base_par

        cls = self.clusters(flags, error_ids, misread_sites, firings)
        labels = [self.classify_cluster(c, T) for c in cls]
        other_sub = [self.other_sublabel(c) for c, l in zip(cls, labels)
                     if l == "other"]
        wlabel = labels[0] if len(labels) == 1 else "multi_cluster"

        o_r = self.oracle(flags, misread_sites, R, T, True, true_class)
        o_u = self.oracle(flags, misread_sites, R, T, False, true_class)
        o_all = self.oracle_all(flags, misread_sites, R, T, true_class)
        size0 = bool(self.tables.decompose(set(flags), R))
        return {"weight": len(flags), "n_clusters": len(cls),
                "cluster_labels": labels, "window_label": wlabel,
                "other_sublabels": other_sub,
                "cluster_weights": [len(c["flags"]) for c in cls],
                "oracle_restricted": o_r, "oracle_unrestricted": o_u,
                "oracle_all": o_all, "size0_decomposes": size0,
                "n_true_misreads": len(misread_sites)}
