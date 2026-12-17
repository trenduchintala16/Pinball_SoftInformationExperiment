"""Pinball-G: Pinball's pairwise clearing rules, derived automatically from a detector error model.

Derivation (see docs/pinball_g.md):
  1. take a decomposed detector error model (DEM) of the circuit;
  2. collect every graph-like component: two-detector edges and one-detector (boundary) edges, with
     the combined probability and the observable flag;
  3. classify each edge by geometry from detector coordinates and the circuit's check adjacency:
     time (same check, consecutive layers), space (adjacent checks, same layer), spacetime (adjacent
     checks, consecutive layers), longer (anything else), boundary;
  4. each edge is one primitive: if both detectors are active, clear both and XOR the edge's
     observable flag into the prediction; a boundary primitive clears one detector;
  5. stage order time -> space -> spacetime -> longer -> boundary; within a class the primitives are
     split into conflict-free groups by greedy edge colouring, most probable first. The colouring is
     done on the round-independent template (check pair, layer offset) so that every round pair
     uses the same hardware stages;
  6. the run is processed as a stream of consecutive layer pairs (prev, curr), exactly as upstream
     Pinball.decode(): time(prev,curr), space(curr), spacetime(prev,curr), longer(curr and
     prev-curr), boundary(prev); after the last pair, boundary(last layer).

Shots are bit-packed along the shot axis, so one primitive group is three bitwise operations on a
(group size, shots/8) uint8 array.
"""
from collections import defaultdict
import numpy as np
import stim

CLASSES = ("time", "space", "spacetime", "longer", "boundary")


# ----------------------------------------------------------------------------- circuit geometry
def detector_layout(circuit):
    """Per detector: check id (x, y) and layer t. Google's detectors carry (x, y, t) of the newest
    measurement first and of the check's previous measurement last; the final layer's first triple is
    a data qubit, so the check is read from the LAST (x, y, t) triple. Stim's generated circuits carry
    a single (x, y, t)."""
    co = circuit.get_detector_coordinates()
    n = circuit.num_detectors
    check, layer = [None] * n, np.zeros(n, int)
    for k in range(n):
        c = co[k]
        layer[k] = int(round(c[2]))
        check[k] = (c[-3], c[-2]) if len(c) >= 6 else (c[0], c[1])
    ts = sorted(set(layer.tolist()))
    remap = {t: i for i, t in enumerate(ts)}
    layer = np.array([remap[t] for t in layer])
    return check, layer


def check_adjacency(circuit):
    """Checks (by coordinate) -> set of data-qubit coordinates they touch with a two-qubit gate.
    Measure qubits are those measured more than once (or, for 1-round circuits, measured before the
    final measurement layer)."""
    qc = {q: tuple(c[:2]) for q, c in circuit.get_final_qubit_coordinates().items()}
    flat = circuit.flattened()
    meas_layers = [[t.value for t in i.targets_copy()] for i in flat if i.name in ("M", "MR", "MX", "MRX", "MZ")]
    measure_q = set(q for layer in meas_layers[:-1] for q in layer) if len(meas_layers) > 1 else set()
    if not measure_q:
        raise ValueError("cannot identify measure qubits")
    touch = defaultdict(set)
    for i in flat:
        if i.name in ("CZ", "CX", "CNOT", "CY", "ISWAP", "XCX", "ZCX", "ZCZ"):
            t = i.targets_copy()
            for a, b in zip(t[::2], t[1::2]):
                if not (a.is_qubit_target and b.is_qubit_target): continue
                a, b = a.value, b.value
                if a in measure_q and b not in measure_q: touch[qc[a]].add(qc[b])
                elif b in measure_q and a not in measure_q: touch[qc[b]].add(qc[a])
    return dict(touch)


# ----------------------------------------------------------------------------- DEM -> edges
def graphlike_edges(dem):
    """Every graph-like component of the DEM. Returns dict key -> {"p": combined probability,
    "obs": 0/1 flag, "p_by_flag": {0: p, 1: p}} where key is (a,) for boundary or (a, b), a < b.
    Also returns counts of components with more than two detectors (skipped) and of detector-free
    components."""
    acc = defaultdict(lambda: {0: 0.0, 1: 0.0})
    n_hyper = 0; n_obs_only = 0
    for inst in dem.flattened():
        if inst.type != "error": continue
        p = inst.args_copy()[0]
        comp_d, comp_o = [], 0
        comps = []
        for t in inst.targets_copy():
            if t.is_separator():
                comps.append((tuple(sorted(comp_d)), comp_o)); comp_d, comp_o = [], 0
            elif t.is_relative_detector_id(): comp_d.append(t.val)
            elif t.is_logical_observable_id(): comp_o ^= 1
        comps.append((tuple(sorted(comp_d)), comp_o))
        for dets, o in comps:
            if len(dets) == 0: n_obs_only += 1; continue
            if len(dets) > 2: n_hyper += 1; continue
            q = acc[dets][o]
            acc[dets][o] = q * (1 - p) + p * (1 - q)
    edges = {}
    for k, v in acc.items():
        o = int(v[1] > v[0])
        edges[k] = {"p": v[0] * (1 - v[1]) + v[1] * (1 - v[0]), "obs": o, "p_by_flag": dict(v)}
    return edges, {"hyper_components_skipped": n_hyper, "detector_free_components": n_obs_only}


def components(n_det, edges):
    """Connected components of the detector graph; returns (label per detector, set of labels that
    contain an observable-flipping edge)."""
    parent = list(range(n_det))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for k in edges:
        if len(k) == 2: parent[find(k[0])] = find(k[1])
    lab = np.array([find(i) for i in range(n_det)])
    obs_labs = set(int(lab[k[0]]) for k, e in edges.items() if e["p_by_flag"][1] > 0)
    return lab, obs_labs


def greedy_colour(items):
    """items: list of (key, endpoints tuple, weight). Greedy edge colouring, heaviest first.
    Returns dict key -> colour."""
    used = defaultdict(set); out = {}
    for key, ends, _ in sorted(items, key=lambda x: (-x[2], str(x[0]))):
        c = 0
        while any(c in used[e] for e in ends): c += 1
        out[key] = c
        for e in ends: used[e].add(c)
    return out


class PinballG:
    """Rules for one circuit. convention: 'obs' = only detectors in the component(s) connected to the
    logical observable (the Pinball paper's single-error-type convention); 'all' = every detector."""

    def __init__(self, circuit, dem, convention="obs", min_p=0.0):
        self.n_det = circuit.num_detectors
        self.check, self.layer = detector_layout(circuit)
        self.n_layers = int(self.layer.max()) + 1
        touch = check_adjacency(circuit)
        self.touch = touch
        edges, self.dem_info = graphlike_edges(dem)
        lab, obs_labs = components(self.n_det, edges)
        self.in_obs = np.isin(lab, list(obs_labs))
        self.use = self.in_obs.copy() if convention == "obs" else np.ones(self.n_det, bool)
        self.convention = convention
        adj = lambda a, b: len(touch.get(a, set()) & touch.get(b, set())) > 0
        # ---- classify
        prims = []      # dict(cls, sub, dets, obs, p, tkey, ends)
        self.dropped = defaultdict(lambda: [0, 0.0])
        for k, e in edges.items():
            if not all(self.use[x] for x in k): continue
            if e["p"] < min_p: self.dropped["below_min_p"][0] += 1; self.dropped["below_min_p"][1] += e["p"]; continue
            if len(k) == 1:
                a = k[0]
                prims.append(dict(cls="boundary", sub="boundary", dets=k, obs=e["obs"], p=e["p"], step=None,
                                  tkey=("b", self.check[a]), ends=()))
                continue
            a, b = sorted(k, key=lambda x: (self.layer[x], x))
            ca, cb, dt = self.check[a], self.check[b], int(self.layer[b] - self.layer[a])
            if dt > 1:
                self.dropped[f"span_{dt}_layers"][0] += 1; self.dropped[f"span_{dt}_layers"][1] += e["p"]; continue
            same = ca == cb
            if same and dt == 1: cls = sub = "time"
            elif not same and adj(ca, cb) and dt == 0: cls = sub = "space"
            elif not same and adj(ca, cb) and dt == 1: cls = sub = "spacetime"
            else:
                cls = "longer"; sub = f"longer_nonadjacent_dt{dt}"
            # template key: orientation matters for dt = 1 (older check first)
            tkey = (cls, ca, cb, dt) if dt == 1 else (cls,) + tuple(sorted([ca, cb])) + (0,)
            ends = (("p", ca), ("c", cb)) if dt == 1 else (("c", ca), ("c", cb))
            prims.append(dict(cls=cls, sub=sub, dets=(a, b), obs=e["obs"], p=e["p"], step=int(self.layer[b]),
                              tkey=tkey, ends=ends))
        self.prims = prims
        # ---- colour templates per class (weight = max probability over rounds)
        self.n_stages = {}
        colour = {}
        for cls in ("time", "space", "spacetime", "longer"):
            tw = {}
            for pr in prims:
                if pr["cls"] == cls:
                    w, ends = tw.get(pr["tkey"], (0.0, pr["ends"]))
                    tw[pr["tkey"]] = (max(w, pr["p"]), ends)
            col = greedy_colour([(k, v[1], v[0]) for k, v in tw.items()])
            colour.update(col)
            self.n_stages[cls] = (max(col.values()) + 1) if col else 0
        self.n_stages["boundary"] = 1 if any(pr["cls"] == "boundary" for pr in prims) else 0
        self.total_stages = int(sum(self.n_stages.values()))
        # ---- per-step programme: list over layers t of list of groups (A, B, F)
        grp = defaultdict(list)
        for pr in prims:
            if pr["cls"] == "boundary": continue
            grp[(pr["step"], CLASSES.index(pr["cls"]), colour[pr["tkey"]])].append(pr)
        self.steps = [[] for _ in range(self.n_layers)]
        for (t, ci, col) in sorted(grp):
            g = grp[(t, ci, col)]
            A = np.array([p["dets"][0] for p in g]); B = np.array([p["dets"][1] for p in g])
            assert len(set(A.tolist()) | set(B.tolist())) == 2 * len(g), "conflict inside a stage"
            self.steps[t].append((A, B, np.array([p["obs"] for p in g], bool)))
        self.bnd = [None] * self.n_layers
        bg = defaultdict(list)
        for p in prims:
            if p["cls"] == "boundary": bg[int(self.layer[p["dets"][0]])].append(p)
        for t, g in bg.items():
            self.bnd[t] = (np.array([p["dets"][0] for p in g]), np.array([p["obs"] for p in g], bool))

    # ------------------------------------------------------------------ description
    def summary(self):
        by = defaultdict(lambda: {"n_primitives": 0, "n_templates": set(), "p_sum": 0.0, "n_obs_flipping": 0})
        for pr in self.prims:
            b = by[pr["sub"]]; b["n_primitives"] += 1; b["n_templates"].add(pr["tkey"]); b["p_sum"] += pr["p"]; b["n_obs_flipping"] += pr["obs"]
        out = {k: {"n_primitives": v["n_primitives"], "n_templates": len(v["n_templates"]), "p_sum": v["p_sum"],
                   "n_obs_flipping": v["n_obs_flipping"]} for k, v in by.items()}
        return {"convention": self.convention, "n_detectors": int(self.n_det), "n_detectors_used": int(self.use.sum()),
                "n_layers": self.n_layers, "classes": out, "stages": dict(self.n_stages), "total_stages": self.total_stages,
                "dropped": {k: {"n": v[0], "p_sum": v[1]} for k, v in self.dropped.items()}, "dem": self.dem_info}

    # ------------------------------------------------------------------ run
    def run(self, det):
        """det: (shots, n_det) bool. Returns (prediction (shots,) bool, residual (shots, n_det) bool).
        Detectors outside the convention are zeroed in the residual (they are ignored, not resolved)."""
        shots = det.shape[0]
        S = np.packbits(np.ascontiguousarray(det.T), axis=1)      # (n_det, nbytes)
        S[~self.use] = 0
        pred = np.zeros(S.shape[1], np.uint8)
        for t in range(self.n_layers):
            for A, B, F in self.steps[t]:
                m = S[A] & S[B]
                S[A] ^= m; S[B] ^= m
                if F.any(): pred ^= np.bitwise_xor.reduce(m[F], axis=0)
            tb = t - 1
            if tb >= 0 and self.bnd[tb] is not None: self._boundary(S, pred, tb)
        if self.bnd[self.n_layers - 1] is not None: self._boundary(S, pred, self.n_layers - 1)
        res = np.unpackbits(S, axis=1, count=shots).T.astype(bool)
        return np.unpackbits(pred, count=shots).astype(bool), res

    def _boundary(self, S, pred, t):
        A, F = self.bnd[t]
        m = S[A].copy(); S[A] = 0
        if F.any(): pred ^= np.bitwise_xor.reduce(m[F], axis=0)

    # ------------------------------------------------------------------ blocks
    def block_of_layer(self, d, rounds):
        """Layer -> block index. Blocks are consecutive groups of d rounds; the final data-measurement
        layer (layer index == rounds) belongs to the block of the last round."""
        lay = np.minimum(np.arange(self.n_layers), max(rounds - 1, 0))
        return lay // d

    def blocks_unresolved(self, res, d, rounds):
        """(shots, n_blocks) bool: any residual flag in the block's layers."""
        bl = self.block_of_layer(d, rounds)[self.layer]
        nb = int(bl.max()) + 1
        out = np.zeros((res.shape[0], nb), bool)
        for b in range(nb):
            out[:, b] = res[:, bl == b].any(1)
        return out
