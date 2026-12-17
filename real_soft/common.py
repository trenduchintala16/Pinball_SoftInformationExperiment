"""Phase 8 shared helpers: loading groups, measurement ordering, confidence scores, small stats."""
import ast, json, os
import h5py, numpy as np, stim

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "real_soft", "data")
ART = os.path.join(ROOT, "artifacts", "phase8")
PLOTS = os.path.join(ART, "plots")
FILES = {"ff": "fast_feedback_raw_data.h5", "s8": "stability_8_without_resets_raw_data.h5",
         "s8r": "stability_8_with_resets_raw_data.h5", "s9": "stability_9_raw_data.h5"}

def save_json(part, name, obj):
    d = os.path.join(ART, part); os.makedirs(d, exist_ok=True)
    def conv(o):
        if isinstance(o, (np.floating, np.integer, np.bool_)): return o.item()
        if isinstance(o, np.ndarray): return o.tolist()
        raise TypeError(type(o))
    with open(os.path.join(d, name + ".json"), "w") as f:
        json.dump(obj, f, indent=1, default=conv)
    print("wrote", os.path.join("artifacts/phase8", part, name + ".json"), flush=True)

def xy(z):
    """complex array -> (...,2) float64 array of (I, Q)."""
    z = np.asarray(z); return np.stack([z.real, z.imag], -1).astype(np.float64)

def open_file(key):
    return h5py.File(os.path.join(DATA, FILES[key]), "r")

def groups(key):
    """Sorted list of (group_name, rounds) for QEC groups in a file."""
    with open_file(key) as f:
        g = [(k, int(f[k]["result"].attrs["rounds"])) for k in f if k.startswith("circuit_")]
    return sorted(g, key=lambda t: t[1])

class Group:
    """One QEC group. soft[q], hard[q]: (shots, n_meas_of_q). `order` = list of qubit IDs in stim
    measurement-record order (from the stim circuit and qubit_mapping, cross-checked against the
    measured_qubits attribute). Extra trailing measurements not in the stim circuit (the
    fast-feedback M2 on the conditional qubit) are kept in soft/hard but excluded from `record()`."""
    def __init__(self, key, name, max_shots=None):
        with open_file(key) as f:
            g = f[name]; r = g["result"]
            self.key, self.name = key, name
            self.attrs = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in r.attrs.items()}
            self.rounds = int(r.attrs["rounds"])
            sl = slice(None, max_shots)
            self.soft = {int(q): r["soft_measurements"][q][sl] for q in r["soft_measurements"]}
            self.hard = {int(q): r["hard_measurements"][q][sl] for q in r["hard_measurements"]}
            self.circuit = stim.Circuit(g["stim_circuits/stim_circuit_0"][()].decode())
            self.mapping = g["qubit_mapping"][:]
            self.decoder = r["decoder_shot_results"][sl] if "decoder_shot_results" in r else None
            self.time = r["time"][sl] if "time" in r else None
        coords = self.circuit.get_final_qubit_coordinates()
        c2q = {(int(a), int(b)): int(q) for a, b, q in self.mapping}
        self.idx2q = {i: c2q[(int(c[0]), int(c[1]))] for i, c in coords.items()}
        self.order = []            # qubit ID per measurement record entry
        for inst in self.circuit.flattened():
            if inst.name in ("M", "MR", "MZ"):
                self.order += [self.idx2q[t.value] for t in inst.targets_copy()]
        mq = [q for layer in ast.literal_eval(self.attrs["measured_qubits"]) for q in layer]
        self.order_matches_attr = (mq[:len(self.order)] == self.order)
        self.extra_meas = len(mq) - len(self.order)
        self.shots = len(next(iter(self.hard.values())))
        self.ancillas = sorted(q for q in self.hard if self.hard[q].shape[1] > 1)
        self.data_qubits = sorted(q for q in self.hard if self.hard[q].shape[1] == 1)
        # Measurements stored but absent from the stim circuit (the fast-feedback M2 on qubit 50) are moved to `extra`.
        self.extra_soft, self.extra_hard = {}, {}
        for q in list(self.hard):
            n = self.order.count(q)
            if self.hard[q].shape[1] > n:
                self.extra_soft[q], self.extra_hard[q] = self.soft[q][:, n:], self.hard[q][:, n:]
                self.soft[q], self.hard[q] = self.soft[q][:, :n], self.hard[q][:, :n]
        cnt = {q: 0 for q in self.hard}; self.rec_col = []   # (qubit, column) per record entry
        for q in self.order:
            self.rec_col.append((q, cnt[q])); cnt[q] += 1

    def record(self, src=None):
        """(shots, n_measurements) array in stim record order, from hard (default) or any dict q->array."""
        src = self.hard if src is None else src
        return np.stack([src[q][:, c] for q, c in self.rec_col], 1)

    def detectors(self, rec=None):
        """Detection events and observable via stim's measurement-to-detector converter."""
        rec = self.record() if rec is None else rec
        conv = self.circuit.compile_m2d_converter()
        return conv.convert(measurements=rec.astype(np.bool_), separate_observables=True)

    def detector_sources(self):
        """For each detector: list of (qubit, column) readouts it is the parity of."""
        out = []; n = 0
        for inst in self.circuit.flattened():
            if inst.name in ("M", "MR", "MZ"): n += len(inst.targets_copy())
            elif inst.name == "DETECTOR":
                out.append([self.rec_col[n + t.value] for t in inst.targets_copy()])
        return out

# ---------- two-Gaussian readout model and confidence ----------
class Readout2:
    """Two-cluster model in the I/Q plane with a shared isotropic-free covariance (LDA-like).
    proj(z): signed coordinate along the 0->1 axis in units of the pooled cluster width, 0 at the
    midpoint. perp(z): orthogonal coordinate, same units. p1(z): posterior of state 1 at equal priors."""
    def __init__(self, mu0, mu1, cov):
        self.mu0, self.mu1, self.cov = np.asarray(mu0, float), np.asarray(mu1, float), np.asarray(cov, float)
        ic = np.linalg.inv(self.cov); d = self.mu1 - self.mu0
        self.w = ic @ d                                  # LDA direction (log-odds gradient)
        self.sep = float(np.sqrt(d @ ic @ d))            # Mahalanobis separation (widths)
        self.mid = (self.mu0 + self.mu1) / 2
        L = np.linalg.cholesky(ic)                       # whitening: u = (z-mid) @ L
        self.L = L
        e = (d @ L); self.e = e / np.linalg.norm(e); self.eperp = np.array([-self.e[1], self.e[0]])
    def white(self, z):
        return (xy(z) - self.mid) @ self.L
    def proj(self, z): return self.white(z) @ self.e
    def perp(self, z): return self.white(z) @ self.eperp
    def llr(self, z): return (xy(z) - self.mid) @ self.w     # log P(z|1)/P(z|0)
    def p1(self, z): return 1 / (1 + np.exp(-self.llr(z)))
    def hard(self, z): return (self.llr(z) > 0).astype(np.uint8)
    def p_wrong(self, z, hard=None):
        """Posterior probability of the state other than the assigned one (0..0.5 if hard is the model's)."""
        p1 = self.p1(z); h = self.hard(z) if hard is None else hard
        return np.where(h == 1, 1 - p1, p1)
    def to_dict(self):
        return {"mu0": self.mu0, "mu1": self.mu1, "cov": self.cov, "separation_widths": self.sep}
    @staticmethod
    def from_labels(z, lab):
        X = xy(z); a, b = X[lab == 0], X[lab == 1]
        cov = (np.cov(a.T) * (len(a) - 1) + np.cov(b.T) * (len(b) - 1)) / (len(a) + len(b) - 2)
        return Readout2(a.mean(0), b.mean(0), cov)

def fit_gmm2(z, hard, n_iter=200, seed=0):
    """Unsupervised 2-Gaussian mixture with a tied covariance, initialised from the stored hard bits,
    so that component 0/1 keep the meaning of state 0/1. Returns (Readout2, weights)."""
    from sklearn.mixture import GaussianMixture
    X = xy(z).reshape(-1, 2); h = np.asarray(hard).reshape(-1)
    init = np.stack([X[h == 0].mean(0), X[h == 1].mean(0)])
    g = GaussianMixture(2, covariance_type="tied", means_init=init, max_iter=n_iter, random_state=seed).fit(X)
    return Readout2(g.means_[0], g.means_[1], g.covariances_), g.weights_

def wilson(k, n, z=1.96):
    if n == 0: return [float("nan")] * 3
    p = k / n; den = 1 + z * z / n; c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return [p, c - h, c + h]

def thr_at_fpr(score_correct, fpr):
    """Threshold t such that a fraction `fpr` of correct readouts has score >= t."""
    return float(np.quantile(score_correct, 1 - fpr))
