'''
Measurement-level sampling pipeline (phase 4).

Phases 1-3 sampled the detector error model (DEM). A DEM sample has no
per-measurement record and no true measured state, so it cannot represent
asymmetric, decay-driven misreads. This pipeline samples raw measurement
records instead and applies a physical readout model to every measurement.

Steps
-----
1. Circuit. `src/utils.generate_stim_circuit` builds the SI1000 memory-X
   circuit (qLDPC 0.2.6 `SI1000NoiseModel`). Its readout-flip term is
   `readout_error = p * 5` (qldpc/circuits/noise_model.py line 609). For
   measurement ops it becomes the probability argument of the measurement
   instruction (noise_model.py lines 269-276 and 379-384). In the
   generated circuit these are exactly:
     - `MR(5p)` on all ancillas, once per round (the first round and the
       REPEAT body), and
     - `MX(5p)` on all data qubits (final data measurement).
   `strip_readout_noise` rewrites only these instructions to `MR` and
   `MX` (no argument). Nothing else changes: reset noise (`X_ERROR(2p)`
   after MR, `Z_ERROR(2p)`/`X_ERROR(2p)` after the initial RX/R), gate
   noise (`DEPOLARIZE1(p/10)`, `DEPOLARIZE2(p)`) and idle noise
   (`DEPOLARIZE1(p/10)`, `DEPOLARIZE1(2p)` while waiting for M/R) stay.
   `strip_readout_noise` returns the list of changed instructions, and
   tests/test_phase4.py checks that the stripped circuit equals the
   original one with those two arguments removed.
2. `clean.compile_sampler()` samples raw measurement records. These are
   the true pre-readout outcomes.
3. The readout model (src/trace_readout.ReadoutLibrary, or a perfect or
   symmetric model) is applied to every measurement: ancillas in every
   round, X and Z type, and the final data measurements. **Measured bit 1
   is treated as the physical excited state |1> at readout time.** (For
   MX this means the basis rotation precedes a Z readout, so bit 1 is |1>
   after the rotation.)
   Pauli frame. With `MR` (measure + reset) the X-ancilla bit equals the
   stabilizer value. A fresh Stim shot starts in the +1 eigenstate, so in a
   d-round window almost every X-ancilla readout is |0>, and decay, which
   only affects |1>, would almost never act. A long-running memory has
   accumulated a random Z frame on the data, so stabilizer values (and
   data X outcomes) are uniformly random. `frame="random"` (default)
   models that steady state exactly: draw a uniformly random Z frame
   f in {0,1}^(d^2) per shot, set physical bit = true bit XOR (frame
   parity of that measurement), apply the readout model to the physical
   bit, then XOR the frame back before detector conversion. The records
   handed to m2d are therefore always (true bits) XOR (readout errors),
   exactly as for `fresh`. This is what a steady-state device that tracks
   its frame sees. Only the *physical* state presented to the readout,
   and hence which readouts can decay, changes. `frame="fresh"`
   keeps Stim's own record (sensitivity variant). Z-ancilla outcomes are
   already uniformly random in this circuit and are left as is.
4. `compile_m2d_converter()` converts observed records to detectors and
   observables. X detectors are mapped to Pinball's (round, syndrome
   index) arrays with metadata/d=*/detectors_to_syndromes_map.pkl
   (vectorized; equal to utils.generate_syndromes_array, pytest).
5. Exact ground truth per measurement: true bit, physical bit, observed
   hard bit, misread flag, whether a transition (decay or excitation)
   occurred during the readout, and the discriminator outputs.
6. Logical-error criterion. `Pinball.is_logical_error(errors, corrections,
   observable_flip)` ignores `errors`. It compares the parity of the
   corrections on the left data column (the X observable) with Stim's
   observable flip. It already uses the observable-based criterion and
   needs no DEM-level data-error arrays, so it is used unchanged here.
   (Clique's version needs data errors. Clique is not used.)
'''

import pickle
from os import path

import numpy as np
import stim

from src import utils

REPO_ROOT = path.abspath(path.join(path.dirname(__file__), '..'))
READOUT_NOISY_OPS = ("MR", "MX", "M", "MZ", "MY", "MRX", "MRY", "MRZ",
                     "MPP")

X_ANC, Z_ANC, DATA = 0, 1, 2


def strip_readout_noise(circuit):
    '''Return (clean_circuit, changes): measurement instructions lose their
    flip-probability argument; every other instruction is copied as is.
    changes: list of (path, name, old_args) where path is the top-level
    instruction index (and REPEAT body index).'''
    changes = []

    def rec(c, prefix):
        out = stim.Circuit()
        for i, ins in enumerate(c):
            if isinstance(ins, stim.CircuitRepeatBlock):
                out.append(stim.CircuitRepeatBlock(
                    ins.repeat_count, rec(ins.body_copy(), prefix + (i,))))
            elif ins.name in READOUT_NOISY_OPS and ins.gate_args_copy():
                changes.append((prefix + (i,), ins.name,
                                tuple(ins.gate_args_copy())))
                out.append(stim.CircuitInstruction(ins.name,
                                                   ins.targets_copy(), []))
            else:
                out.append(ins)
        return out

    return rec(circuit, ()), changes


class MeasurementLayout:
    '''Per-measurement metadata of the clean circuit.

    meas_qubit (M,)   qubit id
    meas_kind  (M,)   X_ANC / Z_ANC / DATA
    meas_round (M,)   ancilla round index (data: 0)
    xcols (d, ns)     measurement index of X-ancilla syndrome a, round r
    frame (M, nd)     GF(2) map from a data Z frame to measurement flips
    det_cols, det_round, det_a: X detectors -> Pinball syndrome array
    '''

    def __init__(self, circuit, distance, num_rounds, d2s):
        flat = circuit.flattened()
        h_qubits, cx_pairs = set(), []
        meas = []        # (qubit, op)
        det_meas = []    # per detector: list of absolute meas indices
        for ins in flat:
            name = ins.name
            tg = [t.value for t in ins.targets_copy()]
            if name == "H":
                h_qubits.update(tg)
            elif name == "CX":
                cx_pairs.extend(zip(tg[0::2], tg[1::2]))
            elif name in ("MR", "MX", "M"):
                for q in tg:
                    meas.append((q, name))
            elif name == "DETECTOR":
                m = len(meas)
                det_meas.append([m + t.value for t in ins.targets_copy()
                                 if t.is_measurement_record_target])
        M = len(meas)
        self.M = M
        self.meas_qubit = np.array([q for q, _ in meas])
        data_qubits = sorted({q for q, op in meas if op == "MX"})
        x_anc = sorted({q for q, op in meas if op == "MR" and q in h_qubits})
        self.data_qubits = data_qubits
        self.x_anc = x_anc
        kind = np.full(M, Z_ANC, np.int8)
        rnd = np.zeros(M, np.int32)
        seen = {}
        for i, (q, op) in enumerate(meas):
            if op == "MX":
                kind[i] = DATA
            elif q in h_qubits:
                kind[i] = X_ANC
            if op == "MR":
                rnd[i] = seen.get(q, 0)
                seen[q] = rnd[i] + 1
        self.meas_kind = kind
        self.meas_round = rnd

        # X-ancilla qubit -> syndrome index, from first-round detectors
        ns = (distance + 1) * ((distance - 1) // 2)
        self.ns = ns
        q2a = {}
        for det, (r, a) in d2s.items():
            if r == 0:
                ms = det_meas[det]
                assert len(ms) == 1, "first-round X detector must be 1 meas"
                q2a[int(self.meas_qubit[ms[0]])] = a
        assert len(q2a) == ns == len(x_anc), (len(q2a), ns, len(x_anc))
        self.q2a = q2a
        xcols = np.full((num_rounds, ns), -1, np.int64)
        for i in range(M):
            if kind[i] == X_ANC:
                xcols[rnd[i], q2a[int(self.meas_qubit[i])]] = i
        assert (xcols >= 0).all()
        self.xcols = xcols

        # Z frame on data -> flips of X-ancilla and data X outcomes
        support = {q: set() for q in x_anc}
        for c, t in cx_pairs:
            if c in support:
                support[c].add(t)
        di = {q: j for j, q in enumerate(data_qubits)}
        F = np.zeros((M, len(data_qubits)), np.float32)
        for i in range(M):
            q = int(self.meas_qubit[i])
            if kind[i] == X_ANC:
                for t in support[q]:
                    F[i, di[t]] = 1.0
            elif kind[i] == DATA:
                F[i, di[q]] = 1.0
        self.frame = F
        self.data_cols = np.flatnonzero(kind == DATA)

        dets = sorted(d2s.keys())
        self.det_cols = np.array(dets, np.int64)
        self.det_round = np.array([d2s[k][0] for k in dets], np.int64)
        self.det_a = np.array([d2s[k][1] for k in dets], np.int64)
        self.det_meas = det_meas


def load_d2s(distance):
    with open(path.join(REPO_ROOT, "metadata", f"d={distance}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        return pickle.load(f)


class MeasurementPipeline:
    def __init__(self, distance, error_rate, num_rounds=None, frame="random"):
        d = distance
        R = num_rounds or d
        self.d, self.p, self.num_rounds = d, error_rate, R
        assert frame in ("random", "fresh")
        self.frame_mode = frame
        self.noisy = utils.generate_stim_circuit(distance=d,
                                                 error_rate=error_rate,
                                                 num_rounds=R)
        self.clean, self.changes = strip_readout_noise(self.noisy)
        self.m2d = self.clean.compile_m2d_converter()
        self.d2s = load_d2s(d)
        self.layout = MeasurementLayout(self.clean, d, R, self.d2s)
        self.R = R + 1   # detector rounds per window

    # -- building blocks ---------------------------------------------------
    def sample_true(self, n, seed):
        '''True pre-readout measurement records (n, M) uint8.'''
        s = self.clean.compile_sampler(seed=seed)
        return s.sample(shots=n).astype(np.uint8)

    def frame_bits(self, n, rng):
        if self.frame_mode == "fresh":
            return np.zeros((n, self.layout.M), np.uint8)
        f = rng.integers(0, 2, size=(n, len(self.layout.data_qubits)))
        fb = f.astype(np.float32) @ self.layout.frame.T
        return (fb.astype(np.int64) & 1).astype(np.uint8)

    def detectors(self, observed):
        dets, obs = self.m2d.convert(measurements=observed.astype(bool),
                                     separate_observables=True)
        return dets, obs

    def syndromes(self, dets):
        L = self.layout
        n = dets.shape[0]
        syn = np.zeros((n, self.R, L.ns), np.uint8)
        syn[:, L.det_round, L.det_a] = dets[:, L.det_cols]
        return syn

    def x_view(self, arr):
        '''(n, M) per-measurement array -> (n, rounds, ns) X-ancilla view.'''
        return arr[:, self.layout.xcols]

    # -- full sample -------------------------------------------------------
    def sample(self, n, seed, readout, discs=None):
        '''
        readout: an object with .draw(phys (n, M), rng) -> (idx, trans),
        .hard(disc, phys, idx) -> observed physical bits (n, M), and
        .soft(disc, phys_x, idx_x) -> (conf, herald) on the X-ancilla
        view (or (None, None)); or None for perfect readout.
        Returns a dict:
          true, phys, frame  (n, M) uint8
          trans (n, M) bool  transition during the readout (None if perfect)
          per[disc] = dict(observed, misread (n, M); syn (n, R, ns);
                           obs (n,) bool; conf_x, herald_x, misread_x
                           (n, rounds, ns))
        '''
        rng = np.random.default_rng([seed, 0x9E37])
        true = self.sample_true(n, seed)
        fb = self.frame_bits(n, rng)
        phys = true ^ fb
        out = {"true": true, "phys": phys, "frame": fb, "per": {}}
        if readout is None:
            dets, obs = self.detectors(true)
            out["trans"] = None
            z = np.zeros((n, self.num_rounds, self.layout.ns))
            out["per"]["perfect"] = {
                "observed": true, "misread": np.zeros_like(true, bool),
                "dets": dets, "syn": self.syndromes(dets), "obs": obs[:, 0],
                "conf_x": z, "herald_x": z.astype(bool),
                "misread_x": z.astype(bool)}
            return out
        idx, trans = readout.draw(phys, rng)
        out["trans"] = trans
        out["idx"] = idx
        xc = self.layout.xcols
        phys_x, idx_x = phys[:, xc], idx[:, xc]
        out["trans_x"] = trans[:, xc]
        for k in (discs or readout.discs):
            hard = readout.hard(k, phys, idx)
            conf, herald = readout.soft(k, phys_x, idx_x)
            observed = hard ^ fb
            misread = hard != phys
            dets, obs = self.detectors(observed)
            out["per"][k] = {
                "observed": observed, "misread": misread, "dets": dets,
                "syn": self.syndromes(dets), "obs": obs[:, 0],
                "conf_x": conf, "herald_x": herald,
                "misread_x": misread[:, xc]}
        return out


class LibraryReadout:
    '''Readout drawn from a ReadoutLibrary, conditioned on the physical
    bit. All discriminators see the same physical trace (one library
    entry per measurement).'''

    def __init__(self, lib, discs):
        self.lib = lib
        self.discs = tuple(discs)

    def draw(self, phys, rng):
        idx = rng.integers(0, self.lib.L, size=phys.shape, dtype=np.int64)
        return idx, self.lib.trans[phys, idx]

    def hard(self, disc, phys, idx):
        return self.lib.out[disc]["hard"][phys, idx]

    def soft(self, disc, phys, idx):
        o = self.lib.out[disc]
        return o["conf"][phys, idx], o["herald"][phys, idx]

    def outputs(self, disc, phys, idx):
        return (self.hard(disc, phys, idx),) + self.soft(disc, phys, idx)


class SymmetricFlipReadout:
    '''Classical symmetric flip with probability q (the SI1000 model);
    confidence-free. For tests only.'''

    def __init__(self, q):
        self.q = q
        self.discs = ("flip",)

    def draw(self, phys, rng):
        return rng.random(phys.shape) < self.q, np.zeros(phys.shape, bool)

    def hard(self, disc, phys, idx):
        return phys ^ idx.astype(np.uint8)

    def soft(self, disc, phys, idx):
        return None, None
