'''
Continuous (multi-window) operation harness (phase 3, part C).

A memory-X circuit with W*d rounds has detector rounds 0..W*d. They are
split into W consecutive windows: windows 0..W-2 cover detector rounds
[k*d, k*d+d) (d rounds each), and the last window covers
[(W-1)*d, W*d] (d+1 rounds, including the data-readout round). Each window
is predecoded on its own, as a Pinball batch whose virtual previous round
is all-zero, exactly like a standalone window.

Pauli frame and logical-error evaluation (what replaces
Pinball.is_logical_error)
------------------------------------------------------------------------
Upstream is_logical_error compares, for ONE window, the X-observable
parity of the predecoder's correction (left data-qubit column) with the
circuit's observable flip. In continuous operation:
  * a RESOLVED window contributes that same left-column parity of its
    correction, XORed into a running one-bit frame (the only frame
    component the X observable reads);
  * a FORWARDED window contributes nothing directly. After the last
    window, ONE MWPM decode is run on the full W*d-round detector error
    model, with the X-detectors of every resolved window zeroed (the
    predecoder claimed them) and every forwarded window's raw detectors
    kept. Its observable prediction is XORed into the frame. This is a
    main decoder that sees exactly what was forwarded, across window
    boundaries.
  * the final frame bit is compared with the observable flip of the
    whole run.
If no window is forwarded this is pure predecoder decoding. If every
window is forwarded it is pure MWPM.
Isolated-window evaluation is the phase-2 procedure on separate d-round
circuits: Pinball resolves or forwards the raw window to MWPM.

Known hazard, measured in D4: a pattern that straddles a window cut (a
misread of a window's last measurement, or a spacetime or hook error
across the cut) leaves an isolated flag on each side. The left window
may resolve its half locally (for example via the edge primitive on its
last round, which upstream treats like the data-readout round) with a
correction that does not match the true error, while the right half goes
to MWPM without its partner. experiments/continuous_ler.py therefore
also reports a "raw fallback" bound, in which MWPM decodes the whole raw
history whenever any window is forwarded.

Confidences in continuous mode: global per-measurement confidences
(W*d measurement rounds) are sliced per window. A non-final window
receives only the measurement rounds whose BOTH detectors lie inside it
(r0..r1-2). So neither stage R nor stage U can hypothesize a misread
whose other detector lies in the next window.

The detector map for W*d rounds is derived from the shipped d-round map
via detector coordinates, (x, y) -> syndrome index and t -> round. A test
checks that this exactly regenerates the shipped map.
'''

import pickle
from os import path, makedirs

import numpy as np

from src import utils
from src.ground_truth import GroundTruth

_REPO = path.abspath(path.join(path.dirname(__file__), ".."))
_CACHE = path.join(_REPO, "cache")


def build_d2s(distance, num_rounds):
    '''detectors_to_syndromes map for a num_rounds-round circuit, derived
    from the shipped d-round metadata via detector coordinates.'''
    with open(path.join(_REPO, "metadata", f"d={distance}",
                        "detectors_to_syndromes_map.pkl"), "rb") as f:
        ref = pickle.load(f)
    ref_circ = utils.generate_stim_circuit(distance, 1e-3, distance)
    ref_co = ref_circ.get_detector_coordinates()
    xy_to_idx = {}
    for det, (rnd, idx) in ref.items():
        x, y, t = ref_co[det][:3]
        assert int(t) == rnd, "detector t-coordinate != syndrome round"
        key = (x, y)
        assert xy_to_idx.get(key, idx) == idx
        xy_to_idx[key] = idx
    circ = utils.generate_stim_circuit(distance, 1e-3, num_rounds)
    co = circ.get_detector_coordinates()
    out = {}
    for det, c in co.items():
        key = (c[0], c[1])
        if key in xy_to_idx:
            out[det] = (int(c[2]), xy_to_idx[key])
    return out


def build_ground_truth_rounds(distance, num_rounds):
    '''GroundTruth for an arbitrary round count (cached). errors_to_qubits
    is not needed for the misread classification (it only separates the
    never-observed TIMELIKE_DATA class from PURE_MEAS; a test checks the
    resulting classes against the shipped d-round GroundTruth).'''
    fn = path.join(_CACHE, f"gt_d={distance}_r={num_rounds}_coord.pkl")
    if path.exists(fn):
        with open(fn, "rb") as f:
            return pickle.load(f)
    d2s = build_d2s(distance, num_rounds)
    circ = utils.generate_stim_circuit(distance, 1e-3, num_rounds)
    dem = circ.detector_error_model(decompose_errors=True)
    gt = GroundTruth(distance, num_rounds, d2s, {}, dem)
    makedirs(_CACHE, exist_ok=True)
    tmp = fn + ".tmp"
    with open(tmp, "wb") as f:
        pickle.dump(gt, f)
    import os
    os.replace(tmp, fn)
    return gt


class ContinuousMemory:
    '''Geometry and decoding for one (d, p, W) continuous experiment.'''

    def __init__(self, distance, error_rate, W):
        import pymatching
        d = distance
        self.d, self.p, self.W = d, error_rate, W
        self.num_rounds = W * d
        self.R_total = W * d + 1
        self.ns = (d + 1) * ((d - 1) // 2)
        self.circuit = utils.generate_stim_circuit(d, error_rate, W * d)
        self.dem = self.circuit.detector_error_model(decompose_errors=True)
        self.mwpm = pymatching.Matching(self.dem)
        self.d2s = build_d2s(d, W * d)
        self.gt = build_ground_truth_rounds(d, W * d)
        self.windows = [(k * d, k * d + d) for k in range(W - 1)]
        self.windows.append(((W - 1) * d, W * d + 1))
        # X-detector ids per window (to zero resolved windows for MWPM)
        by_round = {}
        for det, (rnd, _) in self.d2s.items():
            by_round.setdefault(rnd, []).append(det)
        self.window_xdets = [np.array(sorted(x for r in range(r0, r1)
                                             for x in by_round.get(r, [])),
                                      dtype=np.int64)
                             for (r0, r1) in self.windows]
        self.left_col = [i * d for i in range(d)]

    def sampler(self, seed):
        return self.dem.compile_sampler(seed=seed)

    def syndromes(self, det):
        n = det.shape[0]
        return utils.generate_syndromes_array(
            det, self.d2s, self.d, self.R_total).reshape(n, self.R_total,
                                                         self.ns)

    def window_conf(self, conf, k):
        '''Slice global confidences (W*d, ns) for window k: measurement
        rounds whose both detectors are inside the window.'''
        if conf is None:
            return None
        r0, r1 = self.windows[k]
        return conf[r0:r1 - 1]

    def decode_run(self, syn, det, decoders, conf=None):
        '''
        One continuous run.
        syn: (R_total, ns) syndromes; det: raw detector bools;
        decoders: {window_length: predecoder instance};
        conf: global confidences (W*d, ns) or None.
        Returns (prediction_bool, resolved list[bool]).
        '''
        frame = 0
        resolved = []
        for k, (r0, r1) in enumerate(self.windows):
            dec = decoders[r1 - r0]
            batch = syn[r0:r1].copy()
            if not np.any(batch):
                resolved.append(True)
                continue
            if hasattr(dec, "set_confidences"):
                dec.set_confidences(self.window_conf(conf, k))
            if hasattr(dec, "reset_log"):
                dec.reset_log()
            corr, cx = dec.decode_batch(batch)
            if cx:
                resolved.append(False)
            else:
                resolved.append(True)
                frame ^= int(np.bitwise_xor.reduce(corr[self.left_col]))
        if not all(resolved):
            dmod = det.copy()
            for k, ok in enumerate(resolved):
                if ok:
                    dmod[self.window_xdets[k]] = False
            frame ^= int(self.mwpm.decode(dmod)[0])
        return bool(frame), resolved
