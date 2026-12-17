"""Phase 8 D2 extra: is the stored threshold in the right place, and does a history-dependent threshold help?
The flag probability jumps at the stored threshold (0.37 just below, 0.60 just above), which means the
equal-posterior point lies above it. Test by re-thresholding the soft values and decoding the resulting
hard flags with the SAME matching graph (circuit noise model, p = 0.03), nothing else changed:
  A. fixed shift: hard = Re z > c + delta * width, same delta (in cluster widths) for all four ancillas;
  B. hysteresis: threshold c + delta*width if the previous same-parity readout (two rounds earlier in the
     no-reset runs) was 0, and c - delta*width if it was 1 (a one-bit state machine per ancilla).
Outputs detection fraction and logical error probability per delta. delta = 0 reproduces the stored bits."""
import os, sys, numpy as np, pymatching
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
import partC6_decode as dec
DELTAS = [-0.2, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7]
res = {}
for key, name in (("s8", "circuit_4"), ("s8", "circuit_8"), ("s8", "circuit_14"), ("s8", "circuit_24")):
    F = Feat(key, name); G = F.G; R = F.R
    E = dec.graph_edges(dec.noisy(G.circuit).detector_error_model(decompose_errors=True)); m = dec.build(E, F.det.shape[1])
    conv = G.circuit.compile_m2d_converter(); out = {"rounds": R, "shots": G.shots, "fixed_shift": [], "hysteresis": []}
    def evaluate(hard):
        rec = np.stack([hard[q][:, c] for q, c in G.rec_col], 1).astype(np.bool_)
        det, obs = conv.convert(measurements=rec, separate_observables=True)
        pred = m.decode_batch(det)[:, 0].astype(bool); err = pred != obs[:, 0]
        return float(det.mean()), float(err.mean()), float(np.sqrt(err.mean() * (1 - err.mean()) / len(err))), err
    base_err = None
    for d in DELTAS:
        hard = {q: G.hard[q].copy() for q in G.hard}
        for q in G.ancillas: hard[q] = (F.u[q] > d).astype(np.uint8)
        df, lep, se, err = evaluate(hard)
        if d == 0.0: base_err = err
        out["fixed_shift"].append({"delta_widths": d, "detection_fraction": df, "lep": lep, "se": se, "share_of_ancilla_bits_changed": float(np.mean([(hard[q] != G.hard[q]).mean() for q in G.ancillas]))})
    for d in DELTAS:
        if d < 0: continue
        hard = {q: G.hard[q].copy() for q in G.hard}
        for q in G.ancillas:
            h = np.zeros_like(G.hard[q]); u = F.u[q]
            for t in range(R):
                if t < 2: h[:, t] = u[:, t] > (d if t == 1 else 0.0)      # round 1: no prior; round 2: ideal value is 0
                else: h[:, t] = u[:, t] > np.where(h[:, t - 2] == 1, -d, d)
            hard[q] = h
        df, lep, se, err = evaluate(hard)
        out["hysteresis"].append({"delta_widths": d, "detection_fraction": df, "lep": lep, "se": se, "share_of_ancilla_bits_changed": float(np.mean([(hard[q] != G.hard[q]).mean() for q in G.ancillas])),
                                  "paired_vs_stored": {"fixed": int((base_err & ~err).sum()), "broken": int((~base_err & err).sum())}})
    res[f"{key}/{name}"] = out
    print(key, name, "fixed", [(e["delta_widths"], round(e["detection_fraction"], 4), round(e["lep"], 4)) for e in out["fixed_shift"]], flush=True)
    print("     hyst ", [(e["delta_widths"], round(e["detection_fraction"], 4), round(e["lep"], 4)) for e in out["hysteresis"]], flush=True)
save_json("D", "D2_threshold_shift", res)
