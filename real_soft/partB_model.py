"""Phase 8 B2 extension: model-based f_hard for every qubit (no known states exist except for qubit 50).
From the unlabeled fit (two Gaussians + between-cluster shoulder) of each qubit's QEC readouts, simulate
labelled readouts: state 0 -> cluster 0; state 1 -> cluster 1, or with probability d the shoulder
(d = shoulder weight / (cluster-1 weight + shoulder weight)), i.e. every shoulder event is taken to be a
1-to-0 state change. Misread = wrong side of the stored threshold relative to the starting state.
Flag = inside the matched-FPR band around the stored threshold (same band as parts C and D).
Validation: the same procedure applied to qubit 50 is compared with the supervised calibration result."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qec import *
rng = np.random.default_rng(5)
N = 1_000_000

def simulate(fq, bands=None):
    mu0, s0, mu1, s1 = fq["theta"]; w0, w1, wu = fq["w"]; c = fq["threshold"]; sb = fq["width"]
    d = wu / (w1 + wu)
    x0 = rng.normal(mu0, s0, N)
    dec = rng.random(N) < d; x1 = np.where(dec, rng.uniform(mu0, mu1, N) + rng.normal(0, sb, N), rng.normal(mu1, s1, N))
    m0 = x0 > c; m1 = x1 <= c
    out = {"separation_widths": fq["separation_widths"], "threshold_minus_midpoint_widths": fq["threshold_minus_midpoint_widths"], "shoulder_share_of_state1": d,
           "misread_rate_0to1": float(m0.mean()), "misread_rate_1to0": float(m1.mean()), "misread_1to0_from_shoulder": float((m1 & dec).mean()), "misread_1to0_from_noise": float((m1 & ~dec).mean()),
           "share_of_misreads_noise_like": float((m0.sum() + (m1 & ~dec).sum()) / (m0.sum() + m1.sum())), "share_of_misreads_decay_like": float((m1 & dec).sum() / (m0.sum() + m1.sum()))}
    for f in FPRS:
        # band recomputed on the simulated correct readouts so that FPR is matched exactly in the simulation
        dist = np.r_[np.abs(x0[~m0] - c), np.abs(x1[~m1] - c)]; b = float(np.quantile(dist, f))
        f0 = np.abs(x0 - c) < b; f1 = np.abs(x1 - c) < b
        out[f"fpr_{f}"] = {"band_widths": b / sb, "band_widths_core_definition": fq["band"][str(f)] / sb,
                           "f_hard_0to1": float(1 - f0[m0].mean()), "f_hard_1to0": float(1 - f1[m1].mean()),
                           "f_hard_pooled": float(1 - (f0[m0].sum() + f1[m1].sum()) / (m0.sum() + m1.sum())),
                           "f_hard_noise_only": float(1 - (f0[m0].sum() + f1[m1 & ~dec].sum()) / (m0.sum() + (m1 & ~dec).sum()))}
    return out

res = {"method": __doc__, "per_group": {}, "summary": {}}
for key, sel in (("s8", None), ("s8r", None), ("s9", None), ("ff", None)):
    for name, R in groups(key):
        f = get_fits(key, name); res["per_group"][f"{key}/{name}"] = {q: simulate(f[q]) for q in f}
# summary: median over groups per file and qubit
import collections
for key in ("s8", "s8r", "s9", "ff"):
    agg = collections.defaultdict(list)
    for g, v in res["per_group"].items():
        if g.startswith(key + "/"):
            for q, e in v.items(): agg[q].append(e)
    res["summary"][key] = {q: {"n_groups": len(v), "separation_widths": float(np.median([e["separation_widths"] for e in v])),
        "threshold_minus_midpoint_widths": float(np.median([e["threshold_minus_midpoint_widths"] for e in v])),
        "shoulder_share_of_state1": float(np.median([e["shoulder_share_of_state1"] for e in v])),
        "misread_rate_0to1": float(np.median([e["misread_rate_0to1"] for e in v])), "misread_rate_1to0": float(np.median([e["misread_rate_1to0"] for e in v])),
        "share_of_misreads_decay_like": float(np.median([e["share_of_misreads_decay_like"] for e in v])),
        **{f"f_hard_pooled_fpr_{f}": [float(np.median([e[f"fpr_{f}"]["f_hard_pooled"] for e in v])), float(np.min([e[f"fpr_{f}"]["f_hard_pooled"] for e in v])), float(np.max([e[f"fpr_{f}"]["f_hard_pooled"] for e in v]))] for f in FPRS},
        **{f"f_hard_1to0_fpr_{f}": float(np.median([e[f"fpr_{f}"]["f_hard_1to0"] for e in v])) for f in FPRS},
        **{f"f_hard_0to1_fpr_{f}": float(np.median([e[f"fpr_{f}"]["f_hard_0to1"] for e in v])) for f in FPRS}} for q, v in sorted(agg.items())}
# validation on qubit 50: unlabeled fit of the pooled calibration readouts (labels discarded) vs supervised
B2 = json.load(open(os.path.join(ART, "B", "B2_fhard_q50.json")))["pooled_with_double_first_reading_20k_per_state"]["distance_to_stored_threshold"]
with open_file("ff") as f:
    r = f["reference_data"]; zs = np.concatenate([r[p + "/result/soft_measurements/50"][:, 0] for p in ("measurement_fidelity/zeros", "measurement_fidelity/ones", "double_measurement/zeros", "double_measurement/ones")])
    hs = np.concatenate([r[p + "/result/hard_measurements/50"][:, 0] for p in ("measurement_fidelity/zeros", "measurement_fidelity/ones", "double_measurement/zeros", "double_measurement/ones")])
fq = fit_qubit(zs.reshape(-1, 1), hs.reshape(-1, 1), gmm=False); sim = simulate(fq)
res["validation_q50"] = {"unlabeled_model_on_calibration_readouts": sim,
    "supervised": {f"fpr_{f}": {k: {"f_hard": B2[f"fpr_{f}"][k]["f_hard"], "f_hard_prep_corrected": B2[f"fpr_{f}"][k]["f_hard_prep_corrected"]} for k in ("prep1_read0", "prep0_read1", "pooled")} for f in FPRS},
    "note": "the unlabeled model cannot see state-1 shots that sit inside cluster 0 (1.3% of prepared-1 shots on qubit 50), so it should be compared with the preparation-corrected supervised value"}
save_json("B", "B2_fhard_model_all_qubits", res)
for key in res["summary"]:
    for q, e in res["summary"][key].items(): print(key, q, {k: (round(v, 3) if isinstance(v, float) else [round(a, 3) for a in v] if isinstance(v, list) else v) for k, v in e.items()})
print("validation", json.dumps(res["validation_q50"]["unlabeled_model_on_calibration_readouts"], default=float)[:900]); print(json.dumps(res["validation_q50"]["supervised"], default=float))
