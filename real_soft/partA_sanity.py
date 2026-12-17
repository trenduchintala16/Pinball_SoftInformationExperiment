"""Phase 8 A: does thresholding the soft values reproduce the stored hard bits?
(1) For every QEC group and qubit: best linear boundary in the I/Q plane fitted to the stored hard
    bits (logistic regression, near-unregularised); agreement = share of readouts reproduced.
(2) Qubit 50 calibration: LDA with equal priors trained on prepared-0 / prepared-1 shots (the paper's
    documented classifier), applied to the calibration and QEC soft values of the same session."""
import os, sys, numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *

out = {"linear_fit_to_hard": {}, "lda_from_calibration_q50": {}, "groups": {}}
for key in FILES:
    if not os.path.exists(os.path.join(DATA, FILES[key])): continue
    for name, rounds in groups(key):
        G = Group(key, name, max_shots=20000)
        det, obs = G.detectors()
        out["groups"][f"{key}/{name}"] = {
            "rounds": rounds, "shots_total": None, "ancillas": G.ancillas, "data_qubits": G.data_qubits,
            "order_first_round": G.order[:len(G.ancillas)], "order_final": G.order[-(len(G.ancillas) + len(G.data_qubits)):],
            "order_matches_measured_qubits_attr": G.order_matches_attr, "extra_measurements_not_in_stim": G.extra_meas,
            "n_detectors": det.shape[1], "n_measurements_in_stim": len(G.order),
            "use_resets": bool(G.attrs.get("use_resets")), "utc": G.attrs.get("utc_time_taken"),
            "detection_fraction_first20k": float(det.mean())}
        with open_file(key) as f: out["groups"][f"{key}/{name}"]["shots_total"] = int(f[name]["result/hard_measurements/36"].shape[0])
        res = {}
        for q in sorted(G.soft):
            X = xy(G.soft[q]).reshape(-1, 2); h = G.hard[q].reshape(-1)
            if len(np.unique(h)) < 2: continue
            lr = LogisticRegression(C=1e6, max_iter=2000).fit(X, h)
            agree = float((lr.predict(X) == h).mean())
            w = lr.coef_[0]; ang = float(np.degrees(np.arctan2(w[1], w[0])))
            res[q] = {"agreement": agree, "n": len(h), "n_disagree": int((lr.predict(X) != h).sum()),
                      "boundary_normal_angle_deg": ang, "boundary_offset": float(-lr.intercept_[0] / np.linalg.norm(w)),
                      "frac_hard1": float(h.mean())}
        out["linear_fit_to_hard"][f"{key}/{name}"] = res
        print(key, name, rounds, {q: round(v["agreement"], 5) for q, v in res.items()}, flush=True)

with open_file("ff") as f:
    r = f["reference_data"]
    z0 = r["measurement_fidelity/zeros/result/soft_measurements/50"][:, 0]; z1 = r["measurement_fidelity/ones/result/soft_measurements/50"][:, 0]
    h0 = r["measurement_fidelity/zeros/result/hard_measurements/50"][:, 0]; h1 = r["measurement_fidelity/ones/result/hard_measurements/50"][:, 0]
    lda = LinearDiscriminantAnalysis(priors=[0.5, 0.5]).fit(xy(np.r_[z0, z1]), np.r_[np.zeros(len(z0)), np.ones(len(z1))])
    o = out["lda_from_calibration_q50"]
    o["measurement_fidelity"] = float((lda.predict(xy(np.r_[z0, z1])) == np.r_[h0, h1]).mean())
    for s in ("zeros", "ones"):
        z = r[f"double_measurement/{s}/result/soft_measurements/50"][:]; h = r[f"double_measurement/{s}/result/hard_measurements/50"][:]
        o[f"double_measurement_{s}"] = float((lda.predict(xy(z).reshape(-1, 2)) == h.reshape(-1)).mean())
    zz, hh = [], []
    for k in r["delays"]:
        zz.append(r[f"delays/{k}/result/soft_measurements/50"][:, 0]); hh.append(r[f"delays/{k}/result/hard_measurements/50"][:, 0])
    o["delays"] = float((lda.predict(xy(np.concatenate(zz))) == np.concatenate(hh)).mean())
    zz, hh = [], []
    for k in f:
        if k.startswith("circuit_"):
            zz.append(f[k]["result/soft_measurements/50"][:].ravel()); hh.append(f[k]["result/hard_measurements/50"][:].ravel())
    o["qec_groups_same_session"] = float((lda.predict(xy(np.concatenate(zz))) == np.concatenate(hh)).mean())
    o["note"] = "LDA(priors=0.5) trained on measurement_fidelity prepared-0/1 shots of qubit 50 (10,000 each)"
print(out["lda_from_calibration_q50"])
save_json("A", "sanity_soft_to_hard", out)
