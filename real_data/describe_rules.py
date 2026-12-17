"""Phase 7, part A: describe the Pinball-G rules derived for Google's Willow circuits and for the standard
Stim circuit at the same distances -> artifacts/phase7/validation/rules_description.json"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from pinball_g import PinballG, graphlike_edges, components, detector_layout, check_adjacency
from collections import Counter
sys.path.insert(0, ROOT)
from src import utils

def describe(circ, dem, label):
    out = {"label": label}
    edges, info = graphlike_edges(dem)
    lab, obs_labs = components(circ.num_detectors, edges)
    out["n_components"] = int(len(set(lab.tolist()))); out["n_components_with_observable"] = len(obs_labs)
    out["n_obs_flag_ambiguous_edges"] = sum(1 for e in edges.values() if e["p_by_flag"][0] > 0 and e["p_by_flag"][1] > 0)
    check, layer = detector_layout(circ); touch = check_adjacency(circ)
    out["data_qubits_per_check"] = dict(Counter(len(v) for v in touch.values()))
    for conv in ("obs", "all"):
        G = PinballG(circ, dem, conv); s = G.summary()
        # relative displacement of the two checks for each class (older check -> newer check), bulk layers only
        disp = {}
        for pr in G.prims:
            if pr["cls"] == "boundary": continue
            a, b = pr["dets"]; d = (check[b][0] - check[a][0], check[b][1] - check[a][1]); dt = int(layer[b] - layer[a])
            if dt == 0 and d < (0, 0): d = (-d[0], -d[1])
            disp.setdefault(pr["sub"], Counter())[str((d[0], d[1], dt))] += 1
        s["displacements"] = {k: dict(v) for k, v in disp.items()}
        s["p_share_by_class"] = {k: v["p_sum"] / sum(x["p_sum"] for x in s["classes"].values()) for k, v in s["classes"].items()}
        n_b = Counter(G.layer[pr["dets"][0]] for pr in G.prims if pr["cls"] == "boundary")
        s["boundary_primitives_by_layer"] = [n_b.get(t, 0) for t in range(G.n_layers)]
        s["detectors_by_layer"] = [int((G.use & (G.layer == t)).sum()) for t in range(G.n_layers)]
        out[conv] = s
    return out

if __name__ == "__main__":
    res = {}
    for d, patch in ((3, "q4_5"), (5, "q6_5"), (7, "q6_7")):
        for basis in ("X", "Z"):
            circ = load_circuit(d, patch, basis, 13)
            for prior in ("si1000", "rl"):
                res[f"willow_d{d}_{patch}_{basis}_r13_{prior}"] = describe(circ, load_dem(d, patch, basis, 13, prior), f"Willow d{d} {patch} {basis} 13 rounds, {prior} prior")
            # the shipped SI1000 DEM against one rebuilt from the shipped noisy circuit with decompose_errors=True
            rebuilt = load_circuit(d, patch, basis, 13, noisy=True).detector_error_model(decompose_errors=True)
            e1, _ = graphlike_edges(load_dem(d, patch, basis, 13, "si1000")); e2, _ = graphlike_edges(rebuilt)
            k1, k2 = set(e1), set(e2)
            res[f"willow_d{d}_{patch}_{basis}_r13_shipped_vs_rebuilt"] = {"edges_shipped": len(k1), "edges_rebuilt": len(k2), "only_shipped": len(k1 - k2), "only_rebuilt": len(k2 - k1),
                "p_sum_only_rebuilt": sum(e2[k]["p"] for k in k2 - k1), "p_sum_only_shipped": sum(e1[k]["p"] for k in k1 - k2),
                "obs_flag_differs": sum(1 for k in k1 & k2 if e1[k]["obs"] != e2[k]["obs"]), "max_abs_p_diff_common": max(abs(e1[k]["p"] - e2[k]["p"]) for k in k1 & k2)}
            res[f"willow_d{d}_{patch}_{basis}_r13_rebuilt"] = describe(circ, rebuilt, "rebuilt from noisy circuit")
        if d > 3:
            c = utils.generate_stim_circuit(d, 1e-3, 13)
            res[f"stim_d{d}_r13"] = describe(c, c.detector_error_model(decompose_errors=True), f"Stim rotated_memory_x d{d} 13 rounds SI1000 p=1e-3")
    c = utils.generate_stim_circuit(3, 1e-3, 13)
    res["stim_d3_r13"] = describe(c, c.detector_error_model(decompose_errors=True), "Stim rotated_memory_x d3 13 rounds SI1000 p=1e-3")
    atomic_write_json(os.path.join(ART, "validation", "rules_description.json"), res)
    for k, v in res.items():
        if "shipped_vs_rebuilt" in k: print(k, v); continue
        for conv in ("obs", "all"):
            s = v[conv]
            print(k, conv, "det/layer", s["detectors_by_layer"][:3], s["detectors_by_layer"][-2:], "stages", s["stages"], s["total_stages"], "dropped", s["dropped"], "comp", v["n_components"], v["n_components_with_observable"], "amb", v["n_obs_flag_ambiguous_edges"])
            print("    templates", {c: x["n_templates"] for c, x in s["classes"].items()}, "p-share", {c: round(x, 3) for c, x in s["p_share_by_class"].items()})
            if conv == "obs" and ("d5" in k or "d3" in k): print("    disp", s["displacements"])
