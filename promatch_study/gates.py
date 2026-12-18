'''
Phase 10 gates that do not need the upstream binary.
  G-graph  the "paper" circuit built here with standard stim gives the same decoding graph as upstream's own
           circuit (edges, probabilities, observable up to stabilizers is not compared: only the graph)
  A5       with the cap so high that Promatch never acts, the result equals MWPM exactly
  extra    MWPM on the one-check-type graph agrees with PyMatching on the full detector error model
Writes artifacts/phase10/gates/gates.json.
'''
import json, sys, time
from os import path
import numpy as np
sys.path.insert(0, path.abspath(path.join(path.dirname(__file__), "..")))
from promatch_study import pm_core, pm_graph

out = {}
# -- graph equivalence with upstream ----------------------------------------------------------------------
for d in (11, 13):
    folder = path.join(pm_graph.CACHE, f"up_d{d}_p1e-4")
    if not path.exists(path.join(folder, "graph.txt")):
        continue
    U = pm_graph.load_upstream_dump(folder)
    S = pm_graph.get_setup("paper", d, 1e-4)
    G = S.G
    def canon(g):
        key = {i: tuple(np.round(g.coords[i], 6)) for i in range(g.N)}
        e = {}
        for u, v, p in zip(g.eu, g.ev, g.ep):
            e[frozenset((key[int(u)], key[int(v)]))] = p
        b = {key[int(u)]: g.bp[u] for u in np.flatnonzero(np.isfinite(g.bw))}
        return e, b
    # upstream detector coordinates carry the round in the third entry only through DEM shifts; compare by
    # (x, y, round) where round is recovered from the detector index
    per = (d * d - 1) // 2
    U.coords[:, 2] = np.arange(U.N) // per
    eu, bu = canon(U)
    eg, bg = canon(G)
    same_keys = set(eu) == set(eg) and set(bu) == set(bg)
    rel = max([abs(eu[k] - eg[k]) / eu[k] for k in eu if k in eg] + [abs(bu[k] - bg[k]) / bu[k] for k in bu if k in bg])
    out[f"graph_same_as_upstream_d{d}"] = {"N_ours": int(G.N), "N_upstream": int(U.N), "edges_ours": len(eg),
                                           "edges_upstream": len(eu), "same_edge_set": bool(same_keys),
                                           "max_relative_probability_difference": float(rel),
                                           "pass": bool(same_keys and rel < 1e-6 and G.N == U.N)}
    print(f"graph d={d}:", out[f"graph_same_as_upstream_d{d}"], flush=True)

# -- A5 and the sub-graph MWPM check ----------------------------------------------------------------------
a5 = {}
for regime, d, p, n in (("our", 7, 1e-3, 400000), ("our", 9, 1e-3, 200000), ("our", 11, 1e-3, 100000),
                        ("our", 11, 5e-4, 100000), ("paper", 11, 5e-4, 200000), ("paper", 13, 5e-4, 100000)):
    S = pm_graph.get_setup(regime, d, p)
    core = pm_core.Core(S.G)
    smp = S.sampler(20261218 + d)
    det, obs, _ = smp.sample(shots=n)
    flags = det[:, S.det_of_node]
    mw, mww = S.G.matching.decode_batch(flags, return_weights=True)
    fptr, fidx = pm_core.flags_to_csr(flags)
    r = core.run(fptr, fidx, cap=10**6)
    pred, wt = core.finish(r)
    full = S.full_matching.decode_batch(det)[:, 0]
    k = f"{regime}_d{d}_p{p:g}"
    a5[k] = {"shots": n, "outcomes_different_from_mwpm": int((pred != mw[:, 0]).sum()),
             "weights_different_from_mwpm": int((np.abs(wt - mww) > 1e-9).sum()),
             "matches_made_by_promatch": int(r["steps"].sum()), "cycles": int(r["cycles"].sum()),
             "mwpm_errors": int((mw[:, 0] != obs[:, 0]).sum()),
             "subgraph_mwpm_differs_from_full_dem_pymatching": int((mw[:, 0] != full).sum()),
             "full_dem_pymatching_errors": int((full != obs[:, 0]).sum())}
    a5[k]["pass"] = a5[k]["outcomes_different_from_mwpm"] == 0 and a5[k]["weights_different_from_mwpm"] == 0 \
        and a5[k]["matches_made_by_promatch"] == 0
    print("A5", k, a5[k], flush=True)
out["A5"] = a5
out["A5_pass"] = all(v["pass"] for v in a5.values())
with open(path.join(pm_graph.REPO, "artifacts", "phase10", "gates", "gates.json"), "w") as f:
    json.dump(out, f, indent=1)
print("A5 pass:", out["A5_pass"])
