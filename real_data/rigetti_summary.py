"""Phase 7, part D summary: reads artifacts/phase7/D/<key>_<group>.json, writes artifacts/phase7/summary_rigetti.json.
s8 = stability-8 without resets (12 run lengths, 4 to 26 rounds); s8r = with unconditional resets (6 run
lengths, 4 to 24 rounds); s9 = the 9-qubit run (28 rounds, no reset)."""
import glob, json, os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ART = os.path.join(ROOT, "artifacts", "phase7")


def wmean(vals, ses):
    v, s = np.array(vals, float), np.array(ses, float); w = 1 / np.maximum(s, 1e-9) ** 2
    return [float((w * v).sum() / w.sum()), float(1 / np.sqrt(w.sum())), len(v)]


def ms(x):
    x = np.array(x, float)
    return {"mean": float(x.mean()), "se_over_groups": float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else None, "min": float(x.min()), "max": float(x.max()), "n_groups": len(x)}


def slope(xs, ys):
    xs, ys = np.array(xs, float), np.array(ys, float)
    if len(xs) < 3: return None
    A = np.stack([xs, np.ones_like(xs)], 1); c, res, *_ = np.linalg.lstsq(A, ys, rcond=None)
    r = ys - A @ c; s2 = (r ** 2).sum() / (len(xs) - 2); cov = s2 * np.linalg.inv(A.T @ A)
    return {"slope_per_round": float(c[0]), "slope_se": float(np.sqrt(cov[0, 0])), "intercept": float(c[1]), "value_first": float(ys[0]), "value_last": float(ys[-1]), "rounds": [int(xs[0]), int(xs[-1])]}


def main():
    G = {}
    for fn in glob.glob(os.path.join(ART, "D", "*.json")):
        o = json.load(open(fn)); G[(o["key"], o["rounds"])] = o
    S = {"groups": sorted([f"{k[0]}:{k[1]}" for k in G])}
    # ---- D2
    S["D2"] = {f"{k[0]}:{k[1]}": {"reset": o["reset"], "measurements": o["D2"]["stim_measurements_per_qubit"], "hdf5_soft_columns": o["D2"]["hdf5_soft_columns"],
                                  "soft_dtype": sorted(set(o["D2"]["soft_dtype"].values())), "cz_per_round": o["D2"]["cz_per_round_per_qubit"], "cz_partners": o["D2"]["cz_partners"],
                                  "ancillas": o["ancillas"], "data_qubits": o["data_qubits"]} for k, o in sorted(G.items())}
    for key in ("s8", "s8r", "s9"):
        gs = sorted([(k[1], o) for k, o in G.items() if k[0] == key])
        if not gs: continue
        K = {"run_lengths": [r for r, _ in gs]}
        anc = [str(q) for q in gs[0][1]["ancillas"]]; dq = [str(q) for q in gs[0][1]["data_qubits"]]
        chk = {}
        for q in anc:
            e = {"groups_with_cluster": [r for r, o in gs if o["checks"][q]["has_cluster"]],
                 "cluster_weight_by_run_length": {r: o["checks"][q].get("cluster", {}).get("weight") for r, o in gs},
                 "cluster_across_widths": {r: o["checks"][q].get("cluster", {}).get("across_widths") for r, o in gs}}
            ok = [(r, o["checks"][q]) for r, o in gs if o["checks"][q]["has_cluster"]]
            e["final_leaked_by_run_length"] = {r: c["final_readout_leaked"] for r, c in ok}
            e["final_leaked_slope"] = slope([r for r, _ in ok], [c["final_readout_leaked"][0] for _, c in ok])
            e["final_hmm_by_run_length"] = {r: c["hmm"]["leaked_by_round"][-1] for r, c in ok}
            if ok:
                rl, cl = ok[-1]
                e["longest_run"] = {"rounds": rl, "leaked_by_round_thresholded": cl["leaked_by_round_thresholded"], "leaked_by_round_hmm": cl["hmm"]["leaked_by_round"],
                                    "leaked_by_round_mean_posterior": cl["leaked_by_round_mean_posterior"]}
                # per-round share averaged over all groups that contain that round
                mx = max(r for r, _ in ok); byr = []
                for t in range(mx):
                    v = [c["leaked_by_round_thresholded"][t] for r, c in ok if r > t]; byr.append([float(np.mean(v)), float(np.std(v)), len(v)])
                e["leaked_by_round_over_groups"] = byr
                e["hmm"] = {n: ms([c["hmm"][n][0] for _, c in ok]) for n in ("onset_after_1", "onset_after_0", "onset_ratio_1_over_0", "stay_leaked", "return_per_round")}
                e["hmm"]["onset_ratio_weighted"] = wmean([c["hmm"]["onset_ratio_1_over_0"][0] for _, c in ok], [c["hmm"]["onset_ratio_1_over_0"][1] for _, c in ok])
                e["hmm"]["return_to_0"] = ms([c["hmm"]["return_to_0"] for _, c in ok]); e["hmm"]["return_to_1"] = ms([c["hmm"]["return_to_1"] for _, c in ok])
                e["hmm"]["steady_state_leaked"] = ms([(lambda T: (lambda w, v: float(np.real(v[:, np.argmax(np.real(w))] / v[:, np.argmax(np.real(w))].sum())[2]))(*np.linalg.eig(np.array(T).T)))(c["hmm"]["T"]) for _, c in ok])
                for nm in ("onset", "sustained_onset"):
                    k1 = sum(c["onset_raw"][nm]["k1_n1_k0_n0"][0] for _, c in ok); n1 = sum(c["onset_raw"][nm]["k1_n1_k0_n0"][1] for _, c in ok)
                    k0 = sum(c["onset_raw"][nm]["k1_n1_k0_n0"][2] for _, c in ok); n0 = sum(c["onset_raw"][nm]["k1_n1_k0_n0"][3] for _, c in ok)
                    if k1 and k0:
                        r = (k1 / n1) / (k0 / n0); sl = np.sqrt(1 / k1 + 1 / k0)
                        e[f"raw_{nm}"] = {"after_1": k1 / n1, "after_0": k0 / n0, "k1": k1, "n1": n1, "k0": k0, "n0": n0, "ratio": r, "ci95": [r * np.exp(-1.96 * sl), r * np.exp(1.96 * sl)],
                                          "ratio_by_group": {rr: c["onset_raw"][nm]["ratio"] for rr, c in ok}}
                e["persistence_raw"] = {n: ms([c["persistence_raw"][n] for _, c in ok]) for n in ("P(leak next | leak now)", "P(leak next | not leak now)")}
                h = np.sum([np.array(c["lifetime_hist_raw"]["uncensored"]) for _, c in ok], 0); ha = np.sum([np.array(c["lifetime_hist_raw"]["all"]) for _, c in ok], 0)
                e["lifetime_hist_uncensored"] = h.tolist(); e["lifetime_hist_all"] = ha.tolist()
                e["lifetime_mean_rounds_raw"] = float((h * np.arange(len(h))).sum() / max(h.sum(), 1))
                e["lifetime_share_ge2"] = float(h[2:].sum() / max(h.sum(), 1)); e["lifetime_share_ge3"] = float(h[3:].sum() / max(h.sum(), 1))
                e["hard_bit_of_leaked"] = ms([c["hard_bit_of_leaked"] for _, c in ok if c["hard_bit_of_leaked"] is not None]) if any(c["hard_bit_of_leaked"] is not None for _, c in ok) else None
                nb = {}
                for _, c in ok:
                    for kk, v in c["neighbour_flags"].items(): nb.setdefault(kk, []).append(v)
                e["neighbour_flags"] = {kk: {"difference": wmean([v["round_matched_difference"] for v in vs], [v["se"] for v in vs]),
                                             "flag_rate_leaked": float(np.sum([v["flag_rate_leaked"] * v["n_leaked"] for v in vs]) / np.sum([v["n_leaked"] for v in vs])),
                                             "flag_rate_not_leaked": float(np.mean([v["flag_rate_not_leaked"] for v in vs])), "n_leaked": int(np.sum([v["n_leaked"] for v in vs]))} for kk, vs in nb.items()}
            # classifier-free tail, every group
            e["tail_final_below"] = {r: o["checks"][q]["offaxis_tail_share_final"]["below_-3"] for r, o in gs}
            e["tail_first_below"] = {r: o["checks"][q]["offaxis_tail_share_first"]["below_-3"] for r, o in gs}
            e["tail_final_above"] = {r: o["checks"][q]["offaxis_tail_share_final"]["above_+3"] for r, o in gs}
            e["tail_final_slope"] = slope([r for r, _ in gs], [o["checks"][q]["offaxis_tail_share_final"]["below_-3"] for _, o in gs])
            chk[q] = e
        K["checks"] = chk
        dat = {}
        for q in dq:
            e = {"groups_with_cluster": [r for r, o in gs if o["data"][q]["has_cluster"]],
                 "cluster_weight_by_run_length": {r: o["data"][q]["cluster"]["weight"] for r, o in gs},
                 "cluster_across_widths": {r: o["data"][q]["cluster"]["across_widths"] for r, o in gs},
                 "cluster_along_from_c1_widths": {r: o["data"][q]["cluster"]["along_from_c1_widths"] for r, o in gs},
                 "cluster_weight_slope": slope([r for r, _ in gs], [o["data"][q]["cluster"]["weight"] for _, o in gs]),
                 "tail_final_below": {r: o["data"][q]["offaxis_tail_share"]["below_-3"] for r, o in gs},
                 "tail_final_above": {r: o["data"][q]["offaxis_tail_share"]["above_+3"] for r, o in gs},
                 "tail_final_slope": slope([r for r, _ in gs], [o["data"][q]["offaxis_tail_share"]["below_-3"] for _, o in gs])}
            ok = [(r, o["data"][q]) for r, o in gs if o["data"][q]["has_cluster"]]
            e["final_leaked_by_run_length"] = {r: c["final_readout_leaked"] for r, c in ok}
            e["final_leaked_slope"] = slope([r for r, _ in ok], [c["final_readout_leaked"][0] for _, c in ok])
            e["hard_bit_of_leaked"] = {r: c["hard_bit_of_leaked"] for r, c in ok}
            nb = {}
            for _, c in ok:
                for kk, v in c.get("neighbour_flags", {}).items(): nb.setdefault(kk, []).append(v)
            e["neighbour_flags"] = {kk: {"difference": wmean([v["difference"] for v in vs], [v["se"] for v in vs]), "adjacent": vs[0]["adjacent"]} for kk, vs in nb.items()}
            dat[q] = e
        K["data"] = dat
        S[key] = K
    with open(os.path.join(ART, "summary_rigetti.json"), "w") as f: json.dump(S, f, indent=1)
    return S


if __name__ == "__main__":
    S = main()
    for key in ("s8", "s8r", "s9"):
        if key not in S: continue
        print("=====", key, S[key]["run_lengths"])
        for q, e in S[key]["checks"].items():
            print("check", q, "cluster in", e["groups_with_cluster"])
            print("   weight", {r: round(w, 4) if w else None for r, w in e["cluster_weight_by_run_length"].items()})
            print("   final leaked thr", {r: round(v[0], 4) for r, v in e["final_leaked_by_run_length"].items()}, "slope", e["final_leaked_slope"] and (round(e["final_leaked_slope"]["slope_per_round"], 5), round(e["final_leaked_slope"]["slope_se"], 5)))
            print("   tail final", {r: round(v, 4) for r, v in e["tail_final_below"].items()}, "slope", e["tail_final_slope"] and (round(e["tail_final_slope"]["slope_per_round"], 6), round(e["tail_final_slope"]["slope_se"], 6)), "first", round(np.mean(list(e["tail_first_below"].values())), 4), "above", round(np.mean(list(e["tail_final_above"].values())), 4))
            if "hmm" in e:
                h = e["hmm"]; print("   hmm on1", round(h["onset_after_1"]["mean"], 5), "on0", round(h["onset_after_0"]["mean"], 5), "ratio", round(h["onset_ratio_1_over_0"]["mean"], 2), h["onset_ratio_1_over_0"]["se_over_groups"], (h["onset_ratio_1_over_0"]["min"], h["onset_ratio_1_over_0"]["max"]), "stay", round(h["stay_leaked"]["mean"], 3), "steady", round(h["steady_state_leaked"]["mean"], 4), "ret0/1", round(h["return_to_0"]["mean"], 3), round(h["return_to_1"]["mean"], 3))
                for nm in ("raw_onset", "raw_sustained_onset"):
                    if nm in e: print("  ", nm, round(e[nm]["after_1"], 5), round(e[nm]["after_0"], 5), round(e[nm]["ratio"], 2), np.round(e[nm]["ci95"], 2), e[nm]["k1"], e[nm]["k0"])
                print("   persist", round(e["persistence_raw"]["P(leak next | leak now)"]["mean"], 3), round(e["persistence_raw"]["P(leak next | not leak now)"]["mean"], 4), "life", e["lifetime_hist_uncensored"][:8], "hard", e["hard_bit_of_leaked"] and round(e["hard_bit_of_leaked"]["mean"], 3))
                print("   byround", [round(v[0], 4) for v in e["leaked_by_round_over_groups"]][::3])
                print("   nb", {k: (round(v["difference"][0], 3), round(v["difference"][1], 3)) for k, v in e["neighbour_flags"].items() if "lag0" in k or "lag1" in k})
        for q, e in S[key]["data"].items():
            print("data", q, "cluster in", e["groups_with_cluster"], "weight", {r: round(w, 3) for r, w in e["cluster_weight_by_run_length"].items()})
            print("   across", {r: round(w, 2) for r, w in e["cluster_across_widths"].items()}, "along", {r: round(w, 2) for r, w in e["cluster_along_from_c1_widths"].items()})
            print("   tail below", {r: round(v, 4) for r, v in e["tail_final_below"].items()}, "slope", e["tail_final_slope"] and (round(e["tail_final_slope"]["slope_per_round"], 6), round(e["tail_final_slope"]["slope_se"], 6)), "above", round(np.mean(list(e["tail_final_above"].values())), 4))
            print("   final leaked", {r: round(v[0], 4) for r, v in e["final_leaked_by_run_length"].items()}, "nb", {k: (round(v["difference"][0], 3), round(v["difference"][1], 3), v["adjacent"]) for k, v in e["neighbour_flags"].items() if "last-0" in k})
