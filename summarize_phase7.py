"""Phase 7 summary of the Willow part (C1-C5): reads artifacts/phase7/willow/<source>/*.json, writes
artifacts/phase7/summary_willow.json, artifacts/phase7/tables_willow.md and the plots.
Run:  python summarize_phase7.py
Every table states distance, basis, rounds, data source, prior and detector convention."""
import glob, json, os, sys
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "real_data"))
from common import ART, PLOTS, ROUNDS_ALL, ROUNDS_LER, RUNGS, atomic_write_json, ler_per_cycle, load_dem

SOURCES = ("real",) + RUNGS
SYN_ROUNDS = (1, 10, 13, 30, 50, 70)
LAW = lambda d, p: float(np.exp(-80.9 * d ** 3.32 * p ** 1.95))      # phases 1-5, standard circuit


def load_all():
    R = defaultdict(dict)
    for s in SOURCES:
        for fn in glob.glob(os.path.join(ART, "willow", s, "*.json")):
            o = json.load(open(fn)); R[s][(o["d"], o["patch"], o["basis"], o["rounds"])] = o
    return R


def mean_se(x):
    x = np.asarray(x, float)
    return [float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x))) if len(x) > 1 else float("nan"), int(len(x))]


def coverage(R, src, d, key, rounds=None, by="pooled"):
    """Per-block coverage pooled over the selected configurations; also per (patch, basis)."""
    nb = nr = 0; per = defaultdict(lambda: [0, 0])
    for (dd, patch, basis, r), o in R[src].items():
        if dd != d or key not in o or (rounds is not None and r not in rounds): continue
        e = o[key]; nb += e["n_blocks"]; nr += e["n_blocks_resolved"]
        per[(patch, basis)][0] += e["n_blocks"]; per[(patch, basis)][1] += e["n_blocks_resolved"]
    if nb == 0: return None
    pp = {k: v[1] / v[0] for k, v in per.items()}
    return {"coverage": nr / nb, "n_blocks": nb, "per_patch_basis": {f"{k[0]}|{k[1]}": v for k, v in pp.items()},
            "min": min(pp.values()), "max": max(pp.values()), "n_configs": sum(1 for k in R[src] if k[0] == d and (rounds is None or k[3] in rounds))}


def ler(R, src, d, key, mw):
    """Leaderboard method: mean over configurations (all patches, both bases, rounds 10/13/30) of the per-cycle
    logical error rate. Also pooled counts and paired discordant counts."""
    a = defaultdict(int); pc_m, pc_p, runs_res, wrong = [], [], [], []
    by_r = defaultdict(lambda: defaultdict(int))
    for (dd, patch, basis, r), o in R[src].items():
        if dd != d or r not in ROUNDS_LER or key not in o or "ler" not in o[key] or mw not in o[key]["ler"]: continue
        e = o[key]; L = e["ler"][mw]; n = o["shots"]
        pc_m.append(ler_per_cycle(L["mwpm_errors"] / n, r)); pc_p.append(ler_per_cycle(L["pg_mwpm_errors"] / n, r))
        for k, v in L.items(): a[k] += v; by_r[r][k] += v
        a["shots"] += n; a["runs_resolved"] += e["n_runs_resolved"]; a["wrong_resolved"] += e["n_wrong_resolved"]
        by_r[r]["shots"] += n; by_r[r]["runs_resolved"] += e["n_runs_resolved"]; by_r[r]["wrong_resolved"] += e["n_wrong_resolved"]
        by_r[r]["pc_m"] += ler_per_cycle(L["mwpm_errors"] / n, r); by_r[r]["pc_p"] += ler_per_cycle(L["pg_mwpm_errors"] / n, r); by_r[r]["n"] += 1
    if not pc_m: return None
    b, c = a["discordant_pg_wrong_mwpm_right"], a["discordant_pg_right_mwpm_wrong"]
    ratio = float(np.mean(pc_p) / np.mean(pc_m))
    # standard error of the ratio from the paired discordant counts (delta method on pooled error counts)
    se_ratio = float(np.sqrt(b + c) / max(a["mwpm_errors"], 1))
    out = {"n_configs": len(pc_m), "ler_per_cycle_mwpm": float(np.mean(pc_m)), "ler_per_cycle_pg_mwpm": float(np.mean(pc_p)), "ratio": ratio, "ratio_se": se_ratio,
           "mwpm_errors": a["mwpm_errors"], "pg_mwpm_errors": a["pg_mwpm_errors"], "pg_wrong_mwpm_right": b, "pg_right_mwpm_wrong": c,
           "mcnemar_z": float((b - c) / np.sqrt(max(b + c, 1))), "shots": a["shots"],
           "share_runs_resolved": a["runs_resolved"] / a["shots"], "wrong_resolved_rate": a["wrong_resolved"] / max(a["runs_resolved"], 1), "wrong_resolved": a["wrong_resolved"],
           "resolved_runs_mwpm_error_rate": a["resolved_runs_mwpm_errors"] / max(a["runs_resolved"], 1),
           "by_rounds": {r: {"share_runs_resolved": v["runs_resolved"] / v["shots"], "wrong_resolved_rate": v["wrong_resolved"] / max(v["runs_resolved"], 1),
                             "wrong_resolved": v["wrong_resolved"], "runs_resolved": v["runs_resolved"],
                             "resolved_runs_mwpm_error_rate": v["resolved_runs_mwpm_errors"] / max(v["runs_resolved"], 1),
                             "ler_per_cycle_mwpm": v["pc_m"] / v["n"], "ler_per_cycle_pg_mwpm": v["pc_p"] / v["n"], "ratio": v["pc_p"] / v["pc_m"],
                             "pg_wrong_mwpm_right": v["discordant_pg_wrong_mwpm_right"], "pg_right_mwpm_wrong": v["discordant_pg_right_mwpm_wrong"]} for r, v in sorted(by_r.items())}}
    return out


def p_effective(d, patch, basis, f_target, rounds=30):
    """Scale s of the shipped SI1000 prior (p = 1e-3) whose mean detection fraction equals f_target."""
    dem = load_dem(d, patch, basis, rounds, "si1000")
    ps, ds = [], []
    for inst in dem.flattened():
        if inst.type != "error": continue
        p = inst.args_copy()[0]
        dets = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id(): dets ^= {t.val}
        for k in dets: ps.append(p); ds.append(k)
    ps, ds = np.array(ps), np.array(ds); n = dem.num_detectors
    def f(s):
        lg = np.zeros(n); np.add.at(lg, ds, np.log(np.clip(1 - 2 * s * ps, 1e-9, 1)))
        return float(((1 - np.exp(lg)) / 2).mean())
    lo, hi = 0.1, 20.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if f(mid) < f_target: lo = mid
        else: hi = mid
    return 1e-3 * (lo + hi) / 2, f(1.0)


def c4(R, d, conv="obs", variants=("binomial", "empirical")):
    """Forwarded-block content, real versus each rung, per (patch, basis) then mean and standard error of the
    paired difference real - fit across (patch, basis, rounds) configurations."""
    out = {}
    key = f"si1000|{conv}"
    def stats(o):
        e = o[key]; x = e["extra"]; h = np.array(x["residual_count_hist"], float); s = {}
        nf = h.sum()
        if nf == 0: return None
        s["forwarded_share"] = 1 - e["n_blocks_resolved"] / e["n_blocks"]
        s["residual_mean"] = float((h * np.arange(31)).sum() / nf)
        s["residual_share_ge3"] = float(h[3:].sum() / nf); s["residual_share_ge5"] = float(h[5:].sum() / nf)
        c = x["concentration"]; s["concentration_all"] = c["flags_within_best_qubit"] / max(c["flags_total"], 1)
        s["concentration_ge3"] = c["count_ge3"]["flags_within_best_qubit"] / max(c["count_ge3"]["flags_total"], 1) if c["count_ge3"]["flags_total"] else np.nan
        rb = np.array(x["residual_by_check"], float); lb = np.array(x["layers_by_check"], float); m = lb > 0
        rate = rb[m] / lb[m]; s["check_max_over_mean"] = float(rate.max() / rate.mean()); s["check_cv"] = float(rate.std() / rate.mean())
        raw = np.array(x["raw_by_check"], float)[m] / lb[m]; s["raw_check_cv"] = float(raw.std() / raw.mean())
        if "c5" in x:
            for v in variants:
                c5 = x["c5"][v]; b = o["burst"][v]
                s[f"burst_share_fwd_{v}"] = c5["n_forwarded_blocks_with_burst"] / max(c5["n_forwarded_blocks"], 1)
                nres = e["n_blocks_resolved"]; s[f"burst_share_resolved_{v}"] = c5["n_resolved_blocks_with_burst"] / max(nres, 1)
                s[f"burst_share_runs_{v}"] = b["n_runs_with_burst"] / o["shots"]
                s[f"burst_rate_per_qubit_layer_{v}"] = b["n_flagged_qubit_layers"] / b["n_qubit_layers"]
                dh = np.array(b["duration_hist"], float); nd = dh.sum()
                s[f"burst_dur_mean_{v}"] = float((dh * np.arange(len(dh))).sum() / nd) if nd else np.nan
                s[f"burst_dur_ge5_share_{v}"] = float(dh[5:].sum() / nd) if nd else np.nan
                s[f"burst_dur_ge8_per_run_{v}"] = float(dh[8:].sum() / o["shots"])
                s[f"c5_rescued_of_forwarded_{v}"] = c5["n_rescued_blocks"] / max(c5["n_forwarded_blocks"], 1)
                s[f"c5_rescued_of_burst_fwd_{v}"] = c5["n_rescued_blocks"] / max(c5["n_forwarded_blocks_with_burst"], 1) if c5["n_forwarded_blocks_with_burst"] else np.nan
                s[f"c5_control_rescued_of_masked_{v}"] = c5["control_n_rescued_blocks"] / max(c5["control_n_forwarded_blocks_under_mask"], 1) if c5["control_n_forwarded_blocks_under_mask"] else np.nan
        if "autocorr" in o:
            for lag, a in o["autocorr"].items(): s[f"autocorr_lag{lag}"] = a["mean"]
            lags = [a["mean"] for lag, a in o["autocorr"].items() if int(lag) >= 3]
            if lags: s["autocorr_lag3to10_mean"] = float(np.mean(lags))
        return s
    per = {src: {} for src in SOURCES}
    for src in SOURCES:
        for k, o in R[src].items():
            if k[0] != d or k[3] < 10 or key not in o or "extra" not in o[key]: continue
            st = stats(o)
            if st: per[src][k] = st
    names = sorted(set(n for s in per.values() for st in s.values() for n in st))
    for n in names:
        row = {}
        for src in SOURCES:
            v = [st[n] for st in per[src].values() if n in st and np.isfinite(st[n])]
            if v: row[src] = mean_se(v)
        # paired difference real - fit over configurations present in both, then averaged within (patch, basis) first
        pb = defaultdict(list)
        for k, st in per["real"].items():
            if k in per["fit"] and n in st and n in per["fit"][k] and np.isfinite(st[n]) and np.isfinite(per["fit"][k][n]): pb[(k[1], k[2])].append(st[n] - per["fit"][k][n])
        if pb:
            dv = [np.mean(v) for v in pb.values()]; row["real_minus_fit"] = mean_se(dv)
            allv = [x for v in pb.values() for x in v]; row["real_minus_fit_over_configs"] = mean_se(allv)
            m, se, nn = row["real_minus_fit"] if nn_ok(row["real_minus_fit"]) else row["real_minus_fit_over_configs"]
            row["z"] = float(m / se) if se and np.isfinite(se) and se > 0 else None
            row["z_basis"] = "patch-basis units" if nn_ok(row["real_minus_fit"]) else "configurations (one patch)"
        out[n] = row
    # duration histograms pooled
    for v in variants:
        for src in ("real", "fit"):
            h = np.zeros(41); shots = 0
            for k, o in R[src].items():
                if k[0] == d and k[3] >= 30 and "burst" in o: h += np.array(o["burst"][v]["duration_hist"]); shots += o["shots"]
            out[f"_duration_hist_{v}_{src}"] = {"hist": h.tolist(), "shots": shots}
    for src in ("real", "fit"):
        h = np.zeros(31)
        for k, o in R[src].items():
            if k[0] == d and k[3] >= 10 and key in o and "extra" in o[key]: h += np.array(o[key]["extra"]["residual_count_hist"])
        out[f"_residual_hist_{src}"] = h.tolist()
    return out


def nn_ok(ms): return ms[2] >= 4


def main():
    R = load_all()
    S = {"n_files": {s: len(R[s]) for s in SOURCES}}
    # ---- validation of MWPM against stored results
    chk = {"si1000": [0, 0], "rl": [0, 0]}
    for k, o in R["real"].items():
        if k[3] not in ROUNDS_LER: continue
        for pr in ("si1000", "rl"):
            st = o.get(f"stored_mwpm_errors_{pr}")
            if st is None: continue
            chk[pr][1] += 1; chk[pr][0] += int(st == o[f"{pr}|obs"]["ler"][pr]["mwpm_errors"])
    S["mwpm_matches_stored"] = {k: {"configs_matching": v[0], "configs_checked": v[1]} for k, v in chk.items()}
    # ---- C1 / C2
    for d in (3, 5, 7):
        D = {}
        for conv in ("obs", "all"):
            for src in SOURCES:
                priors = ("si1000", "rl") if src == "real" else ("si1000",)
                for pr in priors:
                    key = f"{pr}|{conv}"; tag = f"{src}|{pr}|{conv}"
                    e = {"all_rounds": coverage(R, src, d, key), "rounds_le70": coverage(R, src, d, key, SYN_ROUNDS), "rounds_ler": coverage(R, src, d, key, ROUNDS_LER),
                         "by_rounds": {r: (coverage(R, src, d, key, (r,)) or {}).get("coverage") for r in ROUNDS_ALL}}
                    # first / last / middle blocks, runs of >= 3 blocks
                    f = l = m = nf = nm = 0
                    for (dd, patch, basis, r), o in R[src].items():
                        if dd != d or key not in o: continue
                        x = o[key]
                        if x["blocks_per_run"] < 3: continue
                        f += x["n_blocks_resolved_first"]; l += x["n_blocks_resolved_last"]; nf += o["shots"]
                        m += x["n_blocks_resolved"] - x["n_blocks_resolved_first"] - x["n_blocks_resolved_last"]; nm += x["n_blocks"] - 2 * o["shots"]
                    if nf: e["first_block"] = f / nf; e["last_block"] = l / nf; e["middle_blocks"] = m / nm
                    e["ler"] = {mw: ler(R, src, d, key, mw) for mw in ((pr,) if src == "real" else ("si1000", "matched"))}
                    st = [o[key]["stages"] for k, o in R[src].items() if k[0] == d and key in o]
                    e["stages"] = sorted(set(st))
                    D[tag] = e
        # paired real - rung coverage difference per (patch, basis), convention obs, SI1000 prior
        for conv in ("obs", "all"):
            for rung in RUNGS:
                a = D[f"real|si1000|{conv}"]["rounds_le70" if rung == "syndrome" else "all_rounds"]; b = D[f"{rung}|si1000|{conv}"]["rounds_le70" if rung == "syndrome" else "all_rounds"]
                if not a or not b: continue
                ks = sorted(set(a["per_patch_basis"]) & set(b["per_patch_basis"]))
                dv = [a["per_patch_basis"][k] - b["per_patch_basis"][k] for k in ks]
                D[f"gap_real_minus_{rung}|{conv}"] = {"pooled": a["coverage"] - b["coverage"], "per_patch_basis_mean_se": mean_se(dv), "min": min(dv), "max": max(dv)}
                # for d = 7 (one patch): spread across round counts and bases
                dr = []
                for (dd, patch, basis, r), o in R["real"].items():
                    k2 = (dd, patch, basis, r)
                    if dd == d and k2 in R[rung] and r >= 10:
                        x, y = o[f"si1000|{conv}"], R[rung][k2][f"si1000|{conv}"]
                        dr.append(x["n_blocks_resolved"] / x["n_blocks"] - y["n_blocks_resolved"] / y["n_blocks"])
                if dr: D[f"gap_real_minus_{rung}|{conv}"]["per_config_mean_sd"] = [float(np.mean(dr)), float(np.std(dr)), len(dr), float(np.min(dr)), float(np.max(dr))]
        # ---- C3
        c3 = []
        pbs = sorted(set((k[1], k[2]) for k in R["real"] if k[0] == d))
        for patch, basis in pbs:
            o = R["real"].get((d, patch, basis, 30))
            if o is None: continue
            pe, f_si = p_effective(d, patch, basis, o["detection_fraction"])
            row = {"patch": patch, "basis": basis, "detection_fraction_real": o["detection_fraction"], "detection_fraction_si1000_prior": f_si, "p_eff": pe, "law_coverage": LAW(d, pe)}
            for src in ("real", "fit", "si1000"):
                nb = nr = 0
                for r in ROUNDS_ALL:
                    x = R[src].get((d, patch, basis, r))
                    if x and "si1000|obs" in x: nb += x["si1000|obs"]["n_blocks"]; nr += x["si1000|obs"]["n_blocks_resolved"]
                row[f"coverage_{src}"] = nr / nb if nb else None
            c3.append(row)
        D["c3"] = c3; D["c3_law_at_p1e-3"] = LAW(d, 1e-3)
        D["c4_obs"] = c4(R, d, "obs"); D["c4_all"] = c4(R, d, "all")
        # per-patch heterogeneity of forwarding (rounds pooled)
        het = {}
        for src in ("real", "fit"):
            cov = D[f"{src}|si1000|obs"]["all_rounds"]
            if cov: v = np.array(list(cov["per_patch_basis"].values())); het[src] = {"forwarded_min": float(1 - v.max()), "forwarded_max": float(1 - v.min()), "forwarded_sd": float(v.std()), "n": len(v)}
        D["patch_heterogeneity"] = het
        # detection fraction by layer (drift), 250-round runs
        drift = {}
        for src in ("real", "fit"):
            v = [np.array(o["detection_fraction_by_layer"]) for k, o in R[src].items() if k[0] == d and k[3] == 250]
            if v:
                m = np.mean(v, 0); drift[src] = {"layers_2_10": float(m[2:11].mean()), "layers_120_130": float(m[120:131].mean()), "layers_240_249": float(m[240:250].mean()), "by_layer": np.round(m, 5).tolist()}
        D["drift_250_rounds"] = drift
        S[f"d{d}"] = D
    atomic_write_json(os.path.join(ART, "summary_willow.json"), S)
    return S


if __name__ == "__main__":
    S = main()
    print(json.dumps(S["n_files"]), S["mwpm_matches_stored"])
    for d in (3, 5, 7):
        D = S[f"d{d}"]
        for tag in [f"{s}|si1000|obs" for s in SOURCES] + ["real|rl|obs", "real|si1000|all", "fit|si1000|all"]:
            e = D.get(tag)
            if not e or not e["all_rounds"]: continue
            L = next(iter(e["ler"].values()))
            print(d, tag, "cov", round(e["all_rounds"]["coverage"], 4), "le70", round(e["rounds_le70"]["coverage"], 4) if e["rounds_le70"] else None, "n", e["all_rounds"]["n_configs"],
                  "| LER", (round(L["ler_per_cycle_mwpm"] * 1e3, 3), round(L["ler_per_cycle_pg_mwpm"] * 1e3, 3), round(L["ratio"], 3), L["pg_wrong_mwpm_right"], L["pg_right_mwpm_wrong"], L["n_configs"]) if L else None)
