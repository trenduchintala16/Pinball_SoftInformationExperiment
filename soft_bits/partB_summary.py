"""Phase 9 part B summary: logical error rates with paired comparisons, share of errors in forwarded windows,
share of the soft gain kept by soft-on-forwarded-only, and traffic. Idempotent; works on partial results.
Writes artifacts/phase9/B/summary.json and summary.md.

Traffic unit: bits sent to room temperature per logical qubit, per measurement round, for one check basis
(ns = (d^2 - 1) / 2 checks; the other basis doubles every number and leaves every ratio unchanged).
  hard bit: 1 per check per round, sent for every window (no predecoder) or for forwarded windows only.
  confidence, fixed width: k bits per readout.
  confidence, sparse: per round a count field of ceil(log2(ns + 1)) bits, then for each readout outside the
      most-confident level an address of ceil(log2 ns) bits plus ceil(log2(L - 1)) level bits.
  confidence, entropy bound: H(level | hard bit) per readout.
  'full precision' is counted as 8 bits per readout (an assumption; any analog word size could be put here).
Intervals: Poisson bootstrap over the shots in which any decoder erred (2,000 resamples)."""
import os, sys, json, glob
import numpy as np
from sb_common import ART, atomic_json

NB = 2000
FULL_BITS = 8
VAR = ("full", "q1", "q2", "one1")
VLAB = {"full": "full precision", "q1": "1 extra bit", "q2": "2 extra bits", "one1": "1 bit, one-sided"}

def point(r):
    cols = r["cols"]; bit = {c: i for i, c in enumerate(cols)}; phi = r.get("phi", 1.0)
    masks = np.array([int(k) for k in r["rows_hist"]]); cnt = np.array([r["rows_hist"][str(k)] for k in masks], float)
    g = lambda c: ((masks >> bit[c]) & 1).astype(float)
    samp = g("sampled") if "sampled" in bit else np.zeros(len(masks))
    wS = np.where(samp > 0, 1.0 / phi, 1.0)
    n = r["n_shots"]; C = r["counts"]; d = r["d"]; ns = (d * d - 1) // 2
    dec = {"hard_all": g("H")}
    for v in VAR: dec[f"soft_all|{v}"] = g(f"S_{v}") * wS
    for pre in ("up", "R"):
        f = g(f"fwd_{pre}"); cw = g(f"covwrong_{pre}")
        dec[f"{pre}|hard"] = cw + f * g("H")
        for v in VAR: dec[f"{pre}|soft|{v}"] = cw + f * g(f"S_{v}")
    rng = np.random.default_rng(0); bc = rng.poisson(cnt, size=(NB, len(cnt))).astype(float)
    tot = {k: float(cnt @ v) for k, v in dec.items()}; bt = {k: bc @ v for k, v in dec.items()}
    out = {"d": d, "model": r["model"], "n_shots": n, "phi": phi, "runtime_s": r["runtime_s"], "core_hours": r["core_hours"], "stopped_early": r["stopped_early"],
           "f_hard_fpr1": r["readout"]["f_hard_at_fpr_1pct"], "f_hard_fpr3": r["readout"]["f_hard_at_fpr_3pct"], "misread_rate": C["x_misreads"] / C["x_readouts"],
           "fwd_up": C["n_fwd_up"] / n, "fwd_R": C["n_fwd_R"] / n, "soft_decoded_share": C["n_soft_decoded"] / n, "ler": {}, "n_err": {}}
    for k in dec:
        out["n_err"][k] = tot[k]; out["ler"][k] = [tot[k] / n, float(bt[k].std()) / n]
    def paired(a, b):
        """a minus b (positive = b better)."""
        x = dec[a] - dec[b]; dsum = float(cnt @ x); bs = bc @ x
        return {"diff": dsum / n, "se": float(bs.std()) / n, "z": dsum / max(float(bs.std()), 1e-9), "relative": dsum / max(tot[a], 1e-9),
                "relative_ci": [float(np.percentile(bs / np.maximum(bt[a], 1e-9), 2.5)), float(np.percentile(bs / np.maximum(bt[a], 1e-9), 97.5))],
                "a_wrong_b_right": float(cnt @ np.clip(x, 0, None)), "a_right_b_wrong": float(cnt @ np.clip(-x, 0, None)), "resolved": bool(np.percentile(bs, 2.5) > 0 or np.percentile(bs, 97.5) < 0)}
    def ratio(na, nb, da, db):
        x = dec[na] - dec[nb]; y = dec[da] - dec[db]; num = float(cnt @ x); den = float(cnt @ y); bn = bc @ x; bd = bc @ y
        rr = bn / np.where(bd == 0, np.nan, bd)
        return {"value": num / den if den else None, "lo": float(np.nanpercentile(rr, 2.5)), "hi": float(np.nanpercentile(rr, 97.5)), "num": num, "den": den}
    P = out["paired"] = {}
    for v in VAR:
        P[f"hard_all_vs_soft_all|{v}"] = paired("hard_all", f"soft_all|{v}")
        for pre in ("up", "R"): P[f"{pre}|hard_vs_soft|{v}"] = paired(f"{pre}|hard", f"{pre}|soft|{v}")
    for pre in ("up", "R"): P[f"{pre}|hard_vs_hard_all"] = paired(f"{pre}|hard", "hard_all")
    P["R|hard_vs_up|hard"] = paired("R|hard", "up|hard")
    # where the errors are
    H = g("H"); out["errors_in_forwarded"] = {}
    for pre in ("up", "R"):
        f = g(f"fwd_{pre}"); cw = g(f"covwrong_{pre}")
        x = bc @ (H * f); y = bc @ H
        out["errors_in_forwarded"][pre] = {
            "share_of_hard_mwpm_errors_in_forwarded_windows": float(cnt @ (H * f)) / max(tot["hard_all"], 1), "ci": [float(np.percentile(x / np.maximum(y, 1), 2.5)), float(np.percentile(x / np.maximum(y, 1), 97.5))],
            "share_of_end_to_end_errors_from_forwarded_windows": float(cnt @ (H * f)) / max(tot[f"{pre}|hard"], 1),
            "predecoder_own_errors": float(cnt @ cw), "forwarded_share_of_windows": C[f"n_fwd_{pre}"] / n}
    out["retained_forwarded_only"] = {f"{pre}|{v}": ratio(f"{pre}|hard", f"{pre}|soft|{v}", "hard_all", f"soft_all|{v}") for pre in ("up", "R") for v in VAR}
    out["retained_vs_full_precision"] = {**{f"all|{v}": ratio("hard_all", f"soft_all|{v}", "hard_all", "soft_all|full") for v in VAR[1:]},
                                         **{f"{pre}|{v}": ratio(f"{pre}|hard", f"{pre}|soft|{v}", f"{pre}|hard", f"{pre}|soft|full") for pre in ("up", "R") for v in VAR[1:]}}
    out["forwarded_scheme_vs_full_everywhere"] = {f"{pre}|{v}": ratio(f"{pre}|hard", f"{pre}|soft|{v}", "hard_all", "soft_all|full") for pre in ("up", "R") for v in VAR}
    out["end_to_end_vs_hard_all"] = {f"{pre}|{v}": paired("hard_all", f"{pre}|soft|{v}") for pre in ("up", "R") for v in VAR}
    # traffic
    T = out["traffic"] = {"ns": ns, "unit": "bits per logical qubit per round, one basis", "hard_all": float(ns)}
    cb = int(np.ceil(np.log2(ns + 1))); ab = int(np.ceil(np.log2(ns)))
    qi = r["readout"]["quantizers"]
    def conf_bits(v, scope):
        """bits per window-round of confidence for scheme v within scope: fixed, sparse, entropy."""
        if v == "full": return {"fixed": FULL_BITS * ns, "sparse": FULL_BITS * ns, "entropy": FULL_BITS * ns, "suspicious_fraction": 1.0}
        c = np.array(C[f"cells|{v}|{scope}"], float); nl = len(c) // 2; L = [len(qi[v]["level_p"][0]), len(qi[v]["level_p"][1])]
        tot_c = c.sum(); susp = 0.0; ent = 0.0; lb = 0
        for s in (0, 1):
            cs = c[s * nl: s * nl + L[s]]
            if L[s] > 1: susp += cs[:-1].sum(); lb = max(lb, int(np.ceil(np.log2(L[s] - 1))) if L[s] > 2 else 0)
            pr = cs[cs > 0] / cs.sum() if cs.sum() else np.array([1.0]); ent += cs.sum() / tot_c * float(-(pr * np.log2(pr)).sum())
        f = susp / tot_c
        return {"fixed": qi[v]["k"] * ns, "sparse": cb + ns * f * (ab + lb), "entropy": ns * ent, "suspicious_fraction": f, "count_bits": cb, "address_bits": ab, "level_bits": lb}
    for v in VAR:
        cbt = conf_bits(v, "all"); T[f"soft_all|{v}"] = {k: ns + cbt[k] for k in ("fixed", "sparse", "entropy")} | {"suspicious_fraction": cbt["suspicious_fraction"]}
    for pre in ("up", "R"):
        f = C[f"n_fwd_{pre}"] / n; T[f"{pre}|hard"] = f * ns
        for v in VAR:
            cbt = conf_bits(v, f"fwd_{pre}")
            T[f"{pre}|soft|{v}"] = {k: f * (ns + cbt[k]) for k in ("fixed", "sparse", "entropy")} | {
                "added_vs_own_hard": {k: cbt[k] / ns for k in ("fixed", "sparse", "entropy")}, "suspicious_fraction_in_forwarded": cbt["suspicious_fraction"],
                "ratio_to_hard_pinball": {k: f * (ns + cbt[k]) / (C["n_fwd_up"] / n * ns) for k in ("fixed", "sparse", "entropy")}}
    T["R|hard_ratio_to_hard_pinball"] = C["n_fwd_R"] / max(C["n_fwd_up"], 1)
    return out

def main():
    S = {}; md = ["# Phase 9 part B summary (simulation: rotated surface code memory, SI1000 p = 1e-3)", ""]
    files = [f for f in sorted(glob.glob(os.path.join(ART, "B", "*_d=*.json"))) if not f.endswith(".error.json") and "_smoke" not in f]
    for fn in files:
        r = json.load(open(fn)); S[f"{r['model']}|d={r['d']}"] = point(r)
    val = {}
    for fn in sorted(glob.glob(os.path.join(ART, "B", "validation", "*.json"))):
        v = json.load(open(fn)); val[v["d"]] = v
    S["_validation_dem"] = val
    atomic_json(os.path.join(ART, "B", "summary.json"), S)
    pts = [v for k, v in S.items() if not k.startswith("_")]
    e = lambda x: f"{x[0]:.3e}"
    md += ["## Validation: hard MWPM logical error rate per window", "", "| d | readout model | shots | errors | this pipeline | DEM-level reference (phases 1-3 method) | difference / se |", "|---|---|---|---|---|---|---|"]
    for p in sorted(pts, key=lambda p: (p["d"], p["model"])):
        v = val.get(p["d"]) or val.get(str(p["d"])); l = p["ler"]["hard_all"]
        ref = "n/a" if not v else f"{v['ler']:.3e} +- {v['se']:.1e}"; z = "n/a" if not v else f"{(l[0] - v['ler']) / np.hypot(l[1], v['se']):+.1f}"
        md.append(f"| {p['d']} | {p['model']} | {p['n_shots']} | {p['n_err']['hard_all']:.0f} | {e(l)} | {ref} | {z} |")
    md += ["", "## Logical error rate per window, every decoder on identical shots", "",
           "| d | model | f_hard at FPR 1% / 3% | hard everywhere | soft everywhere: full / 1 bit / 2 bits / 1 bit one-sided | Pinball + hard | Pinball + soft on forwarded: full / 1 / 2 / one-sided | Pinball+R + hard | Pinball+R + soft on forwarded: full / 1 / 2 / one-sided |", "|---|---|---|---|---|---|---|---|---|"]
    for p in sorted(pts, key=lambda p: (p["d"], p["model"])):
        L = p["ler"]; sl = lambda pre: " / ".join(e(L[f"{pre}|{v}"]) for v in VAR)
        md.append(f"| {p['d']} | {p['model']} | {p['f_hard_fpr1']:.2f} / {p['f_hard_fpr3']:.2f} | {e(L['hard_all'])} | {sl('soft_all')} | {e(L['up|hard'])} | {sl('up|soft')} | {e(L['R|hard'])} | {sl('R|soft')} |")
    md += ["", "## Soft gain, where the errors are, and what forwarded-only keeps", "",
           "| d | model | soft-everywhere gain over hard, full precision [95%] (z) | 1 bit keeps | 2 bits keep | one-sided 1 bit keeps | forwarded share of windows (Pinball / +R) | hard-MWPM errors inside forwarded windows | soft-on-forwarded-only keeps, of soft-everywhere gain: full [95%] / 1 bit | same with Pinball+R: full |", "|---|---|---|---|---|---|---|---|---|---|"]
    pc = lambda x: "n/a" if x is None or x.get("value") is None else f"{100 * x['value']:.0f}% [{100 * x['lo']:.0f}, {100 * x['hi']:.0f}]"
    for p in sorted(pts, key=lambda p: (p["d"], p["model"])):
        g = p["paired"]["hard_all_vs_soft_all|full"]; rv = p["retained_vs_full_precision"]; rf = p["retained_forwarded_only"]; ef = p["errors_in_forwarded"]
        md.append(f"| {p['d']} | {p['model']} | {100 * g['relative']:.1f}% [{100 * g['relative_ci'][0]:.1f}, {100 * g['relative_ci'][1]:.1f}] (z = {g['z']:.1f}) | {pc(rv['all|q1'])} | {pc(rv['all|q2'])} | {pc(rv['all|one1'])} | "
                  f"{100 * p['fwd_up']:.1f}% / {100 * p['fwd_R']:.1f}% | {100 * ef['up']['share_of_hard_mwpm_errors_in_forwarded_windows']:.1f}% [{100 * ef['up']['ci'][0]:.0f}, {100 * ef['up']['ci'][1]:.0f}] | {pc(rf['up|full'])} / {pc(rf['up|q1'])} | {pc(rf['R|full'])} |")
    md += ["", "## Traffic (bits per logical qubit per round, one basis) and ratio to hard Pinball", "",
           "| d | model | hard everywhere | hard Pinball | soft everywhere 1 bit: fixed / sparse | Pinball + 1 bit on forwarded: fixed / sparse / entropy (ratio to hard Pinball) | Pinball + 2 bits: fixed / sparse / entropy (ratio) | Pinball + one-sided 1 bit: sparse (ratio) | Pinball + full precision (8 bits) (ratio) | suspicious share of forwarded readouts, 1 bit / 2 bits |", "|---|---|---|---|---|---|---|---|---|---|"]
    for p in sorted(pts, key=lambda p: (p["d"], p["model"])):
        T = p["traffic"]; f3 = lambda t: f"{t['fixed']:.2f} / {t['sparse']:.2f} / {t['entropy']:.2f} (x{t['ratio_to_hard_pinball']['fixed']:.2f} / x{t['ratio_to_hard_pinball']['sparse']:.2f} / x{t['ratio_to_hard_pinball']['entropy']:.2f})"
        o = T["up|soft|one1"]; fu = T["up|soft|full"]
        md.append(f"| {p['d']} | {p['model']} | {T['hard_all']:.0f} | {T['up|hard']:.2f} | {T['soft_all|q1']['fixed']:.0f} / {T['soft_all|q1']['sparse']:.1f} | {f3(T['up|soft|q1'])} | {f3(T['up|soft|q2'])} | {o['sparse']:.2f} (x{o['ratio_to_hard_pinball']['sparse']:.2f}) | "
                  f"{fu['fixed']:.1f} (x{fu['ratio_to_hard_pinball']['fixed']:.0f}) | {100 * T['up|soft|q1']['suspicious_fraction_in_forwarded']:.1f}% / {100 * T['up|soft|q2']['suspicious_fraction_in_forwarded']:.1f}% |")
    md += ["", "Shots, soft-decoded share, core-hours: " + "; ".join(f"{p['model']} d={p['d']}: {p['n_shots']} shots, {100 * p['soft_decoded_share']:.0f}% soft-decoded (phi = {p['phi']}), {p['core_hours']} core-h{' (stopped: ' + str(p['stopped_early']) + ')' if p['stopped_early'] else ''}" for p in sorted(pts, key=lambda p: (p["d"], p["model"]))), ""]
    with open(os.path.join(ART, "B", "summary.md"), "w") as f: f.write("\n".join(md) + "\n")
    print("\n".join(md))

if __name__ == "__main__":
    main()
