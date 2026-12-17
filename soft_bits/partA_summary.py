"""Phase 9 part A summary: pooled tables, paired bootstrap intervals, bit costs. Idempotent; works on partial
results. Writes artifacts/phase9/A/summary.json and summary.md.

Gain retained by scheme q = sum_g (E_ref - E_q) / sum_g (E_ref - E_full), sums of per-shot errors over the
second-half shots of every run length g of a family. Intervals: paired bootstrap over shots within each group
(2,000 resamples; every decoder is evaluated on the same resampled shots)."""
import os, sys, json, glob
import numpy as np
from sb_common import ART, CACHE, atomic_json

B = 2000
FAM = {"s8": "no resets (rule: replace)", "s8r": "with resets (rule: combine)"}
REFS = ("hard_circuit", "k0", "hard_pairwise")

def load(key):
    out = []
    for fn in glob.glob(os.path.join(ART, "A", f"{key}_circuit_*.json")):
        if fn.endswith(".error.json"): continue
        r = json.load(open(fn)); npz = os.path.join(CACHE, "A", f"{key}_{r['group']}.npz")
        r["err"] = dict(np.load(npz)) if os.path.exists(npz) else {}
        out.append(r)
    return sorted(out, key=lambda r: r["rounds"])

def boot_ratio(groups, num, den, cfg="01", rng=None, min_rounds=0):
    """num, den: (a, b) variant names; ratio = sum(a - b) / sum(a - b). Returns point, lo, hi, and the
    numerator's z-score."""
    rng = rng or np.random.default_rng(0); pn = pd_ = 0.0; bn = np.zeros(B); bd = np.zeros(B)
    for g in groups:
        if g["rounds"] < min_rounds: continue
        e = g["err"]; ks = [f"{cfg}|{x}" for x in (*num, *den)]
        if any(k not in e for k in ks): return None
        x = (e[ks[0]].astype(np.int8) - e[ks[1]].astype(np.int8)); y = (e[ks[2]].astype(np.int8) - e[ks[3]].astype(np.int8))
        code = (x + 1) * 3 + (y + 1); cnt = np.bincount(code, minlength=9).astype(float); n = len(x)
        vx = np.repeat(np.arange(3) - 1, 3); vy = np.tile(np.arange(3) - 1, 3)
        pn += cnt @ vx; pd_ += cnt @ vy
        m = rng.multinomial(n, cnt / n, size=B); bn += m @ vx; bd += m @ vy
    if pd_ == 0: return None
    r = bn / np.where(bd == 0, np.nan, bd)
    return {"value": float(pn / pd_), "lo": float(np.nanpercentile(r, 2.5)), "hi": float(np.nanpercentile(r, 97.5)),
            "num_sum": float(pn), "den_sum": float(pd_), "num_z": float(pn / max(bn.std(), 1e-9)), "den_z": float(pd_ / max(bd.std(), 1e-9))}

def boot_diff(groups, a, b, cfg_a="01", cfg_b="01"):
    """Paired difference of pooled error probabilities, a minus b, with standard error."""
    d = []; n = 0; s = 0.0; v = 0.0
    for g in groups:
        e = g["err"]
        if f"{cfg_a}|{a}" not in e or f"{cfg_b}|{b}" not in e: continue
        x = e[f"{cfg_a}|{a}"].astype(np.int8) - e[f"{cfg_b}|{b}"].astype(np.int8)
        d.append(float(x.mean())); n += len(x); s += x.sum(); v += x.var() * len(x)
    if n == 0: return None
    return {"pooled": float(s / n), "se": float(np.sqrt(v) / n), "per_group": d, "max_abs_group": float(np.max(np.abs(d)))}

def pooled_lep(groups, v, cfg="01"):
    xs = [g["err"][f"{cfg}|{v}"] for g in groups if f"{cfg}|{v}" in g["err"]]
    if not xs: return None
    x = np.concatenate(xs); return [float(x.mean()), float(np.sqrt(x.mean() * (1 - x.mean()) / len(x)))]

def bits_avg(groups, v):
    rows = []
    for g in groups:
        q = g["quantizers"].get(v)
        if not q: continue
        for qb, d in q.items():
            b = d["bits"]; mi = d["model_info_bits"]
            rows.append((g["rounds"], int(qb), b["fixed"], b["entropy"], b["sparse"]["4"]["bits_per_readout"], b["sparse"]["24"]["bits_per_readout"],
                         b["sparse"]["48"]["bits_per_readout"], b["suspicious_fraction"], mi["levels"] / mi["full_precision"], b["sparse_level_bits"]))
    if not rows: return None
    a = np.array(rows, float); out = {"fixed": a[:, 2].mean(), "entropy": a[:, 3].mean(), "sparse_N4": a[:, 4].mean(), "sparse_N24": a[:, 5].mean(), "sparse_N48": a[:, 6].mean(),
                                      "suspicious_fraction": a[:, 7].mean(), "model_info_share": a[:, 8].mean(), "sparse_level_bits": int(a[:, 9].max()), "per_qubit": {}}
    for qb in np.unique(a[:, 1]):
        m = a[:, 1] == qb
        out["per_qubit"][str(int(qb))] = {"entropy": a[m, 3].mean(), "suspicious_fraction": a[m, 7].mean(), "model_info_share": a[m, 8].mean()}
    return out

def main():
    S = {}; md = []
    for key in FAM:
        G = load(key)
        if not G: continue
        names = sorted({k.split("|")[1] for g in G for k in g["err"] if k.startswith("01|")})
        fam = {"family": FAM[key], "n_groups": len(G), "rounds": [g["rounds"] for g in G], "test_shots": [g["shots_half1"] for g in G],
               "train_shots": [g["shots_half0"] for g in G], "pooled_lep": {}, "per_group_lep": {}, "retained": {}, "bits": {}, "vs_control": {}}
        for v in names:
            fam["pooled_lep"][v] = pooled_lep(G, v); fam["per_group_lep"][v] = [g["variants"].get(v, {}).get("01", [None])[0] for g in G]
            b = bits_avg(G, v)
            if b: fam["bits"][v] = b
        rng = np.random.default_rng(1)
        for v in names:
            if v in ("hard_circuit", "hard_pairwise", "no_correction", "full"): continue
            fam["retained"][v] = {ref: boot_ratio(G, (ref, v), (ref, "full"), rng=rng) for ref in REFS}
            fam["retained"][v]["hard_circuit_rounds_ge6"] = boot_ratio(G, ("hard_circuit", v), ("hard_circuit", "full"), rng=rng, min_rounds=6)
        fam["full_gain"] = {ref: boot_diff(G, ref, "full") for ref in REFS}
        fam["full_gain_relative"] = {ref: (fam["pooled_lep"][ref][0] - fam["pooled_lep"]["full"][0]) / fam["pooled_lep"][ref][0] for ref in REFS}
        # one-sided against symmetric one-bit schemes
        sym = [v for v in ("udist_k1", "upost_k1", "mi_k1") if v in names]
        if sym:
            best_sym = max(sym, key=lambda v: fam["retained"][v]["hard_circuit"]["value"]); fam["best_symmetric_k1"] = best_sym
            fam["one_sided_vs_symmetric"] = {v: boot_ratio(G, ("hard_circuit", v), ("hard_circuit", best_sym), rng=rng) for v in names if v.startswith("comp_") or v == "oneside_k1"}
            # comparator position chosen on the training half
            comps = [v for v in names if v.startswith("comp_")]
            tr = {v: pooled_lep(G, v, "00") for v in comps}; tr = {v: x[0] for v, x in tr.items() if x}
            if tr: fam["comp_chosen_on_train"] = min(tr, key=tr.get); fam["comp_train_lep"] = tr
        # best per k
        fam["best_per_k"] = {}
        for k in (1, 2, 3, 4):
            c = [v for v in names if v.endswith(f"_k{k}") and v.split("_")[0] in ("udist", "upost", "mi", "oneside")]
            if c: fam["best_per_k"][str(k)] = max(c, key=lambda v: fam["retained"][v]["hard_circuit"]["value"])
        # train-test differences (same evaluated shots, fit on the other half vs on themselves)
        fam["train_test"] = {}
        for v in names:
            d = boot_diff(G, v, v, "01", "11")
            if d: fam["train_test"][v] = d
        # second-stage variants
        fam["models"] = {v: {"lep": fam["pooled_lep"][v], "retained_vs_plain_full": fam["retained"][v]["hard_circuit"], "diff_vs_plain_full": boot_diff(G, v, "full")}
                         for v in names if v.split("_")[-1] in ("g2", "tail", "leak")}
        for v in list(fam["models"]):
            base = v.rsplit("_", 1)[0]; base = {"full": "full"}.get(base, base)
            cand = [n for n in names if n == base or n == base.replace("_", "_k") or n == base.replace("comp_", "comp_")]
            cand = [n for n in (base, base.replace("mi_", "mi_k").replace("oneside_", "oneside_k").replace("upost_", "upost_k").replace("udist_", "udist_k")) if n in names]
            if cand: fam["models"][v]["plain_counterpart"] = cand[0]; fam["models"][v]["diff_vs_plain_counterpart"] = boot_diff(G, v, cand[0])
        fam["only_qubit"] = {v: {"lep": fam["pooled_lep"][v], "gain_vs_k0": boot_diff(G, "k0", v)} for v in names if "_only" in v}
        fam["leak_fraction_by_qubit"] = {q: float(np.mean([g["fits_half0"][q]["leak_fraction_half1"] for g in G])) for q in G[0]["fits_half0"]}
        fam["separation_widths_by_qubit"] = {q: float(np.mean([g["fits_half0"][q]["separation_widths"] for g in G])) for q in G[0]["fits_half0"]}
        S[key] = fam
        # ---------- markdown
        pl = fam["pooled_lep"]; f4 = lambda x: "n/a" if x is None else f"{x[0]:.4f}"
        md += [f"## {key}: {FAM[key]}; {len(G)} run lengths (rounds {fam['rounds']}), second-half shots {sum(fam['test_shots'])}", "",
               f"Pooled logical error probability: hard (circuit graph) {f4(pl.get('hard_circuit'))}, hard (pairwise graph) {f4(pl.get('hard_pairwise'))}, zero-bit control {f4(pl.get('k0'))}, "
               f"full-precision soft {f4(pl.get('full'))} (other rule {f4(pl.get('full_otherrule'))}). Relative soft gain vs hard: {100 * fam['full_gain_relative']['hard_circuit']:.1f}%.", "",
               "| scheme | extra bits | LEP | gain retained vs hard [95%] | vs zero-bit control [95%] | bits: fixed | entropy | sparse N=4 | sparse N=24 | suspicious share | model info share |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        def row(v):
            r = fam["retained"].get(v); b = fam["bits"].get(v)
            if r is None or r["hard_circuit"] is None: return None
            ci = lambda x: "n/a" if x is None else f"{100 * x['value']:.0f}% [{100 * x['lo']:.0f}, {100 * x['hi']:.0f}]"
            k = v.split("_k")[-1] if "_k" in v else ("1" if v.startswith("comp") else "0")
            bb = "| | | | | |" if not b else f"{b['fixed']} | {b['entropy']:.2f} | {b['sparse_N4']:.2f} | {b['sparse_N24']:.2f} | {100 * b['suspicious_fraction']:.1f}% | {100 * b['model_info_share']:.0f}% |"
            return f"| {v} | {k} | {f4(pl[v])} | {ci(r['hard_circuit'])} | {ci(r['k0'])} | {bb}"
        order = ["k0"] + [f"{a}_k{k}" for k in (1, 2, 3, 4) for a in ("udist", "upost", "mi", "oneside")] + sorted([v for v in names if v.startswith("comp_") and v.count("_") == 1], key=lambda v: float(v[5:]))
        order += [v for v in names if v not in order and v in fam["retained"] and v not in ("k0",)]
        for v in order:
            if v in names:
                r = row(v)
                if r: md.append(r)
        md += ["", "Per run length (LEP, second half): " + "; ".join(f"R={g['rounds']}: hard {g['variants']['hard_circuit']['01'][0]:.4f}, full {g['variants']['full']['01'][0]:.4f}" for g in G), ""]
        if "one_sided_vs_symmetric" in fam:
            md += [f"One-sided against the best symmetric one-bit scheme ({fam['best_symmetric_k1']}): " + "; ".join(f"{v}: {100 * x['value']:.0f}% [{100 * x['lo']:.0f}, {100 * x['hi']:.0f}]" for v, x in fam["one_sided_vs_symmetric"].items() if x),
                   f"Comparator position chosen on the training half: {fam.get('comp_chosen_on_train')}", ""]
        tt = fam["train_test"]
        if tt: md += ["Train-test difference (fit on first half minus fit on the evaluated half, same shots), pooled LEP difference +- se; largest single group: " +
                      "; ".join(f"{v}: {x['pooled']:+.4f} +- {x['se']:.4f}; {x['max_abs_group']:.4f}" for v, x in tt.items()), ""]
        if fam["models"]:
            md += ["Signal models: " + "; ".join(f"{v}: LEP {x['lep'][0]:.4f}, minus plain counterpart {x.get('diff_vs_plain_counterpart', x['diff_vs_plain_full'])['pooled']:+.4f} +- {x.get('diff_vs_plain_counterpart', x['diff_vs_plain_full'])['se']:.4f}" for v, x in fam["models"].items()), ""]
        if fam["only_qubit"]:
            md += ["Confidence from one qubit only (gain over the zero-bit control): " + "; ".join(f"{v}: {x['gain_vs_k0']['pooled']:+.4f} +- {x['gain_vs_k0']['se']:.4f}" for v, x in fam["only_qubit"].items()), ""]
    atomic_json(os.path.join(ART, "A", "summary.json"), S)
    with open(os.path.join(ART, "A", "summary.md"), "w") as f: f.write("# Phase 9 part A summary (real data, Ankaa-2)\n\n" + "\n".join(md) + "\n")
    print("\n".join(md))

if __name__ == "__main__":
    main()
