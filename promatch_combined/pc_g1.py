'''
Phase 11 gate G1: on new seeds at d = 11, p = 1e-3, reproduce five phase 10 numbers.

Rule (written in predictions.json before any run): the new value lies inside the phase 10 95% interval, or
differs from the phase 10 value by at most 2 combined standard errors (both intervals / 3.92, in quadrature).

Also checked here, not a named gate: the confidence-bit rungs of phase 10 Part F (cap 10, one copy, table)
with the vectorized sampler written for phase 11.

  python promatch_combined/pc_g1.py [tag]        tag = gate (default) or main
'''
import json
import sys
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C, pc_stats as ST   # noqa: E402
from promatch_study import summarize as S10   # noqa: E402


def phase10_targets():
    R = json.load(open(path.join(REPO, "artifacts", "phase10", "results.json")))
    P = R["points"]["our_d11_p0.001"]
    r = S10.load_main("our", 11, 1e-3)
    nr = S10.removed_share(r["patterns"], r["BIT"], "cap10", "no_rescan")
    t = {"baseline_ratio": (P["K2"]["N1"]["ratio"], P["K2"]["N1"]["ratio_ci95"]),
         "cap14_ratio": (P["C2"]["cap14"]["unlimited"]["ratio"], P["C2"]["cap14"]["unlimited"]["ratio_ci95"]),
         "no_rescan_excess_removed": (nr["point"], nr["ci95"]),
         "team8_ratio": (P["K2"]["N8"]["ratio"], P["K2"]["N8"]["ratio_ci95"]),
         "formula_more_errors": (P["D2"]["estimate_vs_table"]["ratio"] - 1,
                                 [x - 1 for x in P["D2"]["estimate_vs_table"]["ratio_ci95"]])}
    F = R["soft"]["our_d11_p0.001"]
    return t, F


def g1(tag="gate"):
    r = ST.load(tag, 11, 1e-3)
    t, F = phase10_targets()
    nr_name = "nr_c10" if "nr_c10" in (r.get("names_hard") or r["names_soft"]) else "S_c10"
    b = ST.design_stats(r, "base")
    c14 = ST.design_stats(r, "full_c14")
    nr = ST.pair_stats(r, nr_name, "base")
    t8 = ST.design_stats(r, "full_c10_n8")
    fm = ST.pair_stats(r, "full_c10_F", "base")
    new = {"baseline_ratio": (b["ratio_to_mwpm"], b["ratio_to_mwpm_ci95"]),
           "cap14_ratio": (c14["ratio_to_mwpm"], c14["ratio_to_mwpm_ci95"]),
           "no_rescan_excess_removed": (nr["excess_removed_vs_ref"], nr["excess_removed_vs_ref_ci95"]),
           "team8_ratio": (t8["ratio_to_mwpm"], t8["ratio_to_mwpm_ci95"]),
           "formula_more_errors": (fm["ratio_to_ref"] - 1, [x - 1 for x in fm["ratio_to_ref_ci95"]])}
    out = {"tag": tag, "blocks": r["shots"], "mwpm_errors": b["errors_mwpm"], "baseline_errors": b["errors"],
           "rule": "inside the phase 10 95% interval, or within 2 combined standard errors", "checks": {}}
    ok = True
    for k in t:
        old, oci = t[k]
        val, ci = new[k]
        se = (((ci[1] - ci[0]) / 3.92) ** 2 + ((oci[1] - oci[0]) / 3.92) ** 2) ** 0.5
        inside = oci[0] <= val <= oci[1]
        z = (val - old) / se
        p_ = bool(inside or abs(z) <= 2)
        ok &= p_
        out["checks"][k] = {"phase10": old, "phase10_ci95": oci, "phase11": val, "phase11_ci95": ci,
                            "inside_phase10_interval": bool(inside), "difference_in_combined_se": z, "pass": p_}
    out["G1_pass"] = bool(ok)
    # confidence sampler check (soft chunks only)
    if r.get("names_soft") and "base_conf0" in r["names_soft"]:
        chk = {}
        for nm, key in (("base_conf0", "f0"), ("base_conf85", "f0.85")):
            ps = ST.pair_stats(r, nm, "base", only="soft")
            sm = ST.sums(r, nm)
            old = None
            try:
                old = F["rows"][key]["excess_removed"]
            except Exception:
                pass
            chk[nm] = {"blocks": ps["blocks"], "errors": ps["errors"], "errors_plain": ps["errors_ref"],
                       "errors_mwpm": ps["errors_mwpm"], "excess_removed": ps.get("excess_removed_vs_ref"),
                       "excess_removed_ci95": ps.get("excess_removed_vs_ref_ci95"), "phase10": old,
                       "share_of_misreads_that_look_confident": 1 - sm["conf_low_and_misread"] / sm["conf_misreads"],
                       "share_of_readouts_flagged": sm["conf_low"] / sm["conf_readouts"]}
        out["confidence_sampler_check"] = chk
    return out


if __name__ == "__main__":
    tag = sys.argv[1] if len(sys.argv) > 1 else "gate"
    o = g1(tag)
    with open(path.join(C.ART, "gates", f"g1_{tag}.json"), "w") as f:
        json.dump(o, f, indent=1)
    print(f"G1 on {o['blocks']:,} blocks, MWPM {o['mwpm_errors']} errors")
    for k, v in o["checks"].items():
        print(f"  {k:28s} phase 10 {v['phase10']:.4f} [{v['phase10_ci95'][0]:.4f}, {v['phase10_ci95'][1]:.4f}]   "
              f"phase 11 {v['phase11']:.4f} [{v['phase11_ci95'][0]:.4f}, {v['phase11_ci95'][1]:.4f}]   "
              f"z = {v['difference_in_combined_se']:+.2f}   {'pass' if v['pass'] else 'FAIL'}")
    print("G1 pass:", o["G1_pass"])
    for k, v in o.get("confidence_sampler_check", {}).items():
        print("  ", k, json.dumps(v))
