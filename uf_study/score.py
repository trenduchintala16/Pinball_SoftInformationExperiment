'''Phase 12: predictions (artifacts/phase12/predictions.json, committed first) against results.json.
Writes score.json and score.md. A numeric prediction is right when the result lies in its stated range.'''

import json
import sys
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from uf_study.uf_core import ART   # noqa: E402


def main():
    P = json.load(open(path.join(ART, "predictions.json")))["predictions"]
    R = json.load(open(path.join(ART, "results.json")))
    A, G, B = R["A_accuracy"], R["gates"], R["B_pulse_design"]
    C = R.get("C_verdict", {})
    pf = R["pulse_friendly"]["chosen"]
    rows = []

    def add(name, pred, got, hit, note=""):
        rows.append({"item": name, "predicted": pred, "measured": got, "right": None if hit is None else bool(hit),
                     "note": note})

    def rng(name, pr, got, note=""):
        if got is None:
            add(name, f"{pr['value']} {pr.get('range')}", None, None, "not measured" + (": " + note if note else ""))
        else:
            add(name, f"{pr['value']} {pr['range']}", round(got, 6), pr["range"][0] <= got <= pr["range"][1], note)

    def var(k, n):
        return A.get(k, {}).get("variants", {}).get(n)

    add("G1 MWPM reproduces phase 11", True, G.get("G1", {}).get("pass"), G.get("G1", {}).get("pass") is True,
        f"{G['G1']['difference_in_standard_errors']:+.2f} standard errors" if "G1" in G else "")
    add("G2 every correction valid", True, G["G2"]["pass"], G["G2"]["pass"] is True)
    if "G3" in G:
        add("G3 outcome agreement with the reference at least 99.5%", True, G["G3"]["pass_agreement_99.5"],
            G["G3"]["pass_agreement_99.5"] is True)
        ld = [v["pairs"]["b_full_peel vs ldpc_inv"]["difference_in_standard_errors"]
              for k, v in G["G3"]["runs"].items() if k.startswith("ldpc")]
        if ld:
            within = all(abs(x) <= 2 for x in ld)
            add("G3 ldpc error rate within 2 standard errors of mine (V1b, V2c, V3a)", False, within, within is False,
                "differences in standard errors: " + ", ".join(f"{x:+.1f}" for x in ld))
    if "G4" in G:
        add("G4 union-find error rate falls d = 7, 9, 11", True, G["G4"]["pass"], G["G4"]["pass"] is True)
    m = "d11_p0.001"
    lab = {"V1a_equal_peel": "a_eq_peel", "V1a_4bit_peel": "a_q4_peel", "V1a_3bit_peel": "a_q3_peel",
           "V1a_2bit_peel": "a_q2_peel", "V1a_full_peel": "a_full_peel", "V1b_full_peel": "b_full_peel",
           "V1a_4bit_match": "a_q4_match", "V1a_equal_match": "a_eq_match", "pulse_friendly": pf}
    for k, pr in P["ratio_to_mwpm_d11_p1e-3"].items():
        v = var(m, lab[k])
        rng(f"ratio to MWPM, d = 11, p = 1e-3, {k} ({lab[k]})", pr, v and v["ratio_to_mwpm"])
    add("pulse-friendly decoder is V1(a), 4 bits, V3(b)", "a_q4_match", pf, pf == "a_q4_match",
        "runner-up " + R["pulse_friendly"]["runner_up"])
    for k, kk in (("d9_p1e-3", "d9_p0.001"), ("d13_p1e-3", "d13_p0.001"), ("d11_p7e-4", "d11_p0.0007")):
        v = var(kk, pf)
        rng(f"ratio to MWPM, pulse-friendly, {k}", P["ratio_pulse_friendly_other_points"][k], v and v["ratio_to_mwpm"])
    pe, ma, fu, eq = (var(m, n)["errors"] for n in ("a_q4_peel", "a_q4_match", "a_full_peel", "a_eq_peel"))
    rng("share of peeling errors removed by matching inside clusters (a, 4 bits)",
        P["matching_inside_clusters_removes_share_of_peeling_errors"], (pe - ma) / pe)
    add("4 bits within 5% of full precision (a, peeling)", "within 5%", round(pe / fu, 4), abs(pe / fu - 1) <= 0.05)
    add("equal lengths make 1.3 to 2.5 times the errors of 4 bits (a, peeling)", "[1.3, 2.5]", round(eq / pe, 4),
        1.3 <= eq / pe <= 2.5)
    bf = var(m, "b_full_peel")["errors"]
    add("smallest-first (b) within 15% of all-at-once (a) and not worse (full precision, peeling)", "[0.85, 1.0]",
        round(bf / fu, 4), 0.85 <= bf / fu <= 1.0,
        f"order c (ties together): {var(m, 'c_full_peel')['errors'] / fu:.3f}")
    for k, kk in (("verdict_p1e-3", "d11_p1e-3"), ("verdict_p7e-4", "d11_p7e-4")):
        got = C.get(kk, {}).get("statement")
        add(k, P[k]["value"], got, None if got is None else got == P[k]["value"])
    t = C.get("trend_d11_to_d13")
    if t:
        add("trend d = 11 to 13", "still growing", t["statement"], t["statement"] == "still growing")
        add("ratio(13) / ratio(11) of the pulse-friendly decoder", "1.25 [1.0, 1.7]", round(t["factor"], 4),
            1.0 <= t["factor"] <= 1.7)
        add("union-find's growth 11 to 13 smaller than Promatch's (2.8)", True, t["factor"] < 12.7 / 4.54,
            t["factor"] < 12.7 / 4.54)
        add("union-find below Promatch full combination at d = 13 (12.7; different blocks)", True,
            t["ratio_d13"] < 12.7, t["ratio_d13"] < 12.7)
    v9 = var("d9_p0.001", pf)
    if v9:
        add("union-find below Promatch full combination at d = 9 (1.49; different blocks)", False,
            v9["ratio_to_mwpm"] < 1.49, (v9["ratio_to_mwpm"] < 1.49) is False)
    pb = P["partB_d11_p1e-3_pulse_friendly"]
    lk = pf.split("_")[1]
    b, be = B[m][lk], B[m]["eq"]
    rng("growth steps, equal lengths, mean", pb["growth_steps_equal_lengths_mean"], be["B1_growth_steps"]["mean"])
    rng("growth steps, equal lengths, 99.99th percentile", pb["growth_steps_equal_lengths_p9999"], be["B1_growth_steps"]["p9999"])
    rng("growth steps, equal lengths, largest", pb["growth_steps_equal_lengths_max"], be["B1_growth_steps"]["max"])
    note = f"pulse-friendly lengths ({lk})"
    rng("clusters per block, mean", pb["clusters_per_block_mean"], b["B2_clusters_per_block"]["mean"], note)
    rng("flags per cluster, mean", pb["flags_per_cluster_mean"], b["B2_flags_per_cluster"]["mean"], note)
    rng("flags per cluster, 99.99th percentile", pb["flags_per_cluster_p9999"], b["B2_flags_per_cluster"]["p9999"], note)
    rng("flags per cluster, largest", pb["flags_per_cluster_max"], b["B2_flags_per_cluster"]["max"], note)
    rng("cluster diameter in links, mean", pb["cluster_diameter_links_mean"], b["B2_diameter_links"]["mean"], note)
    rng("cluster diameter in links, 99.99th percentile", pb["cluster_diameter_links_p9999"], b["B2_diameter_links"]["p9999"], note)
    rng("cluster diameter in links, largest", pb["cluster_diameter_links_max"], b["B2_diameter_links"]["max"], note)
    rng("pairings per block, mean", pb["pairings_per_block_mean"], b["B3_pairings_per_block"]["mean"], note)
    rng("share of blocks above 135,135 pairings", pb["share_of_blocks_above_135135_pairings"],
        b["B3_pairings_per_block"]["share_of_blocks_above_135135"], note)
    rng("state bits at d = 11, equal lengths (growth and peeling)", pb["state_bits_total_d11_equal_lengths"],
        be["B4_state_bits"]["total_growth_and_peeling"])
    rng("share of blocks with a vertex race (equal lengths)", pb["share_of_blocks_with_a_vertex_race"],
        be["B5_same_step_same_place"]["share_of_blocks_with_a_vertex_race"])
    rng("share of blocks with three or more clusters joined at one place in one step (equal lengths)",
        pb["share_of_blocks_with_three_or_more_clusters_joined_at_one_place_in_one_step"],
        be["B5_same_step_same_place"]["share_of_blocks_with_three_at_one_vertex"])
    d15 = A.get("d15_p0.001")
    add("d = 15: not run or operational", "not run or operational",
        "not run" if d15 is None else ("operational" if d15["operational"] else "ratio available"),
        d15 is None or d15["operational"])
    scored = [r for r in rows if r["right"] is not None]
    right = sum(r["right"] for r in scored)
    out = {"right": right, "scored": len(scored), "not_scored": len(rows) - len(scored), "rows": rows}
    json.dump(out, open(path.join(ART, "score.json"), "w"), indent=1)
    L = ["# Phase 12: predictions against results", "",
         f"Predictions were committed before any decoder code was written or run. **{right} of {len(scored)} right**"
         + (f" ({len(rows) - len(scored)} not scored)." if len(rows) != len(scored) else "."), "",
         "| item | predicted (range) | measured | right |", "|---|---|---|---|"]
    for r in rows:
        mark = "-" if r["right"] is None else ("yes" if r["right"] else "**no**")
        L.append(f"| {r['item']} | {r['predicted']} | {r['measured']}{' (' + r['note'] + ')' if r['note'] else ''} | {mark} |")
    open(path.join(ART, "score.md"), "w").write("\n".join(L) + "\n")
    print(f"score: {right} of {len(scored)} right; wrong:", [r["item"] for r in scored if not r["right"]])


if __name__ == "__main__":
    sys.exit(main())
