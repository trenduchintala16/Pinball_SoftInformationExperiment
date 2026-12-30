'''
Phase 11 Part A: choose the pass style from the pilot (20 M blocks, d = 11, p = 1e-3, cap 14, N = 1), by the
rule written in artifacts/phase11/predictions.json before any run:

  Primary metric: logical errors with over-time blocks counted, at SFQ 20 GHz. The style with the fewest
  such errors is chosen unless a style with fewer scans (one scan only < no rescan < full) is within the
  paired 95% interval of it, in which case the simpler one is chosen.

Writes artifacts/phase11/partA_choice.json (read by the main pass).

  python promatch_combined/pc_partA.py
'''
import json
import sys
from os import path

REPO = path.abspath(path.join(path.dirname(__file__), ".."))
sys.path.insert(0, REPO)
from promatch_combined import pc_common as C, pc_stats as ST   # noqa: E402

PRIMARY = "SFQ 20 GHz"
r = ST.load("pilot", 11, 1e-3)
styles = ["full", "nr", "ss"]
out = {"blocks": r["shots"], "point": "d = 11, p = 1e-3", "cap": 14, "N": 1, "primary_metric": PRIMARY,
       "rule": "fewest errors at SFQ 20 GHz with over-time blocks counted; a style with fewer scans that is "
               "within the paired 95% interval of the best is preferred",
       "styles": {}, "pairs": {}}
for st in styles:
    row = {"name": C.STYLE_NAME[st]}
    for cond in C.CONDS:
        s = ST.design_stats(r, f"{st}_c14", cond)
        row[cond] = {k: s[k] for k in ("errors", "errors_mwpm", "ratio_to_mwpm", "ratio_to_mwpm_ci95", "excess",
                                        "excess_ci95")}
    sm = ST.sums(r, f"{st}_c14")
    row["blocks_left_above_14_flags"] = sm["left_above_cap_copy0"]
    row["over_time_blocks"] = {c: sm["over_time/" + c] for c in C.CONDS[1:]}
    row["mean_cycles_engaged"] = sm["cycles_copy0"] / sm["engaged"]
    row["engaged_blocks"] = sm["engaged"]
    row["cap10_errors_no_limit"] = ST.design_stats(r, "base" if st == "full" else f"{st}_c10", "none")["errors"]
    out["styles"][st] = row
for cond in ("none", PRIMARY):
    for i, a in enumerate(styles):
        for b in styles[i + 1:]:
            out["pairs"][f"{a} minus {b} ({cond})"] = {k: v for k, v in ST.pair_stats(
                r, f"{a}_c14", f"{b}_c14", cond).items() if k in ("minus_ref", "minus_ref_ci95", "errors", "errors_ref",
                                                                 "a_wrong_ref_right", "a_right_ref_wrong")}
err = {st: out["styles"][st][PRIMARY]["errors"] for st in styles}
best = min(styles, key=lambda s: (err[s], C.SCANS_RANK[s]))
chosen = best
why = f"{C.STYLE_NAME[best]} has the fewest errors at {PRIMARY} ({err[best]})"
for st in sorted(styles, key=lambda s: C.SCANS_RANK[s]):
    if C.SCANS_RANK[st] >= C.SCANS_RANK[best]:
        break
    ps = ST.pair_stats(r, f"{st}_c14", f"{best}_c14", PRIMARY)
    lo, hi = ps["minus_ref_ci95"]
    if lo <= 0 <= hi:
        chosen = st
        why += f"; {C.STYLE_NAME[st]} needs fewer scans and is within the interval ({ps['minus_ref']:+d} [{lo:.0f}, {hi:.0f}])"
        break
out["best_by_errors"] = best
out["chosen_style"] = chosen
out["chosen_style_name"] = C.STYLE_NAME[chosen]
out["why"] = why
with open(path.join(C.ART, "partA_choice.json"), "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps({k: out[k] for k in ("blocks", "best_by_errors", "chosen_style", "why")}, indent=1))
for st in styles:
    x = out["styles"][st]
    print(f"{st:5s} no limit {x['none']['errors']:5d}  20 GHz {x[PRIMARY]['errors']:5d}  MWPM {x['none']['errors_mwpm']}  "
          f"left above 14: {x['blocks_left_above_14_flags']}  over time {x['over_time_blocks']}")
for k, v in out["pairs"].items():
    print(k, v["minus_ref"], v["minus_ref_ci95"])
