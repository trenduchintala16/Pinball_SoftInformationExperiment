"""Phase 7: markdown tables from the two summaries -> artifacts/phase7/tables.md (pasted into RESULTS.md)."""
import json, os
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ART = os.path.join(ROOT, "artifacts", "phase7")
W = json.load(open(os.path.join(ART, "summary_willow.json"))); Rg = json.load(open(os.path.join(ART, "summary_rigetti.json")))
out = []
P = lambda x, n=1: "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{100 * x:.{n}f}%"
SRC = ["real", "uniform", "si1000", "fit", "syndrome"]
NM = {"real": "real Willow", "uniform": "`uniform`", "si1000": "`si1000`", "fit": "`fit`", "syndrome": "`syndrome`"}


def cov(d, tag, which="all_rounds"):
    e = W[f"d{d}"].get(tag); c = e and e.get(which)
    return c["coverage"] if c else None


out.append("### T1. Per-block coverage on real Willow data (C1)\n")
out.append("All patches, both bases, all 15 round counts (1 to 250) pooled; blocks of d rounds. Range = lowest and highest (patch, basis).\n")
out.append("| d | patches x bases | prior | convention | per-block coverage | range over patches and bases | forwarded blocks | first / middle / last block | stages |")
out.append("|---|---|---|---|---|---|---|---|---|")
for d in (3, 5, 7):
    for pr in ("si1000", "rl"):
        for conv, cn in (("obs", "(i) observable-connected"), ("all", "(ii) all detectors")):
            e = W[f"d{d}"][f"real|{pr}|{conv}"]; c = e["all_rounds"]
            out.append(f"| {d} | {len(c['per_patch_basis'])} | {'SI1000' if pr == 'si1000' else 'RL-tuned'} | {cn} | {P(c['coverage'], 2)} | {P(c['min'])} to {P(c['max'])} | {P(1 - c['coverage'], 2)} | "
                       f"{P(e.get('first_block'))} / {P(e.get('middle_blocks'))} / {P(e.get('last_block'))} | {', '.join(map(str, e['stages']))} |")

out.append("\n### T2. Sim-to-real table: per-block coverage (C2)\n")
out.append("Pinball-G rules from the SI1000 prior in every column. Real and the rungs use the same circuits and 50,000 shots per configuration. "
           "`syndrome` was run for rounds 1 to 70 only (6 of 15 round counts); the matching real number is in the last column.\n")
out.append("| d | convention | real Willow | `uniform` | `si1000` | `fit` | real minus `fit` (points) | `syndrome` (rounds <= 70) | real (rounds <= 70) |")
out.append("|---|---|---|---|---|---|---|---|---|")
for d in (3, 5, 7):
    for conv, cn in (("obs", "(i)"), ("all", "(ii)")):
        g = W[f"d{d}"].get(f"gap_real_minus_fit|{conv}")
        if g:
            m, se, n = g["per_patch_basis_mean_se"]
            gs = f"{100 * g['pooled']:+.2f}" + (f" (per patch and basis {100 * m:+.2f} +- {100 * se:.2f}, n = {n}; range {100 * g['min']:+.1f} to {100 * g['max']:+.1f})" if n > 1 else "")
        else: gs = "n/a"
        out.append(f"| {d} | {cn} | {P(cov(d, f'real|si1000|{conv}'), 2)} | {P(cov(d, f'uniform|si1000|{conv}'), 2)} | {P(cov(d, f'si1000|si1000|{conv}'), 2)} | {P(cov(d, f'fit|si1000|{conv}'), 2)} | {gs} | "
                   f"{P(cov(d, f'syndrome|si1000|{conv}', 'rounds_le70'), 2)} | {P(cov(d, f'real|si1000|{conv}', 'rounds_le70'), 2)} |")

out.append("\n### T3. Coverage by run length, convention (i), SI1000 prior\n")
out.append("| d | source | " + " | ".join(str(r) for r in (10, 13, 30, 50, 90, 130, 170, 210, 250)) + " |")
out.append("|---|---|" + "---|" * 9)
for d in (5, 7):
    for s in ("real", "fit", "si1000"):
        br = W[f"d{d}"][f"{s}|si1000|obs"]["by_rounds"]
        out.append(f"| {d} | {NM[s]} | " + " | ".join(P(br.get(str(r))) for r in (10, 13, 30, 50, 90, 130, 170, 210, 250)) + " |")

out.append("\n### T4. Accuracy: Pinball-G + MWPM against MWPM alone, same shots (C1, C2)\n")
out.append("Rounds 10, 13, 30; all patches; both bases; 50,000 shots per configuration. LER per cycle = mean over configurations of (1 - (1 - 2 LER)^(1/rounds)) / 2 "
           "(the leaderboard's definition), in units of 1e-3. Discordant = shots where exactly one of the two is wrong. "
           "MWPM uses the prior named in the column; the Pinball-G rules use the SI1000 prior except in the RL row.\n")
out.append("| d | source | prior (MWPM) | convention | runs fully resolved | wrong-resolved rate | MWPM error rate on those same runs | LER/cycle MWPM | LER/cycle Pinball-G + MWPM | ratio | discordant: P-G wrong / MWPM wrong | z |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
for d in (3, 5, 7):
    rows = [("real", "si1000", "si1000", "obs"), ("real", "rl", "rl", "obs"), ("real", "si1000", "si1000", "all")]
    for s in ("uniform", "si1000", "fit", "syndrome"): rows += [(s, "si1000", "si1000", "obs")]
    rows += [("fit", "si1000", "matched", "obs"), ("fit", "si1000", "si1000", "all")]
    for s, pr, mw, conv in rows:
        e = W[f"d{d}"].get(f"{s}|{pr}|{conv}"); L = e and e["ler"].get(mw)
        if not L: continue
        pn = {"si1000": "SI1000", "rl": "RL-tuned", "matched": "rung's own DEM"}[mw]
        out.append(f"| {d} | {NM[s]} | {pn} | ({'i' if conv == 'obs' else 'ii'}) | {P(L['share_runs_resolved'], 2)} | {P(L['wrong_resolved_rate'], 2)} ({L['wrong_resolved']:,}) | {P(L['resolved_runs_mwpm_error_rate'], 2)} | "
                   f"{1e3 * L['ler_per_cycle_mwpm']:.3f} | {1e3 * L['ler_per_cycle_pg_mwpm']:.3f} | {L['ratio']:.3f} +- {L['ratio_se']:.3f} | {L['pg_wrong_mwpm_right']:,} / {L['pg_right_mwpm_wrong']:,} | {L['mcnemar_z']:+.1f} |")

out.append("\n### T4b. The same by round count, real Willow and `fit`, SI1000 prior, convention (i)\n")
out.append("| d | source | rounds | runs fully resolved | wrong-resolved rate | MWPM error rate on those runs | LER/cycle MWPM (1e-3) | LER/cycle P-G + MWPM (1e-3) | ratio |")
out.append("|---|---|---|---|---|---|---|---|---|")
for d in (3, 5, 7):
    for s in ("real", "fit"):
        L = W[f"d{d}"][f"{s}|si1000|obs"]["ler"]["si1000"]
        if not L: continue
        for r, v in L["by_rounds"].items():
            out.append(f"| {d} | {NM[s]} | {r} | {P(v['share_runs_resolved'], 2)} | {P(v['wrong_resolved_rate'], 2)} ({v['wrong_resolved']:,} of {v['runs_resolved']:,}) | {P(v['resolved_runs_mwpm_error_rate'], 2)} | {1e3 * v['ler_per_cycle_mwpm']:.3f} | {1e3 * v['ler_per_cycle_pg_mwpm']:.3f} | {v['ratio']:.3f} |")

out.append("\n### T5. Coverage law (C3), convention (i), SI1000 prior\n")
out.append("Effective p = the scale of the shipped SI1000 prior (p = 1e-3) at which its mean detection fraction equals the patch's measured one (30-round run). "
           "Law = exp(-80.9 d^3.32 p^1.95), fitted in phases 1 to 5 on the standard circuit with isolated d-round windows; indicative only.\n")
out.append("| d | patch | basis | detection fraction, real | effective p | law | measured, real | measured, `fit` | measured, `si1000` (law at p = 1e-3: {}) |".format("see below"))
out.append("|---|---|---|---|---|---|---|---|---|")
for d in (5, 7):
    for r in W[f"d{d}"]["c3"]:
        out.append(f"| {d} | {r['patch']} | {r['basis']} | {P(r['detection_fraction_real'], 2)} | {r['p_eff']:.2e} | {P(r['law_coverage'])} | {P(r['coverage_real'])} | {P(r['coverage_fit'])} | {P(r['coverage_si1000'])} |")
out.append("\nLaw at p = 1e-3: " + ", ".join(f"d = {d}: {P(W[f'd{d}']['c3_law_at_p1e-3'])}" for d in (5, 7)) + ".")

names = [("forwarded_share", "forwarded share of blocks", 100, "%"), ("residual_mean", "residual flags per forwarded block (mean)", 1, ""), ("residual_share_ge3", "forwarded blocks with 3 or more residual flags", 100, "%"),
         ("concentration_ge3", "share of residual flags next to one data qubit (blocks with 3+ flags)", 100, "%"),
         ("burst_share_fwd_empirical", "forwarded blocks with a burst (z > 5, empirical z)", 100, "%"), ("burst_share_resolved_empirical", "resolved blocks with a burst (empirical z)", 100, "%"),
         ("burst_share_fwd_binomial", "forwarded blocks with a burst (z > 5, binomial z)", 100, "%"), ("burst_share_resolved_binomial", "resolved blocks with a burst (binomial z)", 100, "%"),
         ("burst_dur_mean_empirical", "burst length, consecutive flagged rounds (mean, empirical z)", 1, ""), ("burst_dur_ge5_share_empirical", "bursts lasting 5 or more flagged rounds (empirical z)", 100, "%"),
         ("burst_dur_ge8_per_run_empirical", "bursts of 8 or more flagged rounds per 10,000 runs (empirical z)", 1e4, ""),
         ("check_cv", "spread of residual rate across checks (sd / mean)", 1, ""), ("raw_check_cv", "spread of raw detection rate across checks (sd / mean)", 1, ""),
         ("autocorr_lag1", "same-detector autocorrelation, lag 1", 1, ""), ("autocorr_lag2", "lag 2", 1, ""), ("autocorr_lag3to10_mean", "lags 3 to 10 (mean)", 1, ""),
         ("c5_rescued_of_forwarded_empirical", "C5: forwarded blocks resolved after masking the burst (empirical z)", 100, "%"), ("c5_rescued_of_burst_fwd_empirical", "C5: same, as a share of forwarded blocks that have a burst", 100, "%"),
         ("c5_control_rescued_of_masked_empirical", "C5 control: same masks applied to other shots, share of masked forwarded blocks resolved", 100, "%"),
         ("c5_rescued_of_forwarded_binomial", "C5: forwarded blocks resolved after masking (binomial z)", 100, "%"), ("c5_rescued_of_burst_fwd_binomial", "C5: same, share of forwarded blocks with a burst (binomial z)", 100, "%"),
         ("c5_control_rescued_of_masked_binomial", "C5 control (binomial z)", 100, "%")]
for conv, cn in (("obs", "(i) observable-connected detectors"), ("all", "(ii) all detectors")):
    out.append(f"\n### T6{'' if conv == 'obs' else 'b'}. Forwarded blocks, real Willow against the `fit` rung (C4, C5), convention {cn}, SI1000 prior\n")
    out.append("Mean over configurations (patch, basis, rounds >= 10; autocorrelation rounds >= 13) +- standard error. Difference = real minus `fit`, paired by configuration, "
               "averaged within each (patch, basis) first; z = difference / its standard error across (patch, basis) units (d = 7 has one patch, so its z is across the two bases x round counts and is weaker evidence).\n")
    out.append("| quantity | d | real Willow | `fit` rung | real minus `fit` | z |")
    out.append("|---|---|---|---|---|---|")
    for key, label, sc, u in names:
        for d in (5, 7):
            r = W[f"d{d}"][f"c4_{conv}"].get(key)
            if not r or "real" not in r or "fit" not in r: continue
            f = lambda ms: f"{sc * ms[0]:.4g}{u} +- {sc * ms[1]:.2g}"
            dm = r.get("real_minus_fit") if r.get("real_minus_fit") and r["real_minus_fit"][2] >= 4 else r.get("real_minus_fit_over_configs")
            out.append(f"| {label} | {d} | {f(r['real'])} | {f(r['fit'])} | {sc * dm[0]:+.3g}{u} +- {sc * dm[1]:.2g} | {r['z']:+.1f} |" if dm and r.get("z") is not None else f"| {label} | {d} | {f(r['real'])} | {f(r['fit'])} | n/a | n/a |")

out.append("\n### T7. Patch-to-patch spread of the forwarded share, convention (i), SI1000 prior, all rounds pooled\n")
out.append("| d | source | lowest (patch, basis) | highest | sd across (patch, basis) | n |"); out.append("|---|---|---|---|---|---|")
for d in (5, 7):
    for s in ("real", "fit"):
        h = W[f"d{d}"]["patch_heterogeneity"].get(s)
        if h: out.append(f"| {d} | {NM[s]} | {P(h['forwarded_min'])} | {P(h['forwarded_max'])} | {100 * h['forwarded_sd']:.2f} points | {h['n']} |")
out.append("\n### T8. Detection fraction by round within 250-round runs (all detectors)\n")
out.append("| d | source | rounds 2 to 10 | rounds 120 to 130 | rounds 240 to 249 |"); out.append("|---|---|---|---|---|")
for d in (3, 5, 7):
    for s in ("real", "fit"):
        e = W[f"d{d}"]["drift_250_rounds"].get(s)
        if e: out.append(f"| {d} | {NM[s]} | {P(e['layers_2_10'], 2)} | {P(e['layers_120_130'], 2)} | {P(e['layers_240_249'], 2)} |")

# ------------------------------------------------------------------ Rigetti
out.append("\n### R1. Leaked share at the final readout against run length (D3)\n")
out.append("Rigetti Ankaa-2, stability-8, 100,000 shots per run length. Check qubits: phase 8 classifier (off-axis cluster posterior > 0.5). "
           "All qubits: classifier-free off-axis tail (readouts more than 3 cluster widths off the axis on the side of the off-axis cluster; a pure two-cluster readout gives 0.135%).\n")
for key, nm in (("s8", "no reset"), ("s8r", "with unconditional reset")):
    K = Rg[key]; rl = K["run_lengths"]
    out.append(f"\n**{nm}** (`{key}`)\n")
    out.append("| qubit | role | measure | " + " | ".join(f"{r} rounds" for r in rl) + " | slope per round |"); out.append("|---|---|---|" + "---|" * (len(rl) + 1))
    for q, e in K["checks"].items():
        fl = e["final_leaked_by_run_length"]; sl = e.get("final_leaked_slope")
        out.append(f"| q{q} | check | classifier | " + " | ".join(P(fl[str(r)][0], 2) if str(r) in fl else "no cluster" for r in rl) + f" | {100 * sl['slope_per_round']:+.3f} +- {100 * sl['slope_se']:.3f} points |" if sl else f"| q{q} | check | classifier | " + " | ".join("no cluster" for r in rl) + " | n/a |")
        sl = e["tail_final_slope"]
        out.append(f"| q{q} | check | off-axis tail | " + " | ".join(P(e["tail_final_below"][str(r)], 2) for r in rl) + f" | {100 * sl['slope_per_round']:+.4f} +- {100 * sl['slope_se']:.4f} points |")
    for q, e in K["data"].items():
        sl = e["tail_final_slope"]
        out.append(f"| q{q} | data | off-axis tail | " + " | ".join(P(e["tail_final_below"][str(r)], 2) for r in rl) + f" | {100 * sl['slope_per_round']:+.4f} +- {100 * sl['slope_se']:.4f} points |")
out.append("\n### R2. Check qubits: leaked share by round, rates, onset, lifetime (D3, D4)\n")
out.append("Mean over run lengths (+- standard error over run lengths; s8 12 runs, s8r 6 runs). HMM = three-state hidden Markov fit (0, 1, leaked) with the fitted clusters as emissions. "
           "Raw = thresholded classifier: clearly not leaked at round r (posterior < 0.1), leaked at r+1 (posterior > 0.5); sustained = leaked at r+1 and r+2.\n")
out.append("| qubit | reset | leaked share, round 1 / 5 / 15 / last (classifier) | onset after 0 (HMM) | onset after 1 (HMM) | ratio HMM | ratio raw [95% CI] | ratio raw, sustained [95% CI] | stays leaked per round (HMM) | returns to 0 / to 1 | steady-state leaked share (HMM) | raw lifetimes: 1 / 2 / 3+ rounds |")
out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
for key, nm in (("s8", "no"), ("s8r", "yes")):
    for q, e in Rg[key]["checks"].items():
        if "hmm" not in e: continue
        b = e["leaked_by_round_over_groups"]; h = e["hmm"]; g = lambda i: P(b[min(i, len(b) - 1)][0], 2)
        se = lambda x: f"{x['se_over_groups']:.2g}" if x["se_over_groups"] is not None else "n/a"
        ro = e.get("raw_onset"); rs = e.get("raw_sustained_onset"); lh = e["lifetime_hist_uncensored"]
        out.append(f"| q{q} | {nm} | {g(0)} / {g(4)} / {g(14)} / {g(len(b) - 1)} | {P(h['onset_after_0']['mean'], 3)} | {P(h['onset_after_1']['mean'], 3)} | {h['onset_ratio_1_over_0']['mean']:.1f} +- {se(h['onset_ratio_1_over_0'])} | "
                   + (f"{ro['ratio']:.2f} [{ro['ci95'][0]:.2f}, {ro['ci95'][1]:.2f}]" if ro else "n/a") + " | " + (f"{rs['ratio']:.2f} [{rs['ci95'][0]:.2f}, {rs['ci95'][1]:.2f}]" if rs else "n/a")
                   + f" | {h['stay_leaked']['mean']:.2f} +- {se(h['stay_leaked'])} | {h['return_to_0']['mean']:.2f} / {h['return_to_1']['mean']:.2f} | {P(h['steady_state_leaked']['mean'], 2)} | {lh[1]:,} / {lh[2]:,} / {sum(lh[3:]):,} |")
out.append("\n### R3. Neighbour effect: flag rate on each check while a check qubit is leaked, minus while it is clearly not, same round index (D4)\n")
out.append("Points (percentage points of flag rate) +- standard error, pooled over run lengths. Lag 0 = the detector closing in the same round; lag 1 = the next round.\n")
out.append("| leaked qubit | reset | on q36, lag 0 / 1 | on q38, lag 0 / 1 | on q50, lag 0 / 1 | on q52, lag 0 / 1 | leaked readouts |"); out.append("|---|---|---|---|---|---|---|")
for key, nm in (("s8", "no"), ("s8r", "yes")):
    for q, e in Rg[key]["checks"].items():
        nb = e.get("neighbour_flags")
        if not nb or q == "38": continue
        c = lambda q2: " / ".join(f"{100 * nb[f'check{q2}_lag{l}']['difference'][0]:+.1f} +- {100 * nb[f'check{q2}_lag{l}']['difference'][1]:.1f}" if f"check{q2}_lag{l}" in nb else "n/a" for l in (0, 1))
        out.append(f"| q{q} | {nm} | {c(36)} | {c(38)} | {c(50)} | {c(52)} | {nb['check36_lag0']['n_leaked']:,} |")
open(os.path.join(ART, "tables.md"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
