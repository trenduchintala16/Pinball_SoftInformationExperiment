# Phase 4b pre-registration: fair comparison of readout discriminators

Written 2026-12-09, before any phase-4b experiment code (B1-B6) was written or run. It is committed in its own commit first. **The predictions below are not revised after results come in.**

## What had been seen before writing this

- Everything in RESULTS.md Phase 4 and PHASE4_BRIEF.md (f_hard table, d = 15 coverage, oracle ceiling, safety counts).
- For B0 only: the phase-4 E0 artifacts' boxcar (D0) assignment errors next to their analytic calibration values. Across the 13 phase-4 libraries the library error scatters around the analytic value with both signs (-1.9% to +2.6% relative), consistent with binomial noise of a 2^20-trace library (1.0-1.4% relative, one sigma). The diagnosis "finite-sample library, not a biased formula" was therefore formed before this file; B0 verifies it on 10^7 traces.
- **Not looked at:** the phase-4 `veto_pass_correct` values (the false-alarm rates phase 4 actually ran at), any ROC, any matched-FPR number. The predictions on those are blind, from back-of-envelope Gaussian arithmetic.

## Definitions fixed before running

1. **Flag** = "confidence-of-misread > t" (rule R), or "confidence-of-misread > t, or herald set" (rule HR, the brief's definition). TPR = fraction of that discriminator's own misreads that are flagged. FPR = fraction of its correct readouts that are flagged. Equal state priors (pooled over the two prepared states).
2. **Herald floor.** D2, D2c and D3 heralds are tuned to a 1e-3 false-alarm rate on traces with no transition, and they also fire on true transitions that the discriminator reads correctly. Rule HR therefore has an FPR floor above 1e-3 by construction. Where a matched FPR target lies below a discriminator's herald floor, rule HR is reported as unreachable and rule R (confidence only) is used. Rule R is the primary rule for the matched-FPR comparison; HR is run at FPR = 1e-2 where reachable.
3. **D3 confidence for threshold sweeps.** The phase-4 D3 confidence is a 256-bin equal-mass lookup table, so its flag rate can only move in steps of about 0.4% of all readouts. That cannot be matched to FPR = 1e-4 or 1e-3. For sweeps, D3 uses a lookup table with finer bins where misreads live, linearly interpolated in the margin (same statistic, same hard bit, same herald). The phase-4 operating point (t = 0.001) is reported with the original phase-4 table.
4. **Matched-FPR thresholds** are chosen on the readout library itself (the population the QEC simulation draws from), so the FPR is matched exactly in the simulated population.
5. **D2 sanity check, and the metric it is checked in.** Two statements are theorems for the exact posterior with equal priors and are checked as stated: (i) D2's hard-decision error is the lowest of all discriminators; (ii) in the plane (fraction of all readouts flagged, rate of unflagged misreads per readout), D2's curve lies on or below every other discriminator's (Chow's optimal error-reject rule). The brief's ROC (TPR over own misreads vs FPR over own corrects) is **not** covered by a dominance theorem: a worse hard decision adds misreads that are easy to flag, which raises TPR without costing FPR. If D3 beats D2 in that ROC but not in (i) or (ii), that is recorded as a scoring artifact, not a bug in D2. If D3 beats D2 beyond 3 sigma in (i) or (ii), it is a bug and is fixed before B3-B6.
6. **D2c** = the same Bayesian model as D2 evaluated on K sub-window sums, with K + 2 hypotheses (no transition for each state, decay inside sub-window j with the template averaged over decay times in that sub-window).
7. **Resolution floor** (unchanged from phase 4): a coverage difference is resolved only if its paired McNemar |z| >= 2. A new-wrong-window excess is resolved from zero only if the one-sided 95% Poisson lower bound of (new - lost) paired discordant counts is > 0, evaluated as: new > 0 and the exact binomial (sign) test on (new, lost) has one-sided p < 0.05.
8. **"Best matched FPR"** for the brief table and for B5: for each discriminator, the FPR in {1e-4, 1e-3, 1e-2} (rule R) that maximizes d = 11, T1 = 50 us coverage subject to true-rescue fraction >= 90%. If no FPR meets 90%, the one with the highest true-rescue fraction is used and labelled.

## Predictions

**P1. Phase-4 false-alarm rates (t = 0.001, no herald; p = 1e-3, T1 = 50 us).**
- D2: 8% of correct readouts flagged (range 4-15%).
- D3K8: 30% (range 12-55%). Reason: 0.4%-wide table bins, and on the "read 0" side the misread posterior has a floor near 1e-3 from early decays, so many whole bins sit just above the threshold.
- D0: 10% (range 6-14%).
- Direction: D3K8's phase-4 FPR is at least 2x D2's. At T1 = 20 us both exceed 40% (every "read 0" readout carries an early-decay posterior above 0.001).

**P2. TPR at FPR = 1e-3 (rule R; p = 1e-3, T1 = 50 us).**
- D0: 0.19 (range 0.12-0.27).
- D3K8: 0.22 (range 0.14-0.32).
- D2: 0.25 (range 0.15-0.38).
- All three are low. At FPR = 1e-3 only the thin band of readouts nearest the decision boundary can be flagged. Phase 4's "f_hard about 0.03" was bought with a false-alarm rate of order 10%.
- At T1 = 20 us, D2's TPR is the *lowest* of the three (below 0.10): its remaining misreads are early decays that no statistic can separate from a true 0.

**P3. Stage R coverage at d = 15, p = 1e-3, T1 = 50 us, FPR = 1e-3 (rule R).**
- Upstream on D0 bits: 39.6% (phase-4 value, expected to move by a few tenths with the recalibrated library).
- Upstream on D3K8 bits: 42.0%. Upstream on D2 bits: 42.5%.
- R + D3K8: 43.2% (range 41.5-45.5). R + D2: 43.6% (range 42-46).
- D2 minus D3K8: +0.4 pp (range 0 to +1.0).
- The phase-4 figure of 51.2% for R + D3 is not reproduced at any FPR <= 1e-2 with true-rescue fraction >= 90%.

**P4. True-rescue fraction (d = 15, T1 = 50 us).**
- FPR = 1e-4: 97%. FPR = 1e-3: 85%. FPR = 1e-2: 55%. (Same within 5 points for D3K8 and D2.)
- At the phase-4 operating point (t = 0.001) it was below 50% for D3K8. The coverage above the oracle ceiling consists of rescues with no real misread behind them.
- At FPR <= 1e-3 no configuration exceeds the unrestricted misread-oracle coverage by more than 0.1 pp.

**P5. System-wide benefit without rescue (B3).** At T1 = 50 us, p = 1e-3, D2 hard bits cut the raw misread rate from 0.50% (D0) to 0.36% (range 0.32-0.40%). D3K8 reaches 0.40%. MWPM-only LER at d = 7 falls by 10-25% (relative) from D0 to D2. Most of the phase-4 "trace-aware" coverage gain that survives matched FPR comes from better hard bits, not from the rescue.

**P6. Safety (B5).** At the chosen matched FPR, new wrong windows vs own upstream: 0-3 in up to 20M shots for each of D0, D3K8, D2. None resolved from zero.

**P7. Device point (B6).** At d = 7 some matched FPR <= 1e-3 has new wrong windows not resolved from zero, with at least half of the best matched-FPR coverage gain kept.

## Verdict rule for Q5 (fixed)

- **"Cheap suffices"** if D3-K8's TPR at FPR = 1e-3 is within 5 percentage points of D2's at every T1 in {20, 50, 100, 200} us (p = 1e-3, rule R), **and** R's coverage at d = 15 (p = 1e-3, T1 = 50 us, FPR = 1e-3) with D3-K8 is within 0.5 pp of R's coverage with D2.
- **"Compute matters"** otherwise. In that case, report the cost point from B2 at which the benefit saturates (the cheapest discriminator within 5 pp TPR and 0.5 pp coverage of D2).

Predicted verdict: **cheap suffices** on the coverage clause (confidence about 65%). The TPR clause is at risk at T1 = 20 us, where the two TPRs may differ by more than 5 points *with D3-K8 higher*, for the scoring reason in definition 5. If the rule returns "compute matters" only through that case, the verdict is stated as the rule gives it and the reason is stated next to it.
