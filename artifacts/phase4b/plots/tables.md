# Phase 4b (branch `trace-readout`): fair comparison of readout discriminators

## Assessment (hand-written 2026-12-09, after B0-B6 finished)

Nothing failed and no experiment was scaled down. Pipeline status: **validated** (B0). Compute: 2.6 h wall of the 3.5 h budget, about 113 core-hours, at most 46 of 96 cores at nice 10, no GPU. No shots were reduced; B4 ran at twice the brief's shots (2M / 600k / 300k) because the timed cost allowed it. One supplementary run outside the brief's grid (B4x, FPR 0.03-0.3) is labelled as such and is not used for any pre-registered verdict.

Labels: `[trace T1=x, Dk, FPR=y]` is the trace-model readout at that T1 with discriminator Dk and stage R at matched false-alarm rate y; `[trace T1=x, Dk, P4]` is the phase-4 operating point (confidence > 0.001) re-measured in phase 4b; `[device]` is the device-calibrated readout; `[phase 4]` quotes the phase-4 write-up. All QEC numbers are at p = 1e-3.

### Q1. After recalibration, does the pipeline pass validation test (b)? **Yes.**

- **Cause of the miss.** The calibration formula is exact: 10^7 freshly generated traces per state agree with it at all 10 parameter sets (largest |z| = 1.45; at p = 1e-3, T1 = inf: 0.5018% +- 0.0016% against 0.5000%). The miss was the finite readout library. The QEC run draws readouts from a library of 2^20 traces per state, so it sees the library's realized error, which scatters by 1.0-1.4% (one sigma). The phase-4 T1 = inf library landed 2.5% high (0.5126%) `[phase 4]`. The ring-up transient is not involved.
- **Fix.** Stratified libraries: each of the four strata {transition or not} x {boxcar correct or misread} gets exactly its analytic share. The boxcar error of every new library is within 0.003% (relative) of its target; the requirement was 0.5%. Direct sampling can only resolve 0.32% (one sigma) at 10^7 traces per state, so the 0.5% claim rests on the construction, with the 10^7-trace check as a consistency test.
- **Test (a):** 1,000,000 / 1,000,000 shots identical at d = 7 and at d = 11.
- **Test (b)**, upstream coverage, DEM pipeline vs trace pipeline `[trace T1=inf, D0]`:

  | d | shots | DEM | trace | difference | z | phase 4 `[phase 4]` |
  |---|---|---|---|---|---|---|
  | 7 | 1M | 92.390% | 92.398% | +0.008 +- 0.037 pp | +0.2 | 92.390 vs 92.309, z = -2.2 |
  | 11 | 300k | 70.646% | 70.637% | -0.009 +- 0.118 pp | -0.1 | 70.646 vs 70.231, z = -3.5 (fail) |
  | 7 | 3M (new seeds) | 92.413% | 92.412% | -0.000 +- 0.022 pp | -0.0 | |
  | 11 | 1M (new seeds) | 70.654% | 70.667% | +0.012 +- 0.064 pp | +0.2 | |

  The DEM side of the first two rows reproduces the phase-4 DEM numbers exactly (same seeds), which checks that the control reproduces. Wrong-window counts agree (20 vs 15, 53 vs 45, 0 vs 0).

### Q2. At matched false-alarm rate, how do D0-D3 compare at catching misreads? **Nearly the same. Phase 4 compared them at false-alarm rates between 7% and 49%.**

- **What phase 4 actually ran** (t = 0.001; p = 1e-3, T1 = 50 us): D0 flagged 6.7% of its correct readouts, D2 28.6%, D3K8 48.6%. At T1 = 20 us: D0 0.3%, D2 35%, D3K8 51%. The f_hard values of about 0.03 for D2 and D3 were obtained by flagging a third to a half of all correct readouts.
- **At matched FPR** (TPR = share of own misreads flagged; +- 0.003 to 0.005):

  | `[trace T1=50]` | error rate | TPR at FPR 1e-4 | 1e-3 | 1e-2 | unflagged misreads per 10^4 readouts at FPR 1e-2 |
  |---|---|---|---|---|---|
  | D0 (boxcar) | 0.500% | 0.018 | 0.153 | 0.563 | 21.9 |
  | D1 (matched filter) | 0.478% | 0.020 | 0.161 | 0.552 | 21.4 |
  | D3K8 (CUSUM) | 0.484% | 0.038 | 0.195 | 0.593 | 19.7 |
  | D2cK8 | 0.466% | 0.020 | 0.165 | 0.602 | 18.5 |
  | D2 (exact) | 0.454% | 0.020 | 0.168 | 0.607 | 17.8 |

  At FPR = 1e-3 every discriminator catches only 15-20% of its misreads (14-19% at T1 = 20 us, 17-22% at 200 us). The largest spread is at T1 = 20 us and FPR = 1e-2: D2 0.495, D0 0.381, D3K8 0.239.
- **Sanity check on D2.** D2 has the lowest hard-decision error at every T1 and p, up to noise: in 81 paired comparisons the largest z against D2 is +1.2 (D2f at T1 = 100 us), and only D2f and D2cK32 come within 3 sigma of it. In the error-reject plane (unflagged misreads vs fraction of all readouts flagged), where the exact posterior is provably optimal, no discriminator beats D2 (largest z +1.0).
- **D3 does beat D2 in the brief's ROC**, beyond noise: TPR at FPR = 1e-3 is 0.195 vs 0.168 at T1 = 50 us (z = +7.0), and similarly at 100 and 200 us. This is not a bug in D2. It is a property of the score: TPR is measured over each discriminator's *own* misreads, D3 makes 7% more misreads than D2 at T1 = 50 us, and the extra ones are easy to flag. In absolute terms D2 leaves fewer unflagged misreads at every FPR (last column). This was anticipated in the pre-registration (definition 5).
- **What was wrong, and fixed.** (1) Phase 4's comparison metric: f_hard at a fixed confidence threshold ignores the false-alarm rate (Problems 2 and 3). (2) The phase-4 D3 confidence table has 0.4%-wide bins and cannot be thresholded at FPR <= 1e-3; phase 4b uses an interpolated table for sweeps. (3) A scoring bug of my own in the first B1 run: ties in the error-reject curve were broken by array order, which leaked the prepared state for coarse table scores and made D0L appear to beat D2 at T1 = 200 us (z = 5.3). With random tie-breaking it is gone; B1 was rerun before B3-B6. The first-run files are kept in `cache/phase4b/B1_first_run_tie_bug/`.
- **Calibration of the confidence.** ECE relative to the error rate, T1 = 50 us: D2 0.01, D2cK8 0.02, D3K8 0.06, D0 0.36, D1 0.40. D0 and D1 confidences ignore decay and are badly calibrated; at T1 = 20 us their ECE is 94% of the error rate.

### Q3. Stage R at matched false-alarm rate. **R gains 0.1 / 0.8 / 3.1 pp at d = 15 for FPR 1e-4 / 1e-3 / 1e-2, the same for every discriminator; 97-99% of those rescues have a real misread behind them; nothing at matched FPR exceeds the oracle.**

- d = 15, T1 = 50 us, 300k shots:

  | `[trace T1=50, Dk, FPR=y]` | upstream | R at 1e-4 | R at 1e-3 | R at 1e-2 | true rescues at 1e-2 | unrestricted oracle ceiling | phase-4 point (P4) | true rescues at P4 |
  |---|---|---|---|---|---|---|---|---|
  | D0 | 39.30% | 39.37% | 40.01% | 42.33% | 97% | 48.01% | 44.34% | 88% |
  | D3K8 | 40.06% | 40.23% | 40.96% | 43.25% | 97% | 48.42% | **50.89%** | **63%** |
  | D2cK8 | 40.69% | 40.79% | 41.46% | 43.85% | 97% | 48.85% | | |
  | D2 | 41.12% | 41.20% | 41.88% | 44.23% | 97% | 49.09% | 49.68% | 70% |

- **Problem 1 explained.** At the phase-4 point, R + D3K8 exceeds its own oracle ceiling by 2.5 pp, and 4.2% of all windows are resolved without any correct misread explanation; 37% of its rescues hypothesize a readout that was read correctly. At matched FPR <= 1e-2 no configuration exceeds its ceiling at any of the 9 grid points: at d = 15 they are 3.9-9.8 pp *below* it (0.5-1.6 pp below at d = 7), and at most 0.12% of windows are resolved outside the oracle.
- A rescue with no misread behind it is not necessarily a wrong correction. Reset and ancilla faults leave the same syndrome footprint as a misread, and the same correction fixes them. That is why the phase-4 point produced few wrong windows at d = 11. It does produce them at d = 7: 11 new wrong windows in 2M for D3K8 at P4 against 0 at FPR <= 1e-2 `[trace T1=50]`.
- **Rule HR (herald) is never better than rule R:** -0.06 pp at d = 15, FPR = 1e-2. Below FPR = 1e-2 it is unreachable, because the heralds alone flag more than 0.1% of correct readouts.
- **The gain is set by the false-alarm rate, not by the discriminator.** Supplementary run B4x (not in the brief's grid, not pre-registered; same samples) continues the sweep at d = 15, T1 = 50 us: FPR 0.03 gives +4.1 to +4.4 pp with 93% true rescues, FPR 0.1 gives +5.6 to +6.0 pp with 84%, FPR 0.3 gives +8.5 to +8.8 pp with 70%, for each of D0, D3K8, D2cK8 and D2. The phase-4 points sit on this one curve: D0 at FPR 0.07, D2 at 0.29, D3K8 at 0.49. Coverage first exceeds the oracle ceiling at FPR 0.3 (by +0.3 to +0.8 pp for D3K8, D2cK8, D2). Had 0.03 been in the brief's grid, it would have been the best matched FPR under the 90% rule.
- T1 = 20 us: R + D3K8 gains only +1.0 pp at FPR = 1e-2 (true rescues 89%), R + D2 gains +1.9 pp (94%). T1 = 100 us: +3.5 to +3.7 pp for all.

### Q4. What does a better discriminator buy with no rescue at all? **At T1 = 50-100 us, about 9% fewer misreads, 8-10% lower logical error rate and +1.6 to +1.8 pp coverage at d = 15. At T1 = 20 us, 41% fewer misreads, 34% lower logical error rate and +8.8 pp coverage.**

  | D0 -> D2, no rescue | misread rate | MWPM-only LER, d = 7 (4M shots) | upstream coverage d = 7 | d = 11 | d = 15 |
  |---|---|---|---|---|---|
  | `[trace T1=20]` | 0.500% -> 0.296% | 1.23e-4 -> 0.81e-4 (-34%, z = -11.7) | 92.21 -> 94.02% | 69.94 -> 75.84% | 38.39 -> 47.21% |
  | `[trace T1=50]` | 0.500% -> 0.454% | 1.11e-4 -> 1.02e-4 (-8%, z = -3.2) | 92.38 -> 92.79% | 70.55 -> 71.80% | 39.30 -> 41.12% |
  | `[trace T1=100]` | 0.500% -> 0.459% | 1.18e-4 -> 1.06e-4 (-10%, z = -3.8) | 92.41 -> 92.76% | 70.68 -> 71.80% | 39.50 -> 41.05% |

- The cheap discriminators each work in one regime only. D3K8 gets most of D2's benefit at T1 = 20 us (+7.9 of +8.8 pp at d = 15) and little at 100 us (+0.3 of +1.6 pp). D1 does the opposite (+1.3 of +1.6 pp at 100 us; -0.6 pp, worse than boxcar, at 20 us). D2cK8 is within 0.5 pp of D2 at all three T1.
- Upstream wrong-window rates do not get worse with better bits (d = 7, T1 = 50 us: 2.1e-5 for D0, 1.8e-5 for D2).

### Q5. Does more discriminator computation buy measurable benefit? **By the pre-registered rule the verdict is "compute matters": D3-K8's stage-R coverage at d = 15 is 0.92 pp below D2's (40.96% vs 41.88% `[trace T1=50, FPR=1e-3]`), outside the 0.5 pp tolerance, although its TPR is within 5 points at every T1; the benefit saturates at D2c-K8, which costs about twice a boxcar (80 multiply-accumulates per readout, one multiplier), so the in-fridge reader does not need heavy compute.**

- TPR clause (D3K8 minus D2 at FPR = 1e-3): -4.3, +2.7, +2.8, +3.2 points at T1 = 20, 50, 100, 200 us. Met.
- Coverage clause: -0.92 pp. Not met. The gap is almost entirely in the hard bits (upstream 40.06% vs 41.12%), not in the rescue (+0.90 vs +0.76 pp).
- Cost points (operations per readout relative to boxcar) and distance to D2 in d = 15 R coverage: D3K8 1.3x, -0.92 pp; **D2cK8 1.9x, -0.42 pp**; D2cK16 4.0x, -0.16 pp; D2cK32 11.8x, -0.08 pp; D2 107x. D2cK8 is also inside both tolerances at T1 = 20 and 100 us (upstream -0.48 and -0.41 pp).
- Caveat on the rule: 0.5 pp at d = 15 is small against the 3 pp that the rescue itself buys and the 9 pp that T1 = 20 us costs. The verdict would flip to "cheap suffices" with a 1 pp tolerance.

### Safety (B5) and the device point (B6)

- **B5** `[trace T1=50, Dk, FPR=1e-2]`, d = 11, 20,000,000 shots, paired: **0 new wrong windows** for each of D0, D3K8 and D2 (about 370,000 rescued windows each). One-sided 95% upper bound: 1.5e-7 per window. Upstream itself: 1, 0, 0 wrong windows. MWPM on the same shots: 57, 56, 49 logical errors, none of them in a rescued window.
- **B6** `[device]`, d = 7, 4,000,000 shots. New wrong windows against the same discriminator's upstream (D0 / D3K8 / D2):

  | setting | coverage gain | new wrong windows | per million | resolved from zero |
  |---|---|---|---|---|
  | FPR <= 3e-4 | <= +0.04 pp | 0 / 0 / 1 | <= 0.25 | no |
  | FPR = 1e-3 | +0.12 pp | 0 / 2 / 1 | <= 0.5 | no |
  | FPR = 3e-3 | +0.32 pp | 3 / 4 / 2 | <= 1.0 | no (upper bound 2.3 per million) |
  | FPR = 1e-2 | +0.79 pp | 9 / 10 / 7 | 1.8-2.5 | yes |
  | FPR = 3e-2 | +1.3 pp | 17 / 18 / 12 | 3.0-4.5 | yes |
  | phase-4 point (P4) | +2.2 / +3.4 / +3.1 pp | 34 / 68 / 68 | 8.5 / 17 / 17 | yes |

  So yes: FPR <= 3e-3 removes the d = 7 problem in the sense asked (new wrong windows not resolved from zero), and keeps +0.32 pp, about a tenth of the coverage the phase-4 point bought. With 2-4 events the test has little power; the honest reading is that the count falls in proportion to the number of rescued windows (2-5 wrong per 10^4 rescued windows at every setting). No threshold makes rescues at d = 7 safer per rescue; it only makes them rarer.
- Two things put that in context. First, at FPR <= 3e-2 the slow decoder would itself have been wrong on about as many of those same windows (MWPM wrong on 6 / 9 / 7 of the windows rescued at FPR = 1e-2, against R's 9 / 10 / 7), so handing them to Pinball costs no resolved accuracy; at the phase-4 point R is wrong on 34 / 68 / 68 against MWPM's 18 / 38 / 37. Second, upstream Pinball with no rescue already has 222-245 wrong windows in the same 4M shots.
- d = 11 `[device]`, 1M shots: 0 new wrong windows at every matched FPR (gain +2.6 pp at 1e-2, +4.3 to +4.6 pp at 3e-2); 1 each for D3K8 and D2 at the phase-4 point.

### Phase-4 claims: confirmed, corrected, withdrawn

**Confirmed**
- Boxcar f_hard at t = 0.001 of 0.76 / 0.23 / 0.11 / 0.06 at T1 = 20 / 50 / 100 / 200 us (re-measured: 0.756 / 0.225 / 0.113 / 0.058).
- d = 15, T1 = 50 us: upstream 39.6% (now 39.30%), R + D0 at t = 0.001 44.6% (now 44.34%), oracle ceiling 48.3-48.8% (now 48.0-49.1%).
- HeraldRescue adds nothing over R.
- Rescue at d = 11 is safe (now with a tighter bound and at a defined false-alarm rate).
- The device d = 7 safety problem at the phase-4 threshold (23 per million `[phase 4]`; 17 per million here).

**Corrected**
- "Validation test (b) fails at d = 11": it passes once the library is stratified. Phase-4 absolute coverages were biased by library noise of up to 2.6% in the misread rate; its paired comparisons were not.
- "Trace-aware discriminators cut f_hard to 0.03": true only at false-alarm rates of 29-51%. At a 1% false-alarm rate they miss 39-41% of their misreads and boxcar misses 44% `[trace T1=50]`.
- "R + D3 reaches 51.2% at d = 15": the number reproduces (50.89%), but 37% of those rescues have no misread behind them. At matched FPR = 1e-2 with 97% true rescues, R + D3K8 reaches 43.25% and R + D2 44.23%.
- "The rescue threshold needs re-tuning per device at small distances": more precisely, the wrong-window count scales with the number of rescues, and at d = 7 on the device-calibrated readout only FPR <= 3e-3 (gain +0.3 pp) keeps it unresolved.

**Withdrawn**
- "D3 (CUSUM) is the best discriminator and the exact Bayesian D2 performs slightly worse." D2 has the lowest error everywhere and the best error-reject curve; D3's lead came from running at a higher false-alarm rate.
- "Trace-aware readout roughly triples the coverage stage R buys." At matched FPR the rescue buys the same coverage with every discriminator (+3.0 to +3.2 pp at d = 15, FPR = 1e-2). What a better discriminator adds is better hard bits (Q4).
- "R beats the oracle because its looser veto rescues windows the oracle may not touch" as a favourable result. It is the signature of rescues without a misread behind them, as in phase 3.
- "A discriminator at about boxcar cost (D3) is sufficient." By the pre-registered rule it is not; about 2x boxcar (D2cK8) is.

### Predictions vs measured (docs/phase4b_predictions.md)

| | predicted | measured | |
|---|---|---|---|
| P1 phase-4 FPR, D2 `[trace T1=50]` | 8% (4-15%) | 28.6% | miss |
| P1 phase-4 FPR, D3K8 | 30% (12-55%) | 48.6% | in range |
| P1 phase-4 FPR, D0 | 10% (6-14%) | 6.7% | in range |
| P1 D3K8 at least 2x D2 | >= 2x | 1.7x | miss (direction right) |
| P1 T1 = 20 us, both above 40% | | D3K8 51%, D2 35% | half right |
| P2 TPR at FPR 1e-3: D0 / D3K8 / D2 | 0.19 / 0.22 / 0.25 | 0.153 / 0.195 / 0.168 | in range; order of D3K8 and D2 wrong |
| P2 T1 = 20 us: D2's TPR lowest, below 0.10 | | 0.192, the highest | miss |
| P3 upstream D3K8 / D2, d = 15 | 42.0 / 42.5% | 40.06 / 41.12% | miss (hard-bit gain overestimated) |
| P3 R + D3K8 / R + D2 at FPR 1e-3 | 43.2 / 43.6% | 40.96 / 41.88% | miss (below range) |
| P3 D2 minus D3K8 | +0.4 pp (0 to 1.0) | +0.92 pp | in range |
| P3 51.2% not reproduced at FPR <= 1e-2 | | highest 44.23% | hit |
| P4 true-rescue fraction at 1e-4 / 1e-3 / 1e-2 | 97 / 85 / 55% | 99 / 99 / 97% | miss at 1e-3 and 1e-2 (much better than predicted) |
| P4 true-rescue fraction at the phase-4 point, D3K8 | below 50% | 63% | miss (direction right) |
| P4 nothing above the oracle at FPR <= 1e-3 | | at d = 15 all 5-10 pp below | hit |
| P5 D2 misread rate `[trace T1=50]` | 0.36% | 0.454% | miss |
| P5 MWPM LER, d = 7, D0 -> D2 | -10 to -25% | -8% (T1 = 50), -34% (T1 = 20) | just outside |
| P5 surviving gain is mostly hard bits | | true at T1 = 20 us (8.8 vs 1.9 pp); at T1 = 50 us the rescue at FPR 1e-2 gives more (3.1 vs 1.8 pp) | mixed |
| P6 new wrong windows in B5 | 0-3 each, unresolved | 0 / 0 / 0 in 20M | hit |
| P7 device d = 7: some FPR <= 1e-3 unresolved, keeping at least half the best matched-FPR gain | | unresolved up to 3e-3, but keeping +0.32 of +1.3 pp | half right |
| Q5 verdict | cheap suffices (65%) | compute matters | miss; and it failed on the coverage clause, not on the TPR clause I had flagged |

The misses share one cause: I overestimated how much information the trace holds beyond the boxcar sum at T1 = 50 us. The exact discriminator removes only 9% of misreads there, and the low-FPR part of every ROC is nearly the same curve.

### Limits

- One trace model (single ring-up time, white Gaussian noise, at most one transition, no measurement-induced transitions). D2 is exact for that model only; on hardware its advantage over D2c could be smaller or larger.
- MWPM used the standard SI1000 matching graph for every discriminator. Re-weighting the graph per discriminator was not tested.
- B5 bounds new wrong windows at d = 11 only. d = 7 safety at matched FPR was measured in B4 (2M shots: 0 to 2 new wrong windows at FPR = 1e-2) and B6, not at 20M shots.
- The 0.5% calibration requirement is met by construction for the boxcar error. Other discriminators' error rates still carry library sampling noise of about 0.7% (one sigma), common to all experiments that share a library.

## Auto-generated tables

Pipeline status: **VALIDATED**. Pre-registration: `docs/phase4b_predictions.md`. Labels: `[trace T1=x, Dk, FPR=y]` = trace-model readout at that T1, discriminator Dk, stage R at that matched false-alarm rate; `[device]` = device-calibrated readout. All QEC numbers are at p = 1e-3 (SI1000 circuit noise) with the steady-state random Pauli frame, as in phase 4.

Q5 rule, evaluated mechanically: **compute matters**. D3K8 vs D2: largest |TPR difference| at FPR = 1e-3 over T1 = 4.3 pp (signed, by T1: 20 us -4.3, 50 us +2.7, 100 us +2.8, 200 us +3.2); R coverage difference at d = 15 = -0.92 pp. Cheapest discriminator inside both tolerances: D2cK8.

## B0. Calibration fix and validation

**Cause of the phase-4 miss.** The analytic calibration is exact. The QEC simulation draws readouts from a finite library, so its effective boxcar error is the library's realized error. A 2^20-trace library has a binomial scatter of 1.0-1.4% relative (one sigma); the phase-4 libraries scatter around their targets with both signs, and the T1 = inf library landed 2.5% high (0.5126%). The ring-up transient is not involved: the analytic formula already integrates over it.

**Fix.** Stratified libraries (`src/trace_readout_b.py`): for each prepared state the four strata {transition or not} x {boxcar correct or misread} get exactly their analytic share of the 2^21 library traces. The boxcar error is then exact to 1/L.

Boxcar (D0) assignment error, average of the two prepared states. "Direct" = 10^7 freshly generated traces per state, no library. "Library" = population value of the new library. "10^7 draws" = relative deviation seen in 10^7 uniform draws per state from the library.

| library | target (analytic) | direct, 10^7 traces/state | new library (rel. dev.) | 10^7 draws | phase-4 library |
|---|---|---|---|---|---|
| p=0.001_T1=inf | 0.5000% | 0.5018% (+0.36% +- 0.32%, z = +1.1) | 0.50001% (+0.0023%) | -0.26% | 0.5126% (+2.52%) |
| p=0.001_T1=20 | 0.5000% | 0.4989% (-0.22% +- 0.32%, z = -0.7) | 0.49999% (-0.0025%) | +0.15% | 0.5128% (+2.57%) |
| p=0.001_T1=50 | 0.5000% | 0.4977% (-0.46% +- 0.32%, z = -1.4) | 0.50001% (+0.0023%) | +0.16% | 0.4963% (-0.73%) |
| p=0.001_T1=100 | 0.5000% | 0.5000% (+0.00% +- 0.32%, z = +0.0) | 0.50001% (+0.0023%) | +0.11% | 0.4992% (-0.17%) |
| p=0.001_T1=200 | 0.5000% | 0.4995% (-0.09% +- 0.32%, z = -0.3) | 0.49999% (-0.0025%) | -0.05% | 0.5088% (+1.76%) |
| p=0.0005_T1=20 | 0.7413% | 0.7399% (-0.20% +- 0.26%, z = -0.8) | 0.74136% (+0.0019%) | +0.20% | 0.7476% (+0.84%) |
| p=0.0005_T1=50 | 0.2500% | 0.2506% (+0.22% +- 0.45%, z = +0.5) | 0.25001% (+0.0023%) | +0.97% | 0.2452% (-1.92%) |
| p=0.0005_T1=100 | 0.2500% | 0.2503% (+0.14% +- 0.45%, z = +0.3) | 0.25001% (+0.0023%) | -0.44% | 0.2498% (-0.07%) |
| p=0.0005_T1=200 | 0.2500% | 0.2489% (-0.43% +- 0.45%, z = -1.0) | 0.25001% (+0.0023%) | +0.13% | 0.2504% (+0.17%) |
| device | 1.2000% | 1.2034% (+0.29% +- 0.20%, z = +1.4) | 1.20001% (+0.0007%) | -0.04% | 1.1936% (-0.53%) |

New libraries within 0.5% of target: **True** (largest deviation 0.0025%). Direct generation consistent with the analytic value at 3 sigma: **True** (max |z| = 1.45 over 10 libraries). The p = 5e-4, T1 = 20 us row is the pre-registered infeasible point (target = the fallback total error, not 5p).

**Test (a)**, perfect readout, measurement pipeline vs Stim's detector sampler, seed for seed:

| d | identical shots | result |
|---|---|---|
| 7 | 1000000/1000000 | PASS |
| 11 | 1000000/1000000 | PASS |

**Test (b)**, T1 = inf, boxcar D0 `[trace T1=inf, D0]` vs the DEM pipeline `[SI1000 DEM]`, upstream Pinball, p = 1e-3. Two-sample test; pass = |z| < 3 on coverage and on wrong windows.

| d | run | shots | DEM coverage % | trace coverage % | difference (pp) | z | wrong windows DEM / trace | trace misread rate | result |
|---|---|---|---|---|---|---|---|---|---|
| 7 | phase-4 shot count and seeds | 1,000,000 | 92.390 +- 0.027 | 92.398 +- 0.027 | +0.008 +- 0.037 | +0.21 | 20 / 15 (z = -0.85) | 0.4998% | PASS |
| 7 | phase 4 (old library), quoted | 1,000,000 | 92.390 | 92.309 | -0.082 | -2.18 |  | 0.5124% | PASS |
| 7 | extended | 3,000,000 | 92.413 +- 0.015 | 92.412 +- 0.015 | -0.000 +- 0.022 | -0.02 | 53 / 45 (z = -0.81) | 0.5001% | PASS |
| 11 | phase-4 shot count and seeds | 300,000 | 70.646 +- 0.083 | 70.637 +- 0.083 | -0.009 +- 0.118 | -0.07 | 0 / 0 (z = +0.00) | 0.5004% | PASS |
| 11 | phase 4 (old library), quoted | 300,000 | 70.646 | 70.231 | -0.415 | -3.52 |  | 0.5125% | FAIL |
| 11 | extended | 1,000,000 | 70.654 +- 0.046 | 70.666 +- 0.046 | +0.012 +- 0.064 | +0.19 | 0 / 0 (z = +0.00) | 0.5002% | PASS |

**Pipeline status: VALIDATED** (all runs of test (b) pass).

## B1. Discriminator ROC and sanity checks (no QEC)

Flag rule R: confidence-of-misread > t. Rule HR: the same, or herald set. TPR = flagged fraction of that discriminator's own misreads; FPR = flagged fraction of its own correct readouts. 2.1M traces per prepared state. `+-` is one binomial standard error.

### p = 0.001, T1 = 20 us `[trace T1=20]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.0063 / 0.9937 | 0.5000 | 0.8530 | 0.020 +- 0.001 | 0.141 +- 0.002 | 0.381 +- 0.003 | none | 0.003 / 0.244 | 0.003 / 0.244 | 4.70e-03 (0.94) |
| D0L | 0.0538 / 0.8412 | 0.4475 | 0.9153 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.355 +- 0.003 | none | 0.478 / 0.991 | 0.478 / 0.991 | 1.91e-04 (0.04) |
| D1 | 0.0048 / 1.0248 | 0.5148 | 0.8389 | 0.018 +- 0.001 | 0.141 +- 0.002 | 0.367 +- 0.003 | none | 0.002 / 0.224 | 0.002 / 0.224 | 4.88e-03 (0.95) |
| D3K4 | 0.1277 / 0.5473 | 0.3375 | 0.8813 | 0.042 +- 0.002 | 0.182 +- 0.003 | 0.297 +- 0.004 | 5.14e-03 / 0.181 | 0.495 / 0.995 | 0.497 / 0.995 | 3.92e-04 (0.12) |
| D3K8 | 0.1010 / 0.5368 | 0.3189 | 0.8713 | 0.040 +- 0.002 | 0.148 +- 0.003 | 0.239 +- 0.004 | 5.42e-03 / 0.151 | 0.506 / 1.000 | 0.509 / 1.000 | 4.13e-04 (0.13) |
| D2cK8 | 0.0695 / 0.5455 | 0.3075 | 0.9389 | 0.032 +- 0.002 | 0.185 +- 0.003 | 0.488 +- 0.004 | 5.64e-03 / 0.149 | 0.322 / 0.954 | 0.325 / 0.954 | 1.80e-04 (0.06) |
| D2cK16 | 0.0674 / 0.5333 | 0.3003 | 0.9385 | 0.032 +- 0.002 | 0.195 +- 0.004 | 0.493 +- 0.004 | 5.76e-03 / 0.151 | 0.352 / 0.964 | 0.356 / 0.964 | 5.66e-05 (0.02) |
| D2cK32 | 0.0679 / 0.5273 | 0.2976 | 0.9392 | 0.029 +- 0.002 | 0.192 +- 0.004 | 0.494 +- 0.004 | 5.79e-03 / 0.152 | 0.353 / 0.965 | 0.357 / 0.965 | 5.84e-05 (0.02) |
| D2f | 0.0690 / 0.5276 | 0.2983 | 0.9385 | 0.031 +- 0.002 | 0.194 +- 0.004 | 0.490 +- 0.004 | 5.74e-03 / 0.154 | 0.487 / 0.998 | 0.490 / 0.998 | 4.32e-04 (0.14) |
| D2 | 0.0675 / 0.5250 | 0.2962 | 0.9395 | 0.031 +- 0.002 | 0.192 +- 0.004 | 0.495 +- 0.004 | 5.80e-03 / 0.151 | 0.352 / 0.965 | 0.355 / 0.965 | 5.89e-05 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 9876 / 1329 | -80.7 | +0.0 | -0.012 (z = -6.3) | -0.050 (z = -11.7) | -0.114 (z = -20.4) |
| D0L | 7703 / 1356 | -66.7 | +0.0 | -0.031 (z = -20.1) | -0.192 (z = -54.3) | -0.140 (z = -24.5) |
| D1 | 10483 / 1315 | -84.4 | +0.0 | -0.013 (z = -7.3) | -0.051 (z = -12.0) | -0.128 (z = -23.0) |
| D3K4 | 2842 / 1111 | -27.5 | +0.0 | +0.011 (z = +4.7) | -0.009 (z = -2.0) | -0.198 (z = -33.5) |
| D3K8 | 1847 / 896 | -18.2 | +0.0 | +0.009 (z = +3.7) | -0.043 (z = -9.2) | -0.256 (z = -44.0) |
| D2cK8 | 1176 / 702 | -10.9 | +0.0 | +0.001 (z = +0.4) | -0.006 (z = -1.3) | -0.007 (z = -1.1) |
| D2cK16 | 600 / 427 | -5.4 | +0.0 | +0.000 (z = +0.1) | +0.003 (z = +0.6) | -0.002 (z = -0.3) |
| D2cK32 | 321 / 261 | -2.5 | +0.1 | -0.002 (z = -1.0) | -0.000 (z = -0.0) | -0.000 (z = -0.1) |
| D2f | 376 / 288 | -3.4 | +0.0 | -0.000 (z = -0.2) | +0.002 (z = +0.4) | -0.004 (z = -0.7) |

### p = 0.001, T1 = 50 us `[trace T1=50]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.3030 / 0.6970 | 0.5000 | 0.9159 | 0.018 +- 0.001 | 0.153 +- 0.002 | 0.563 +- 0.003 | none | 0.067 / 0.775 | 0.067 / 0.775 | 1.81e-03 (0.36) |
| D0L | 0.3030 / 0.6970 | 0.5000 | 0.9454 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.547 +- 0.003 | none | 0.454 / 0.984 | 0.454 / 0.984 | 2.31e-04 (0.05) |
| D1 | 0.2752 / 0.6806 | 0.4779 | 0.9055 | 0.020 +- 0.001 | 0.161 +- 0.003 | 0.552 +- 0.004 | none | 0.061 / 0.747 | 0.061 / 0.747 | 1.90e-03 (0.40) |
| D3K4 | 0.3827 / 0.6122 | 0.4975 | 0.9428 | 0.042 +- 0.001 | 0.193 +- 0.003 | 0.593 +- 0.003 | 1.33e-03 / 0.100 | 0.475 / 0.986 | 0.475 / 0.986 | 2.97e-04 (0.06) |
| D3K8 | 0.3745 / 0.5935 | 0.4840 | 0.9412 | 0.038 +- 0.001 | 0.195 +- 0.003 | 0.593 +- 0.003 | 1.40e-03 / 0.103 | 0.486 / 0.986 | 0.486 / 0.986 | 3.05e-04 (0.06) |
| D2cK8 | 0.3167 / 0.6147 | 0.4657 | 0.9611 | 0.020 +- 0.001 | 0.165 +- 0.003 | 0.602 +- 0.004 | 1.61e-03 / 0.074 | 0.299 / 0.968 | 0.300 / 0.968 | 1.06e-04 (0.02) |
| D2cK16 | 0.3132 / 0.6046 | 0.4589 | 0.9613 | 0.022 +- 0.001 | 0.171 +- 0.003 | 0.607 +- 0.004 | 1.64e-03 / 0.074 | 0.292 / 0.966 | 0.292 / 0.966 | 8.43e-05 (0.02) |
| D2cK32 | 0.3121 / 0.6008 | 0.4564 | 0.9616 | 0.023 +- 0.001 | 0.173 +- 0.003 | 0.607 +- 0.004 | 1.68e-03 / 0.076 | 0.288 / 0.965 | 0.288 / 0.965 | 6.42e-05 (0.01) |
| D2f | 0.3095 / 0.5993 | 0.4544 | 0.9613 | 0.022 +- 0.001 | 0.169 +- 0.003 | 0.608 +- 0.004 | 1.68e-03 / 0.076 | 0.375 / 0.981 | 0.375 / 0.981 | 2.05e-04 (0.05) |
| D2 | 0.3092 / 0.5980 | 0.4536 | 0.9616 | 0.020 +- 0.001 | 0.168 +- 0.003 | 0.607 +- 0.004 | 1.70e-03 / 0.076 | 0.286 / 0.964 | 0.286 / 0.964 | 5.43e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4127 / 2182 | -24.5 | +0.0 | -0.002 (z = -1.6) | -0.015 (z = -4.0) | -0.045 (z = -9.1) |
| D0L | 4127 / 2182 | -24.5 | +0.0 | -0.020 (z = -19.6) | -0.168 (z = -62.0) | -0.060 (z = -12.2) |
| D1 | 1735 / 718 | -20.5 | +0.0 | -0.000 (z = -0.1) | -0.007 (z = -2.0) | -0.056 (z = -11.1) |
| D3K4 | 3924 / 2086 | -23.7 | +0.0 | +0.022 (z = +13.0) | +0.025 (z = +6.6) | -0.014 (z = -2.9) |
| D3K8 | 2980 / 1706 | -18.6 | +0.0 | +0.018 (z = +10.8) | +0.027 (z = +7.0) | -0.014 (z = -2.8) |
| D2cK8 | 1865 / 1359 | -8.9 | +0.3 | +0.000 (z = +0.2) | -0.003 (z = -0.7) | -0.005 (z = -1.0) |
| D2cK16 | 997 / 775 | -5.3 | +0.1 | +0.002 (z = +1.5) | +0.003 (z = +0.9) | -0.001 (z = -0.1) |
| D2cK32 | 571 / 454 | -3.7 | +0.0 | +0.003 (z = +2.0) | +0.005 (z = +1.2) | -0.000 (z = -0.0) |
| D2f | 124 / 91 | -2.3 | +0.0 | +0.002 (z = +1.4) | +0.001 (z = +0.2) | +0.000 (z = +0.0) |

### p = 0.001, T1 = 100 us `[trace T1=100]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.4016 / 0.5984 | 0.5000 | 0.9505 | 0.020 +- 0.001 | 0.168 +- 0.003 | 0.646 +- 0.003 | none | 0.085 / 0.887 | 0.085 / 0.887 | 8.99e-04 (0.18) |
| D0L | 0.4016 / 0.5984 | 0.5000 | 0.9631 | 0.000 +- 0.000 | 0.092 +- 0.002 | 0.607 +- 0.003 | none | 0.328 / 0.968 | 0.328 / 0.968 | 2.23e-04 (0.04) |
| D1 | 0.3640 / 0.5634 | 0.4637 | 0.9441 | 0.020 +- 0.001 | 0.174 +- 0.003 | 0.645 +- 0.003 | none | 0.078 / 0.871 | 0.078 / 0.871 | 9.22e-04 (0.20) |
| D3K4 | 0.4762 / 0.5451 | 0.5106 | 0.9637 | 0.057 +- 0.002 | 0.206 +- 0.003 | 0.668 +- 0.003 | 8.64e-04 / 0.100 | 0.345 / 0.970 | 0.345 / 0.970 | 2.52e-04 (0.05) |
| D3K8 | 0.4595 / 0.5287 | 0.4941 | 0.9629 | 0.052 +- 0.002 | 0.208 +- 0.003 | 0.673 +- 0.003 | 8.87e-04 / 0.099 | 0.333 / 0.966 | 0.333 / 0.966 | 2.35e-04 (0.05) |
| D2cK8 | 0.3892 / 0.5504 | 0.4698 | 0.9719 | 0.022 +- 0.001 | 0.171 +- 0.003 | 0.658 +- 0.003 | 1.15e-03 / 0.054 | 0.210 / 0.964 | 0.210 / 0.964 | 7.94e-05 (0.02) |
| D2cK16 | 0.3822 / 0.5387 | 0.4605 | 0.9722 | 0.017 +- 0.001 | 0.171 +- 0.003 | 0.658 +- 0.003 | 1.17e-03 / 0.052 | 0.200 / 0.963 | 0.200 / 0.963 | 6.54e-05 (0.01) |
| D2cK32 | 0.3830 / 0.5385 | 0.4608 | 0.9726 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.663 +- 0.003 | 1.16e-03 / 0.053 | 0.198 / 0.963 | 0.198 / 0.963 | 8.43e-05 (0.02) |
| D2f | 0.3818 / 0.5351 | 0.4584 | 0.9724 | 0.022 +- 0.001 | 0.177 +- 0.003 | 0.663 +- 0.003 | 1.15e-03 / 0.052 | 0.232 / 0.970 | 0.232 / 0.970 | 1.35e-04 (0.03) |
| D2 | 0.3816 / 0.5358 | 0.4587 | 0.9726 | 0.023 +- 0.001 | 0.180 +- 0.003 | 0.664 +- 0.003 | 1.16e-03 / 0.054 | 0.197 / 0.963 | 0.197 / 0.963 | 5.77e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4109 / 2377 | -21.5 | +0.0 | -0.002 (z = -1.7) | -0.012 (z = -3.2) | -0.018 (z = -3.8) |
| D0L | 4109 / 2377 | -21.5 | +0.0 | -0.023 (z = -21.1) | -0.088 (z = -25.7) | -0.057 (z = -11.9) |
| D1 | 583 / 375 | -6.7 | +0.0 | -0.003 (z = -1.7) | -0.006 (z = -1.6) | -0.019 (z = -3.9) |
| D3K4 | 4495 / 2318 | -26.4 | +0.0 | +0.034 (z = +18.0) | +0.027 (z = +6.8) | +0.004 (z = +0.9) |
| D3K8 | 3408 / 1923 | -20.3 | +0.0 | +0.029 (z = +15.5) | +0.028 (z = +7.1) | +0.009 (z = +1.9) |
| D2cK8 | 2030 / 1565 | -7.8 | +0.0 | -0.001 (z = -0.6) | -0.008 (z = -2.2) | -0.005 (z = -1.1) |
| D2cK16 | 1025 / 952 | -1.6 | +0.1 | -0.005 (z = -3.8) | -0.009 (z = -2.3) | -0.005 (z = -1.1) |
| D2cK32 | 619 / 533 | -2.5 | +0.4 | -0.001 (z = -0.7) | +0.004 (z = +1.0) | -0.001 (z = -0.1) |
| D2f | 43 / 55 | +1.2 | +0.1 | -0.001 (z = -0.7) | -0.002 (z = -0.6) | -0.000 (z = -0.1) |

### p = 0.001, T1 = 200 us `[trace T1=200]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.4508 / 0.5492 | 0.5000 | 0.9696 | 0.024 +- 0.001 | 0.172 +- 0.003 | 0.680 +- 0.003 | none | 0.094 / 0.942 | 0.094 / 0.942 | 4.65e-04 (0.09) |
| D0L | 0.4508 / 0.5492 | 0.5000 | 0.9742 | 0.000 +- 0.000 | 0.048 +- 0.001 | 0.629 +- 0.003 | none | 0.168 / 0.961 | 0.168 / 0.961 | 1.81e-04 (0.04) |
| D1 | 0.4109 / 0.5096 | 0.4603 | 0.9665 | 0.022 +- 0.001 | 0.181 +- 0.003 | 0.695 +- 0.003 | none | 0.087 / 0.932 | 0.087 / 0.932 | 4.78e-04 (0.10) |
| D3K4 | 0.5204 / 0.5084 | 0.5144 | 0.9759 | 0.066 +- 0.002 | 0.210 +- 0.003 | 0.710 +- 0.003 | 6.94e-04 / 0.093 | 0.177 / 0.962 | 0.177 / 0.962 | 1.76e-04 (0.03) |
| D3K8 | 0.5088 / 0.4941 | 0.5015 | 0.9758 | 0.066 +- 0.002 | 0.217 +- 0.003 | 0.714 +- 0.003 | 6.81e-04 / 0.096 | 0.169 / 0.962 | 0.169 / 0.962 | 2.07e-04 (0.04) |
| D2cK8 | 0.4292 / 0.5131 | 0.4711 | 0.9796 | 0.020 +- 0.001 | 0.175 +- 0.003 | 0.694 +- 0.003 | 1.00e-03 / 0.038 | 0.150 / 0.970 | 0.151 / 0.970 | 5.12e-05 (0.01) |
| D2cK16 | 0.4221 / 0.5015 | 0.4618 | 0.9797 | 0.021 +- 0.001 | 0.180 +- 0.003 | 0.700 +- 0.003 | 9.80e-04 / 0.039 | 0.146 / 0.969 | 0.146 / 0.969 | 5.37e-05 (0.01) |
| D2cK32 | 0.4176 / 0.5010 | 0.4593 | 0.9798 | 0.020 +- 0.001 | 0.185 +- 0.003 | 0.699 +- 0.003 | 1.00e-03 / 0.038 | 0.145 / 0.968 | 0.145 / 0.968 | 6.87e-05 (0.01) |
| D2f | 0.4185 / 0.4989 | 0.4587 | 0.9798 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.702 +- 0.003 | 1.00e-03 / 0.037 | 0.155 / 0.971 | 0.155 / 0.971 | 1.04e-04 (0.02) |
| D2 | 0.4182 / 0.4991 | 0.4586 | 0.9799 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.702 +- 0.003 | 9.93e-04 / 0.039 | 0.144 / 0.970 | 0.144 / 0.970 | 6.69e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4253 / 2519 | -21.1 | +0.0 | +0.002 (z = +1.4) | -0.012 (z = -3.1) | -0.022 (z = -4.8) |
| D0L | 4253 / 2519 | -21.1 | +0.0 | -0.022 (z = -20.8) | -0.137 (z = -43.3) | -0.073 (z = -15.5) |
| D1 | 222 / 153 | -3.6 | +0.0 | +0.000 (z = +0.3) | -0.003 (z = -0.8) | -0.007 (z = -1.5) |
| D3K4 | 4825 / 2488 | -27.3 | +0.0 | +0.044 (z = +21.9) | +0.025 (z = +6.5) | +0.008 (z = +1.8) |
| D3K8 | 3762 / 1966 | -23.7 | +0.0 | +0.044 (z = +21.8) | +0.032 (z = +8.1) | +0.012 (z = +2.7) |
| D2cK8 | 2160 / 1637 | -8.5 | +0.3 | -0.002 (z = -1.7) | -0.009 (z = -2.4) | -0.008 (z = -1.6) |
| D2cK16 | 1156 / 1023 | -2.8 | +0.3 | -0.001 (z = -0.7) | -0.004 (z = -1.1) | -0.002 (z = -0.5) |
| D2cK32 | 657 / 630 | -0.8 | +0.4 | -0.002 (z = -1.3) | +0.001 (z = +0.1) | -0.003 (z = -0.6) |
| D2f | 21 / 18 | -0.5 | +0.4 | -0.000 (z = -0.2) | +0.000 (z = +0.0) | +0.000 (z = +0.1) |

### p = 0.0005, T1 = 20 us `[trace T1=20]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.2500 / 1.2327 | 0.7414 | 0.8648 | 0.014 +- 0.001 | 0.109 +- 0.002 | 0.406 +- 0.003 | none | 0.057 / 0.617 | 0.057 / 0.617 | 4.50e-03 (0.61) |
| D0L | 0.3441 / 1.1284 | 0.7363 | 0.9202 | 0.000 +- 0.000 | 0.064 +- 0.001 | 0.403 +- 0.003 | none | 0.524 / 0.996 | 0.524 / 0.996 | 1.61e-04 (0.02) |
| D1 | 0.2236 / 1.2373 | 0.7304 | 0.8510 | 0.013 +- 0.001 | 0.108 +- 0.002 | 0.389 +- 0.003 | none | 0.052 / 0.580 | 0.052 / 0.580 | 4.68e-03 (0.64) |
| D3K4 | 0.3340 / 1.0386 | 0.6863 | 0.9099 | 0.012 +- 0.001 | 0.119 +- 0.002 | 0.417 +- 0.003 | 2.72e-03 / 0.075 | 0.534 / 0.998 | 0.534 / 0.998 | 2.75e-04 (0.04) |
| D3K8 | 0.3256 / 1.0016 | 0.6636 | 0.9062 | 0.013 +- 0.001 | 0.112 +- 0.002 | 0.412 +- 0.003 | 2.90e-03 / 0.079 | 0.533 / 0.998 | 0.534 / 0.998 | 4.22e-04 (0.06) |
| D2cK8 | 0.3238 / 0.9809 | 0.6523 | 0.9438 | 0.014 +- 0.001 | 0.122 +- 0.002 | 0.492 +- 0.003 | 3.09e-03 / 0.077 | 0.443 / 0.986 | 0.443 / 0.986 | 1.49e-04 (0.02) |
| D2cK16 | 0.3206 / 0.9654 | 0.6430 | 0.9443 | 0.015 +- 0.001 | 0.127 +- 0.002 | 0.499 +- 0.003 | 3.10e-03 / 0.077 | 0.464 / 0.989 | 0.464 / 0.989 | 7.38e-05 (0.01) |
| D2cK32 | 0.3202 / 0.9600 | 0.6401 | 0.9448 | 0.017 +- 0.001 | 0.130 +- 0.002 | 0.501 +- 0.003 | 3.15e-03 / 0.076 | 0.466 / 0.990 | 0.467 / 0.990 | 1.05e-04 (0.02) |
| D2f | 0.3200 / 0.9594 | 0.6397 | 0.9447 | 0.015 +- 0.001 | 0.131 +- 0.002 | 0.502 +- 0.003 | 3.13e-03 / 0.079 | 0.528 / 0.997 | 0.529 / 0.997 | 5.70e-04 (0.09) |
| D2 | 0.3190 / 0.9590 | 0.6390 | 0.9451 | 0.015 +- 0.001 | 0.131 +- 0.002 | 0.503 +- 0.003 | 3.16e-03 / 0.078 | 0.467 / 0.990 | 0.468 / 0.990 | 1.21e-04 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 7304 / 3009 | -42.3 | +0.0 | -0.001 (z = -0.7) | -0.022 (z = -8.0) | -0.097 (z = -23.4) |
| D0L | 7146 / 3064 | -40.4 | +0.0 | -0.015 (z = -20.2) | -0.067 (z = -27.0) | -0.099 (z = -24.0) |
| D1 | 5844 / 2007 | -43.3 | +0.0 | -0.002 (z = -2.5) | -0.023 (z = -8.4) | -0.114 (z = -27.5) |
| D3K4 | 4561 / 2574 | -23.5 | +0.0 | -0.003 (z = -2.6) | -0.012 (z = -4.3) | -0.086 (z = -20.4) |
| D3K8 | 3107 / 2073 | -14.4 | +0.0 | -0.002 (z = -2.0) | -0.019 (z = -6.7) | -0.091 (z = -21.4) |
| D2cK8 | 2324 / 1763 | -8.8 | +0.0 | -0.001 (z = -0.9) | -0.009 (z = -3.2) | -0.010 (z = -2.4) |
| D2cK16 | 1204 / 1034 | -3.6 | +0.1 | +0.000 (z = +0.1) | -0.004 (z = -1.4) | -0.004 (z = -0.9) |
| D2cK32 | 645 / 596 | -1.4 | +0.3 | +0.002 (z = +1.9) | -0.002 (z = -0.5) | -0.002 (z = -0.4) |
| D2f | 341 / 311 | -1.2 | +0.4 | +0.000 (z = +0.2) | -0.000 (z = -0.1) | -0.000 (z = -0.1) |

### p = 0.0005, T1 = 50 us `[trace T1=50]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.0521 / 0.4479 | 0.2500 | 0.8653 | 0.037 +- 0.002 | 0.204 +- 0.004 | 0.428 +- 0.005 | none | 0.013 / 0.455 | 0.013 / 0.455 | 1.85e-03 (0.74) |
| D0L | 0.0521 / 0.4479 | 0.2500 | 0.9264 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.425 +- 0.005 | none | 0.382 / 0.957 | 0.382 / 0.957 | 1.97e-04 (0.08) |
| D1 | 0.0458 / 0.4522 | 0.2490 | 0.8506 | 0.037 +- 0.002 | 0.186 +- 0.004 | 0.406 +- 0.005 | none | 0.011 / 0.418 | 0.011 / 0.418 | 1.93e-03 (0.77) |
| D3K4 | 0.1534 / 0.3212 | 0.2373 | 0.9182 | 0.099 +- 0.003 | 0.328 +- 0.005 | 0.488 +- 0.005 | 1.87e-03 / 0.226 | 0.418 / 0.965 | 0.418 / 0.965 | 2.58e-04 (0.11) |
| D3K8 | 0.1415 / 0.3065 | 0.2240 | 0.9112 | 0.096 +- 0.003 | 0.318 +- 0.005 | 0.452 +- 0.005 | 2.01e-03 / 0.219 | 0.438 / 0.971 | 0.438 / 0.971 | 4.29e-04 (0.19) |
| D2cK8 | 0.0761 / 0.3341 | 0.2051 | 0.9505 | 0.048 +- 0.002 | 0.257 +- 0.005 | 0.581 +- 0.005 | 2.21e-03 / 0.161 | 0.221 / 0.924 | 0.221 / 0.924 | 1.11e-04 (0.05) |
| D2cK16 | 0.0753 / 0.3262 | 0.2007 | 0.9506 | 0.039 +- 0.002 | 0.259 +- 0.005 | 0.586 +- 0.005 | 2.27e-03 / 0.168 | 0.211 / 0.918 | 0.212 / 0.918 | 7.17e-05 (0.04) |
| D2cK32 | 0.0766 / 0.3243 | 0.2005 | 0.9515 | 0.044 +- 0.002 | 0.264 +- 0.005 | 0.590 +- 0.005 | 2.30e-03 / 0.173 | 0.206 / 0.918 | 0.207 / 0.918 | 5.89e-05 (0.03) |
| D2f | 0.0774 / 0.3236 | 0.2005 | 0.9514 | 0.043 +- 0.002 | 0.268 +- 0.005 | 0.587 +- 0.005 | 2.26e-03 / 0.172 | 0.288 / 0.949 | 0.288 / 0.949 | 2.23e-04 (0.11) |
| D2 | 0.0766 / 0.3234 | 0.2000 | 0.9519 | 0.044 +- 0.002 | 0.269 +- 0.005 | 0.591 +- 0.005 | 2.28e-03 / 0.174 | 0.203 / 0.918 | 0.204 / 0.918 | 5.01e-05 (0.03) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2996 / 898 | -33.6 | +0.0 | -0.007 (z = -2.4) | -0.065 (z = -10.4) | -0.163 (z = -22.6) |
| D0L | 2996 / 898 | -33.6 | +0.0 | -0.044 (z = -19.7) | -0.269 (z = -55.5) | -0.167 (z = -23.1) |
| D1 | 2703 / 646 | -35.5 | +0.0 | -0.007 (z = -2.4) | -0.082 (z = -13.4) | -0.185 (z = -25.7) |
| D3K4 | 2501 / 936 | -26.7 | +0.0 | +0.054 (z = +14.6) | +0.059 (z = +8.7) | -0.103 (z = -14.0) |
| D3K8 | 1801 / 794 | -19.8 | +0.0 | +0.052 (z = +13.7) | +0.049 (z = +7.2) | -0.140 (z = -18.8) |
| D2cK8 | 731 / 517 | -6.1 | +0.0 | +0.004 (z = +1.3) | -0.012 (z = -1.7) | -0.010 (z = -1.3) |
| D2cK16 | 359 / 327 | -1.2 | +0.0 | -0.005 (z = -1.8) | -0.010 (z = -1.5) | -0.006 (z = -0.8) |
| D2cK32 | 212 / 192 | -1.0 | +0.2 | +0.000 (z = +0.1) | -0.004 (z = -0.7) | -0.001 (z = -0.1) |
| D2f | 136 / 115 | -1.3 | +1.0 | -0.001 (z = -0.5) | -0.001 (z = -0.1) | -0.004 (z = -0.6) |

### p = 0.0005, T1 = 100 us `[trace T1=100]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.1511 / 0.3489 | 0.2500 | 0.9215 | 0.035 +- 0.002 | 0.253 +- 0.004 | 0.637 +- 0.005 | none | 0.035 / 0.748 | 0.035 / 0.748 | 9.25e-04 (0.37) |
| D0L | 0.1511 / 0.3489 | 0.2500 | 0.9502 | 0.000 +- 0.000 | 0.164 +- 0.004 | 0.581 +- 0.005 | none | 0.272 / 0.940 | 0.272 / 0.940 | 1.56e-04 (0.06) |
| D1 | 0.1369 / 0.3365 | 0.2367 | 0.9096 | 0.039 +- 0.002 | 0.267 +- 0.004 | 0.620 +- 0.005 | none | 0.031 / 0.713 | 0.031 / 0.713 | 9.63e-04 (0.41) |
| D3K4 | 0.2415 / 0.2913 | 0.2664 | 0.9522 | 0.120 +- 0.003 | 0.362 +- 0.005 | 0.695 +- 0.004 | 9.96e-04 / 0.192 | 0.308 / 0.948 | 0.308 / 0.948 | 2.83e-04 (0.11) |
| D3K8 | 0.2379 / 0.2794 | 0.2586 | 0.9512 | 0.115 +- 0.003 | 0.375 +- 0.005 | 0.698 +- 0.004 | 1.07e-03 / 0.197 | 0.304 / 0.945 | 0.304 / 0.945 | 2.37e-04 (0.09) |
| D2cK8 | 0.1578 / 0.3047 | 0.2312 | 0.9684 | 0.043 +- 0.002 | 0.283 +- 0.005 | 0.695 +- 0.005 | 1.34e-03 / 0.108 | 0.153 / 0.935 | 0.154 / 0.935 | 7.25e-05 (0.03) |
| D2cK16 | 0.1548 / 0.2986 | 0.2267 | 0.9688 | 0.046 +- 0.002 | 0.285 +- 0.005 | 0.703 +- 0.005 | 1.35e-03 / 0.110 | 0.143 / 0.931 | 0.143 / 0.931 | 5.30e-05 (0.02) |
| D2cK32 | 0.1538 / 0.2966 | 0.2252 | 0.9690 | 0.042 +- 0.002 | 0.289 +- 0.005 | 0.703 +- 0.005 | 1.37e-03 / 0.113 | 0.140 / 0.930 | 0.141 / 0.930 | 4.66e-05 (0.02) |
| D2f | 0.1529 / 0.2965 | 0.2247 | 0.9687 | 0.043 +- 0.002 | 0.291 +- 0.005 | 0.705 +- 0.005 | 1.36e-03 / 0.111 | 0.171 / 0.940 | 0.171 / 0.940 | 1.27e-04 (0.06) |
| D2 | 0.1527 / 0.2961 | 0.2244 | 0.9689 | 0.043 +- 0.002 | 0.290 +- 0.005 | 0.705 +- 0.005 | 1.37e-03 / 0.111 | 0.139 / 0.930 | 0.140 / 0.930 | 5.15e-05 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2169 / 1095 | -18.8 | +0.0 | -0.008 (z = -3.0) | -0.037 (z = -5.9) | -0.068 (z = -10.2) |
| D0L | 2169 / 1095 | -18.8 | +0.0 | -0.043 (z = -20.6) | -0.126 (z = -21.4) | -0.124 (z = -18.5) |
| D1 | 847 / 331 | -15.0 | +0.0 | -0.005 (z = -1.6) | -0.023 (z = -3.6) | -0.085 (z = -12.6) |
| D3K4 | 2927 / 1166 | -27.5 | +0.0 | +0.077 (z = +20.7) | +0.072 (z = +11.0) | -0.010 (z = -1.6) |
| D3K8 | 2486 / 1050 | -24.1 | +0.0 | +0.072 (z = +19.4) | +0.085 (z = +12.9) | -0.007 (z = -1.0) |
| D2cK8 | 962 / 675 | -7.1 | +0.0 | -0.000 (z = -0.0) | -0.007 (z = -1.1) | -0.010 (z = -1.5) |
| D2cK16 | 505 / 409 | -3.2 | +0.3 | +0.003 (z = +1.0) | -0.004 (z = -0.7) | -0.002 (z = -0.4) |
| D2cK32 | 283 / 248 | -1.5 | +0.3 | -0.001 (z = -0.3) | -0.001 (z = -0.1) | -0.002 (z = -0.3) |
| D2f | 59 / 47 | -1.2 | +0.2 | -0.000 (z = -0.1) | +0.002 (z = +0.2) | -0.000 (z = -0.0) |

### p = 0.0005, T1 = 200 us `[trace T1=200]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.2006 / 0.2995 | 0.2500 | 0.9576 | 0.040 +- 0.002 | 0.271 +- 0.004 | 0.745 +- 0.004 | none | 0.045 / 0.872 | 0.045 / 0.872 | 4.66e-04 (0.19) |
| D0L | 0.2006 / 0.2995 | 0.2500 | 0.9691 | 0.000 +- 0.000 | 0.094 +- 0.003 | 0.726 +- 0.004 | none | 0.158 / 0.938 | 0.158 / 0.938 | 1.07e-04 (0.04) |
| D1 | 0.1807 / 0.2842 | 0.2325 | 0.9511 | 0.041 +- 0.002 | 0.288 +- 0.005 | 0.742 +- 0.004 | none | 0.040 / 0.853 | 0.040 / 0.853 | 5.02e-04 (0.22) |
| D3K4 | 0.2820 / 0.2680 | 0.2750 | 0.9713 | 0.135 +- 0.003 | 0.363 +- 0.004 | 0.768 +- 0.004 | 7.05e-04 / 0.175 | 0.151 / 0.934 | 0.151 / 0.934 | 2.47e-04 (0.09) |
| D3K8 | 0.2761 / 0.2617 | 0.2689 | 0.9717 | 0.136 +- 0.003 | 0.381 +- 0.005 | 0.792 +- 0.004 | 7.42e-04 / 0.178 | 0.143 / 0.930 | 0.143 / 0.930 | 1.83e-04 (0.07) |
| D2cK8 | 0.1937 / 0.2791 | 0.2364 | 0.9792 | 0.043 +- 0.002 | 0.298 +- 0.005 | 0.767 +- 0.004 | 1.08e-03 / 0.070 | 0.100 / 0.945 | 0.101 / 0.945 | 6.81e-05 (0.03) |
| D2cK16 | 0.1911 / 0.2727 | 0.2319 | 0.9793 | 0.045 +- 0.002 | 0.302 +- 0.005 | 0.773 +- 0.004 | 1.08e-03 / 0.068 | 0.096 / 0.943 | 0.096 / 0.943 | 8.22e-05 (0.04) |
| D2cK32 | 0.1877 / 0.2702 | 0.2290 | 0.9793 | 0.044 +- 0.002 | 0.296 +- 0.005 | 0.770 +- 0.004 | 1.10e-03 / 0.073 | 0.095 / 0.942 | 0.095 / 0.942 | 6.52e-05 (0.03) |
| D2f | 0.1882 / 0.2684 | 0.2283 | 0.9792 | 0.040 +- 0.002 | 0.296 +- 0.005 | 0.769 +- 0.004 | 1.10e-03 / 0.069 | 0.104 / 0.947 | 0.104 / 0.947 | 8.37e-05 (0.04) |
| D2 | 0.1877 / 0.2687 | 0.2282 | 0.9794 | 0.041 +- 0.002 | 0.295 +- 0.005 | 0.769 +- 0.004 | 1.08e-03 / 0.071 | 0.094 / 0.943 | 0.094 / 0.943 | 6.11e-05 (0.03) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2176 / 1260 | -15.6 | +0.0 | -0.001 (z = -0.4) | -0.024 (z = -3.8) | -0.025 (z = -4.1) |
| D0L | 2176 / 1260 | -15.6 | +0.0 | -0.041 (z = -20.2) | -0.201 (z = -36.9) | -0.043 (z = -7.1) |
| D1 | 327 / 147 | -8.3 | +0.0 | -0.000 (z = -0.0) | -0.007 (z = -1.1) | -0.027 (z = -4.4) |
| D3K4 | 3202 / 1238 | -29.5 | +0.0 | +0.094 (z = +25.0) | +0.068 (z = +10.6) | -0.001 (z = -0.2) |
| D3K8 | 2746 / 1037 | -27.8 | +0.0 | +0.095 (z = +25.0) | +0.086 (z = +13.1) | +0.023 (z = +3.9) |
| D2cK8 | 1115 / 768 | -8.0 | +0.0 | +0.003 (z = +0.9) | +0.003 (z = +0.5) | -0.003 (z = -0.4) |
| D2cK16 | 632 / 477 | -4.7 | +0.0 | +0.004 (z = +1.4) | +0.007 (z = +1.1) | +0.004 (z = +0.6) |
| D2cK32 | 318 / 285 | -1.3 | +0.1 | +0.003 (z = +1.2) | +0.001 (z = +0.2) | +0.000 (z = +0.1) |
| D2f | 27 / 22 | -0.7 | +0.2 | -0.001 (z = -0.2) | +0.001 (z = +0.2) | -0.000 (z = -0.1) |

### Device-calibrated library `[device]`

| disc | error % | AUC | TPR at 1e-4 | TPR at 1e-3 | TPR at 1e-2 | phase-4 point FPR / TPR |
|---|---|---|---|---|---|---|
| D0 | 1.2000 | 0.9071 | 0.009 | 0.075 | 0.419 | 0.156 / 0.835 |
| D0L | 1.1991 | 0.9341 | 0.000 | 0.013 | 0.357 | 0.589 / 0.998 |
| D1 | 1.1513 | 0.8981 | 0.009 | 0.075 | 0.419 | 0.145 / 0.811 |
| D3K4 | 1.1752 | 0.9302 | 0.008 | 0.079 | 0.428 | 0.589 / 0.998 |
| D3K8 | 1.1460 | 0.9291 | 0.009 | 0.079 | 0.431 | 0.590 / 0.998 |
| D2cK8 | 1.1353 | 0.9473 | 0.008 | 0.079 | 0.441 | 0.511 / 0.992 |
| D2cK16 | 1.1192 | 0.9478 | 0.009 | 0.079 | 0.443 | 0.525 / 0.994 |
| D2cK32 | 1.1123 | 0.9481 | 0.009 | 0.080 | 0.444 | 0.526 / 0.994 |
| D2f | 1.1102 | 0.9480 | 0.009 | 0.078 | 0.444 | 0.574 / 0.998 |
| D2 | 1.1095 | 0.9482 | 0.009 | 0.078 | 0.444 | 0.526 / 0.994 |

Theorem violations: **none**.

Plots: `artifacts/phase4b/plots/b1_roc_T1_*.png`, `b1_error_reject_T1_*.png`, `b1_reliability_T1_50.png`, `b1_phase4_operating_points.png`.

## B2. Cost per readout (analytic)

N = 105 samples of 4 ns, 12-bit samples. "Multipliers" = hardware multipliers needed when the multiply-accumulates (MACs) are spread over the window at the sample clock. D2c-K = the D2 model on K sub-window sums with K + 2 hypotheses.

| discriminator | adds | MACs | compares | lookups | ops/readout | x D0 | multipliers | state bits | latency after window |
|---|---|---|---|---|---|---|---|---|---|
| D0 (boxcar) | 105 | 0 | 2 | 0 | 107 | 1.0 | 0 | 19 | 1 cycles (4 ns) |
| D1 (matched filter) | 0 | 105 | 2 | 0 | 107 | 1.0 | 1 | 27 | 3 cycles (12 ns) |
| D3K4 (CUSUM, K = 4) | 113 | 4 | 8 | 1 | 126 | 1.2 | 1 | 127 | 6 cycles (24 ns) |
| D3K8 (CUSUM, K = 8) | 121 | 8 | 12 | 1 | 142 | 1.3 | 1 | 235 | 7 cycles (28 ns) |
| D2cK8 (Bayes on 8 sub-sums) | 115 | 80 | 3 | 10 | 208 | 1.9 | 1 | 329 | 8 cycles (32 ns) |
| D2cK16 (Bayes on 16 sub-sums) | 123 | 288 | 3 | 18 | 432 | 4.0 | 3 | 577 | 9 cycles (36 ns) |
| D2cK32 (Bayes on 32 sub-sums) | 139 | 1088 | 3 | 34 | 1264 | 11.8 | 11 | 1073 | 10 cycles (40 ns) |
| D2 (exact Bayes (path sum)) | 107 | 11235 | 3 | 107 | 11452 | 107.0 | 107 | 3317 | 11 cycles (44 ns) |

## B3. What better readout buys the whole system (no rescue)

Hard bits only; no stage R. Paired samples: every discriminator reads the same physical traces. MWPM uses the standard SI1000 matching graph for every discriminator. z = paired (McNemar) z against D0 on the same shots; negative = fewer logical errors.

### d = 5, p = 1e-3, T1 = 20 us, 2,000,000 shots `[trace T1=20, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.0064 / 0.9934 | 0.4998 | 6.475e-04 +- 1.8e-05 (1295) | +0.0% (z = +0.0) | 97.562 | +0.000 +- 0.000 | 3.89e-04 (777) |
| D1 | 0.0048 / 1.0245 | 0.5146 | 6.660e-04 +- 1.8e-05 (1332) | +2.9% (z = +4.6) | 97.515 | -0.047 +- 0.002 | 4.00e-04 (800) |
| D3K4 | 0.1279 / 0.5473 | 0.3376 | 4.905e-04 +- 1.6e-05 (981) | -24.2% (z = -13.7) | 98.068 | +0.506 +- 0.007 | 3.07e-04 (615) |
| D3K8 | 0.1007 / 0.5369 | 0.3188 | 4.790e-04 +- 1.5e-05 (958) | -26.0% (z = -14.9) | 98.116 | +0.554 +- 0.006 | 3.05e-04 (610) |
| D2cK8 | 0.0692 / 0.5457 | 0.3075 | 4.700e-04 +- 1.5e-05 (940) | -27.4% (z = -16.2) | 98.140 | +0.577 +- 0.006 | 2.96e-04 (591) |
| D2cK16 | 0.0671 / 0.5338 | 0.3004 | 4.625e-04 +- 1.5e-05 (925) | -28.6% (z = -16.9) | 98.158 | +0.595 +- 0.006 | 2.92e-04 (584) |
| D2cK32 | 0.0680 / 0.5275 | 0.2977 | 4.595e-04 +- 1.5e-05 (919) | -29.0% (z = -17.2) | 98.169 | +0.607 +- 0.006 | 2.91e-04 (581) |
| D2 | 0.0674 / 0.5252 | 0.2963 | 4.555e-04 +- 1.5e-05 (911) | -29.7% (z = -17.5) | 98.172 | +0.610 +- 0.006 | 2.89e-04 (579) |

### d = 5, p = 1e-3, T1 = 50 us, 2,000,000 shots `[trace T1=50, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.3018 / 0.6969 | 0.4993 | 6.540e-04 +- 1.8e-05 (1308) | +0.0% (z = +0.0) | 97.606 | +0.000 +- 0.000 | 3.86e-04 (772) |
| D1 | 0.2747 / 0.6811 | 0.4779 | 6.315e-04 +- 1.8e-05 (1263) | -3.4% (z = -2.8) | 97.672 | +0.066 +- 0.004 | 3.74e-04 (748) |
| D3K4 | 0.3820 / 0.6125 | 0.4972 | 6.315e-04 +- 1.8e-05 (1263) | -3.4% (z = -2.6) | 97.627 | +0.021 +- 0.005 | 3.92e-04 (785) |
| D3K8 | 0.3738 / 0.5938 | 0.4838 | 6.240e-04 +- 1.8e-05 (1248) | -4.6% (z = -3.2) | 97.659 | +0.053 +- 0.005 | 3.79e-04 (758) |
| D2cK8 | 0.3155 / 0.6151 | 0.4653 | 6.050e-04 +- 1.7e-05 (1210) | -7.5% (z = -6.0) | 97.711 | +0.105 +- 0.004 | 3.65e-04 (731) |
| D2cK16 | 0.3119 / 0.6050 | 0.4584 | 5.960e-04 +- 1.7e-05 (1192) | -8.9% (z = -6.8) | 97.731 | +0.125 +- 0.005 | 3.60e-04 (720) |
| D2cK32 | 0.3110 / 0.6013 | 0.4561 | 6.005e-04 +- 1.7e-05 (1201) | -8.2% (z = -6.1) | 97.735 | +0.130 +- 0.005 | 3.63e-04 (727) |
| D2 | 0.3085 / 0.5986 | 0.4536 | 5.990e-04 +- 1.7e-05 (1198) | -8.4% (z = -6.2) | 97.743 | +0.137 +- 0.005 | 3.63e-04 (727) |

### d = 5, p = 1e-3, T1 = 100 us, 2,000,000 shots `[trace T1=100, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.4015 / 0.5987 | 0.5001 | 6.320e-04 +- 1.8e-05 (1264) | +0.0% (z = +0.0) | 97.597 | +0.000 +- 0.000 | 3.69e-04 (739) |
| D1 | 0.3632 / 0.5638 | 0.4635 | 5.890e-04 +- 1.7e-05 (1178) | -6.8% (z = -4.8) | 97.704 | +0.106 +- 0.005 | 3.43e-04 (686) |
| D3K4 | 0.4757 / 0.5450 | 0.5103 | 6.415e-04 +- 1.8e-05 (1283) | +1.5% (z = +1.1) | 97.567 | -0.031 +- 0.005 | 3.74e-04 (747) |
| D3K8 | 0.4594 / 0.5287 | 0.4940 | 6.285e-04 +- 1.8e-05 (1257) | -0.6% (z = -0.4) | 97.615 | +0.018 +- 0.005 | 3.66e-04 (732) |
| D2cK8 | 0.3893 / 0.5506 | 0.4699 | 5.975e-04 +- 1.7e-05 (1195) | -5.5% (z = -4.1) | 97.683 | +0.086 +- 0.004 | 3.54e-04 (709) |
| D2cK16 | 0.3820 / 0.5384 | 0.4602 | 5.840e-04 +- 1.7e-05 (1168) | -7.6% (z = -5.6) | 97.712 | +0.114 +- 0.005 | 3.48e-04 (696) |
| D2cK32 | 0.3825 / 0.5389 | 0.4607 | 5.875e-04 +- 1.7e-05 (1175) | -7.0% (z = -5.0) | 97.715 | +0.117 +- 0.005 | 3.44e-04 (688) |
| D2 | 0.3807 / 0.5360 | 0.4583 | 5.825e-04 +- 1.7e-05 (1165) | -7.8% (z = -5.5) | 97.720 | +0.123 +- 0.005 | 3.39e-04 (678) |

### d = 7, p = 1e-3, T1 = 20 us, 4,000,000 shots `[trace T1=20, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.0062 / 0.9945 | 0.5004 | 1.232e-04 +- 5.6e-06 (493) | +0.0% (z = +0.0) | 92.215 | +0.000 +- 0.000 | 1.95e-05 (78) |
| D1 | 0.0047 / 1.0255 | 0.5151 | 1.273e-04 +- 5.6e-06 (509) | +3.2% (z = +3.3) | 92.079 | -0.136 +- 0.002 | 2.05e-05 (82) |
| D3K4 | 0.1271 / 0.5477 | 0.3374 | 8.675e-05 +- 4.7e-06 (347) | -29.6% (z = -9.8) | 93.708 | +1.493 +- 0.008 | 1.50e-05 (60) |
| D3K8 | 0.1008 / 0.5374 | 0.3191 | 8.400e-05 +- 4.6e-06 (336) | -31.8% (z = -10.7) | 93.848 | +1.633 +- 0.008 | 1.38e-05 (55) |
| D2cK8 | 0.0693 / 0.5462 | 0.3078 | 8.225e-05 +- 4.5e-06 (329) | -33.3% (z = -11.7) | 93.927 | +1.712 +- 0.008 | 1.38e-05 (55) |
| D2cK16 | 0.0672 / 0.5340 | 0.3006 | 8.200e-05 +- 4.5e-06 (328) | -33.5% (z = -11.6) | 93.986 | +1.771 +- 0.008 | 1.40e-05 (56) |
| D2cK32 | 0.0677 / 0.5281 | 0.2979 | 8.050e-05 +- 4.5e-06 (322) | -34.7% (z = -12.0) | 94.007 | +1.792 +- 0.008 | 1.33e-05 (53) |
| D2 | 0.0672 / 0.5257 | 0.2964 | 8.075e-05 +- 4.5e-06 (323) | -34.5% (z = -11.7) | 94.016 | +1.801 +- 0.008 | 1.35e-05 (54) |

### d = 7, p = 1e-3, T1 = 50 us, 4,000,000 shots `[trace T1=50, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.3032 / 0.6971 | 0.5002 | 1.112e-04 +- 5.3e-06 (445) | +0.0% (z = +0.0) | 92.379 | +0.000 +- 0.000 | 2.07e-05 (83) |
| D1 | 0.2753 / 0.6809 | 0.4781 | 1.080e-04 +- 5.2e-06 (432) | -2.9% (z = -1.3) | 92.567 | +0.188 +- 0.005 | 1.93e-05 (77) |
| D3K4 | 0.3831 / 0.6125 | 0.4978 | 1.110e-04 +- 5.3e-06 (444) | -0.2% (z = -0.1) | 92.433 | +0.054 +- 0.006 | 1.87e-05 (75) |
| D3K8 | 0.3747 / 0.5938 | 0.4843 | 1.075e-04 +- 5.2e-06 (430) | -3.4% (z = -1.2) | 92.546 | +0.167 +- 0.006 | 1.93e-05 (77) |
| D2cK8 | 0.3170 / 0.6151 | 0.4660 | 1.047e-04 +- 5.1e-06 (419) | -5.8% (z = -2.5) | 92.684 | +0.305 +- 0.005 | 1.87e-05 (75) |
| D2cK16 | 0.3134 / 0.6051 | 0.4593 | 1.028e-04 +- 5.1e-06 (411) | -7.6% (z = -3.0) | 92.750 | +0.371 +- 0.006 | 1.80e-05 (72) |
| D2cK32 | 0.3124 / 0.6010 | 0.4567 | 1.040e-04 +- 5.1e-06 (416) | -6.5% (z = -2.5) | 92.768 | +0.389 +- 0.006 | 1.75e-05 (70) |
| D2 | 0.3095 / 0.5983 | 0.4539 | 1.020e-04 +- 5.0e-06 (408) | -8.3% (z = -3.2) | 92.790 | +0.411 +- 0.006 | 1.78e-05 (71) |

### d = 7, p = 1e-3, T1 = 100 us, 4,000,000 shots `[trace T1=100, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.4017 / 0.5991 | 0.5004 | 1.178e-04 +- 5.4e-06 (471) | +0.0% (z = +0.0) | 92.407 | +0.000 +- 0.000 | 1.85e-05 (74) |
| D1 | 0.3643 / 0.5639 | 0.4641 | 1.080e-04 +- 5.2e-06 (432) | -8.3% (z = -3.4) | 92.710 | +0.302 +- 0.006 | 1.72e-05 (69) |
| D3K4 | 0.4765 / 0.5457 | 0.5111 | 1.228e-04 +- 5.5e-06 (491) | +4.2% (z = +1.7) | 92.325 | -0.082 +- 0.006 | 1.97e-05 (79) |
| D3K8 | 0.4596 / 0.5294 | 0.4945 | 1.175e-04 +- 5.4e-06 (470) | -0.2% (z = -0.1) | 92.465 | +0.058 +- 0.006 | 1.78e-05 (71) |
| D2cK8 | 0.3895 / 0.5512 | 0.4703 | 1.115e-04 +- 5.3e-06 (446) | -5.3% (z = -2.3) | 92.663 | +0.256 +- 0.005 | 1.75e-05 (70) |
| D2cK16 | 0.3824 / 0.5394 | 0.4609 | 1.068e-04 +- 5.2e-06 (427) | -9.3% (z = -3.8) | 92.739 | +0.332 +- 0.006 | 1.68e-05 (67) |
| D2cK32 | 0.3835 / 0.5390 | 0.4612 | 1.060e-04 +- 5.1e-06 (424) | -10.0% (z = -3.9) | 92.736 | +0.329 +- 0.006 | 1.68e-05 (67) |
| D2 | 0.3820 / 0.5362 | 0.4591 | 1.062e-04 +- 5.2e-06 (425) | -9.8% (z = -3.8) | 92.756 | +0.348 +- 0.006 | 1.72e-05 (69) |

### Upstream Pinball coverage % at d = 11 and 15 (from the B4 samples; in brackets: paired difference to D0 in pp) `[trace T1=x, Dk, no rescue]`

| d | T1 (us) | shots | D0 | D1 | D3K4 | D3K8 | D2cK8 | D2cK16 | D2cK32 | D2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 20 | 600,000 | 69.94 (+0.00) | 69.51 (-0.43) | 74.79 (+4.85) | 75.29 (+5.35) | 75.56 (+5.62) | 75.74 (+5.80) | 75.81 (+5.87) | 75.84 (+5.90) |
| 11 | 50 | 600,000 | 70.55 (+0.00) | 71.12 (+0.57) | 70.71 (+0.16) | 71.06 (+0.51) | 71.51 (+0.96) | 71.68 (+1.13) | 71.73 (+1.18) | 71.80 (+1.25) |
| 11 | 100 | 600,000 | 70.68 (+0.00) | 71.65 (+0.97) | 70.44 (-0.24) | 70.87 (+0.19) | 71.50 (+0.82) | 71.76 (+1.08) | 71.75 (+1.07) | 71.80 (+1.13) |
| 15 | 20 | 300,000 | 38.39 (+0.00) | 37.77 (-0.62) | 45.55 (+7.16) | 46.29 (+7.90) | 46.73 (+8.34) | 47.03 (+8.64) | 47.18 (+8.79) | 47.21 (+8.82) |
| 15 | 50 | 300,000 | 39.30 (+0.00) | 40.09 (+0.79) | 39.54 (+0.24) | 40.06 (+0.76) | 40.69 (+1.40) | 40.95 (+1.66) | 41.01 (+1.71) | 41.12 (+1.82) |
| 15 | 100 | 300,000 | 39.50 (+0.00) | 40.82 (+1.31) | 39.11 (-0.39) | 39.78 (+0.27) | 40.64 (+1.14) | 41.02 (+1.51) | 40.98 (+1.47) | 41.05 (+1.55) |

## B4. Stage R at matched false-alarm rate

Rule R at FPR = 1e-4, 1e-3, 1e-2 on each discriminator's correct readouts; rule HR (with herald) at 1e-2 where reachable; "P4" = the phase-4 operating point (phase-4 confidence > 0.001) re-measured on the same samples. "True rescues" = share of rescues with at least one really misread hypothesized readout. "Above oracle" = windows the configuration resolved for which the misread oracle (given that discriminator's true misreads, up to 3) has no correct explanation, in pp of all windows (unrestricted / restricted oracle). "Traffic reduction" = forwarded windows of the same discriminator's upstream / forwarded windows with stage R.

### d = 7, p = 1e-3, T1 = 50 us, 2,000,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.96e-05 / 0.018 | 92.38 | 92.39 | +0.01 | +0.01 | 7.61 | 1.002x | 27 / 27 (+0) | 0.0001 | 98.1 | 0.00 / 0.00 | -1.35 |
| D0 | R | 0.001 | 1.00e-03 / 0.153 | 92.38 | 92.48 | +0.11 | +0.11 | 7.52 | 1.014x | 27 / 27 (+0) | 0.0011 | 98.6 | 0.00 / 0.00 | -1.26 |
| D0 | R | 0.01 | 1.00e-02 / 0.563 | 92.38 | 92.82 | +0.44 | +0.44 | 7.18 | 1.061x | 27 / 27 (+0) | 0.0047 | 96.8 | 0.01 / 0.01 | -0.92 |
| D1 | R | 0.0001 | 9.93e-05 / 0.020 | 92.56 | 92.58 | +0.01 | +0.20 | 7.42 | 1.002x | 28 / 28 (+0) | 0.0001 | 98.7 | 0.00 / 0.00 | -1.28 |
| D1 | R | 0.001 | 9.99e-04 / 0.161 | 92.56 | 92.67 | +0.11 | +0.29 | 7.33 | 1.014x | 28 / 28 (+0) | 0.0011 | 98.5 | 0.00 / 0.00 | -1.19 |
| D1 | R | 0.01 | 1.00e-02 / 0.552 | 92.56 | 92.97 | +0.41 | +0.59 | 7.03 | 1.058x | 28 / 28 (+0) | 0.0043 | 96.5 | 0.01 / 0.01 | -0.89 |
| D3K4 | R | 0.0001 | 9.98e-05 / 0.042 | 92.42 | 92.45 | +0.03 | +0.07 | 7.55 | 1.004x | 32 / 32 (+0) | 0.0003 | 99.8 | 0.00 / 0.00 | -1.30 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.193 | 92.42 | 92.55 | +0.13 | +0.18 | 7.45 | 1.018x | 32 / 32 (+0) | 0.0014 | 99.0 | 0.00 / 0.00 | -1.20 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.593 | 92.42 | 92.88 | +0.46 | +0.50 | 7.12 | 1.064x | 32 / 32 (+0) | 0.0049 | 96.9 | 0.01 / 0.01 | -0.87 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.584 | 92.42 | 92.87 | +0.45 | +0.50 | 7.13 | 1.063x | 32 / 32 (+0) | 0.0048 | 96.9 | 0.01 / 0.01 | -0.88 |
| D3K8 | R | 0.0001 | 9.93e-05 / 0.038 | 92.54 | 92.56 | +0.02 | +0.19 | 7.44 | 1.003x | 31 / 31 (+0) | 0.0003 | 99.4 | 0.00 / 0.00 | -1.26 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.195 | 92.54 | 92.67 | +0.13 | +0.29 | 7.33 | 1.017x | 31 / 31 (+0) | 0.0014 | 98.9 | 0.00 / 0.00 | -1.16 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.594 | 92.54 | 92.98 | +0.44 | +0.61 | 7.02 | 1.063x | 31 / 31 (+0) | 0.0047 | 96.9 | 0.01 / 0.01 | -0.84 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.586 | 92.54 | 92.98 | +0.44 | +0.60 | 7.02 | 1.062x | 31 / 31 (+0) | 0.0047 | 96.9 | 0.01 / 0.01 | -0.85 |
| D2cK8 | R | 0.0001 | 9.93e-05 / 0.020 | 92.68 | 92.69 | +0.01 | +0.32 | 7.31 | 1.002x | 29 / 29 (+0) | 0.0001 | 99.3 | 0.00 / 0.00 | -1.23 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.166 | 92.68 | 92.79 | +0.11 | +0.41 | 7.21 | 1.015x | 29 / 29 (+0) | 0.0011 | 98.7 | 0.00 / 0.00 | -1.13 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.602 | 92.68 | 93.12 | +0.44 | +0.74 | 6.88 | 1.064x | 29 / 29 (+0) | 0.0047 | 96.8 | 0.01 / 0.01 | -0.80 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.588 | 92.68 | 93.11 | +0.43 | +0.73 | 6.89 | 1.062x | 29 / 29 (+0) | 0.0045 | 96.9 | 0.01 / 0.01 | -0.81 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.022 | 92.74 | 92.75 | +0.01 | +0.37 | 7.25 | 1.002x | 28 / 28 (+0) | 0.0001 | 98.6 | 0.00 / 0.00 | -1.20 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 92.74 | 92.85 | +0.11 | +0.47 | 7.15 | 1.015x | 28 / 28 (+0) | 0.0012 | 98.8 | 0.00 / 0.00 | -1.11 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.607 | 92.74 | 93.17 | +0.43 | +0.79 | 6.83 | 1.063x | 28 / 28 (+0) | 0.0046 | 96.8 | 0.01 / 0.01 | -0.79 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.593 | 92.74 | 93.16 | +0.42 | +0.78 | 6.84 | 1.061x | 28 / 28 (+0) | 0.0045 | 96.8 | 0.01 / 0.01 | -0.80 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 92.76 | 92.77 | +0.01 | +0.40 | 7.23 | 1.002x | 26 / 26 (+0) | 0.0002 | 98.7 | 0.00 / 0.00 | -1.19 |
| D2cK32 | R | 0.001 | 9.98e-04 / 0.173 | 92.76 | 92.87 | +0.11 | +0.49 | 7.13 | 1.015x | 26 / 26 (+0) | 0.0012 | 98.6 | 0.00 / 0.00 | -1.10 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.607 | 92.76 | 93.19 | +0.43 | +0.81 | 6.81 | 1.063x | 26 / 26 (+0) | 0.0046 | 96.8 | 0.01 / 0.01 | -0.78 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.594 | 92.76 | 93.18 | +0.42 | +0.80 | 6.82 | 1.061x | 26 / 26 (+0) | 0.0044 | 96.7 | 0.01 / 0.01 | -0.79 |
| D2 | R | 0.0001 | 1.00e-04 / 0.020 | 92.77 | 92.79 | +0.01 | +0.41 | 7.21 | 1.002x | 28 / 28 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.19 |
| D2 | R | 0.001 | 9.99e-04 / 0.168 | 92.77 | 92.88 | +0.11 | +0.51 | 7.12 | 1.015x | 28 / 28 (+0) | 0.0011 | 98.7 | 0.00 / 0.00 | -1.09 |
| D2 | R | 0.01 | 1.00e-02 / 0.607 | 92.77 | 93.20 | +0.43 | +0.83 | 6.80 | 1.063x | 28 / 28 (+0) | 0.0045 | 96.8 | 0.01 / 0.01 | -0.77 |
| D2 | HR | 0.01 | 1.00e-02 / 0.595 | 92.77 | 93.19 | +0.42 | +0.82 | 6.81 | 1.061x | 28 / 28 (+0) | 0.0044 | 96.8 | 0.01 / 0.01 | -0.78 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.775 | 92.38 | 93.10 | +0.72 | +0.72 | 6.90 | 1.104x | 27 / 30 (+3) | 0.0076 | 87.8 | 0.08 / 0.08 | -0.64 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 92.54 | 93.98 | +1.45 | +1.61 | 6.02 | 1.240x | 31 / 42 (+11) | 0.0153 | 63.0 | 0.52 / 0.52 | +0.16 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 92.77 | 93.90 | +1.13 | +1.52 | 6.10 | 1.185x | 28 / 37 (+9) | 0.0119 | 69.9 | 0.33 / 0.33 | -0.08 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.38 | 93.73 | 93.74 |
| D1 | 92.56 | 93.85 | 93.86 |
| D3K4 | 92.42 | 93.74 | 93.75 |
| D3K8 | 92.54 | 93.81 | 93.82 |
| D2cK8 | 92.68 | 93.91 | 93.92 |
| D2cK16 | 92.74 | 93.95 | 93.95 |
| D2cK32 | 92.76 | 93.96 | 93.97 |
| D2 | 92.77 | 93.97 | 93.98 |

### d = 11, p = 1e-3, T1 = 50 us, 600,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.018 | 70.55 | 70.60 | +0.05 | +0.05 | 29.40 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.3 | 0.00 / 0.00 | -5.25 |
| D0 | R | 0.001 | 1.00e-03 / 0.154 | 70.55 | 71.00 | +0.45 | +0.45 | 29.00 | 1.016x | 0 / 0 (+0) | 0.0062 | 98.7 | 0.00 / 0.00 | -4.85 |
| D0 | R | 0.01 | 1.00e-02 / 0.564 | 70.55 | 72.41 | +1.86 | +1.86 | 27.59 | 1.067x | 0 / 0 (+0) | 0.0256 | 97.0 | 0.05 / 0.05 | -3.44 |
| D1 | R | 0.0001 | 9.99e-05 / 0.020 | 71.12 | 71.17 | +0.05 | +0.62 | 28.83 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.9 | 0.00 / 0.00 | -5.02 |
| D1 | R | 0.001 | 1.00e-03 / 0.161 | 71.12 | 71.58 | +0.46 | +1.03 | 28.42 | 1.016x | 0 / 0 (+0) | 0.0064 | 98.9 | 0.01 / 0.01 | -4.61 |
| D1 | R | 0.01 | 1.00e-02 / 0.553 | 71.12 | 72.90 | +1.78 | +2.35 | 27.10 | 1.066x | 0 / 0 (+0) | 0.0244 | 96.7 | 0.05 / 0.05 | -3.30 |
| D3K4 | R | 0.0001 | 9.99e-05 / 0.042 | 70.71 | 70.84 | +0.13 | +0.29 | 29.16 | 1.004x | 0 / 0 (+0) | 0.0017 | 99.6 | 0.00 / 0.00 | -5.09 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.194 | 70.71 | 71.29 | +0.58 | +0.75 | 28.71 | 1.020x | 0 / 0 (+0) | 0.0079 | 98.8 | 0.01 / 0.01 | -4.64 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.594 | 70.71 | 72.70 | +1.99 | +2.15 | 27.30 | 1.073x | 0 / 0 (+0) | 0.0271 | 97.0 | 0.05 / 0.05 | -3.23 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.586 | 70.71 | 72.67 | +1.96 | +2.12 | 27.33 | 1.072x | 0 / 0 (+0) | 0.0267 | 96.9 | 0.06 / 0.06 | -3.26 |
| D3K8 | R | 0.0001 | 9.92e-05 / 0.038 | 71.06 | 71.16 | +0.10 | +0.61 | 28.84 | 1.003x | 0 / 0 (+0) | 0.0014 | 99.4 | 0.00 / 0.00 | -4.97 |
| D3K8 | R | 0.001 | 9.99e-04 / 0.196 | 71.06 | 71.63 | +0.57 | +1.08 | 28.37 | 1.020x | 0 / 0 (+0) | 0.0079 | 98.9 | 0.00 / 0.00 | -4.50 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.595 | 71.06 | 73.01 | +1.95 | +2.46 | 26.99 | 1.072x | 0 / 0 (+0) | 0.0266 | 97.0 | 0.05 / 0.05 | -3.12 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.587 | 71.06 | 72.98 | +1.93 | +2.44 | 27.02 | 1.071x | 0 / 0 (+0) | 0.0262 | 96.8 | 0.06 / 0.06 | -3.15 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.020 | 71.51 | 71.56 | +0.06 | +1.02 | 28.44 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.9 | 0.00 / 0.00 | -4.85 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.166 | 71.51 | 71.97 | +0.46 | +1.43 | 28.03 | 1.017x | 0 / 0 (+0) | 0.0064 | 98.7 | 0.00 / 0.00 | -4.44 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.603 | 71.51 | 73.41 | +1.90 | +2.86 | 26.59 | 1.071x | 0 / 0 (+0) | 0.0258 | 96.8 | 0.06 / 0.06 | -3.00 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.590 | 71.51 | 73.36 | +1.85 | +2.82 | 26.64 | 1.070x | 0 / 0 (+0) | 0.0252 | 96.7 | 0.06 / 0.06 | -3.05 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.022 | 71.68 | 71.74 | +0.06 | +1.19 | 28.26 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.5 | 0.00 / 0.00 | -4.77 |
| D2cK16 | R | 0.001 | 9.99e-04 / 0.172 | 71.68 | 72.15 | +0.47 | +1.60 | 27.85 | 1.017x | 0 / 0 (+0) | 0.0064 | 99.0 | 0.00 / 0.00 | -4.36 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.608 | 71.68 | 73.58 | +1.90 | +3.03 | 26.42 | 1.072x | 0 / 0 (+0) | 0.0256 | 96.8 | 0.06 / 0.06 | -2.93 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.594 | 71.68 | 73.53 | +1.86 | +2.99 | 26.47 | 1.070x | 0 / 0 (+0) | 0.0251 | 96.7 | 0.06 / 0.06 | -2.98 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 71.73 | 71.78 | +0.06 | +1.24 | 28.22 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.4 | 0.00 / 0.00 | -4.75 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.173 | 71.73 | 72.20 | +0.48 | +1.65 | 27.80 | 1.017x | 0 / 0 (+0) | 0.0065 | 99.0 | 0.00 / 0.00 | -4.33 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.608 | 71.73 | 73.61 | +1.89 | +3.06 | 26.39 | 1.071x | 0 / 0 (+0) | 0.0255 | 96.8 | 0.06 / 0.06 | -2.92 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.595 | 71.73 | 73.57 | +1.84 | +3.02 | 26.43 | 1.070x | 0 / 0 (+0) | 0.0249 | 96.7 | 0.06 / 0.06 | -2.97 |
| D2 | R | 0.0001 | 9.98e-05 / 0.020 | 71.80 | 71.84 | +0.05 | +1.30 | 28.16 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.8 | 0.00 / 0.00 | -4.73 |
| D2 | R | 0.001 | 9.99e-04 / 0.168 | 71.80 | 72.26 | +0.46 | +1.71 | 27.74 | 1.017x | 0 / 0 (+0) | 0.0063 | 98.7 | 0.01 / 0.01 | -4.31 |
| D2 | R | 0.01 | 1.00e-02 / 0.608 | 71.80 | 73.68 | +1.88 | +3.13 | 26.32 | 1.071x | 0 / 0 (+0) | 0.0254 | 96.7 | 0.06 / 0.06 | -2.89 |
| D2 | HR | 0.01 | 1.00e-02 / 0.596 | 71.80 | 73.64 | +1.84 | +3.09 | 26.36 | 1.070x | 0 / 0 (+0) | 0.0249 | 96.6 | 0.06 / 0.06 | -2.93 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.776 | 70.55 | 73.62 | +3.07 | +3.07 | 26.38 | 1.116x | 0 / 0 (+0) | 0.0420 | 87.6 | 0.37 / 0.37 | -2.23 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 71.06 | 77.30 | +6.24 | +6.75 | 22.70 | 1.275x | 0 / 0 (+0) | 0.0828 | 63.0 | 2.30 / 2.30 | +1.17 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 71.80 | 76.72 | +4.93 | +6.18 | 23.28 | 1.212x | 0 / 0 (+0) | 0.0653 | 69.8 | 1.48 / 1.48 | +0.15 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 70.55 | 75.83 | 75.85 |
| D1 | 71.12 | 76.18 | 76.19 |
| D3K4 | 70.71 | 75.91 | 75.93 |
| D3K8 | 71.06 | 76.11 | 76.13 |
| D2cK8 | 71.51 | 76.39 | 76.41 |
| D2cK16 | 71.68 | 76.49 | 76.51 |
| D2cK32 | 71.73 | 76.52 | 76.53 |
| D2 | 71.80 | 76.55 | 76.57 |

### d = 15, p = 1e-3, T1 = 50 us, 300,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.96e-05 / 0.018 | 39.30 | 39.37 | +0.08 | +0.08 | 60.63 | 1.001x | 0 / 0 (+0) | 0.0020 | 99.7 | 0.00 / 0.00 | -8.64 |
| D0 | R | 0.001 | 1.00e-03 / 0.153 | 39.30 | 40.01 | +0.71 | +0.71 | 59.99 | 1.012x | 0 / 0 (+0) | 0.0178 | 99.1 | 0.01 / 0.01 | -8.00 |
| D0 | R | 0.01 | 1.00e-02 / 0.563 | 39.30 | 42.33 | +3.03 | +3.03 | 57.67 | 1.053x | 0 / 0 (+0) | 0.0740 | 97.0 | 0.09 / 0.09 | -5.68 |
| D1 | R | 0.0001 | 9.95e-05 / 0.020 | 40.09 | 40.17 | +0.08 | +0.87 | 59.83 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.5 | 0.00 / 0.00 | -8.35 |
| D1 | R | 0.001 | 9.98e-04 / 0.160 | 40.09 | 40.82 | +0.74 | +1.53 | 59.18 | 1.012x | 0 / 0 (+0) | 0.0178 | 98.9 | 0.01 / 0.01 | -7.69 |
| D1 | R | 0.01 | 9.99e-03 / 0.552 | 40.09 | 42.99 | +2.90 | +3.69 | 57.01 | 1.051x | 0 / 0 (+0) | 0.0692 | 96.8 | 0.09 / 0.09 | -5.53 |
| D3K4 | R | 0.0001 | 9.97e-05 / 0.042 | 39.54 | 39.73 | +0.19 | +0.43 | 60.27 | 1.003x | 0 / 0 (+0) | 0.0046 | 99.3 | 0.00 / 0.00 | -8.40 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.193 | 39.54 | 40.47 | +0.94 | +1.17 | 59.53 | 1.016x | 0 / 0 (+0) | 0.0226 | 98.9 | 0.01 / 0.01 | -7.66 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.593 | 39.54 | 42.81 | +3.28 | +3.52 | 57.19 | 1.057x | 0 / 0 (+0) | 0.0779 | 97.3 | 0.09 / 0.09 | -5.31 |
| D3K4 | HR | 0.01 | 9.99e-03 / 0.584 | 39.54 | 42.76 | +3.23 | +3.46 | 57.24 | 1.056x | 0 / 0 (+0) | 0.0766 | 97.3 | 0.09 / 0.09 | -5.37 |
| D3K8 | R | 0.0001 | 9.98e-05 / 0.038 | 40.06 | 40.23 | +0.17 | +0.93 | 59.77 | 1.003x | 0 / 0 (+0) | 0.0042 | 99.4 | 0.00 / 0.00 | -8.19 |
| D3K8 | R | 0.001 | 9.99e-04 / 0.194 | 40.06 | 40.96 | +0.90 | +1.66 | 59.04 | 1.015x | 0 / 0 (+0) | 0.0221 | 99.0 | 0.01 / 0.01 | -7.46 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.593 | 40.06 | 43.25 | +3.19 | +3.95 | 56.75 | 1.056x | 0 / 0 (+0) | 0.0756 | 97.1 | 0.09 / 0.09 | -5.17 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.585 | 40.06 | 43.19 | +3.13 | +3.89 | 56.81 | 1.055x | 0 / 0 (+0) | 0.0744 | 97.1 | 0.09 / 0.09 | -5.23 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.020 | 40.69 | 40.79 | +0.09 | +1.49 | 59.21 | 1.002x | 0 / 0 (+0) | 0.0022 | 98.0 | 0.00 / 0.00 | -8.07 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.165 | 40.69 | 41.46 | +0.76 | +2.16 | 58.54 | 1.013x | 0 / 0 (+0) | 0.0183 | 98.6 | 0.01 / 0.01 | -7.40 |
| D2cK8 | R | 0.01 | 9.99e-03 / 0.602 | 40.69 | 43.85 | +3.16 | +4.55 | 56.15 | 1.056x | 0 / 0 (+0) | 0.0738 | 97.0 | 0.09 / 0.09 | -5.01 |
| D2cK8 | HR | 0.01 | 9.99e-03 / 0.588 | 40.69 | 43.77 | +3.07 | +4.47 | 56.23 | 1.055x | 0 / 0 (+0) | 0.0719 | 97.1 | 0.09 / 0.09 | -5.09 |
| D2cK16 | R | 0.0001 | 9.93e-05 / 0.022 | 40.95 | 41.05 | +0.09 | +1.75 | 58.95 | 1.002x | 0 / 0 (+0) | 0.0023 | 99.3 | 0.00 / 0.00 | -7.96 |
| D2cK16 | R | 0.001 | 9.97e-04 / 0.171 | 40.95 | 41.72 | +0.77 | +2.42 | 58.28 | 1.013x | 0 / 0 (+0) | 0.0184 | 98.7 | 0.01 / 0.01 | -7.28 |
| D2cK16 | R | 0.01 | 9.99e-03 / 0.607 | 40.95 | 44.10 | +3.15 | +4.81 | 55.90 | 1.056x | 0 / 0 (+0) | 0.0733 | 97.1 | 0.10 / 0.10 | -4.90 |
| D2cK16 | HR | 0.01 | 9.99e-03 / 0.593 | 40.95 | 44.02 | +3.07 | +4.72 | 55.98 | 1.055x | 0 / 0 (+0) | 0.0714 | 97.1 | 0.09 / 0.09 | -4.98 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 41.01 | 41.10 | +0.09 | +1.81 | 58.90 | 1.002x | 0 / 0 (+0) | 0.0022 | 98.2 | 0.00 / 0.00 | -7.94 |
| D2cK32 | R | 0.001 | 9.97e-04 / 0.173 | 41.01 | 41.80 | +0.79 | +2.50 | 58.20 | 1.014x | 0 / 0 (+0) | 0.0185 | 98.7 | 0.01 / 0.01 | -7.24 |
| D2cK32 | R | 0.01 | 9.99e-03 / 0.608 | 41.01 | 44.15 | +3.14 | +4.85 | 55.85 | 1.056x | 0 / 0 (+0) | 0.0729 | 97.0 | 0.10 / 0.10 | -4.89 |
| D2cK32 | HR | 0.01 | 9.99e-03 / 0.595 | 41.01 | 44.08 | +3.07 | +4.78 | 55.92 | 1.055x | 0 / 0 (+0) | 0.0711 | 97.1 | 0.09 / 0.09 | -4.96 |
| D2 | R | 0.0001 | 1.00e-04 / 0.020 | 41.12 | 41.20 | +0.08 | +1.90 | 58.80 | 1.001x | 0 / 0 (+0) | 0.0020 | 99.3 | 0.00 / 0.00 | -7.90 |
| D2 | R | 0.001 | 9.97e-04 / 0.168 | 41.12 | 41.88 | +0.76 | +2.58 | 58.12 | 1.013x | 0 / 0 (+0) | 0.0178 | 98.8 | 0.01 / 0.01 | -7.22 |
| D2 | R | 0.01 | 9.99e-03 / 0.608 | 41.12 | 44.23 | +3.11 | +4.93 | 55.77 | 1.056x | 0 / 0 (+0) | 0.0723 | 97.0 | 0.10 / 0.10 | -4.86 |
| D2 | HR | 0.01 | 9.99e-03 / 0.595 | 41.12 | 44.17 | +3.05 | +4.87 | 55.83 | 1.055x | 0 / 0 (+0) | 0.0706 | 97.1 | 0.09 / 0.09 | -4.93 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.775 | 39.30 | 44.34 | +5.05 | +5.05 | 55.66 | 1.091x | 0 / 0 (+0) | 0.1201 | 88.0 | 0.61 / 0.61 | -3.67 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 40.06 | 50.89 | +10.83 | +11.59 | 49.11 | 1.221x | 0 / 0 (+0) | 0.2353 | 63.0 | 4.24 / 4.24 | +2.47 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 41.12 | 49.68 | +8.57 | +10.39 | 50.32 | 1.170x | 0 / 0 (+0) | 0.1859 | 69.7 | 2.73 / 2.73 | +0.59 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 39.30 | 47.99 | 48.01 |
| D1 | 40.09 | 48.49 | 48.51 |
| D3K4 | 39.54 | 48.10 | 48.13 |
| D3K8 | 40.06 | 48.40 | 48.42 |
| D2cK8 | 40.69 | 48.83 | 48.85 |
| D2cK16 | 40.95 | 48.98 | 49.00 |
| D2cK32 | 41.01 | 49.02 | 49.04 |
| D2 | 41.12 | 49.07 | 49.09 |

### d = 7, p = 1e-3, T1 = 20 us, 2,000,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.020 | 92.21 | 92.22 | +0.01 | +0.01 | 7.78 | 1.002x | 32 / 32 (+0) | 0.0001 | 100.0 | 0.00 / 0.00 | -1.49 |
| D0 | R | 0.001 | 1.00e-03 / 0.142 | 92.21 | 92.31 | +0.10 | +0.10 | 7.69 | 1.013x | 32 / 32 (+0) | 0.0011 | 99.2 | 0.00 / 0.00 | -1.40 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 92.21 | 92.52 | +0.31 | +0.31 | 7.48 | 1.042x | 32 / 33 (+1) | 0.0034 | 96.0 | 0.01 / 0.01 | -1.19 |
| D1 | R | 0.0001 | 9.85e-05 / 0.018 | 92.07 | 92.08 | +0.01 | -0.13 | 7.92 | 1.002x | 36 / 36 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.55 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 92.07 | 92.17 | +0.10 | -0.04 | 7.83 | 1.013x | 36 / 36 (+0) | 0.0011 | 99.0 | 0.00 / 0.00 | -1.46 |
| D1 | R | 0.01 | 1.00e-02 / 0.367 | 92.07 | 92.38 | +0.31 | +0.17 | 7.62 | 1.041x | 36 / 37 (+1) | 0.0033 | 95.7 | 0.01 / 0.01 | -1.25 |
| D3K4 | R | 0.0001 | 9.95e-05 / 0.042 | 93.69 | 93.71 | +0.02 | +1.51 | 6.29 | 1.003x | 22 / 22 (+0) | 0.0002 | 99.5 | 0.00 / 0.00 | -0.86 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.182 | 93.69 | 93.78 | +0.08 | +1.57 | 6.22 | 1.014x | 22 / 22 (+0) | 0.0009 | 98.8 | 0.00 / 0.00 | -0.79 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.297 | 93.69 | 93.84 | +0.15 | +1.64 | 6.16 | 1.025x | 22 / 23 (+1) | 0.0016 | 92.1 | 0.01 / 0.01 | -0.73 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 93.69 | 93.83 | +0.14 | +1.62 | 6.17 | 1.022x | 22 / 23 (+1) | 0.0014 | 90.5 | 0.01 / 0.01 | -0.74 |
| D3K8 | R | 0.0001 | 1.01e-04 / 0.040 | 93.83 | 93.85 | +0.02 | +1.64 | 6.15 | 1.003x | 27 / 27 (+0) | 0.0002 | 99.1 | 0.00 / 0.00 | -0.81 |
| D3K8 | R | 0.001 | 9.98e-04 / 0.148 | 93.83 | 93.90 | +0.06 | +1.69 | 6.10 | 1.011x | 27 / 27 (+0) | 0.0007 | 98.5 | 0.00 / 0.00 | -0.77 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.239 | 93.83 | 93.95 | +0.12 | +1.74 | 6.05 | 1.019x | 27 / 28 (+1) | 0.0013 | 89.1 | 0.01 / 0.01 | -0.71 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.208 | 93.83 | 93.94 | +0.10 | +1.73 | 6.06 | 1.017x | 27 / 28 (+1) | 0.0011 | 87.7 | 0.01 / 0.01 | -0.73 |
| D2cK8 | R | 0.0001 | 9.89e-05 / 0.032 | 93.91 | 93.92 | +0.01 | +1.72 | 6.08 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.8 | 0.00 / 0.00 | -0.80 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.185 | 93.91 | 93.99 | +0.08 | +1.78 | 6.01 | 1.013x | 26 / 26 (+0) | 0.0008 | 97.9 | 0.00 / 0.00 | -0.73 |
| D2cK8 | R | 0.01 | 9.99e-03 / 0.488 | 93.91 | 94.14 | +0.23 | +1.93 | 5.86 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.2 | 0.01 / 0.01 | -0.58 |
| D2cK8 | HR | 0.01 | 9.99e-03 / 0.410 | 93.91 | 94.10 | +0.19 | +1.90 | 5.90 | 1.033x | 26 / 28 (+2) | 0.0020 | 93.5 | 0.01 / 0.01 | -0.61 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.031 | 93.97 | 93.98 | +0.01 | +1.78 | 6.02 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.0 | 0.00 / 0.00 | -0.77 |
| D2cK16 | R | 0.001 | 9.96e-04 / 0.195 | 93.97 | 94.05 | +0.08 | +1.84 | 5.95 | 1.013x | 26 / 26 (+0) | 0.0008 | 98.3 | 0.00 / 0.00 | -0.70 |
| D2cK16 | R | 0.01 | 9.99e-03 / 0.494 | 93.97 | 94.19 | +0.23 | +1.99 | 5.81 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.7 | 0.01 / 0.01 | -0.56 |
| D2cK16 | HR | 0.01 | 9.99e-03 / 0.411 | 93.97 | 94.16 | +0.19 | +1.95 | 5.84 | 1.032x | 26 / 28 (+2) | 0.0020 | 93.5 | 0.01 / 0.01 | -0.59 |
| D2cK32 | R | 0.0001 | 9.97e-05 / 0.029 | 94.00 | 94.01 | +0.01 | +1.80 | 5.99 | 1.002x | 25 / 25 (+0) | 0.0001 | 98.4 | 0.00 / 0.00 | -0.76 |
| D2cK32 | R | 0.001 | 9.98e-04 / 0.192 | 94.00 | 94.07 | +0.08 | +1.87 | 5.93 | 1.013x | 25 / 25 (+0) | 0.0008 | 98.2 | 0.00 / 0.00 | -0.70 |
| D2cK32 | R | 0.01 | 9.99e-03 / 0.495 | 94.00 | 94.22 | +0.22 | +2.02 | 5.78 | 1.039x | 25 / 26 (+1) | 0.0024 | 94.6 | 0.01 / 0.01 | -0.55 |
| D2cK32 | HR | 0.01 | 9.99e-03 / 0.418 | 94.00 | 94.19 | +0.19 | +1.98 | 5.81 | 1.033x | 25 / 27 (+2) | 0.0020 | 93.3 | 0.01 / 0.01 | -0.58 |
| D2 | R | 0.0001 | 1.01e-04 / 0.031 | 94.01 | 94.02 | +0.01 | +1.81 | 5.98 | 1.002x | 26 / 26 (+0) | 0.0001 | 99.2 | 0.00 / 0.00 | -0.76 |
| D2 | R | 0.001 | 9.98e-04 / 0.192 | 94.01 | 94.08 | +0.08 | +1.88 | 5.92 | 1.013x | 26 / 26 (+0) | 0.0008 | 98.4 | 0.00 / 0.00 | -0.69 |
| D2 | R | 0.01 | 9.99e-03 / 0.495 | 94.01 | 94.23 | +0.22 | +2.02 | 5.77 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.6 | 0.01 / 0.01 | -0.55 |
| D2 | HR | 0.01 | 9.99e-03 / 0.420 | 94.01 | 94.20 | +0.19 | +1.99 | 5.80 | 1.033x | 26 / 28 (+2) | 0.0020 | 93.4 | 0.01 / 0.01 | -0.58 |
| D0 | P4 | t=0.001 | 2.74e-03 / 0.244 | 92.21 | 92.39 | +0.18 | +0.18 | 7.61 | 1.024x | 32 / 32 (+0) | 0.0020 | 98.1 | 0.00 / 0.00 | -1.32 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 93.83 | 95.01 | +1.18 | +2.81 | 4.99 | 1.236x | 27 / 34 (+7) | 0.0124 | 54.6 | 0.53 / 0.53 | +0.35 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 94.01 | 94.95 | +0.95 | +2.75 | 5.05 | 1.187x | 26 / 31 (+5) | 0.0099 | 58.3 | 0.39 / 0.39 | +0.18 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.21 | 93.70 | 93.71 |
| D1 | 92.07 | 93.62 | 93.63 |
| D3K4 | 93.69 | 94.57 | 94.57 |
| D3K8 | 93.83 | 94.66 | 94.66 |
| D2cK8 | 93.91 | 94.71 | 94.72 |
| D2cK16 | 93.97 | 94.75 | 94.75 |
| D2cK32 | 94.00 | 94.77 | 94.77 |
| D2 | 94.01 | 94.77 | 94.78 |

### d = 11, p = 1e-3, T1 = 20 us, 600,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.020 | 69.94 | 70.00 | +0.06 | +0.06 | 30.00 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.7 | 0.00 / 0.00 | -5.78 |
| D0 | R | 0.001 | 1.00e-03 / 0.141 | 69.94 | 70.37 | +0.42 | +0.42 | 29.63 | 1.014x | 0 / 0 (+0) | 0.0059 | 98.9 | 0.00 / 0.00 | -5.41 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 69.94 | 71.26 | +1.32 | +1.32 | 28.74 | 1.046x | 0 / 0 (+0) | 0.0183 | 95.8 | 0.05 / 0.05 | -4.52 |
| D1 | R | 0.0001 | 1.00e-04 / 0.018 | 69.51 | 69.56 | +0.05 | -0.38 | 30.44 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.1 | 0.00 / 0.00 | -6.00 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 69.51 | 69.94 | +0.44 | +0.00 | 30.06 | 1.014x | 0 / 0 (+0) | 0.0062 | 99.1 | 0.00 / 0.00 | -5.61 |
| D1 | R | 0.01 | 9.99e-03 / 0.367 | 69.51 | 70.82 | +1.31 | +0.87 | 29.18 | 1.045x | 0 / 0 (+0) | 0.0183 | 95.8 | 0.05 / 0.05 | -4.74 |
| D3K4 | R | 0.0001 | 9.89e-05 / 0.042 | 74.79 | 74.88 | +0.09 | +4.93 | 25.12 | 1.003x | 0 / 0 (+0) | 0.0011 | 98.8 | 0.00 / 0.00 | -3.46 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.182 | 74.79 | 75.17 | +0.38 | +5.22 | 24.83 | 1.015x | 0 / 0 (+0) | 0.0049 | 98.3 | 0.01 / 0.01 | -3.17 |
| D3K4 | R | 0.01 | 9.99e-03 / 0.297 | 74.79 | 75.48 | +0.69 | +5.54 | 24.52 | 1.028x | 0 / 0 (+0) | 0.0089 | 91.6 | 0.06 / 0.06 | -2.86 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 74.79 | 75.41 | +0.62 | +5.46 | 24.59 | 1.025x | 0 / 0 (+0) | 0.0080 | 90.3 | 0.06 / 0.06 | -2.93 |
| D3K8 | R | 0.0001 | 9.91e-05 / 0.040 | 75.29 | 75.36 | +0.07 | +5.42 | 24.64 | 1.003x | 0 / 0 (+0) | 0.0009 | 98.9 | 0.00 / 0.00 | -3.27 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.148 | 75.29 | 75.57 | +0.28 | +5.63 | 24.43 | 1.012x | 0 / 0 (+0) | 0.0037 | 97.8 | 0.01 / 0.01 | -3.06 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.239 | 75.29 | 75.82 | +0.53 | +5.88 | 24.18 | 1.022x | 0 / 0 (+0) | 0.0069 | 88.7 | 0.06 / 0.06 | -2.81 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.208 | 75.29 | 75.76 | +0.47 | +5.82 | 24.24 | 1.019x | 0 / 0 (+0) | 0.0061 | 87.4 | 0.06 / 0.06 | -2.87 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.033 | 75.56 | 75.61 | +0.06 | +5.67 | 24.39 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.7 | 0.00 / 0.00 | -3.20 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.185 | 75.56 | 75.91 | +0.35 | +5.96 | 24.09 | 1.014x | 0 / 0 (+0) | 0.0046 | 98.6 | 0.00 / 0.00 | -2.91 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.488 | 75.56 | 76.60 | +1.04 | +6.65 | 23.40 | 1.044x | 0 / 0 (+0) | 0.0134 | 94.1 | 0.06 / 0.06 | -2.22 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.410 | 75.56 | 76.41 | +0.85 | +6.47 | 23.59 | 1.036x | 0 / 0 (+0) | 0.0111 | 93.5 | 0.05 / 0.05 | -2.40 |
| D2cK16 | R | 0.0001 | 1.01e-04 / 0.031 | 75.74 | 75.80 | +0.06 | +5.86 | 24.20 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.6 | 0.00 / 0.00 | -3.12 |
| D2cK16 | R | 0.001 | 9.99e-04 / 0.195 | 75.74 | 76.10 | +0.36 | +6.16 | 23.90 | 1.015x | 0 / 0 (+0) | 0.0047 | 98.7 | 0.00 / 0.00 | -2.82 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.493 | 75.74 | 76.77 | +1.03 | +6.83 | 23.23 | 1.044x | 0 / 0 (+0) | 0.0134 | 94.3 | 0.06 / 0.06 | -2.15 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.411 | 75.74 | 76.59 | +0.84 | +6.64 | 23.41 | 1.036x | 0 / 0 (+0) | 0.0110 | 93.4 | 0.06 / 0.06 | -2.33 |
| D2cK32 | R | 0.0001 | 1.01e-04 / 0.029 | 75.81 | 75.86 | +0.05 | +5.92 | 24.14 | 1.002x | 0 / 0 (+0) | 0.0006 | 98.5 | 0.00 / 0.00 | -3.09 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.192 | 75.81 | 76.15 | +0.34 | +6.21 | 23.85 | 1.014x | 0 / 0 (+0) | 0.0045 | 98.8 | 0.00 / 0.00 | -2.80 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.495 | 75.81 | 76.82 | +1.01 | +6.88 | 23.18 | 1.044x | 0 / 0 (+0) | 0.0131 | 94.2 | 0.06 / 0.06 | -2.13 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.419 | 75.81 | 76.65 | +0.84 | +6.71 | 23.35 | 1.036x | 0 / 0 (+0) | 0.0109 | 93.1 | 0.06 / 0.06 | -2.30 |
| D2 | R | 0.0001 | 1.00e-04 / 0.031 | 75.84 | 75.89 | +0.05 | +5.95 | 24.11 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.1 | 0.00 / 0.00 | -3.08 |
| D2 | R | 0.001 | 1.00e-03 / 0.192 | 75.84 | 76.19 | +0.35 | +6.24 | 23.81 | 1.015x | 0 / 0 (+0) | 0.0045 | 98.8 | 0.00 / 0.00 | -2.78 |
| D2 | R | 0.01 | 1.00e-02 / 0.495 | 75.84 | 76.85 | +1.01 | +6.91 | 23.15 | 1.044x | 0 / 0 (+0) | 0.0131 | 94.4 | 0.06 / 0.06 | -2.12 |
| D2 | HR | 0.01 | 1.00e-02 / 0.420 | 75.84 | 76.69 | +0.85 | +6.75 | 23.31 | 1.036x | 0 / 0 (+0) | 0.0110 | 93.3 | 0.06 / 0.06 | -2.28 |
| D0 | P4 | t=0.001 | 2.73e-03 / 0.243 | 69.94 | 70.71 | +0.77 | +0.77 | 29.29 | 1.026x | 0 / 0 (+0) | 0.0107 | 98.1 | 0.01 / 0.01 | -5.07 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 75.29 | 80.56 | +5.27 | +10.62 | 19.44 | 1.271x | 0 / 0 (+0) | 0.0670 | 53.6 | 2.45 / 2.45 | +1.93 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 75.84 | 80.11 | +4.27 | +10.16 | 19.89 | 1.215x | 0 / 0 (+0) | 0.0542 | 57.3 | 1.83 / 1.83 | +1.14 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 69.94 | 75.76 | 75.78 |
| D1 | 69.51 | 75.53 | 75.56 |
| D3K4 | 74.79 | 78.33 | 78.34 |
| D3K8 | 75.29 | 78.62 | 78.63 |
| D2cK8 | 75.56 | 78.81 | 78.81 |
| D2cK16 | 75.74 | 78.92 | 78.92 |
| D2cK32 | 75.81 | 78.94 | 78.95 |
| D2 | 75.84 | 78.96 | 78.97 |

### d = 15, p = 1e-3, T1 = 20 us, 300,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.99e-05 / 0.020 | 38.39 | 38.48 | +0.08 | +0.08 | 61.52 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.1 | 0.00 / 0.00 | -9.58 |
| D0 | R | 0.001 | 1.00e-03 / 0.142 | 38.39 | 39.08 | +0.68 | +0.68 | 60.92 | 1.011x | 0 / 0 (+0) | 0.0171 | 98.8 | 0.01 / 0.01 | -8.98 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 38.39 | 40.50 | +2.11 | +2.11 | 59.50 | 1.035x | 0 / 0 (+0) | 0.0524 | 95.8 | 0.10 / 0.10 | -7.55 |
| D1 | R | 0.0001 | 9.96e-05 / 0.018 | 37.77 | 37.86 | +0.09 | -0.54 | 62.14 | 1.001x | 0 / 0 (+0) | 0.0022 | 97.6 | 0.00 / 0.00 | -9.81 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 37.77 | 38.44 | +0.67 | +0.04 | 61.56 | 1.011x | 0 / 0 (+0) | 0.0175 | 98.6 | 0.01 / 0.01 | -9.23 |
| D1 | R | 0.01 | 1.00e-02 / 0.367 | 37.77 | 39.82 | +2.05 | +1.43 | 60.18 | 1.034x | 0 / 0 (+0) | 0.0521 | 95.7 | 0.09 / 0.09 | -7.84 |
| D3K4 | R | 0.0001 | 1.00e-04 / 0.042 | 45.55 | 45.70 | +0.14 | +7.30 | 54.30 | 1.003x | 0 / 0 (+0) | 0.0032 | 99.3 | 0.00 / 0.00 | -6.26 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.182 | 45.55 | 46.22 | +0.67 | +7.83 | 53.78 | 1.012x | 0 / 0 (+0) | 0.0145 | 98.3 | 0.01 / 0.01 | -5.73 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.298 | 45.55 | 46.79 | +1.24 | +8.40 | 53.21 | 1.023x | 0 / 0 (+0) | 0.0262 | 91.5 | 0.11 / 0.11 | -5.17 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 45.55 | 46.66 | +1.11 | +8.27 | 53.34 | 1.021x | 0 / 0 (+0) | 0.0234 | 90.7 | 0.10 / 0.10 | -5.29 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.040 | 46.29 | 46.42 | +0.13 | +8.03 | 53.58 | 1.002x | 0 / 0 (+0) | 0.0028 | 99.2 | 0.00 / 0.00 | -5.99 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.149 | 46.29 | 46.81 | +0.52 | +8.42 | 53.19 | 1.010x | 0 / 0 (+0) | 0.0112 | 97.7 | 0.01 / 0.01 | -5.60 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.240 | 46.29 | 47.25 | +0.96 | +8.86 | 52.75 | 1.018x | 0 / 0 (+0) | 0.0204 | 89.1 | 0.10 / 0.10 | -5.16 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.209 | 46.29 | 47.15 | +0.85 | +8.75 | 52.85 | 1.016x | 0 / 0 (+0) | 0.0181 | 87.7 | 0.10 / 0.10 | -5.27 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.032 | 46.73 | 46.83 | +0.10 | +8.44 | 53.17 | 1.002x | 0 / 0 (+0) | 0.0021 | 99.5 | 0.00 / 0.00 | -5.89 |
| D2cK8 | R | 0.001 | 9.99e-04 / 0.185 | 46.73 | 47.36 | +0.63 | +8.97 | 52.64 | 1.012x | 0 / 0 (+0) | 0.0132 | 98.3 | 0.01 / 0.01 | -5.36 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.488 | 46.73 | 48.61 | +1.89 | +10.22 | 51.39 | 1.037x | 0 / 0 (+0) | 0.0390 | 94.2 | 0.11 / 0.11 | -4.10 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.410 | 46.73 | 48.32 | +1.59 | +9.93 | 51.68 | 1.031x | 0 / 0 (+0) | 0.0327 | 93.3 | 0.11 / 0.11 | -4.40 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.032 | 47.03 | 47.13 | +0.09 | +8.73 | 52.87 | 1.002x | 0 / 0 (+0) | 0.0021 | 98.8 | 0.00 / 0.00 | -5.76 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.195 | 47.03 | 47.69 | +0.66 | +9.30 | 52.31 | 1.013x | 0 / 0 (+0) | 0.0139 | 98.2 | 0.01 / 0.01 | -5.19 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.494 | 47.03 | 48.92 | +1.88 | +10.52 | 51.08 | 1.037x | 0 / 0 (+0) | 0.0389 | 94.3 | 0.11 / 0.11 | -3.97 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.411 | 47.03 | 48.59 | +1.56 | +10.20 | 51.41 | 1.030x | 0 / 0 (+0) | 0.0324 | 93.2 | 0.12 / 0.12 | -4.29 |
| D2cK32 | R | 0.0001 | 1.01e-04 / 0.029 | 47.18 | 47.27 | +0.09 | +8.88 | 52.73 | 1.002x | 0 / 0 (+0) | 0.0020 | 99.1 | 0.00 / 0.00 | -5.71 |
| D2cK32 | R | 0.001 | 1.00e-03 / 0.192 | 47.18 | 47.81 | +0.63 | +9.42 | 52.19 | 1.012x | 0 / 0 (+0) | 0.0133 | 98.1 | 0.01 / 0.01 | -5.17 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.495 | 47.18 | 49.05 | +1.88 | +10.66 | 50.95 | 1.037x | 0 / 0 (+0) | 0.0385 | 94.3 | 0.12 / 0.12 | -3.92 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.419 | 47.18 | 48.75 | +1.57 | +10.36 | 51.25 | 1.031x | 0 / 0 (+0) | 0.0326 | 93.3 | 0.12 / 0.12 | -4.23 |
| D2 | R | 0.0001 | 9.94e-05 / 0.031 | 47.21 | 47.31 | +0.10 | +8.92 | 52.69 | 1.002x | 0 / 0 (+0) | 0.0020 | 99.2 | 0.00 / 0.00 | -5.68 |
| D2 | R | 0.001 | 1.00e-03 / 0.192 | 47.21 | 47.85 | +0.64 | +9.46 | 52.15 | 1.012x | 0 / 0 (+0) | 0.0134 | 98.2 | 0.01 / 0.01 | -5.14 |
| D2 | R | 0.01 | 1.00e-02 / 0.496 | 47.21 | 49.08 | +1.87 | +10.69 | 50.92 | 1.037x | 0 / 0 (+0) | 0.0383 | 94.2 | 0.12 / 0.12 | -3.91 |
| D2 | HR | 0.01 | 1.00e-02 / 0.420 | 47.21 | 48.79 | +1.58 | +10.40 | 51.21 | 1.031x | 0 / 0 (+0) | 0.0326 | 93.3 | 0.12 / 0.12 | -4.20 |
| D0 | P4 | t=0.001 | 2.74e-03 / 0.244 | 38.39 | 39.62 | +1.23 | +1.23 | 60.38 | 1.020x | 0 / 0 (+0) | 0.0309 | 98.0 | 0.02 / 0.02 | -8.43 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 46.29 | 56.45 | +10.15 | +18.05 | 43.55 | 1.233x | 0 / 0 (+0) | 0.1938 | 53.8 | 4.87 / 4.87 | +4.03 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 47.21 | 55.41 | +8.21 | +17.02 | 44.59 | 1.184x | 0 / 0 (+0) | 0.1572 | 57.3 | 3.61 / 3.61 | +2.42 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 38.39 | 48.02 | 48.05 |
| D1 | 37.77 | 47.63 | 47.67 |
| D3K4 | 45.55 | 51.95 | 51.96 |
| D3K8 | 46.29 | 52.41 | 52.42 |
| D2cK8 | 46.73 | 52.71 | 52.72 |
| D2cK16 | 47.03 | 52.88 | 52.89 |
| D2cK32 | 47.18 | 52.97 | 52.98 |
| D2 | 47.21 | 52.98 | 52.99 |

### d = 7, p = 1e-3, T1 = 100 us, 2,000,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.97e-05 / 0.020 | 92.42 | 92.43 | +0.01 | +0.01 | 7.57 | 1.002x | 33 / 33 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.31 |
| D0 | R | 0.001 | 1.00e-03 / 0.168 | 92.42 | 92.54 | +0.11 | +0.11 | 7.46 | 1.015x | 33 / 33 (+0) | 0.0012 | 98.8 | 0.00 / 0.00 | -1.21 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 92.42 | 92.92 | +0.50 | +0.50 | 7.08 | 1.071x | 33 / 33 (+0) | 0.0054 | 97.4 | 0.01 / 0.01 | -0.82 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 92.73 | 92.74 | +0.01 | +0.32 | 7.26 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.8 | 0.00 / 0.00 | -1.20 |
| D1 | R | 0.001 | 1.00e-03 / 0.174 | 92.73 | 92.83 | +0.11 | +0.41 | 7.17 | 1.015x | 26 / 27 (+1) | 0.0012 | 98.7 | 0.00 / 0.00 | -1.10 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 92.73 | 93.19 | +0.46 | +0.77 | 6.81 | 1.068x | 26 / 28 (+2) | 0.0049 | 97.3 | 0.01 / 0.01 | -0.75 |
| D3K4 | R | 0.0001 | 9.93e-05 / 0.057 | 92.34 | 92.38 | +0.04 | -0.05 | 7.62 | 1.005x | 28 / 28 (+0) | 0.0004 | 100.0 | 0.00 / 0.00 | -1.31 |
| D3K4 | R | 0.001 | 9.97e-04 / 0.207 | 92.34 | 92.48 | +0.14 | +0.06 | 7.52 | 1.019x | 28 / 28 (+0) | 0.0015 | 99.3 | 0.00 / 0.00 | -1.20 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.669 | 92.34 | 92.87 | +0.53 | +0.45 | 7.13 | 1.075x | 28 / 28 (+0) | 0.0057 | 97.6 | 0.01 / 0.01 | -0.81 |
| D3K4 | HR | 0.01 | 9.99e-03 / 0.662 | 92.34 | 92.87 | +0.53 | +0.44 | 7.13 | 1.074x | 28 / 28 (+0) | 0.0056 | 97.6 | 0.01 / 0.01 | -0.82 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.052 | 92.47 | 92.50 | +0.04 | +0.08 | 7.50 | 1.005x | 31 / 31 (+0) | 0.0004 | 99.7 | 0.00 / 0.00 | -1.27 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.208 | 92.47 | 92.61 | +0.14 | +0.19 | 7.39 | 1.019x | 31 / 31 (+0) | 0.0015 | 98.8 | 0.00 / 0.00 | -1.16 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.673 | 92.47 | 92.99 | +0.52 | +0.57 | 7.01 | 1.074x | 31 / 32 (+1) | 0.0056 | 97.5 | 0.01 / 0.01 | -0.78 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.666 | 92.47 | 92.99 | +0.52 | +0.56 | 7.01 | 1.074x | 31 / 32 (+1) | 0.0055 | 97.5 | 0.01 / 0.01 | -0.79 |
| D2cK8 | R | 0.0001 | 9.96e-05 / 0.022 | 92.67 | 92.69 | +0.01 | +0.26 | 7.31 | 1.002x | 30 / 30 (+0) | 0.0001 | 98.1 | 0.00 / 0.00 | -1.22 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.172 | 92.67 | 92.78 | +0.11 | +0.36 | 7.22 | 1.015x | 30 / 30 (+0) | 0.0012 | 98.7 | 0.00 / 0.00 | -1.12 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.659 | 92.67 | 93.15 | +0.48 | +0.73 | 6.85 | 1.070x | 30 / 30 (+0) | 0.0051 | 97.4 | 0.01 / 0.01 | -0.75 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.650 | 92.67 | 93.15 | +0.47 | +0.72 | 6.85 | 1.069x | 30 / 30 (+0) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.76 |
| D2cK16 | R | 0.0001 | 9.97e-05 / 0.017 | 92.75 | 92.76 | +0.01 | +0.34 | 7.24 | 1.002x | 28 / 28 (+0) | 0.0001 | 99.2 | 0.00 / 0.00 | -1.19 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 92.75 | 92.86 | +0.11 | +0.44 | 7.14 | 1.015x | 28 / 28 (+0) | 0.0011 | 98.8 | 0.00 / 0.00 | -1.10 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.659 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.069x | 28 / 28 (+0) | 0.0050 | 97.4 | 0.01 / 0.01 | -0.74 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.650 | 92.75 | 93.21 | +0.46 | +0.79 | 6.79 | 1.068x | 28 / 28 (+0) | 0.0049 | 97.3 | 0.01 / 0.01 | -0.74 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.021 | 92.75 | 92.76 | +0.01 | +0.34 | 7.24 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.5 | 0.00 / 0.00 | -1.19 |
| D2cK32 | R | 0.001 | 1.00e-03 / 0.184 | 92.75 | 92.87 | +0.11 | +0.44 | 7.13 | 1.016x | 26 / 27 (+1) | 0.0012 | 98.9 | 0.00 / 0.00 | -1.09 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.664 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.070x | 26 / 28 (+2) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.73 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.656 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.069x | 26 / 28 (+2) | 0.0050 | 97.2 | 0.01 / 0.01 | -0.74 |
| D2 | R | 0.0001 | 1.00e-04 / 0.023 | 92.77 | 92.78 | +0.01 | +0.36 | 7.22 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.3 | 0.00 / 0.00 | -1.18 |
| D2 | R | 0.001 | 1.00e-03 / 0.180 | 92.77 | 92.88 | +0.11 | +0.46 | 7.12 | 1.016x | 26 / 27 (+1) | 0.0012 | 98.9 | 0.00 / 0.00 | -1.08 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 92.77 | 93.24 | +0.47 | +0.82 | 6.76 | 1.070x | 26 / 28 (+2) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.72 |
| D2 | HR | 0.01 | 1.00e-02 / 0.655 | 92.77 | 93.23 | +0.46 | +0.81 | 6.77 | 1.068x | 26 / 28 (+2) | 0.0049 | 97.2 | 0.01 / 0.01 | -0.73 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 92.42 | 93.26 | +0.84 | +0.84 | 6.74 | 1.124x | 33 / 36 (+3) | 0.0089 | 87.0 | 0.11 / 0.11 | -0.49 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 92.47 | 93.71 | +1.24 | +1.29 | 6.29 | 1.197x | 31 / 40 (+9) | 0.0132 | 68.7 | 0.38 / 0.38 | -0.06 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 92.77 | 93.77 | +1.00 | +1.34 | 6.23 | 1.160x | 26 / 33 (+7) | 0.0105 | 75.8 | 0.24 / 0.24 | -0.20 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.42 | 93.74 | 93.74 |
| D1 | 92.73 | 93.93 | 93.94 |
| D3K4 | 92.34 | 93.68 | 93.68 |
| D3K8 | 92.47 | 93.76 | 93.77 |
| D2cK8 | 92.67 | 93.90 | 93.91 |
| D2cK16 | 92.75 | 93.95 | 93.96 |
| D2cK32 | 92.75 | 93.95 | 93.96 |
| D2 | 92.77 | 93.96 | 93.97 |

### d = 11, p = 1e-3, T1 = 100 us, 600,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.01e-04 / 0.020 | 70.68 | 70.74 | +0.06 | +0.06 | 29.26 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.2 | 0.00 / 0.00 | -5.12 |
| D0 | R | 0.001 | 1.00e-03 / 0.167 | 70.68 | 71.17 | +0.49 | +0.49 | 28.83 | 1.017x | 0 / 0 (+0) | 0.0068 | 98.9 | 0.01 / 0.01 | -4.70 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 70.68 | 72.85 | +2.17 | +2.17 | 27.15 | 1.080x | 0 / 0 (+0) | 0.0297 | 97.2 | 0.06 / 0.06 | -3.01 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 71.65 | 71.70 | +0.06 | +1.03 | 28.30 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.9 | 0.00 / 0.00 | -4.73 |
| D1 | R | 0.001 | 9.97e-04 / 0.174 | 71.65 | 72.13 | +0.48 | +1.45 | 27.87 | 1.017x | 0 / 0 (+0) | 0.0065 | 98.9 | 0.01 / 0.01 | -4.30 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 71.65 | 73.65 | +2.00 | +2.98 | 26.35 | 1.076x | 0 / 0 (+0) | 0.0271 | 97.2 | 0.06 / 0.06 | -2.78 |
| D3K4 | R | 0.0001 | 9.90e-05 / 0.057 | 70.44 | 70.60 | +0.17 | -0.07 | 29.40 | 1.006x | 0 / 0 (+0) | 0.0024 | 99.4 | 0.00 / 0.00 | -5.11 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.206 | 70.44 | 71.07 | +0.64 | +0.39 | 28.93 | 1.022x | 0 / 0 (+0) | 0.0088 | 99.2 | 0.01 / 0.01 | -4.64 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.668 | 70.44 | 72.75 | +2.32 | +2.08 | 27.25 | 1.085x | 0 / 0 (+0) | 0.0315 | 97.5 | 0.06 / 0.06 | -2.96 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.661 | 70.44 | 72.73 | +2.30 | +2.05 | 27.27 | 1.084x | 0 / 0 (+0) | 0.0312 | 97.4 | 0.06 / 0.06 | -2.98 |
| D3K8 | R | 0.0001 | 9.92e-05 / 0.052 | 70.87 | 71.00 | +0.13 | +0.33 | 29.00 | 1.005x | 0 / 0 (+0) | 0.0019 | 99.6 | 0.00 / 0.00 | -4.94 |
| D3K8 | R | 0.001 | 9.97e-04 / 0.208 | 70.87 | 71.48 | +0.61 | +0.80 | 28.52 | 1.021x | 0 / 0 (+0) | 0.0085 | 99.1 | 0.01 / 0.01 | -4.47 |
| D3K8 | R | 0.01 | 9.99e-03 / 0.672 | 70.87 | 73.09 | +2.22 | +2.41 | 26.91 | 1.083x | 0 / 0 (+0) | 0.0304 | 97.4 | 0.06 / 0.06 | -2.86 |
| D3K8 | HR | 0.01 | 9.99e-03 / 0.665 | 70.87 | 73.06 | +2.19 | +2.38 | 26.94 | 1.081x | 0 / 0 (+0) | 0.0300 | 97.3 | 0.06 / 0.06 | -2.89 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.022 | 71.50 | 71.56 | +0.06 | +0.88 | 28.44 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.1 | 0.00 / 0.00 | -4.79 |
| D2cK8 | R | 0.001 | 9.98e-04 / 0.172 | 71.50 | 71.99 | +0.49 | +1.31 | 28.01 | 1.017x | 0 / 0 (+0) | 0.0067 | 98.8 | 0.01 / 0.01 | -4.35 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.658 | 71.50 | 73.58 | +2.08 | +2.90 | 26.42 | 1.079x | 0 / 0 (+0) | 0.0282 | 97.2 | 0.06 / 0.06 | -2.76 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.649 | 71.50 | 73.55 | +2.05 | +2.87 | 26.45 | 1.077x | 0 / 0 (+0) | 0.0278 | 97.1 | 0.06 / 0.06 | -2.79 |
| D2cK16 | R | 0.0001 | 1.01e-04 / 0.017 | 71.76 | 71.81 | +0.05 | +1.13 | 28.19 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.8 | 0.00 / 0.00 | -4.69 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 71.76 | 72.25 | +0.48 | +1.57 | 27.76 | 1.017x | 0 / 0 (+0) | 0.0066 | 98.9 | 0.00 / 0.00 | -4.25 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.658 | 71.76 | 73.80 | +2.04 | +3.13 | 26.20 | 1.078x | 0 / 0 (+0) | 0.0276 | 97.2 | 0.06 / 0.06 | -2.70 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.649 | 71.76 | 73.77 | +2.01 | +3.10 | 26.23 | 1.077x | 0 / 0 (+0) | 0.0272 | 97.1 | 0.06 / 0.06 | -2.73 |
| D2cK32 | R | 0.0001 | 9.99e-05 / 0.021 | 71.75 | 71.81 | +0.06 | +1.13 | 28.19 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.4 | 0.00 / 0.00 | -4.68 |
| D2cK32 | R | 0.001 | 9.97e-04 / 0.184 | 71.75 | 72.26 | +0.51 | +1.58 | 27.74 | 1.018x | 0 / 0 (+0) | 0.0070 | 98.9 | 0.01 / 0.01 | -4.23 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.663 | 71.75 | 73.81 | +2.06 | +3.13 | 26.19 | 1.079x | 0 / 0 (+0) | 0.0278 | 97.1 | 0.06 / 0.06 | -2.68 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.655 | 71.75 | 73.78 | +2.03 | +3.10 | 26.22 | 1.077x | 0 / 0 (+0) | 0.0274 | 97.2 | 0.06 / 0.06 | -2.71 |
| D2 | R | 0.0001 | 1.01e-04 / 0.023 | 71.80 | 71.86 | +0.06 | +1.19 | 28.14 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.1 | 0.00 / 0.00 | -4.66 |
| D2 | R | 0.001 | 9.98e-04 / 0.180 | 71.80 | 72.30 | +0.49 | +1.62 | 27.70 | 1.018x | 0 / 0 (+0) | 0.0067 | 98.9 | 0.01 / 0.01 | -4.22 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 71.80 | 73.85 | +2.05 | +3.17 | 26.15 | 1.078x | 0 / 0 (+0) | 0.0275 | 97.2 | 0.06 / 0.06 | -2.67 |
| D2 | HR | 0.01 | 1.00e-02 / 0.654 | 71.80 | 73.82 | +2.02 | +3.14 | 26.18 | 1.077x | 0 / 0 (+0) | 0.0271 | 97.2 | 0.06 / 0.06 | -2.70 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 70.68 | 74.26 | +3.58 | +3.58 | 25.74 | 1.139x | 0 / 0 (+0) | 0.0486 | 87.0 | 0.46 / 0.46 | -1.60 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 70.87 | 76.17 | +5.30 | +5.49 | 23.83 | 1.222x | 0 / 0 (+0) | 0.0710 | 68.4 | 1.66 / 1.66 | +0.22 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 71.80 | 76.11 | +4.30 | +5.43 | 23.89 | 1.180x | 0 / 0 (+0) | 0.0573 | 75.4 | 1.04 / 1.04 | -0.41 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 70.68 | 75.84 | 75.86 |
| D1 | 71.65 | 76.41 | 76.43 |
| D3K4 | 70.44 | 75.69 | 75.71 |
| D3K8 | 70.87 | 75.93 | 75.95 |
| D2cK8 | 71.50 | 76.33 | 76.34 |
| D2cK16 | 71.76 | 76.48 | 76.50 |
| D2cK32 | 71.75 | 76.47 | 76.49 |
| D2 | 71.80 | 76.50 | 76.52 |

### d = 15, p = 1e-3, T1 = 100 us, 300,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.94e-05 / 0.020 | 39.50 | 39.59 | +0.09 | +0.09 | 60.41 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.8 | 0.00 / 0.00 | -8.53 |
| D0 | R | 0.001 | 9.99e-04 / 0.168 | 39.50 | 40.32 | +0.82 | +0.82 | 59.68 | 1.014x | 0 / 0 (+0) | 0.0197 | 99.0 | 0.01 / 0.01 | -7.80 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 39.50 | 43.05 | +3.55 | +3.55 | 56.95 | 1.062x | 0 / 0 (+0) | 0.0851 | 97.2 | 0.10 / 0.10 | -5.06 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 40.82 | 40.90 | +0.08 | +1.40 | 59.10 | 1.001x | 0 / 0 (+0) | 0.0020 | 98.8 | 0.00 / 0.00 | -8.06 |
| D1 | R | 0.001 | 1.00e-03 / 0.174 | 40.82 | 41.57 | +0.76 | +2.07 | 58.43 | 1.013x | 0 / 0 (+0) | 0.0186 | 99.0 | 0.01 / 0.01 | -7.38 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 40.82 | 44.22 | +3.40 | +4.71 | 55.78 | 1.061x | 0 / 0 (+0) | 0.0791 | 96.9 | 0.11 / 0.11 | -4.74 |
| D3K4 | R | 0.0001 | 9.97e-05 / 0.057 | 39.11 | 39.37 | +0.26 | -0.13 | 60.63 | 1.004x | 0 / 0 (+0) | 0.0064 | 99.7 | 0.00 / 0.00 | -8.49 |
| D3K4 | R | 0.001 | 9.99e-04 / 0.207 | 39.11 | 40.10 | +0.99 | +0.60 | 59.90 | 1.016x | 0 / 0 (+0) | 0.0248 | 99.2 | 0.01 / 0.01 | -7.76 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.668 | 39.11 | 42.91 | +3.80 | +3.41 | 57.09 | 1.067x | 0 / 0 (+0) | 0.0908 | 97.3 | 0.10 / 0.10 | -4.95 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.662 | 39.11 | 42.87 | +3.76 | +3.37 | 57.13 | 1.066x | 0 / 0 (+0) | 0.0898 | 97.2 | 0.11 / 0.11 | -4.99 |
| D3K8 | R | 0.0001 | 9.99e-05 / 0.052 | 39.78 | 40.01 | +0.23 | +0.51 | 59.99 | 1.004x | 0 / 0 (+0) | 0.0056 | 99.7 | 0.00 / 0.00 | -8.28 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.208 | 39.78 | 40.77 | +0.99 | +1.27 | 59.23 | 1.017x | 0 / 0 (+0) | 0.0242 | 99.1 | 0.01 / 0.01 | -7.52 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.673 | 39.78 | 43.50 | +3.72 | +4.00 | 56.50 | 1.066x | 0 / 0 (+0) | 0.0885 | 97.3 | 0.10 / 0.10 | -4.79 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.666 | 39.78 | 43.45 | +3.67 | +3.94 | 56.55 | 1.065x | 0 / 0 (+0) | 0.0874 | 97.2 | 0.10 / 0.10 | -4.85 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.022 | 40.64 | 40.73 | +0.09 | +1.23 | 59.27 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.5 | 0.00 / 0.00 | -8.13 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.172 | 40.64 | 41.43 | +0.78 | +1.93 | 58.57 | 1.013x | 0 / 0 (+0) | 0.0189 | 98.8 | 0.01 / 0.01 | -7.43 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.659 | 40.64 | 44.17 | +3.52 | +4.66 | 55.83 | 1.063x | 0 / 0 (+0) | 0.0819 | 97.1 | 0.10 / 0.10 | -4.69 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.650 | 40.64 | 44.10 | +3.46 | +4.60 | 55.90 | 1.062x | 0 / 0 (+0) | 0.0807 | 97.1 | 0.10 / 0.10 | -4.75 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.017 | 41.02 | 41.09 | +0.07 | +1.59 | 58.91 | 1.001x | 0 / 0 (+0) | 0.0016 | 98.4 | 0.00 / 0.00 | -7.99 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 41.02 | 41.78 | +0.76 | +2.28 | 58.22 | 1.013x | 0 / 0 (+0) | 0.0181 | 98.8 | 0.01 / 0.01 | -7.31 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.658 | 41.02 | 44.48 | +3.47 | +4.98 | 55.52 | 1.062x | 0 / 0 (+0) | 0.0801 | 97.0 | 0.11 / 0.11 | -4.60 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.650 | 41.02 | 44.43 | +3.42 | +4.93 | 55.57 | 1.061x | 0 / 0 (+0) | 0.0788 | 97.0 | 0.11 / 0.11 | -4.65 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.022 | 40.98 | 41.06 | +0.08 | +1.55 | 58.94 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.9 | 0.00 / 0.00 | -7.98 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.184 | 40.98 | 41.77 | +0.80 | +2.27 | 58.23 | 1.014x | 0 / 0 (+0) | 0.0196 | 99.0 | 0.01 / 0.01 | -7.26 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.663 | 40.98 | 44.46 | +3.49 | +4.96 | 55.54 | 1.063x | 0 / 0 (+0) | 0.0808 | 97.0 | 0.11 / 0.11 | -4.57 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.655 | 40.98 | 44.41 | +3.44 | +4.91 | 55.59 | 1.062x | 0 / 0 (+0) | 0.0797 | 96.9 | 0.11 / 0.11 | -4.62 |
| D2 | R | 0.0001 | 1.00e-04 / 0.023 | 41.05 | 41.14 | +0.09 | +1.64 | 58.86 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.2 | 0.00 / 0.00 | -7.94 |
| D2 | R | 0.001 | 1.00e-03 / 0.180 | 41.05 | 41.83 | +0.78 | +2.33 | 58.17 | 1.013x | 0 / 0 (+0) | 0.0189 | 99.0 | 0.01 / 0.01 | -7.25 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 41.05 | 44.53 | +3.48 | +5.03 | 55.47 | 1.063x | 0 / 0 (+0) | 0.0803 | 97.0 | 0.11 / 0.11 | -4.55 |
| D2 | HR | 0.01 | 1.00e-02 / 0.655 | 41.05 | 44.47 | +3.42 | +4.97 | 55.53 | 1.062x | 0 / 0 (+0) | 0.0791 | 97.0 | 0.11 / 0.11 | -4.60 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 39.50 | 45.60 | +6.09 | +6.09 | 54.40 | 1.112x | 0 / 0 (+0) | 0.1413 | 86.5 | 0.85 / 0.85 | -2.52 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 39.78 | 48.97 | +9.20 | +9.47 | 51.03 | 1.180x | 0 / 0 (+0) | 0.2052 | 68.6 | 3.04 / 3.04 | +0.68 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 41.05 | 48.60 | +7.55 | +9.10 | 51.40 | 1.147x | 0 / 0 (+0) | 0.1665 | 75.5 | 1.94 / 1.94 | -0.47 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 39.50 | 48.09 | 48.12 |
| D1 | 40.82 | 48.93 | 48.95 |
| D3K4 | 39.11 | 47.83 | 47.86 |
| D3K8 | 39.78 | 48.26 | 48.29 |
| D2cK8 | 40.64 | 48.83 | 48.86 |
| D2cK16 | 41.02 | 49.06 | 49.08 |
| D2cK32 | 40.98 | 49.01 | 49.03 |
| D2 | 41.05 | 49.05 | 49.07 |

### Table for the brief: best matched FPR, T1 = 50 us `[trace T1=50, Dk, FPR=best]`

Best matched FPR = the FPR in {1e-4, 1e-3, 1e-2} (rule R) with the highest d = 11 coverage among those with true-rescue fraction >= 90% (pre-registered).

| disc | best FPR | d=7 coverage % (gain) | d=7 traffic | d=11 coverage % (gain) | d=11 traffic | d=15 coverage % (gain) | d=15 traffic |
|---|---|---|---|---|---|---|---|
| D0 | 0.01 | 92.38 -> 92.82 (+0.44 pp, true 97%) | 1.061x | 70.55 -> 72.41 (+1.86 pp, true 97%) | 1.067x | 39.30 -> 42.33 (+3.03 pp, true 97%) | 1.053x |
| D3K8 | 0.01 | 92.54 -> 92.98 (+0.44 pp, true 97%) | 1.063x | 71.06 -> 73.01 (+1.95 pp, true 97%) | 1.072x | 40.06 -> 43.25 (+3.19 pp, true 97%) | 1.056x |
| D2 | 0.01 | 92.77 -> 93.20 (+0.43 pp, true 97%) | 1.063x | 71.80 -> 73.68 (+1.88 pp, true 97%) | 1.071x | 41.12 -> 44.23 (+3.11 pp, true 97%) | 1.056x |

## B4x. Supplementary (not in the brief's grid, not pre-registered): larger matched FPRs, T1 = 50 us

Same samples as B4 (same seeds). Rule R at matched FPR above the brief's grid, to connect FPR = 1e-2 with the phase-4 operating points (FPR 7% to 49%). `[trace T1=50, Dk, FPR=y]`

| d | disc | FPR | TPR in context | upstream cov % | coverage % | gain (pp) | traffic reduction | true rescues | new wrong windows | above oracle (pp, unrestr.) | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | D0 | 0.03 | 0.704 | 92.38 | 92.97 | +0.59 | 1.084x | 93.1% | 0 (0.0/M) | 0.04 | -0.77 |
| 7 | D0 | 0.1 | 0.807 | 92.38 | 93.18 | +0.80 | 1.117x | 83.8% | 4 (2.0/M) | 0.13 | -0.56 |
| 7 | D0 | 0.3 | 0.898 | 92.38 | 93.55 | +1.17 | 1.181x | 69.6% | 9 (4.5/M) | 0.35 | -0.19 |
| 7 | D3K8 | 0.03 | 0.712 | 92.54 | 93.11 | +0.57 | 1.083x | 93.1% | 0 (0.0/M) | 0.04 | -0.71 |
| 7 | D3K8 | 0.1 | 0.817 | 92.54 | 93.31 | +0.77 | 1.115x | 83.4% | 3 (1.5/M) | 0.13 | -0.51 |
| 7 | D3K8 | 0.3 | 0.932 | 92.54 | 93.70 | +1.17 | 1.185x | 69.3% | 9 (4.5/M) | 0.35 | -0.12 |
| 7 | D2cK8 | 0.03 | 0.766 | 92.68 | 93.28 | +0.60 | 1.089x | 93.4% | 0 (0.0/M) | 0.04 | -0.64 |
| 7 | D2cK8 | 0.1 | 0.886 | 92.68 | 93.49 | +0.81 | 1.125x | 84.4% | 2 (1.0/M) | 0.12 | -0.43 |
| 7 | D2cK8 | 0.3 | 0.968 | 92.68 | 93.85 | +1.17 | 1.191x | 70.0% | 5 (2.5/M) | 0.34 | -0.07 |
| 7 | D2 | 0.03 | 0.771 | 92.77 | 93.36 | +0.59 | 1.088x | 93.2% | 0 (0.0/M) | 0.04 | -0.62 |
| 7 | D2 | 0.1 | 0.889 | 92.77 | 93.57 | +0.79 | 1.123x | 84.0% | 2 (1.0/M) | 0.12 | -0.41 |
| 7 | D2 | 0.3 | 0.968 | 92.77 | 93.92 | +1.15 | 1.189x | 69.3% | 9 (4.5/M) | 0.34 | -0.05 |
| 11 | D0 | 0.03 | 0.705 | 70.55 | 73.08 | +2.54 | 1.094x | 93.2% | 0 (0.0/M) | 0.16 | -2.77 |
| 11 | D0 | 0.1 | 0.808 | 70.55 | 73.98 | +3.43 | 1.132x | 83.6% | 0 (0.0/M) | 0.55 | -1.87 |
| 11 | D0 | 0.3 | 0.899 | 70.55 | 75.52 | +4.98 | 1.203x | 69.6% | 0 (0.0/M) | 1.50 | -0.32 |
| 11 | D3K8 | 0.03 | 0.712 | 71.06 | 73.56 | +2.50 | 1.095x | 93.0% | 0 (0.0/M) | 0.17 | -2.57 |
| 11 | D3K8 | 0.1 | 0.818 | 71.06 | 74.43 | +3.37 | 1.132x | 83.4% | 0 (0.0/M) | 0.55 | -1.70 |
| 11 | D3K8 | 0.3 | 0.932 | 71.06 | 76.10 | +5.04 | 1.211x | 69.3% | 0 (0.0/M) | 1.54 | -0.03 |
| 11 | D2cK8 | 0.03 | 0.766 | 71.51 | 74.12 | +2.61 | 1.101x | 93.2% | 0 (0.0/M) | 0.17 | -2.29 |
| 11 | D2cK8 | 0.1 | 0.886 | 71.51 | 75.06 | +3.55 | 1.142x | 83.9% | 0 (0.0/M) | 0.57 | -1.35 |
| 11 | D2cK8 | 0.3 | 0.968 | 71.51 | 76.60 | +5.09 | 1.217x | 69.8% | 0 (0.0/M) | 1.53 | +0.19 |
| 11 | D2 | 0.03 | 0.771 | 71.80 | 74.37 | +2.57 | 1.100x | 93.2% | 0 (0.0/M) | 0.17 | -2.20 |
| 11 | D2 | 0.1 | 0.889 | 71.80 | 75.28 | +3.48 | 1.141x | 83.7% | 0 (0.0/M) | 0.56 | -1.29 |
| 11 | D2 | 0.3 | 0.968 | 71.80 | 76.82 | +5.03 | 1.217x | 69.1% | 0 (0.0/M) | 1.55 | +0.25 |
| 15 | D0 | 0.03 | 0.704 | 39.30 | 43.45 | +4.16 | 1.073x | 93.4% | 0 (0.0/M) | 0.28 | -4.56 |
| 15 | D0 | 0.1 | 0.807 | 39.30 | 44.97 | +5.67 | 1.103x | 84.1% | 0 (0.0/M) | 0.93 | -3.04 |
| 15 | D0 | 0.3 | 0.898 | 39.30 | 47.79 | +8.49 | 1.163x | 69.6% | 0 (0.0/M) | 2.70 | -0.22 |
| 15 | D3K8 | 0.03 | 0.712 | 40.06 | 44.18 | +4.12 | 1.074x | 93.2% | 0 (0.0/M) | 0.29 | -4.24 |
| 15 | D3K8 | 0.1 | 0.818 | 40.06 | 45.69 | +5.63 | 1.104x | 83.6% | 0 (0.0/M) | 0.95 | -2.73 |
| 15 | D3K8 | 0.3 | 0.931 | 40.06 | 48.73 | +8.67 | 1.169x | 69.3% | 0 (0.0/M) | 2.80 | +0.31 |
| 15 | D2cK8 | 0.03 | 0.766 | 40.69 | 45.09 | +4.39 | 1.080x | 93.5% | 0 (0.0/M) | 0.30 | -3.77 |
| 15 | D2cK8 | 0.1 | 0.886 | 40.69 | 46.71 | +6.02 | 1.113x | 84.2% | 0 (0.0/M) | 0.99 | -2.14 |
| 15 | D2cK8 | 0.3 | 0.968 | 40.69 | 49.53 | +8.83 | 1.175x | 69.6% | 0 (0.0/M) | 2.82 | +0.67 |
| 15 | D2 | 0.03 | 0.771 | 41.12 | 45.45 | +4.33 | 1.079x | 93.4% | 0 (0.0/M) | 0.30 | -3.65 |
| 15 | D2 | 0.1 | 0.888 | 41.12 | 47.04 | +5.93 | 1.112x | 84.0% | 0 (0.0/M) | 0.99 | -2.05 |
| 15 | D2 | 0.3 | 0.968 | 41.12 | 49.85 | +8.73 | 1.174x | 69.0% | 0 (0.0/M) | 2.86 | +0.76 |

## B5. Safety at matched false-alarm rate (d = 11, p = 1e-3, T1 = 50 us)

20,000,000 shots, 72 min. Paired samples. Stage R only acts on windows upstream forwards, so "lost" wrong windows against the same discriminator's upstream are zero by construction; the discordant pair against D0 upstream is given as well. "Upper 95%" = one-sided Poisson bound on the rate of new wrong windows per shot. "Sign p" = one-sided exact test of new > lost (resolved from zero if < 0.05). The last two columns compare with the slow decoder (MWPM) on the same windows: rescued windows that R got wrong and MWPM would have got right, and rescued windows that MWPM would have got wrong.

`[trace T1=50, Dk, FPR=best]`

| disc | FPR | upstream cov % | coverage % | upstream wrong | wrong with R | new / lost vs own upstream | upper 95% (per shot) | sign p | new / lost vs D0 upstream | windows rescued | true rescues | R wrong, MWPM right | rescued, MWPM wrong |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.01 | 70.562 | 72.424 | 1 | 1 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 0 | 372,446 | 97.0% | 0 | 0 |
| D3K8 | 0.01 | 71.067 | 72.985 | 0 | 0 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 1 | 383,614 | 97.0% | 0 | 0 |
| D2 | 0.01 | 71.836 | 73.683 | 0 | 0 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 1 | 369,346 | 96.9% | 0 | 0 |

Selection (from B4, d = 11): D0: FPR 0.01; D3K8: FPR 0.01; D2: FPR 0.01.

## B6. Device-calibrated point `[device]` (readout 1.2% at T1 = 23 us; circuit noise SI1000, p = 1e-3)

### d = 7, 4,000,000 shots `[device, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain (pp) | upstream wrong | new wrong windows | upper 95% | resolved from zero | true rescues | R wrong, MWPM right |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 1e-05 | 9.94e-06 / 0.001 | 85.474 | 85.475 | +0.002 | 245 | 0 (0.0/M) | 0.7/M | no | 98.7% | 0 |
| D0 | R | 3e-05 | 2.99e-05 / 0.003 | 85.474 | 85.478 | +0.004 | 245 | 0 (0.0/M) | 0.7/M | no | 99.4% | 0 |
| D0 | R | 0.0001 | 9.99e-05 / 0.009 | 85.474 | 85.486 | +0.012 | 245 | 0 (0.0/M) | 0.7/M | no | 99.3% | 0 |
| D0 | R | 0.0003 | 3.01e-04 / 0.024 | 85.474 | 85.510 | +0.036 | 245 | 0 (0.0/M) | 0.7/M | no | 98.9% | 0 |
| D0 | R | 0.001 | 1.00e-03 / 0.075 | 85.474 | 85.592 | +0.119 | 245 | 0 (0.0/M) | 0.7/M | no | 98.6% | 0 |
| D0 | R | 0.003 | 3.00e-03 / 0.194 | 85.474 | 85.798 | +0.325 | 245 | 3 (0.8/M) | 1.9/M | no | 98.6% | 2 |
| D0 | R | 0.01 | 1.00e-02 / 0.419 | 85.474 | 86.272 | +0.798 | 245 | 9 (2.2/M) | 3.9/M | yes | 98.1% | 6 |
| D0 | R | 0.03 | 3.00e-02 / 0.635 | 85.474 | 86.843 | +1.370 | 245 | 17 (4.2/M) | 6.4/M | yes | 96.6% | 11 |
| D3K8 | R | 1e-05 | 9.91e-06 / 0.001 | 86.088 | 86.090 | +0.002 | 240 | 0 (0.0/M) | 0.7/M | no | 100.0% | 0 |
| D3K8 | R | 3e-05 | 3.00e-05 / 0.003 | 86.088 | 86.092 | +0.004 | 240 | 0 (0.0/M) | 0.7/M | no | 99.4% | 0 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.009 | 86.088 | 86.101 | +0.013 | 240 | 0 (0.0/M) | 0.7/M | no | 99.7% | 0 |
| D3K8 | R | 0.0003 | 3.00e-04 / 0.026 | 86.088 | 86.124 | +0.037 | 240 | 0 (0.0/M) | 0.7/M | no | 99.0% | 0 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.079 | 86.088 | 86.206 | +0.118 | 240 | 2 (0.5/M) | 1.6/M | no | 99.0% | 2 |
| D3K8 | R | 0.003 | 3.00e-03 / 0.202 | 86.088 | 86.411 | +0.323 | 240 | 4 (1.0/M) | 2.3/M | no | 98.7% | 4 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.431 | 86.088 | 86.874 | +0.786 | 240 | 10 (2.5/M) | 4.2/M | yes | 98.2% | 8 |
| D3K8 | R | 0.03 | 3.00e-02 / 0.637 | 86.088 | 87.396 | +1.308 | 240 | 18 (4.5/M) | 6.7/M | yes | 96.5% | 15 |
| D2 | R | 1e-05 | 9.72e-06 / 0.001 | 86.488 | 86.489 | +0.001 | 222 | 0 (0.0/M) | 0.7/M | no | 97.6% | 0 |
| D2 | R | 3e-05 | 2.99e-05 / 0.003 | 86.488 | 86.492 | +0.005 | 222 | 0 (0.0/M) | 0.7/M | no | 98.1% | 0 |
| D2 | R | 0.0001 | 1.00e-04 / 0.009 | 86.488 | 86.500 | +0.013 | 222 | 0 (0.0/M) | 0.7/M | no | 97.7% | 0 |
| D2 | R | 0.0003 | 2.99e-04 / 0.025 | 86.488 | 86.525 | +0.038 | 222 | 1 (0.2/M) | 1.2/M | no | 98.3% | 0 |
| D2 | R | 0.001 | 1.00e-03 / 0.078 | 86.488 | 86.604 | +0.116 | 222 | 1 (0.2/M) | 1.2/M | no | 98.5% | 0 |
| D2 | R | 0.003 | 3.00e-03 / 0.204 | 86.488 | 86.807 | +0.319 | 222 | 2 (0.5/M) | 1.6/M | no | 98.5% | 1 |
| D2 | R | 0.01 | 1.00e-02 / 0.444 | 86.488 | 87.279 | +0.792 | 222 | 7 (1.8/M) | 3.3/M | yes | 98.1% | 5 |
| D2 | R | 0.03 | 3.00e-02 / 0.677 | 86.488 | 87.848 | +1.360 | 222 | 12 (3.0/M) | 4.9/M | yes | 96.7% | 10 |
| D0 | P4 | t=0.001 | 1.56e-01 / 0.835 | 85.474 | 87.676 | +2.203 | 245 | 34 (8.5/M) | 11.3/M | yes | 89.4% | 25 |
| D3K8 | P4 | t=0.001 | 5.90e-01 / 0.998 | 86.088 | 89.437 | +3.350 | 240 | 68 (17.0/M) | 20.8/M | yes | 78.0% | 46 |
| D2 | P4 | t=0.001 | 5.26e-01 / 0.994 | 86.488 | 89.624 | +3.137 | 222 | 68 (17.0/M) | 20.8/M | yes | 78.8% | 45 |

### d = 11, 1,000,000 shots `[device, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain (pp) | upstream wrong | new wrong windows | upper 95% | resolved from zero | true rescues | R wrong, MWPM right |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 1e-05 | 9.83e-06 / 0.001 | 51.732 | 51.735 | +0.003 | 1 | 0 (0.0/M) | 3.0/M | no | 100.0% | 0 |
| D0 | R | 3e-05 | 3.00e-05 / 0.003 | 51.732 | 51.745 | +0.013 | 1 | 0 (0.0/M) | 3.0/M | no | 99.2% | 0 |
| D0 | R | 0.0001 | 1.00e-04 / 0.009 | 51.732 | 51.777 | +0.045 | 1 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D0 | R | 0.0003 | 3.00e-04 / 0.024 | 51.732 | 51.853 | +0.121 | 1 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D0 | R | 0.001 | 1.00e-03 / 0.075 | 51.732 | 52.115 | +0.383 | 1 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D0 | R | 0.003 | 3.00e-03 / 0.194 | 51.732 | 52.790 | +1.058 | 1 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D0 | R | 0.01 | 1.00e-02 / 0.419 | 51.732 | 54.340 | +2.607 | 1 | 0 (0.0/M) | 3.0/M | no | 98.1% | 0 |
| D0 | R | 0.03 | 3.00e-02 / 0.635 | 51.732 | 56.230 | +4.498 | 1 | 0 (0.0/M) | 3.0/M | no | 96.7% | 0 |
| D3K8 | R | 1e-05 | 9.80e-06 / 0.001 | 53.323 | 53.328 | +0.005 | 0 | 0 (0.0/M) | 3.0/M | no | 99.1% | 0 |
| D3K8 | R | 3e-05 | 3.00e-05 / 0.003 | 53.323 | 53.335 | +0.012 | 0 | 0 (0.0/M) | 3.0/M | no | 97.7% | 0 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.009 | 53.323 | 53.364 | +0.041 | 0 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D3K8 | R | 0.0003 | 3.00e-04 / 0.026 | 53.323 | 53.444 | +0.121 | 0 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.079 | 53.323 | 53.727 | +0.404 | 0 | 0 (0.0/M) | 3.0/M | no | 98.9% | 0 |
| D3K8 | R | 0.003 | 3.00e-03 / 0.202 | 53.323 | 54.415 | +1.093 | 0 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D3K8 | R | 0.01 | 9.99e-03 / 0.431 | 53.323 | 55.931 | +2.608 | 0 | 0 (0.0/M) | 3.0/M | no | 98.1% | 0 |
| D3K8 | R | 0.03 | 3.00e-02 / 0.638 | 53.323 | 57.662 | +4.339 | 0 | 0 (0.0/M) | 3.0/M | no | 96.7% | 0 |
| D2 | R | 1e-05 | 9.81e-06 / 0.001 | 54.241 | 54.245 | +0.004 | 0 | 0 (0.0/M) | 3.0/M | no | 98.5% | 0 |
| D2 | R | 3e-05 | 2.99e-05 / 0.003 | 54.241 | 54.256 | +0.014 | 0 | 0 (0.0/M) | 3.0/M | no | 98.9% | 0 |
| D2 | R | 0.0001 | 1.00e-04 / 0.009 | 54.241 | 54.284 | +0.043 | 0 | 0 (0.0/M) | 3.0/M | no | 99.4% | 0 |
| D2 | R | 0.0003 | 3.00e-04 / 0.026 | 54.241 | 54.369 | +0.128 | 0 | 0 (0.0/M) | 3.0/M | no | 99.0% | 0 |
| D2 | R | 0.001 | 1.00e-03 / 0.078 | 54.241 | 54.635 | +0.394 | 0 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D2 | R | 0.003 | 3.00e-03 / 0.204 | 54.241 | 55.330 | +1.089 | 0 | 0 (0.0/M) | 3.0/M | no | 98.6% | 0 |
| D2 | R | 0.01 | 9.99e-03 / 0.444 | 54.241 | 56.917 | +2.675 | 0 | 0 (0.0/M) | 3.0/M | no | 98.2% | 0 |
| D2 | R | 0.03 | 3.00e-02 / 0.677 | 54.241 | 58.869 | +4.628 | 0 | 0 (0.0/M) | 3.0/M | no | 96.8% | 0 |
| D0 | P4 | t=0.001 | 1.56e-01 / 0.835 | 51.732 | 59.028 | +7.296 | 1 | 0 (0.0/M) | 3.0/M | no | 89.9% | 0 |
| D3K8 | P4 | t=0.001 | 5.90e-01 / 0.998 | 53.323 | 64.712 | +11.389 | 0 | 1 (1.0/M) | 4.7/M | no | 78.8% | 1 |
| D2 | P4 | t=0.001 | 5.26e-01 / 0.994 | 54.241 | 65.066 | +10.825 | 0 | 1 (1.0/M) | 4.7/M | no | 79.4% | 1 |
