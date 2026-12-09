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
