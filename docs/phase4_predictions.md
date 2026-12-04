# Phase 4 pre-registration: time-resolved readout

Written 2026-12-03, before `run_phase4.sh` was launched. It is committed in its own commit before the experiments start. **The predictions below are not revised after results come in.** The final assessment in RESULTS.md compares the results against this file.

## What had been seen before writing this

Being explicit about this, because some of the numbers below are close to measurements rather than blind guesses:

- **Development trace statistics** (2^17 traces per state, not the E0 libraries) at (p, T1) = (1e-3, 50 us), (1e-3, 20 us), (5e-4, 50 us), (1e-3, inf). These gave:
  - D0 effective f_hard of about 0.23, 0.75 and 0.53 at the three finite-T1 points;
  - D2 0.04-0.075;
  - D3K8 0.03-0.055;
  - decay shares 0.39, 0.99 and 0.75.
  **The f_hard and decay-share predictions are therefore essentially seen, not blind.** They are listed so the full-scale numbers can confirm them.
- **QEC smoke runs** at d = 5 only (20k shots; T1 = 50 us and inf at p = 1e-3, plus the device library). Nothing at d >= 7 had been run.
- **Boxcar calibration** (analytic, below).

## Modeling decisions fixed before launch

1. **Calibration.** s/sigma is chosen so that the boxcar, threshold-0 assignment error, averaged over both states, equals 5p. Analytic values:

   | p | T1 (us) | feasible | s/sigma | P(err\|0) | P(err\|1) | decay floor |
   |---|---|---|---|---|---|---|
   | 1e-3 | 20 | yes (barely) | 0.396 | 0.006% | 0.994% | 0.494% |
   | 1e-3 | 50 | yes | 0.283 | 0.303% | 0.697% | 0.198% |
   | 1e-3 | 100 | yes | 0.274 | 0.402% | 0.598% | 0.099% |
   | 1e-3 | 200 | yes | 0.270 | 0.451% | 0.549% | 0.050% |
   | 5e-4 | 20 | **no** | 0.290 (fallback) | 0.250% | 1.233% | 0.494% |
   | 5e-4 | 50 | yes | 0.339 | 0.052% | 0.448% | 0.198% |
   | 5e-4 | 100 | yes | 0.306 | 0.151% | 0.349% | 0.099% |
   | 5e-4 | 200 | yes | 0.297 | 0.201% | 0.299% | 0.050% |

   **Infeasible-point rule.** At p = 5e-4, T1 = 20 us, the decay floor (0.494%) exceeds 5p = 0.25%. That point uses the SNR calibrated at T1 = inf (the same amplifier chain, with decay added on top). Its total boxcar error is 0.741%, about 3x the SI1000 value, and it is reported as such. Device variant: s/sigma = 0.250 for 1.2% at T1 = 23 us.
2. **Pauli frame.** The default is `frame="random"`, a steady-state random Z frame, so X-ancilla readouts are about 50% |1>. With Stim's fresh record (`frame="fresh"`) X-ancillas read |1> only 3-5% of the time in a d-round window, and decay would barely act. `fresh` is run once as a sensitivity point (E2, d = 11, p = 1e-3, T1 = 50 us).
3. **D2** is the exact Bayesian posterior: the forward-backward sum over the (state, time since transition) chain, which with at most one transition is a sum over N + 2 paths. The plain two-state forward-backward recursion (D2f) is evaluated in E0 only.
4. **Herald threshold rule** (D2 and D3): the smallest threshold whose false-alarm rate on no-transition calibration traces is <= 1e-3.
5. **D3 confidence** is a 256-bin lookup table on (herald, margin), with a bin edge forced at 0. It is fitted on the held-out calibration set. D0 and D1 keep the no-decay Gaussian likelihood ratio, as specified.
6. **Best trace discriminator** (used to report E3 and E4; E3 and E4 run all four anyway): among D1, D2 and D3K8, the one with the highest R(0.001) coverage at d = 11, p = 1e-3, T1 = 50 us in E2. It must also satisfy: R's new wrong windows vs its own upstream <= D0-R's + 2. Ties within 0.1 pp go to the cheaper discriminator (E5 operations per sample).
7. **Resolution floor.** A coverage difference between two configurations is reported as resolved only if its paired McNemar |z| >= 2 (gains and losses counted on identical shots). A new-wrong-window excess counts as resolved only if the Poisson 95% lower bound on the paired excess is > 0.

## Predictions

**P1. Decay-limited share of misreads at T1 = 50 us, D0** (E0, per-state average):
- p = 1e-3: 0.39 (range 0.36-0.42).
- p = 5e-4: 0.75 (range 0.71-0.79).
- In the QEC context with the random frame, the X-ancilla share equals the E0 value within 0.03.
- With the fresh frame it drops to 0.04-0.10.

f_hard as a function of T1/T_RO (D0, p = 1e-3): about 0.75 at T1/T_RO = 48 (20 us), 0.23 at 119 (50 us), and 0.10-0.15 at 238 (100 us). At 476 (200 us) it is 0.05-0.08, and at T1 = inf it is 0.01. It falls roughly like the decay share times about 0.6.

**P2. Effective f_hard** (fraction of misreads with conf <= 0.001), E0, T1 = 50 us:

| | p = 1e-3 | p = 5e-4 |
|---|---|---|
| D0 | 0.23 (0.20-0.26) | 0.53 (0.48-0.58) |
| D2 | 0.04 (0.02-0.07) | 0.07 (0.04-0.10) |
| D3K8 | 0.03 (0.01-0.06) | 0.05 (0.03-0.08) |

- **Structural prediction.** For any calibrated confidence, f_hard <= t P(conf <= t) / misread rate <= 0.2 at p = 1e-3. D2 and D3 respect this bound and D0 does not, because D0's no-decay likelihood ratio is miscalibrated.
- **The price of calibration.** The veto pass rate on correct readouts, P(conf > t | correct), rises from about 0.07 (D0) to about 0.29 (D2) and 0.45 (D3K8) at p = 1e-3, T1 = 50 us. A confident-looking |0> could be an early-decayed |1>, so a calibrated confidence cannot drop below about P(early decay) ~ 1e-3.
- **Misread rate.** D2 cuts it relative to D0 by about 10% at T1 = 50 us and by about 45% at T1 = 20 us (p = 1e-3).

**P3. R's coverage gain at d = 15, p = 1e-3, T1 = 50 us** (E2). Gain = R coverage minus D0-upstream coverage, both on the same shots.
- D0-upstream coverage: 39.7% +- 1.5 pp, the same as phase 3's DEM value, because the total misread rate is the same.
- T1 = inf control, D0: R gain +6.5 pp (range 4.5-8.5). This is below phase 3's +10.3 pp `[syn f=0]` because only genuine readout errors (5p of the ~8p time-like mechanisms) carry a confidence signal in this pipeline.
- T1 = 50 us, D0: +5.0 pp (range 3.5-6.5).
- T1 = 50 us, best trace discriminator (expected: D2): +7.0 pp (range 5.0-9.0). That is about 1 pp from fewer misreads alone (its upstream) plus R.
- Recovery fraction = (gain_best - gain_D0) / (gain_D0,inf - gain_D0) at T1 = 50 us: >= 0.5, possibly above 1.
- At T1 = 20 us, p = 1e-3, D2's upstream alone beats D0 upstream by >= 2 pp, because its misread rate is about half.
- Rescue true fraction: about 0.85 for D0-R and 0.65-0.80 for D2-R and D3-R (more permissive veto).

**P4. HeraldRescue vs R.** HeraldRescue does **not** beat R meaningfully: the coverage difference is < 0.3 pp and unresolved (McNemar |z| < 2) for D2 and D3K8 at every d = 11 and 15 point. Reasons:
- D2's herald fires mostly on late decays that D2 already reads correctly. Herald precision for "this readout is misread" is predicted at < 0.3.
- D2's confidence already flags the ambiguous early decays.
- If HR adds coverage anywhere, it does so at T1 = 20 us with D3K8.

**P5. New wrong windows at d = 11** (E3, 20M shots, p = 1e-3, T1 = 50 us; paired vs the same discriminator's upstream):
- D0-R adds 0-2.
- D2-R and D3K8-R add 0-5. Their veto is permissive, but R still requires an exact R1-R5 shape.
- No configuration produces a resolved excess, under the rule in item 7.
- HR adds at most R's count + 3.
- Upstream with D2 hard bits makes no more wrong windows than D0 upstream (fewer misreads).
- In E2's 300k-shot d = 11 points, every configuration shows 0-1 new wrong windows.

**P6. Device point (E4, d = 7 and 11).**
- Upstream coverage falls substantially relative to the SI1000 readout (1.2% vs 0.5% readout error): about -3 pp at d = 7 and -10 pp at d = 11 (D0).
- The best trace discriminator recovers 1-3 pp of upstream coverage at d = 11.
- R's gain is larger than at the SI1000 point, because there are more misreads to rescue.

**P7. Gamma_up sensitivity** (E0, p = 1e-3, T1 = 50 us, Gamma_up = 1/(5 ms) and 1/(1 ms)): misread rate, decay share and f_hard each change by < 0.02 (absolute), because T_RO Gamma_up < 5e-4.

## Decision rule for the headline question

"A trace-aware discriminator recovers stage R's decay-limited coverage" is **supported** at a given T1 if, at d = 15 and p = 1e-3, both of these hold:
- the best trace discriminator's R gain exceeds D0's R gain by a resolved margin (McNemar |z| >= 2) and by >= 50% of the D0 loss relative to T1 = inf;
- E3 shows no resolved new-wrong-window excess for that discriminator.

It is **partially supported** if the gain is resolved but recovers < 50% of the loss, and **not supported** otherwise. Every conclusion states the T1 range it holds for.
