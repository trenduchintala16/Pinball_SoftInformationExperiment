# Phase 9b brief: does the simulated soft gain match the device once readout error matches?

**Bottom line: no. Verdict stands.** Raising the simulated readout error from 0.5% to the device's 5% does not
lift the simulated soft gain at f_hard 0.85 toward the device's 8.8%. It stays under 1% and is not resolved from
zero: 0.3% [-0.1, 0.8] at distance 5 and 0.8% [0.0, 1.7] at distance 7. The gain falls as readout error rises, at
every f_hard. But the row the rule points at is harsher than the device for two reasons that are not about
readout error (see "Unexpected"); with the device's measured f_hard matched instead, the same simulation gives
6% to 8%.

Terms: *soft gain* = logical errors removed by letting the decoder trust borderline readouts less, as a share
of hard decoding's errors on the same shots. *f_hard* (held exactly as in phase 9) = the model setting for the
share of misreads drawn as confident values; the phase 9 "0.85" row is setting 0.85. *Measured f_hard* = share of
misreads left unflagged when the 1% least confident correct readouts are flagged (false-alarm rate 1%, as in
phase 9); it was 0.88 for that row. *d* = code distance. *n.r.* = not resolved from zero. Brackets are 95%
intervals from a paired bootstrap over shots.

**Simulated soft gain, full precision** (surface code, every readout misread at the stated rate, all else as
phase 9; 3,000 or more hard-decoding errors per cell except d = 7 at 0.5% and 1%, which hit the 12-minute
deadline at 243 and 689):

| readout error | d = 5, f 0 | d = 5, f 0.5 | d = 5, f 0.85 | d = 7, f 0 | d = 7, f 0.5 | d = 7, f 0.85 |
|---|---|---|---|---|---|---|
| 0.5% | 14.9% [12.9, 16.9] | 5.6% [4.1, 7.0] | 1.5% [0.6, 2.4] | 21.8% [14.1, 29.3] | 9.1% [3.0, 14.9] | 4.1% [0.4, 7.9] |
| 1% | 15.9% [13.9, 17.9] | 6.4% [5.0, 7.9] | 1.2% [0.3, 2.0] | 22.6% [18.2, 27.0] | 8.7% [5.4, 12.1] | 0.7% [-1.6, 3.0] n.r. |
| 2% | 13.6% [11.9, 15.3] | 3.9% [2.5, 5.2] | 0.5% [-0.2, 1.3] n.r. | 18.6% [16.6, 20.4] | 7.1% [5.5, 8.6] | 1.4% [0.5, 2.3] |
| 3% | 10.4% [9.1, 11.7] | 3.1% [2.2, 4.0] | 0.2% [-0.3, 0.8] n.r. | 14.6% [12.8, 16.5] | 3.3% [1.9, 4.7] | 0.0% [-0.9, 0.9] n.r. |
| 4% | 9.8% [8.6, 11.0] | 2.5% [1.5, 3.4] | 0.2% [-0.4, 0.8] n.r. | 13.0% [11.2, 14.7] | 3.8% [2.5, 5.1] | 0.5% [-0.4, 1.3] n.r. |
| **5%** | 8.6% [7.7, 9.5] | 2.2% [1.4, 2.9] | **0.3% [-0.1, 0.8] n.r.** | 12.1% [10.4, 13.8] | 3.3% [2.1, 4.6] | **0.8% [0.0, 1.7] n.r.** |

Device (Ankaa-2, real data): 8.8% [8.35, 9.26]; median readout error 5.0% (qubits 3.5% to 8.5%); measured
f_hard 0.855; 13.5% of readouts borderline. Simulation at 5%: 8.1% borderline at f 0.85, 18.2% at f 0.
One confidence bit keeps 85% to 92% of the gain at 0.5% error and 72% to 73% at 5% (f 0). Pinball's coverage at
d = 7 falls from 92% to 40% between 0.5% and 5% error; forwarded windows still hold 90% to 93% of the errors,
but at 5% error 60% of windows are forwarded, so "confidence for forwarded windows only" saves little.

**Gates: both passed.** G1: on phase 9's own seeds the new harness reproduces the phase 9 worker exactly
(100,000 shots); on new seeds at 0.5%, d = 5, hard rate, soft rate and gain agree with phase 9 within 0.2, 0.2
and 1.6 standard errors. G2: hard decoding at 3%, d = 5 is 1.098e-2 against 1.109e-2 from an independent Stim
and PyMatching reference (0.7 standard errors).

**Verdict (part C).**
1. Phase 9 rule, unchanged: *"'Not worth including' if 2 bits retain under 50% on real data, or the simulated
   gain over hard decoding is not resolved from zero at f_hard = 0.85"*; *"a contrast is 'resolved' if the paired
   95% interval (bootstrap over shots, or the exact test on discordant shots) excludes zero."* At f_hard 0.85 and
   5% readout error the gain is **not resolved at d = 5** (200 shots where only hard is wrong against 173 where
   only soft is wrong) and **not resolved at d = 7** (99 against 74; exact test p = 0.07; a near miss). The
   clause is still met: "not worth including".
2. **"Verdict stands."**

**Unexpected, and it matters for how to read the verdict.**
- *Final data readouts swamp the error budget.* The unchanged simulation also gives the last readout of every
  data qubit the 5% error, and no decoder gets confidence for those. They cause 96% to 98% of the logical errors
  at 5% (hard error rate up 54 times at d = 5). Raising only the mid-circuit readouts (a diagnostic, not used in
  the verdict) gives 36% (d = 5) and 50% (d = 7) at f 0, and at f 0.85 2.3% [1.0, 3.6] (d = 5) and 1.4%
  [-2.0, 4.6] n.r. (d = 7, 715 errors).
- *"f_hard 0.85" means a different readout at 5% error.* With the setting fixed, measured f_hard rises from 0.88
  to 0.97, because correct readouts crowd the threshold; pure noise alone measures 0.84. The device's 0.855 is a
  measured value and corresponds to setting 0.13. One extra point with that setting, on the same shots: **5.9%
  [5.0, 6.8] at d = 5 and 8.1% [6.5, 9.6] at d = 7**, both resolved; the d = 7 interval overlaps the device's.
  Read that way, part C would say "Mismatch remains" at d = 5 and "Verdict flips" at d = 7. I registered the
  fixed-setting reading before running, so the verdict above is the one that counts.
- *At 0.5%, new shots resolve a small gain at f 0.85* (1.5% [0.6, 2.4] at d = 5; phase 9 had 0.6% [-0.0, 1.2];
  together 0.8%). Phase 9's "not resolved" there was lack of shots; the gain is real but about 1%.
- *Part B, the device-matched point, overshoots.* The device's own circuits and run lengths, the paper's noise
  model, each qubit's readout error and the device's measured f_hard give a soft gain of **39.3% [38.8, 39.7]**
  against the real 8.8%, with a hard error probability of 0.075 against the real 0.2435. The simulated experiment
  is far quieter than the device. Captured: code, size, rounds, no resets, per-qubit readout error, share of
  unwarned misreads. Not captured: decay during readout (most real misreads, mostly looking confident), the
  one-sided warning, decay while idle, leakage, threshold drift, correlated errors.

So the simulation gives anything from 0.3% to 39% at the device's readout error depending on choices the
device data do not settle. It does not yet reproduce the device's 8.8% for the right reasons.

**Deviations.** The three f_hard values at each point share shots and one 12-minute deadline (two d = 7 points
fell short of 3,000 errors, as noted). Batches of 48 chunks, so some points have up to 8,315 errors. The one-bit
scheme uses phase 9's fitted thresholds (0.44 to 0.48 widths in this model, not 0.7; fixed 0.7 gives the same
gains). Pinball at d = 7 only. Two runs beyond the prompt: the mid-circuit-only diagnostic (registered as
optional) and the matched-f_hard point (prediction written after the first results). Device readout error taken
as the 5.0% median of the phase 8 per-qubit fits, not the "3% to 5%" of the phase 9 brief; the device interval
was computed here. Part B took about 30 minutes of code. 72 core-hours, about 2 hours, at most 48 processes.

**Predictions:** right on the verdict, on "not resolved" at f 0.85 (4 of 4), 30 of 36 gains, coverage (6 of 6)
and borderline shares (6 of 6); wrong on the size of the hard error rates (3 of 12, 2 to 3 times too low) and
on part B (predicted 12%, got 39%).

Details: RESULTS.md "Phase 9b"; `artifacts/phase9b/results.json`; figure
`artifacts/phase9b/plots/gain_vs_readout_error.png`; rerun with `./run_phase9b.sh`.
