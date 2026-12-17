# Phase 9 pre-registration (bits of readout confidence for the full decoder)

Written 2026-12-17, before any phase 9 script was run. Committed before parts A3 and B2.
Not to be revised after results; the assessment goes in RESULTS.md "Phase 9".

## What was already known when this was written (disclosure)

- Phase 8 results (`artifacts/phase8/C/C6_decode_*.json`, RESULTS.md "Phase 8"): hard and full-precision soft
  logical error probabilities for every Ankaa-2 group, so the size of the full soft gain is **known**, not
  predicted. Phase 8 also showed flag rates of 0.55-0.6 just above the threshold against 0.35-0.4 just below.
- Earlier simulation phases: upstream Pinball coverage at p = 1e-3 (about 96% / 89% at d = 5 / 7), and
  MWPM-only logical error rates from phase 4b.
- Nothing about quantized confidence, bit costs, or soft decoding in the surface-code simulation had been
  computed. No phase 9 code existed.

## Definitions

- **Gain retained (real data)** = (LEP_hard - LEP_scheme) / (LEP_hard - LEP_full-soft), pooled over the run
  lengths of one data group family (`s8` no resets, `s8r` with resets), second half of the shots, everything
  fitted on the first half. LEP_hard is the phase 8 hard baseline (matching on the circuit-noise graph).
  A second, matched reference is also reported: the same graph and rule with zero confidence bits
  (every readout of a qubit gets that qubit's average misassignment probability).
- **Edge rule per data group** (taken from phase 8, not re-chosen here): `s8`: replace the measurement-edge
  probability by the per-shot value (the paper's rule, which reproduced the published numbers); `s8r`:
  combine it with the rest of the edge, p_edge = p_soft(1 - p_other) + p_other(1 - p_soft).
- **Forwarded window (simulation)**: a d-round window that upstream Pinball (or Pinball + stage R) does not
  resolve completely and hands to MWPM.

## Predictions

| # | Quantity | Prediction | Range counted as correct |
|---|---|---|---|
| P1 | Real, `s8`: share of the full soft gain retained with 1 extra bit, best quantizer | 65% | 50% to 80% |
| P2 | Real, `s8`: share retained with 2 extra bits, best quantizer | 88% | 78% to 96% |
| P3 | Real, `s8`: 3 and 4 extra bits | 96% and 99% | at least 90% and 95% |
| P4 | Real: best quantizer family | mutual-information thresholds, with uniform-in-posterior worst at 1 bit | MI best or within noise of best at k = 1 and 2 |
| P5 | Real: one-sided single comparator against the symmetric one-bit scheme | **Not within 10%**: the one-sided comparator retains about 0.65 of what the symmetric one-bit scheme retains (ratio of retained shares 0.5 to 0.85) | ratio in 0.5 to 0.85 |
| P6 | Real: best comparator position in the sweep | 0.5 to 1.0 cluster widths above the threshold | in that interval |
| P7 | Real: average bits per readout, 1-extra-bit scheme: entropy coding | 1.3 bits (hard bit included) | 1.15 to 1.5 |
| P8 | Real: better signal models (two-Gaussian fit, decay tail, leakage level) | none beats the plain Gaussian model by more than 10% of the soft gain | all within +-10% of the gain |
| P9 | Real: train-test difference (fit on first half vs fit on the evaluated half) | below 0.002 in logical error probability for every scheme | below 0.002 |
| P10 | Sim, d = 7, p = 1e-3: share of hard-MWPM logical errors that fall in windows upstream Pinball forwards | 97% | at least 93% |
| P11 | Sim: relative reduction of the logical error rate, soft MWPM everywhere against hard, d = 7 | f_hard 0: 20%; f_hard 0.5: 10%; f_hard 0.85: 3%; trace T1 = 50 us boxcar: 15% | each within a factor 1.6; f_hard 0.85 resolved from zero at 2 to 3 standard errors only |
| P12 | Sim: share of the soft-everywhere gain kept by soft on forwarded windows only (upstream Pinball), d = 7, f_hard 0 and 0.5 | 95% | at least 88% |
| P13 | Sim: 1 and 2 extra bits keep, of the full-precision soft gain (f_hard 0, d = 7) | 70% and 90% | 55% to 85%, 80% to 98% |
| P14 | Sim, d = 7: traffic added to the forwarded syndrome traffic by the recommended scheme (1 extra bit, sparse encoding, forwarded windows only) | +12% | +5% to +30% |
| P15 | Sim, same, fixed-width encoding | +100% for 1 bit, +200% for 2 bits (by construction, per readout) | by construction |
| P16 | Verdict under the decision rule | "worth including" (about 60% confident; the weak point is whether the gain at f_hard 0.85 is resolved) | - |

## Decision rule

- **"Worth including"** if at most 2 extra bits retain at least 80% of the full soft gain on real data, and in
  simulation soft-on-forwarded-only retains at least 90% of the soft-everywhere gain while adding at most 50%
  to the forwarded traffic under the sparse encoding.
- **"Not worth including"** if 2 bits retain under 50% on real data, or the simulated gain over hard decoding
  is not resolved from zero at f_hard = 0.85.
- Otherwise **"marginal"**.

Resolution: a contrast is "resolved" if the paired 95% interval (bootstrap over shots, or the exact test on
discordant shots) excludes zero. A contrast that is not resolved is reported as unresolved and given no
direction. Real-data shares are evaluated on `s8` (the group family where phase 8 reproduced the published
soft result); `s8r` is reported alongside. Simulated shares are evaluated at d = 7; "retains at least 90%" is
judged on the point estimate pooled over f_hard 0 and 0.5 (where the soft-everywhere gain is large enough to
divide by), with its interval stated.
