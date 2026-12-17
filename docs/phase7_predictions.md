# Phase 7 predictions (pre-registered)

Written 2026-12-16, before any Pinball-G run on Willow data or on a synthetic rung (C1, C2) and before any
Rigetti leakage-versus-rounds analysis (D3, D4). This file is committed before those runs and is not
revised afterwards; the assessment against it goes in RESULTS.md.

## What was already known when this was written

- The MWPM validation gate had passed (d3, Z, q4_5, 10 rounds: 3635 errors, exact match).
- The generator validation on the standard Stim circuit had run (Pinball-G 97.8% / 92.8% against upstream
  Pinball 97.6% / 92.3% at d = 5 / 7, same shots).
- The mean detection fraction of one configuration (d3, Z, q4_5, 10 rounds): real 0.0586; `si1000` rung
  0.0304; `fit` 0.0574; `syndrome` 0.0588; `uniform` 0.0635. So real Willow fires about twice as often as
  SI1000 at p = 1e-3, and the `fit` rung reproduces the firing rate.
- Phase 8 (Rigetti, no-reset runs): off-axis population on one check qubit grew from 0.8% to 4.0% of
  readouts over 26 rounds, and persists from round to round. The leaderboard and both papers had been read.
- Nothing else. No Pinball-G coverage, residual, or accuracy number on Willow or on any rung had been
  computed, and no conditional-onset or data-qubit leakage number on the Rigetti data.

## Willow predictions

Convention for all numbers: per-block coverage (blocks of d rounds), detectors connected to the logical
observable only (convention i), SI1000 prior, all patches, both bases, all round counts pooled.

Reasoning: the phase 1-5 law -ln(coverage) = 80.9 d^3.32 p^1.95 with an effective p of about 2.3e-3 (d = 5)
to 2.7e-3 (d = 7) from the detection fractions gives 88% and 60%. The law does not apply at d = 3 and was
fitted on another circuit, so these are rough.

| Quantity | Prediction |
|---|---|
| Real per-block coverage, d = 3 | 96% (range 93 to 99) |
| Real per-block coverage, d = 5 | 86% (range 80 to 91) |
| Real per-block coverage, d = 7 | 58% (range 48 to 68) |
| Gap, `fit` rung minus real, d = 3 / 5 / 7 | +1 / +2.5 / +5 points (real lower) |
| LER-per-cycle ratio, Pinball-G + MWPM over MWPM, real, d = 7, rounds 10/13/30 pooled | 1.2 (range 1.0 to 1.6) |
| Same ratio on the `fit` rung, d = 7 | 1.15 |
| Share of forwarded (unresolved) blocks containing a flagged burst, real, d = 7 | 5% |
| Same on the `fit` rung, d = 7 | 2% (so real about 2.5 times the `fit` rung) |

I expect the real-versus-`fit` differences to be: a small excess of bursts, a positive same-detector
autocorrelation beyond lag 2 on real data that the `fit` rung lacks, and more patch-to-patch spread.

## Rigetti predictions

| Quantity | Prediction |
|---|---|
| Leaked share at the final readout, check qubits, 26-round run without reset (mean over checks with a visible off-axis cluster) | 3% |
| Leaked share at the final readout, data qubits, 26-round run | 1% if measurable; I put 50% on the classifier not being calibratable on data qubits (one readout per shot, cluster may not be visible) |
| Ratio check / data after 26 rounds | about 3, if measurable |
| Ratio of leakage onset at round r+1 after outcome 1 at round r to onset after outcome 0 (no-reset runs) | about 3 |
| Same ratio in the runs with reset | closer to 1 than without reset (about 1.5) |
| Q5 verdict | "mixed" or "consistent with readout-induced"; I do not expect the data to exclude gates |

Caveat stated in advance: a CZ gate leaks mainly from the two-qubit state with both qubits excited, and
readout-induced transitions mainly start from the 1 state, so both mechanisms favour a qubit that is in 1.
The onset test separates them only through timing: the check qubit passes through a Hadamard before the
gates of round r+1, so its state during those gates does not depend on its outcome at round r, whereas its
state during the readout of round r is exactly that outcome.

## Decision rule for the Willow part

Coverage = per-block coverage, convention (i), SI1000 prior. Accuracy penalty = LER-per-cycle ratio of
Pinball-G + MWPM to MWPM alone on the same shots (rounds 10, 13, 30 pooled); "synthetic" = the `fit` rung.

- **"Matches simulation"** if real coverage is within 3 points of the `fit` rung at every distance and the
  accuracy penalty is within 1.5x of the synthetic one.
- **"Hardware gap"** if coverage is more than 5 points lower at d = 7, or the accuracy penalty is more than
  2x the synthetic one.
- Otherwise **"partial gap"**.

Resolution floor: a real-versus-`fit` difference smaller than the patch-to-patch standard error of that
difference (or, at d = 7 with one patch, smaller than the spread across the two bases and the round counts)
is reported as not resolved, not given a direction.
