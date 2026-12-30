# Phase 11 brief: do the Promatch fixes combine?

**Bottom line.** They combine, but they overlap, and together they are not enough. At distance 11 and error
rate 1e-3, the best combination that fits the 960 ns window on a superconducting-logic (SFQ) clock makes
**4.53 times** the logical errors of full matching [4.29, 4.80], down from 13.1 times for baseline Promatch.
Had the single gains multiplied, it would be at 3.9. By the rule fixed before the run:

- **Design is not viable at p = 1e-3** (d = 11: 4,612 errors against 1,017 for MWPM; 4.0 or more is "not viable").
- At d = 11, p = 7e-4: 3.01 times MWPM [2.80, 3.24]: **marginal**.
- From d = 11 to d = 13 at p = 1e-3 the gap is **still growing**: 4.53 to 12.6 times MWPM (d = 9: 1.49).

The cap of the exact matcher gives half of the gain and cannot be raised further in the timing model.

**Limits.** Simulation only, SI1000 noise, one check type, blocks of d rounds sampled from the error model.
"Fits" rests on the phase 10 timing model, not on hardware.

Terms (as in phase 10): *flag* = a check that changed between rounds. *Block* = one memory experiment of d
rounds. *Promatch* = a predecoder that pairs neighbouring flags and stops when at most *cap* flags are left; an
*exact matcher* (PyMatching) pairs the rest. *MWPM* = PyMatching on the whole block. *Ratio* = logical errors
divided by MWPM's on the same blocks; *excess errors* = errors minus MWPM's. Brackets are 95% paired intervals.
*Over time* = predecoder plus exact matcher take more than 960 ns for that block; it then counts as an error.
*Operational* = MWPM made fewer than 200 errors, so no ratio is given. The five fixes ("levers"): *no rescan*
(Promatch does not recompute who neighbours whom after each pairing), *cap 14* instead of 10, *team of 8*
(eight copies with weights perturbed by 10%; a referee keeps the answer with the lowest total weight),
*formula* (path lengths from coordinates instead of a stored table), *confidence bit* (one bit per readout
saying it may be wrong). *Baseline* = Promatch as published, cap 10. *Full combination* = the first four levers.

**Gates: both pass.** G1, phase 10 numbers on 177 M new blocks (phase 10 value second): baseline 12.82 / 12.93
times MWPM; cap 14 6.00 / 5.98; no rescan removes 28.8% / 28.1% of excess errors; team of 8 9.55 / 9.79;
formula +2.65% / +2.65% errors. G2: with the cap never reached, outcome and total weight equal MWPM's on all
900,000 blocks tried. The new decoding code gives the same result as the phase 10 code on every one of
150,000 shared blocks.

**Pass style (Part A, chosen on a separate pilot of 20 M blocks before the main run): no rescan.** At cap 14:
full Promatch 362 errors, no rescan 337, "one scan only" 337 but 362 at SFQ 20 GHz, because it leaves 25
blocks above 14 flags and those are over time.

**Ladder at d = 11, p = 1e-3** (329 M blocks, MWPM 1,017 errors). No block is over time at 20, 50 or 90 GHz, so
the numbers hold for every SFQ clock and for no time limit. On the 250 MHz FPGA no cap-14 design fits (96% of
blocks over time).

| design | errors | ratio to MWPM | excess errors removed vs baseline |
|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 13,281 | 13.06 [12.29, 13.91] | |
| + no rescan | 10,018 | 9.85 [9.30, 10.45] | 27% |
| + cap 14 | 5,602 | 5.51 [5.21, 5.84] | 63% |
| + team of 8 (best design that fits; used for the verdict) | 4,612 | 4.53 [4.29, 4.80] | 71% |
| + formula (full combination) | 4,616 | 4.54 [4.29, 4.80] | 71% |
| full combination + confidence bit, 29% of wrong readouts look confident | 3,755 | 3.69 [3.49, 3.91] | 78% |
| full combination + confidence bit, 88.5% look confident (near the real device) | 4,545 | 4.47 [4.22, 4.73] | 71% |

| other points | blocks | MWPM errors | baseline | full combination | excess removed |
|---|---|---|---|---|---|
| d = 9, p = 1e-3 | 59 M | 1,082 | 3.62 [3.43, 3.82] | 1.49 [1.43, 1.54] | 81% |
| d = 13, p = 1e-3 | 1,013 M | 469 | 49.0 [45.0, 54.0] | 12.7 [11.7, 13.9] | 76% |
| d = 11, p = 7e-4 | 1,465 M | 514 | 11.3 [10.4, 12.4] | 3.01 [2.80, 3.24] | 81% |
| d = 11, p = 5e-4, operational | 1,176 M | 45 | 505 errors | 108 errors (0.21 of baseline [0.18, 0.25]) | 86% |

**Leave one out of the full combination** (ratio to MWPM without the lever; share of the excess errors the
lever removes inside the combination):

| removed lever | d = 11, p = 1e-3 | d = 9 | d = 13 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| none | 4.54 | 1.49 | 12.7 | 3.01 |
| no rescan | 4.67; 4% [1, 6] | 1.42; -16% [-24, -8] | 18.4; 33% [31, 35] | 2.99; -1% [-5, 4] |
| cap 14 | 8.25; 51% [50, 53] | 2.95; 75% | 23.6; 48% | 7.11; 67% |
| team of 8 | 5.51; 22% [20, 23] | 1.71; 32% | 15.5; 19% | 3.66; 25% |
| formula | 4.53; 0% | 1.49; 0% | 12.6; -0.7% | 3.01; 0% |

**The levers overlap.** Excess errors, relative to baseline: full combination 0.293; product of the four
single-lever factors 0.238; ratio 1.23 [1.19, 1.27]. No rescan loses most (removes 27% alone, 4% inside the
combination): it and cap 14 remove the same errors. Cap 14 and the team keep most of their effect. The formula
costs nothing once the other levers are in. The confidence bit does not overlap (24% on top, 29% alone), but
only if most wrong readouts are flagged. Caps: 10, 12, 14 give 8.25, 6.12, 4.54 with eight copies; four copies
reach 77% of the gain of eight. Cap 16 would give 3.33 but 84% of blocks are over time at every SFQ clock.

**Hardware (Part D), full combination, d = 11** (no synthesis; "model" rows are not measurements):

| item | value | source |
|---|---|---|
| state, 8 copies, without path table | 268,856 bits (65,520 if the copies share one edge-weight table) | phase 10 layout |
| same at d = 9 / d = 13 | 149,056 / 449,824 bits | phase 10 layout |
| storage area at d = 11, dense / standard SFQ cell | 0.65 / 168 mm^2 | literature cell sizes |
| path table, if kept | 1,036,800 more bits | phase 10 layout |
| flags handed to the exact matcher: mean / largest | 13.3 / 14 | measured |
| predecoder cycles: mean / largest | 15.5 / 384 | measured |
| pairings the exact matchers examine per block, all 8 copies | 992,000 (135,135 per copy at 14 flags) | measured flags, model |
| time per block at 20 GHz: mean / largest | 749 / 834 ns of 960 | model |
| weight precision: errors with 3 / 4 / 6 / 8 bits per weight | +4.0% / +0.8% / -0.1% / -0.1% | measured, 317 M blocks |
| referee | 8 weights, 7 comparisons; all 8 copies agree on the weight in 99.34% of blocks | measured |
| two copies tie on the lowest weight with different answers | 0 of 277 M blocks (8 of 267 M with 8-bit weights) | measured |

**Exploratory, not part of the verdict (Part E).** Handing the leftover flags to the exact matcher in separate
far-apart groups (same pairing budget): with groups more than 4.5 typical edge weights apart, 3.74 times MWPM
against 4.16 for the full combination on the same 177 M blocks (10% fewer errors [8, 12]). At 2.5: 48.6
times, because one block in 1,200 gets a non-minimal answer.

**Unexpected.** (1) No rescan almost disappears inside the combination at d = 11, costs 5% at d = 9, yet is
the second-largest lever at d = 13. (2) No rescan at cap 10 nearly removes the FPGA's timeouts: 10.8 times MWPM
on the 250 MHz FPGA against 1,254 for the baseline. (3) Four bits per weight are nearly enough. (4) The verdict:
"marginal" was predicted (3.9), "not viable" measured. Predictions written first: 88 of 95 right.

**Deviations.** (1) At the start, tracked files were clean and nothing was running, but old untracked logs of
phases 3, 4 and 10 were present and the branch already existed without commits; the run went ahead. (2) The
exact matcher's time is charged at the flags a block actually leaves (prompt); phase 10 charged it at the cap.
No SFQ result depends on it. (3) Pass styles were compared on errors at SFQ 20 GHz with over-time blocks
counted (written before the pilot); with no time limit, "one scan only" ties with no rescan. (4) The best
design by the rule keeps the path table (4 errors fewer); the hardware table is for the formula variant.
(5) Confidence rows use a quarter of the blocks at d = 13, p = 7e-4 and 5e-4, and a faster re-implementation
of the phase 10 confidence model (checked: 29.4% removed against 30.0%). "29%" and "88.5%" hold at p = 1e-3;
the same settings give 21% and 87% at p = 7e-4. (6) As in phase 10, the formula only orders candidate pairs;
weights given to the referee are true path weights (using estimates changed 1 answer in 317 M blocks).
(7) Three points ran to their deadline; d = 11, p = 5e-4 stayed operational. (8) Part E needed a generated
copy of the phase 10 loop with one added stop test (identical to phase 10 with the test off); grouping time is
not modelled. (9) Choices the prompt left open: G1 was run on its own 12-minute pass (and holds on the main
pass too); a team's time is that of its slowest copy; weight precision means rounding edge weights to equal
steps, with the predecoder's own ordering left unrounded; with the confidence bit, the referee compares the
weights the predecoder used. No file of phases 1 to 10 was changed. 46 processes, 339 core-hours, about 8 of
12 hours.

**Not verified:** the timing model (456 ns for 10 flags, scaled by pairings and clock), SFQ cell areas, logic
area, the exact matcher's own storage, real hardware, real readout data.

Full numbers: `RESULTS.md` (Phase 11), `artifacts/phase11/results.json`, `tables.md`, `score.md`, three
figures in `artifacts/phase11/plots/`. Rerun: `./run_phase11.sh`.
