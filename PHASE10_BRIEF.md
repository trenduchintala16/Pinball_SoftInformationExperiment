# Phase 10 brief: what limits a Promatch-style predecoder?

**Bottom line.** For a superconducting-logic (SFQ) version, **accuracy bites first**, not speed and not state.
At error rate 1e-3, Promatch followed by an exact matcher makes **12.9 times** the logical errors of full
matching at distance 11 (3.4 times at distance 9, 1.2 times at 7). It needs only tens of cycles per block, so
any clock from about 1 GHz removes practically every timeout, and almost all of its state is one table that can
be dropped for 3% more errors. Readout confidence, a team of copies and chaining after Pinball each recover a third of the
gap at most.

**Limits.** Simulation only. "Our regime" is the SI1000 noise model; the technology rows rest on a timing model,
not on hardware. Everything is one check type, blocks of d rounds, sampled from the error model.

Terms: *flag* = a check that changed between rounds. *Block* = one memory experiment of d rounds. *Promatch* =
a predecoder (Alavisamani et al. 2024) that pairs neighbouring flags, safest pairs first, and stops when at most
*cap* flags are left (10 in the paper); an *exact matcher* (here PyMatching) pairs the rest. *MWPM* = PyMatching
on the whole block. *Cycle* = one neighbouring pair of flags examined. *Stranded flag* = a flag with no flagged
neighbour. *Step 1* = pairing two flags that are each other's only flagged neighbour. *Step 3* = pairing a
stranded flag with the nearest flag, from a table of path lengths. *Rescan* = recomputing who neighbours whom
after each pairing. *Pinball* = the small predecoder of the earlier phases. *Excess errors* = logical errors
minus MWPM's on the same blocks. *Ratio* = errors divided by MWPM's.
Brackets are 95% intervals. *Operational* = MWPM made fewer than 200 errors there, so no ratio is claimed.

**Gates.** Upstream Promatch builds and runs unmodified. Our copy of its control flow agrees with it on pairs,
cycles and steps in 100% of 751,766 blocks with more than 10 flags; Promatch as specified in the prompt gives
the same logical outcome in 99.83% (d = 11) and 99.995% (d = 13). Share of blocks that need only Step 1 at
p = 1e-4: 0.9948 and 0.9985 (paper 0.9956, 0.9983): **pass**. Flags left: never above 10: **pass**. With the cap
never reached the result equals MWPM exactly: **pass**. **Mean latency not reproduced:** 29 ns by the prompt's
cycle count, 41 ns by upstream's own clock, paper 68 to 70 ns; upstream's code reaches 68 ns only in runs with
11 or more injected faults (probability 5e-11). Explained in part, so the study went on. The paper's Table 2 was
not attempted.

**Speed (Part C), cap 10.** Over-budget blocks count as errors.

| our regime, p = 1e-3 | d = 9 | d = 11 | d = 13 (operational) |
|---|---|---|---|
| flags per block, mean; share of blocks above 10 flags | 11; 54% | 21; 96% | 34; 100% |
| cycles per block above 10 flags: mean / 99.99th percentile / largest | 12 / 155 / 432 | 19 / 262 / 716 | 41 / 451 / 1,128 |
| blocks over 240 cycles (the paper's budget at 250 MHz) | 0.0002% | 0.016% | 0.39% |
| ratio to MWPM at 240 cycles / with no cycle limit | 3.6 / 3.4 | 65 / 12.9 [12.2, 13.7] | 1,046,011 / 5,889 errors, MWPM 158 |
| best cap that fits and its ratio: FPGA 250 MHz / SFQ 20, 50 or 90 GHz (timing model) | 6: 9.6 / 14: 1.6 | 6: 112 / 14: 6.0 | 6 / 14 |

Larger caps help (d = 11: cap 6, 10, 12, 14, 16 give 34, 12.9, 8.9, 6.0, 4.1 times MWPM), but cap 16 never fits:
its exact matcher alone would take 2.7 microseconds at 90 GHz. **C4 verdict: speed matters**, by the rule fixed
in advance (240 cycles to the 90 GHz budget cuts errors 5.0 times at d = 11). Practically all of it is gained
by 1,000 cycles. In the paper's own regime (p up to 5e-4) no block exceeded 240 cycles.

**State (Part D).** 1.07 million bits at d = 11 and 2.82 million at d = 13; 97% to 98% is the table of path
lengths used by Step 3. Area for storage: 2.6 and 6.8 mm^2 with a dense cell (2.4 square microns per bit,
simulated only), 669 and 1,764 mm^2 with standard SFQ cells. Replacing the table by a formula from the node
coordinates leaves 34,000 and 56,000 bits (0.08 and 0.13 mm^2 dense, 21 and 35 mm^2 standard) and costs 2.7%
more errors at d = 11 [2.3, 3.0], 9% at d = 13. Logic area was not estimated (no gate count).

**Which rule carries the safety (Part B),** ratio to MWPM on the same blocks, p = 1e-3:

| | full Promatch | no rescan after each match | no stranded-flag rule | no early stop | phase 5 partial forwarding |
|---|---|---|---|---|---|
| d = 9 | 3.4 | 3.3 | 17.6 | 14.6 | 78 |
| d = 11 | 13.6 | 10.1 | 74 | 43 | 201 |

Two rules carry it about equally: never strand a flag, and stop as soon as the exact matcher can take over. The
rescan carries none; dropping it lowers the excess errors by 28% at d = 11 (323 M blocks).
**Why phase 5 partial forwarding failed:** it kept every pairing Pinball had made in blocks Pinball could not
finish and sent only the leftover flags on. Pinball pairs greedily, with neither of the two rules above, so
some pairings join flags from different faults and strand others, and no later decoder can undo them. Promatch
with either rule removed fails the same way, only less.

**Chaining and teams (Part K),** d = 11, p = 1e-3:

| | blocks Promatch works on | logical errors in 83 M blocks | blocks over 240 cycles |
|---|---|---|---|
| MWPM / Pinball then MWPM | | 251 / 251 | |
| Promatch alone | 96% | 3,405 | 13,428 |
| Pinball, then Promatch on unresolved blocks | 29% | 3,336 | 10,771 |

The chain cuts Promatch's workload by 70% but its errors by 2% and its slow blocks by 20%: Pinball resolves the
blocks Promatch gets right anyway. A team of 2, 4, 8 perturbed copies with a lowest-weight referee gives 11.5,
10.4, 9.8 times MWPM against 12.9 for one copy; 8 copies remove 26% [25, 27] of the excess errors. For the
chain, speed is reached first at 250 MHz, accuracy from about 1 GHz.

**Wrong readouts (Parts E, F),** d = 11, p = 1e-3, 118 M blocks. 28% of stranded flags and 30% of Promatch's
failures have a second flag two links away through a truly wrong readout (9% of all blocks do).

| extra neighbour edges through... | excess errors removed | Step 3 uses |
|---|---|---|
| truly wrong readouts (oracle) | 29.9% [28.3, 31.5] | -81% |
| low-confidence readouts, one bit; 29% of wrong readouts look confident | 30.0% [28.4, 31.6] | -72% |
| same; 64% look confident | 16.2% [14.7, 17.7] | -47% |
| same; 88.5% look confident (close to the real device's 85%) | 3.7% [2.5, 4.8] | -18% |

**E3 verdict: passed** (the oracle had to remove 20%), so Part F was run. Cycles rise by under 2%.

| which limit bites first | evidence | where |
|---|---|---|
| speed | tens of cycles on average, 1,128 at most; at 1,000 cycles 10 blocks in 268 M time out (d = 13), else none | only on the 250 MHz FPGA, d = 11 and 13 |
| state | 1 to 3 million bits, nearly all one table that costs 3% to 9% to drop | only with standard SFQ cells |
| **accuracy** | 12.9 times MWPM at cap 10, 6.0 at cap 14, 9.8 with 8 copies, at any speed | **first at every SFQ clock rate** |

**Unexpected.** (1) Tens of cycles per block, not thousands. (2) The accuracy gap at p = 1e-3 is four times
larger than predicted. (3) The rescan hurts. (4) The chain barely helps. (5) One confidence bit equals the
oracle when most wrong readouts give a warning.

**Deviations.** Shorter deadlines at points that cannot reach 200 MWPM errors; the d = 11 chain run took 155
minutes in two runs to pass 200. d = 13 is operational everywhere. Pinball and partial forwarding exist only in
our regime. Parts E and F ran in one pass, so F's numbers were seen together with E's (E3 passed anyway); the
pass was rerun after a bookkeeping bug lost MWPM's errors. A supplementary pass redid the weight comparisons of the team (the main pass used too
tight a tolerance) and added a stricter no-rescan variant. Path-length groups, perturbation size (10%) and
array layouts are our choices. 46 processes, about 350 core-hours, 8.5 hours.
**Not verified:** the paper's latency and Table 2; SFQ cell areas and the exact-matcher timing model (taken
from the literature and the prompt); logic area. Predictions, written first: 66 of 100 right; the misses are
mostly one error, 1.6 times too few flags per block and so too small an accuracy gap.

Full numbers: `RESULTS.md` (Phase 10), `artifacts/phase10/results.json`, `tables.md`, `score.md`, four figures.
