# Phase 8 brief: what real analog readout data says (Rigetti Ankaa-2, public data)

**Limits.** One device (Rigetti Ankaa-2). A small experiment: 8 qubits (4 check qubits), 4 to 26 rounds. Not a
distance-3-or-larger surface-code memory, so Pinball itself cannot run on it. No known answers inside the
error-correction runs; known prepared states exist for one qubit only (qubit 50). Data: Zenodo
10.5281/zenodo.13961129 (Caune et al.). Analysis only, no simulation.

Terms: *soft value* = the analog number behind a readout. *Flag* = a parity check that changed. *FPR* = share of
correct readouts marked suspicious. *f_hard* = share of misreads NOT marked at that FPR. *Width* = spread of one
readout cluster.

**The soft signal.** One complex number (two voltages, I and Q) per readout, pre-rotated so the hard bit is
exactly "first coordinate above a fixed threshold". The second coordinate says nothing about 0 vs 1 but shows
a third, off-axis cluster. The 0 and 1 clusters sit 3.4 to 4.4 widths apart on the check qubits.

**Misread types** (qubit 50, known states, 20,000 shots per state; 3.3% of 0s and 5.3% of 1s are misread):

| type of misread | share | does the soft value warn? |
|---|---|---|
| noise (value just across the threshold) | 42% | partly: it is borderline |
| state change during readout (1 decays to 0; value between the clusters) | 42% | rarely: mostly looks like a confident 0 |
| inside the wrong cluster (decay at the very start, or bad preparation) | 16% | no |
| leakage (off-axis) | 0% in calibration | yes, when present (see below) |

**f_hard: misreads with no warning.** Worse than every simulated assumption.

| | FPR 1% | FPR 3% | simulations assumed |
|---|---|---|---|
| qubit 50, known states [95% interval] | **0.855** [0.84, 0.87] | **0.667** [0.64, 0.69] | 0, 0.5, 0.6 |
| 1 read as 0 / 0 read as 1 | 0.94 / 0.72 | 0.81 / 0.44 | |
| median of 8 qubits (model fit, no known states; runs ~0.05 low) | 0.845 | 0.656 | |

Pure noise would give 0.34 and 0.16. The gap is decay: the qubit lifetime (13 microseconds) is only 14 times
the readout time, so 7% to 8% of 1s decay mid-readout. Readout error itself (3% to 10%) is also several times
the simulated range (0.1% to 2%).

**Do low-confidence readouts predict flags?** Yes. Flag probability is 0.48 for a readout within 0.1 widths of
the threshold and 0.24 for one beyond 3 widths. Enrichment (flag rate with a suspicious readout divided by
flag rate without), pooled over check qubits: **1.5 to 1.7 at FPR 1%, 1.45 to 1.6 at FPR 3%** (predicted 1.5
and 1.35). But 4 flags in 5 come with every readout looking confident.

**Leakage** (qubit leaves its two working states): visible as an off-axis cluster, always read as 1. Clear on
one check qubit (50: grows from 0.8% to 4.0% of readouts over 26 rounds, and persists round to round), faint
on two (0.2% to 0.8%), absent on one. It raises neighbouring checks' flag rates by 3 to 5 points.

**Physical effects found, ranked.**

| # | effect | size | verdict | hardware needed |
|---|---|---|---|---|
| 1 | borderline value means a likely misread | flag rate 2x; all 4 check qubits | strong | a second threshold |
| 2 | the warning is one-sided: a borderline 1 is wrong far more often than a borderline 0 | flag rate 0.55-0.6 just above vs 0.35-0.4 just below the threshold; all 4 | strong | one comparator, not two |
| 3 | decay during readout | 58% of qubit-50 misreads | strong physics, weak lever (looks confident) | - |
| 4 | off-axis leakage cluster | up to 4.6% on 1 qubit | strong on 1 of 4 | comparator on the second voltage + 1 stored bit |
| 5 | soft value predicts the *next* round's flag | 0.001 bits | weak | 1 stored bit |
| 6 | threshold misplaced; drifts 0.2-0.4 widths between days | 1% to 2% fewer logical errors if moved | weak | per-qubit offset |
| 7 | memory between readouts, crosstalk, multi-qubit bursts, odd cluster shapes | at or below noise floor | absent | - |

**Single most exploitable effect:** #1 with #2: one extra comparator placed just above the threshold.

**Information beyond the hard bit:** 0.010 to 0.012 bits per readout about that readout's own two flags
(shuffled baseline 0.0001 to 0.0007 bits; the flags carry 1.75 bits). Real, but about 0.6% of what there is to know.

**Soft decoding check** (full software decoder, all shots): soft weights cut the logical error rate by 8% to
11% without resets (e.g. 0.250 to 0.227 at 10 rounds; paper: 0.249 to 0.228). My hard and soft numbers match
the published ones to within 0.004. With resets the paper's literal weighting rule did not help in my hands;
a modified one did.

**Can the analog signal tell us what kind of error occurred, and is there exploitable physics?** Only partly:
one soft value separates "borderline" from "confident" and shows leakage on the one qubit that has much of it,
but it cannot tell noise from decay for an individual readout, and most misreads and most flags carry no
warning at all. The exploitable physics is modest: a one-sided borderline band (one comparator) and, on some
qubits, a leakage marker from the second voltage. For a predecoder this device is worse than every simulation
in phases 1 to 6 assumed (f_hard 0.67 to 0.86 against 0 to 0.6), so by lookup, on a different device and code,
stage R's coverage gain would be about 1 to 2 percentage points or less instead of 3 to 11.

Predictions: 8 of 13 right, 2 half right; wrong on f_hard (predicted 0.70 and 0.45) and on noise being the majority of
misreads. Details, per-qubit numbers and failures: RESULTS.md "Phase 8"; rerun with `./run_phase8.sh`.
