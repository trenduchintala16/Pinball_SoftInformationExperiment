# Phase 7 brief: Pinball on real Willow data, and the source of the Rigetti leakage

Full tables and plots: `RESULTS.md`, "Phase 7". Terms: a *block* is d rounds of a run; *coverage* is the share
of blocks the predecoder clears alone; the rest are *forwarded* to the full decoder (MWPM). `fit` is the
benchmark's best simulated noise model (25 parameters fitted per patch). Willow numbers: convention (i)
(detectors tied to the logical observable), SI1000 prior, all 15 run lengths, X and Z, HF copy of the dataset.

**Validation.** MWPM gate: 3,635 errors, exact; 84 of 84 leaderboard configurations match shot for shot.
Pinball-G (rules derived automatically from the error model) against upstream Pinball on the standard circuit:
97.80% vs 97.63% (d=5), 92.78% vs 92.28% (d=7). Both gates pass.

**Sim-to-real (coverage per block).**

| d | Real Willow | `fit` | `syndrome` (rounds ≤70; real 80.7 / 50.4) | `si1000` 1e-3 | `uniform` 2e-3 | Real − `fit` |
|---|---|---|---|---|---|---|
| 3 | 100% (by construction) | 100% | 100% | 100% | 100% | 0 |
| 5 | 80.0% | 83.3% | 82.6% | 96.4% | 72.6% | −3.3 ± 0.3 points (8 patch/basis units) |
| 7 | 46.0% | 52.3% | 52.9% | 88.6% | 28.0% | −6.3 points (one patch) |

**Accuracy** (logical error per round, predecoder + MWPM over MWPM alone; rounds 10/13/30): real ×1.079,
×1.051, ×1.004 at d = 3, 5, 7; `fit` ×1.122, ×1.084, ×1.007. No extra accuracy loss on hardware. At d=7 the
loss is small mainly because the predecoder decides only 22% of runs by itself.

**Verdict by the pre-registered rule: "Hardware gap"** — d=7 coverage is 6.3 points below `fit` (line: 5),
on a single patch; the accuracy penalty equals simulation.

**What real forwarded blocks contain that simulated ones do not.** Long bursts (8+ rounds of excess flags
around one data qubit): 47 per 10,000 runs at d=7 against 0.6 in `fit`. Weak correlation in time beyond one
round (absent in `fit`). Slightly more leftover flags (1.82 vs 1.71 per block). Not different: how
concentrated the flags are; no drift over 250 rounds. **Burst-rule ceiling:** masking burst regions rescues
1.1% (d=5) and 0.6% (d=7) of forwarded blocks, the same as in `fit`, and rescued runs are often wrong. Bursts
are real but are not where the gap is; the gap's cause was not found.

**NVIDIA predecoder.** Its authors attribute the poor leaderboard result to models trained for a different
lattice layout with receptive fields wider than d ≤ 7, fed Willow data through a mapping. They argue this by
elimination (the gap also appears on all synthetic rungs); it is not tested directly.

**Rigetti readout settings stated in the paper:** pulse 964 ns + 336 ns ring-down, no reset in main runs;
photon number, readout power and per-qubit dispersive shift are not stated.

**Leaked share vs rounds** (Ankaa-2, stability-8, no reset; checks read every round, data qubits once at end;
both see 2 gates per round). Check = classifier at final readout; data = off-axis tail, since the classifier
cannot be calibrated on data qubits (so no check/data ratio).

| Run length | Check q50 | Checks q36, q52 | Data q51 | Data q37 |
|---|---|---|---|---|
| 4 rounds | 1.63% | 0.1–0.3% | 3.66% | 2.28% |
| 10 | 2.79% | 0.1–0.3% | 3.36% | 0.54% (fit artefact) |
| 18 | 4.35% | 0.2–0.3% | 4.09% | 2.96% |
| 26 | 4.02% | 0.24–0.25% | 3.98% | 2.15% |

**Onset on q50:** 3.06% per round after reading 1, 1.11% after reading 0, ratio 2.8 (with reset 2.1). State
persistence alone explains 1.4. **Q5 verdict: "mixed".** Part of q50's onset depends on its previous readout
state, which gates cannot cause; but onset after 0 could account for up to 58% of onsets, three other checks
with the same readouts barely leak, and the only growing data qubit (q51) is q50's gate partner.

**Next direction.** Find the cause of the 3–6 point coverage gap by adding one hardware feature at a time to
`fit` (time-correlated errors, uneven checks) until simulated coverage matches. Do not build a burst rule.
For leakage, the decisive experiment needs runs at several readout powers, which this dataset lacks.

**Limits.** Willow: d ≤ 7, one d=7 patch, no analog readout. Rigetti: one device, 8 qubits, leakage in effect
on one of them. `syndrome` rung run to 70 rounds only. Compute: about 25 core-hours, 70 minutes wall.
