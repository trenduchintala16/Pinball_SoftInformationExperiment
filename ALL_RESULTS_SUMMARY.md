# Pinball_FalsePositive: consolidated results, phases 1 to 8

Written 2026-12-17. Replaces the phase 1 to 5 summary. Readers: computer architects.

**Labels.** Every number carries its phase, experiment, conditions, and a source tag: `[sim]` (simulation), `[real: Willow]` (Google Willow, public detection-event data), `[real: Ankaa-2]` (Rigetti Ankaa-2, public analog readout data, Zenodo 10.5281/zenodo.13961129). d is the code distance, p the gate error rate. Numbers were checked against the JSON under `artifacts/` on their branch; exceptions and brief-against-JSON differences are in section I.

**Terms, one line each.**
- *Surface code, distance d*: the error-correcting code; larger d tolerates more errors and needs about d² check qubits.
- *Flag*: a parity check whose value changed between rounds; the raw sign of an error.
- *Window* or *block*: d or d+1 consecutive rounds of flags, the unit a predecoder works on.
- *Predecoder*: a small circuit beside the qubits that fixes easy windows itself and *forwards* the rest. Pinball is one (arXiv:2512.09807).
- *MWPM*: minimum-weight perfect matching, the standard full software decoder.
- *Coverage*: share of windows the predecoder resolves alone. *Wrong window*: one it resolved and got wrong.
- *LER*: logical error rate, how often the protected qubit ends up wrong.
- *Misread*: a readout whose recorded bit is wrong. *Soft information*: the analog value behind the bit, used as a confidence.
- *FPR*: share of correct readouts the confidence test marks as suspicious. *f_hard*: share of misreads it fails to mark at that FPR (0 is ideal).
- *SI1000*: the standard simulated noise model for superconducting qubits, with one parameter p.
- *T1*: qubit lifetime. *Leakage*: the qubit leaves its two working states.
- *Stage R (rescue)*: an added stage that resolves a forwarded window if it looks like a known pattern plus one misread and that readout has low confidence (the *veto*).
- *Misread oracle*: an ideal fixer that knows every misread; the ceiling for any misread-based method.
- *`fit`*: the Willow benchmark's best simulated noise model, 25 parameters fitted per patch to the real flag statistics.
- *Pinball-G*: Pinball-style rules derived automatically from an error model, needed because Google's circuit differs from Pinball's.

## A. The trail of questions

| # | Question | Short answer | Most important number | Phase, source |
|---|---|---|---|---|
| 1 | Does soft readout information make Pinball more accurate? | A little, and only where Pinball is already accurate. | A confidence gate removes 30% of wrong windows at d = 5 (360 → 253 per 1M, p = 1e-3, ideal confidence). Pinball's LER cost is already small: +17% / +19% / +5% over MWPM at d = 3 / 5 / 7. | 1, 2A `[sim]` |
| 2 | Does it let Pinball resolve more windows, and how much, safely? | Yes, by a few points. Larger gains came from marking too many good readouts. | Stage R at d = 15, p = 1e-3: +3.1 points at FPR 1%, +4.1 to +4.4 at FPR 3% (93% of rescues true); 0 new wrong windows in 20M at d = 11. | 2, 3, 4b `[sim]` |
| 3 | What is the ceiling for any misread-based method? | About 12 points of coverage at d = 15. Most forwarded windows are hard for other reasons. | Oracle coverage 52.0 to 52.2% against 39.3 to 39.7% (d = 15, p = 1e-3); never above 46.7% of forwarded windows for readout error 0.1% to 2%. | 3 D1, 6 A `[sim]` |
| 4 | What decides how much Pinball forwards? | Two faults landing close together anywhere in the window. | −ln(coverage) = 80.9 · d^3.32 · p^1.95 on the standard circuit, d = 5 to 15. It overestimates on Willow (section B). | 1 to 5 `[sim]`; 7 `[real: Willow]` |
| 5 | Where does Pinball lose accuracy, including in continuous operation? | Not in its rules; its wrong windows vanish with d. The loss is at the seams between windows. | Wrong-window rate at p = 1e-3: 3.7e-3 (d = 3), 2.0e-5 (d = 7), 6.7e-8 (d = 11). Stitching windows costs 3.5x LER; MWPM window by window with no predecoder costs 163x (d = 7). | 1, 2A, 3, 5 D7 `[sim]` |
| 6 | What does Pinball's computation cost, and where is the energy? | The logic is near-minimal. The energy is in sending forwarded windows out. | About 1,042 three-gate cells, 4,000 gates at d = 21. Forwarding estimated at 0.5 mW per logical qubit, 20 times the predecoder's low-power draw (d = 21, p = 1e-3). An estimate, not a measurement. | 5 Q5 (RTL count, arithmetic) |
| 7 | Does soft information help more when readout error is larger, or inside a belief-propagation (BP) predecoder? | No to both. | Best realistic stage-R gain over readout error 0.1% to 2%: +4.39 points. Soft priors made BP converge less often (second-stage calls 68.0% → 78.5%, surface code d = 7). | 6 A, B `[sim]` |
| 8 | What does real analog readout look like, and how many real misreads carry a warning? | Two clusters 3.4 to 4.4 widths apart. Most misreads look confident. | f_hard = 0.855 at FPR 1%, 0.667 at FPR 3% (qubit 50, known states). Simulations assumed 0, 0.5 or 0.6. | 8 B2 `[real: Ankaa-2]` |
| 9 | Can the analog signal identify the type of error? | Only partly: borderline against confident, and leakage on one qubit. Not noise against decay. | Misreads on qubit 50: 42% noise, 42% decay during readout, 16% inside the wrong cluster. About 4 flags in 5 come with no warning. | 8 B3, C4 `[real: Ankaa-2]` |
| 10 | How does a Pinball-style predecoder behave on real Willow data? | It keeps its accuracy and covers far fewer blocks than simulation suggests. | Coverage 80.0% (d = 5), 46.0% (d = 7); standard simulation 96.4%, 88.6%; `fit` 83.3%, 52.3%. LER penalty x1.051, x1.004. | 7 `[real: Willow]` |
| 11 | Where does the leakage on the Rigetti device come from? | Undetermined: part depends on the previous readout, part does not. In effect one qubit. | Qubit 50 leaks with 3.06% chance per round after reading 1, 1.11% after reading 0 (ratio 2.8; state persistence explains 1.4). | 7 D `[real: Ankaa-2]` |

## B. Simulation against real hardware

"Standard" means SI1000 at p = 1e-3. For Willow there are three simulated models of the same circuits: `si1000` (standard), `uniform` (flat noise, 2e-3) and `fit`. Willow numbers use Pinball-G, the SI1000 prior, and the checks connected to the logical observable.

| Quantity | Simulated assumption or prediction | Real measurement | Simulation was |
|---|---|---|---|
| f_hard at FPR 1% and 3% | 0, 0.5 or 0.6 (phases 1 to 6). Pure noise at the real cluster separation: 0.34, 0.16. | 0.855, 0.667 on qubit 50; median of 8 qubits by model fit 0.845, 0.656 (phase 8 B2 `[real: Ankaa-2]`) | **Optimistic.** At FPR 10% the real value (0.43) is inside the simulated range, but phase 4b showed that FPR is unsafe. |
| Readout error | 0.5% stock SI1000; 0.1% to 2% (phase 6); 1.2% calibrated model (phases 2C to 4b) | 3.3% (0 read as 1), 5.3% (1 read as 0) on qubit 50 (phase 8 `[real: Ankaa-2]`). Not available for Willow. | **Optimistic** for this device. |
| Coverage, d = 5 | 97.6% upstream Pinball (phase 1); 96.4% `si1000`; 72.6% `uniform`; 83.3% `fit` | 80.0%, 8 patch-and-basis units (phase 7 `[real: Willow]`) | Standard **optimistic** by 16 points; `fit` by 3.3 ± 0.3. |
| Coverage, d = 7 | 92.4% upstream (phase 1); 88.6% `si1000`; 28.0% `uniform`; 52.3% `fit` | 46.0%, one patch (phase 7 `[real: Willow]`) | Standard **optimistic** by 43 points; `fit` by 6.3. |
| LER penalty, predecoder + MWPM over MWPM | d = 5: +19% (phase 1), x1.346 `si1000`, x1.084 `fit`. d = 7: +5% (phase 1), x1.078 `si1000`, x1.007 `fit`. | x1.051 (d = 5), x1.004 (d = 7) (phase 7, rounds 10, 13, 30 `[real: Willow]`) | **Pessimistic or about right.** No extra loss on hardware. |
| Whole runs the predecoder decides alone, d = 7 | 75.7% `si1000` (85 / 81 / 61% at 10 / 13 / 30 rounds); 26.9% `fit`; 37.9% upstream Pinball over 40 rounds (phases 3 D4, 5 D7) | 22.0% (36.3 / 26.2 / 3.6% at 10 / 13 / 30 rounds) (phase 7 `[real: Willow]`) | Standard **optimistic**; `fit` slightly optimistic. |
| Bursts (8 or more flagged rounds around one data qubit) per 10,000 runs | d = 7: 0.6 `fit`, 8.2 `si1000`. d = 5: 0.5 `fit`. | 47 (d = 7), 22 (d = 5) (phase 7 C4 `[real: Willow]`) | **Optimistic**, 45 to 75 times against `fit`. Little effect on coverage: masking bursts rescues 0.6% of forwarded d = 7 blocks. |
| Gain from soft decoding at the full decoder | No like-for-like simulation. Nearest: BP+OSD on a [[72,12,6]] code, LER −13% with ideal confidence, +0.7% at f_hard = 0.5, +27% (worse) at 2% readout error (phase 6 B). Literature: −6.8%. | LER −7% to −11.5% with MWPM, 6 to 26 rounds (phase 8 C6, 8 qubits, no resets `[real: Ankaa-2]`) | **Pessimistic or inconclusive**: different code and decoder. |

Reading: standard simulation overstates what a predecoder covers, how often it decides alone, and how useful soft information is. It does not understate the accuracy cost. A device-fitted simulation closes most of the coverage gap; the last 3 to 6 points are unexplained.

## C. What soft information is good for

**1. A safety veto that makes the rescue stage trustworthy.** Evidence: simulation.
- *Shown.* With the veto, 90% to 97% of rescues have a real misread behind them, and no new wrong windows appear in 10M to 30M windows at d = 11 (phases 3 D3, 4b B5, 6 `[sim]`). Without it (phase 2, d = 15, p = 1e-3 `[sim]`): coverage gain 13.8 points instead of 10.7, only 79% of rescues true, coverage above the oracle ceiling (53.1% against 52.2%), and new wrong windows at d = 7 go from 1 to 7 per 500k. Stage U, which accepts any consistent misread story, is 32% true and adds 21 wrong windows per 30M at d = 11 (phase 3 D3). On Willow, a rescue with no confidence signal (masking bursts) left 4 wrong in 27 rescued runs where MWPM had 3 (phase 7 C5, one configuration `[real: Willow]`).
- *Size.* It buys safety, not coverage; it protects +3 to +4 points at d = 15.
- *Not shown.* The veto on real hardware.
- *Strongest objection.* At the real f_hard the veto also blocks most true rescues. Reading the simulated tables at 0.67 to 0.86 gives about +1 to +2 points or less (phase 8 Q6, a lookup). A safe stage that rescues almost nothing is not worth a pipeline stage.

**2. A characterization result: usefulness is set by readout time relative to qubit lifetime.** Evidence: one real device, simulation in support.
- *Shown.* On Ankaa-2 the lifetime (13.2 μs) is about 14 times the readout pulse (964 ns). T1 alone predicts that 6.6% of 1s decay during readout; the fit finds 8.1%. State changes are 58% of qubit-50 misreads and mostly look like a confident 0 (phase 8 B3 `[real: Ankaa-2]`). In simulation with time-resolved readout, the gain from a better discriminator also tracks T1: MWPM LER −34% at 20 μs, −8% at 50 μs (phase 4b B3, d = 7 `[sim]`).
- *Size.* At FPR 1%, f_hard is 0.34 with noise alone and 0.855 as measured.
- *Not shown.* The trend across devices or readout durations: there is one device and one ratio.
- *Strongest objection.* Known states exist for one qubit on one day. A device whose lifetime is 100 times its readout could match the optimistic simulations.

**3. Soft decoding at the full decoder, and sending confidence only for forwarded windows.** Evidence: real data for the first; none for the second.
- *Shown.* Per-shot confidence weights in MWPM lower the logical error probability at all 12 run lengths, by 7% to 11.5% from 6 rounds on (0.2497 → 0.2273 at 10 rounds), within 0.004 of the published values (phase 8 C6 `[real: Ankaa-2]`). One readout carries 0.010 to 0.012 bits about its own flags beyond the hard bit (phase 8 D3).
- *Not shown.* Keeping the predecoder hard-decision and sending confidence bits only with forwarded windows has not been tested in any phase: neither its bandwidth nor its gain.
- *Size.* At most 11.5% in LER on real data; unknown for the forwarded-only idea.
- *Strongest objection.* The gain is on an 8-qubit experiment with logical error near 20% to 30%. With resets the paper's weighting rule made decoding worse from 12 rounds on. Partial confidence made BP+OSD worse in simulation (+27%, phase 6 B). And Willow forwards 54% of d = 7 blocks, so "only forwarded windows" saves little.

**4. A leakage flag from the second readout voltage.** Evidence: real data, one qubit.
- *Shown.* The second voltage, useless for telling 0 from 1, shows a third cluster on qubit 50. It grows from 1.6% of final readouts (4 rounds) to 4.0% (26 rounds), reads as 1 in 99.9% of cases, persists (0.22 chance of staying against 0.02 of entering), and raises the other checks' flag rates by 2.7 to 5.1 points (phase 8 Q5, phase 7 D `[real: Ankaa-2]`). Hardware: one comparator and one stored bit.
- *Not shown.* That any decoder does better with the flag; that the cluster is leakage, by independent calibration; a second device.
- *Size.* One of four check qubits; two more show 0.1% to 0.35%, possibly noise.
- *Strongest objection.* One qubit. The device's authors already lowered readout power to avoid leakage, so a better-tuned device may have nothing to flag.

## D. Evidence map for a possible paper

| Candidate claim | Supporting results | Strength | Main gap a reviewer would raise |
|---|---|---|---|
| On real hardware a rule-based predecoder keeps its accuracy but covers far fewer blocks than standard simulations suggest. | Coverage 80.0%, 46.0% against 96.4%, 88.6%; penalty x1.051, x1.004 against x1.084, x1.007 in `fit`; MWPM reproduced exactly on 84 of 84 leaderboard configurations (phase 7). | One real device | One d = 7 patch. Pinball-G, not Pinball. Standard simulation at 1e-3 is a weak baseline: Willow's flag rate matches p near 2.3e-3. The honest gap is 3 to 6 points against `fit`, cause not found. |
| Coverage follows a simple law in code distance and error rate. | Fit over d = 5 to 15; agrees with the Pinball paper's d = 21 figure (phases 1 to 5). | Simulation only | On Willow it predicts 86 to 90% and 68% where real data give 78 to 82% and 45 to 47%. It is 5 and 16 points off even in simulation of Google's circuit. |
| Predecoders are defined on isolated blocks; in continuous operation they rarely decide alone. | Whole d = 7 runs decided alone: 22% on Willow (3.6% at 30 rounds), 37.9% in standard simulation. Stitching costs 3.5x LER; sending the raw history costs 1.02x but forwards 61% of runs (phases 3 D4, 5 D7, 7). | Simulation and one real device | Overlapping windows, the standard fix, were never tested. "Decides the whole run" is stricter than a real system needs. |
| Soft readout information is a weak lever for predecoding, in simulation and on real data. | Oracle below 50% of forwarded windows; realistic gain at most +4.39 points (phase 6). Real f_hard 0.67 to 0.86; 4 flags in 5 carry no warning; 0.010 to 0.012 bits per readout (phase 8). | Simulation and one real device | No predecoder was run on real soft data. The device is small with T1 = 13 μs. The step from f_hard to coverage is a lookup. |
| Pinball's logic is near-minimal; the energy is in forwarding. | Gate and register counts from the RTL; forwarding about 20 times the predecoder's draw (phase 5 Q5). Low real coverage points the same way (phase 7). | Arithmetic on published constants | Nothing was synthesized or measured. One operating point, simulated coverage. |

## E. Numbers safe to quote

1. Upstream Pinball coverage at p = 1e-3: **97.6% (d = 5), 92.4% (d = 7), 39.3 to 39.7% (d = 15)**. Isolated windows, SI1000 (phases 1 to 4b `[sim]`).
2. Coverage law **−ln(coverage) = 80.9 · d^3.32 · p^1.95**, d = 5 to 15, standard circuit, isolated windows (phases 1 to 5 `[sim]`). Does not transfer to Willow.
3. Pinball LER over MWPM at p = 1e-3: **+17% (d = 3), +19% (d = 5), +5% (d = 7)**, paired shots (phase 1 `[sim]`).
4. Pinball wrong-window rate at p = 1e-3: **3.7e-3 (d = 3), 2.0e-5 (d = 7, 492 in 25M), 6.7e-8 (d = 11, 2 in 30M)** (phases 1, 2A, 3 D3 `[sim]`).
5. Stage R at d = 15, p = 1e-3: **+3.1 points at FPR 1% (97% true), +4.1 to +4.4 at FPR 3% (93% true)**; time-resolved readout model, T1 = 50 μs (phase 4b `[sim]`).
6. Stage R at d = 11: **0 new wrong windows in 30M** (f_hard = 0.6), **20M** (FPR 1%), **10M** (FPR 3%, f_hard = 0.5, readout error 1%) (phases 3, 4b, 6 `[sim]`).
7. Rescue without the veto, d = 15: **+13.8 points, 79% true, above the oracle ceiling** (phase 2 `[sim]`).
8. Misread-oracle ceiling, d = 15, p = 1e-3: **52.0 to 52.2%** coverage (phase 3 D1); at most **46.7%** of forwarded windows over readout error 0.1% to 2% (phase 6) `[sim]`.
9. Largest realistic stage-R gain in phase 6: **+4.39 points** (d = 15, p = 5e-4, readout error 1%, f_hard = 0.5, FPR 3%) `[sim]`.
10. Soft priors in BP, surface code d = 7: second-stage calls **68.0% → 78.5%**; at 2% readout error **71.7% → 93.1%** (phase 6 B, f_hard = 0.5 `[sim]`).
11. Windowing, d = 7, p = 1e-3, 5 windows: stitched Pinball **3.5x** continuous MWPM; windowed MWPM with no predecoder **163x** (phase 5 D7 `[sim]`).
12. Real f_hard: **0.855 [0.838, 0.871] at FPR 1%; 0.667 [0.644, 0.689] at FPR 3%** (phase 8 B2, qubit 50, 20,000 shots per state `[real: Ankaa-2]`).
13. Real readout error **3.3% and 5.3%** on qubit 50; T1 = 13.2 μs, readout pulse 964 ns (phase 8 `[real: Ankaa-2]`).
14. Real misread types: **42% noise, 42% decay during readout, 16% inside the wrong cluster** (phase 8 B3, qubit 50 `[real: Ankaa-2]`).
15. Flags are **1.5 to 1.7 times** more likely when a readout is marked at FPR 1%; the soft value adds **0.010 to 0.012 bits** per readout (phase 8 C2, D3, four check qubits, no resets `[real: Ankaa-2]`).
16. Soft decoding with MWPM: logical error probability **−7% to −11.5%**, 6 to 26 rounds, no resets, 100,000 shots each (phase 8 C6 `[real: Ankaa-2]`).
17. Coverage on Willow: **100% (d = 3, by construction), 80.0% (d = 5), 46.0% (d = 7)**; `fit` 83.3%, 52.3%; standard simulation 96.4%, 88.6% (phase 7, 15 run lengths, both bases).
18. LER per round, Pinball-G + MWPM over MWPM on Willow: **x1.079, x1.051, x1.004** at d = 3, 5, 7 (phase 7, rounds 10, 13, 30 `[real: Willow]`).
19. Whole d = 7 runs decided by the predecoder alone on Willow: **22%** (36% at 10 rounds, 3.6% at 30) (phase 7 `[real: Willow]`).
20. Leakage on qubit 50: **1.6% → 4.0%** of final readouts from 4 to 26 rounds; onset **3.06% per round after a 1, 1.11% after a 0** (phase 7 D, no resets `[real: Ankaa-2]`).

## F. Claims withdrawn or superseded

**New in this version.**
- *"The decisive unmeasured quantity is the real f_hard."* Now measured on one device: 0.855 and 0.667, above the most pessimistic simulated value (0.6).
- *"Stage R safely buys +3 to +4.4 points at d = 15."* True only for the simulated readout models. At the measured f_hard the expected gain is about +1 to +2 points or less (a lookup, not a measurement). The earlier +10.7, +5.8 and +4.6 points (phase 2) are further out of reach.
- *"Coverage is 97.6% and 92.4% at d = 5 and 7"* as a guide to hardware. Willow: 80.0% and 46.0%.
- *"The coverage law predicts coverage"* in general. It holds for the standard circuit with isolated windows; on Willow it is about 8 points (d = 5) and 22 points (d = 7) too high.
- *"Pinball costs +5% LER at d = 7"* as a deployment figure. On Willow it is x1.004, because the predecoder decides only 22% of runs, not because it is more accurate: on the runs it decides, its error rate is 1.1 to 1.2 times MWPM's.
- *"Spend soft information on a better discriminator"* (phase 4b). Still simulation only. The public Rigetti data hold one integrated value per readout, so it cannot be tested; moving the threshold gains at most about 2% (phase 8 D2).
- *A burst rule for the predecoder* (phase 7). Dropped: masking bursts rescues 0.6% to 1.1% of forwarded blocks and the rescued runs are often wrong.
- *Wrong-window rate 1.2e-5 at d = 7* (old summary, 6 events). The 25M-shot census gives 2.0e-5.
- *Pre-registered predictions that failed.* Phase 6: soft rescue "moderate" at high readout error (measured minor); soft priors help BP on the BB code (no change, 0.98x to 1.00x). Phase 8: f_hard 0.70 and 0.45; noise is the majority of misreads (42%). Phase 7: d = 7 coverage 58% (46.0%); LER ratio 1.2 at d = 7 (1.004); d = 3 coverage 96% (100% by construction).

**Carried over from phases 1 to 5, still withdrawn.**
- Phase 4: "the CUSUM discriminator is best" and "trace-aware readout triples stage R's gain" (both from comparing at FPR 7% against 49%); its +11.6 points at d = 15 (needs FPR 49%); its absolute coverages (pipeline failed validation; phase 4b replaced them).
- HeraldRescue (act on a "decay happened" flag): no gain. Phase 8 agrees: real decays mostly look confident.
- Stage U, partial forwarding, and local exact decoding: more coverage or less traffic, measurably unsafe. Partial forwarding gives 12,158 logical errors in 20M at d = 11 where MWPM gives 67, even with one ideal decode of what is left.
- Phase 2's "LER unchanged at d ≤ 7 with R": d = 7 is the weak spot (1 to 6 new wrong windows at three d = 7 grid points in phase 6).
- Every confidence number from phases 1 to 3 is an upper bound.

## G. Open questions, ranked by how much they would change the conclusions

| Rank | Question | Why it matters | Data needed | Public? |
|---|---|---|---|---|
| 1 | What causes the 3 to 6 point coverage gap between Willow and `fit`? | Decides whether the shortfall is a modelling detail or a design requirement. Measured candidates: flag correlation beyond one round (0.003 to 0.004 real, 0 in `fit`), uneven checks. | Willow detection events; add one feature at a time to `fit`. | Yes |
| 2 | Does hardware coverage keep falling at d ≥ 9? | At 46% for d = 7 the predecoder is already marginal. | Surface-code memory data at d ≥ 9. | No; none exists |
| 3 | What is f_hard when lifetime is long compared with readout? | Decides whether "weak lever" is general or specific to Ankaa-2. | Analog readout with known states from a Willow-class device. | No |
| 4 | How should a predecoder be used in continuous operation? | It decides 22% of d = 7 runs alone; overlapping windows were never tested. | Willow detection events (runs up to 250 rounds). | Yes |
| 5 | Does confidence sent only with forwarded windows keep the soft-decoding gain at lower bandwidth? | The one constructive soft-information idea left, untested. | Analog readout from a memory experiment at d ≥ 5, or simulation with the measured readout model. | Real: no. Simulation: possible now |
| 6 | Is stage R worth anything at the real f_hard? | Replaces the lookup in C.1 with a number. | Simulation at f_hard 0.67 to 0.86 with the measured misread mix. | No real data needed |
| 7 | Is the Rigetti leakage caused by readout? | Decides whether a leakage flag is a lasting need. | Runs at several readout powers. | No |
| 8 | Where is the energy, measured? | The forwarding claim rests on arithmetic. | Synthesis of the RTL and a link power model. | RTL yes; measurement no |

## H. Limits

- The simulations use simplified noise: SI1000, isolated windows, and readout models that the real data showed to be optimistic.
- The Willow data stop at distance 7, with one distance-7 patch, and have no analog readout.
- The Rigetti data are one device with 8 qubits (4 check qubits), 4 to 28 rounds, known prepared states for one qubit. It is not a surface-code memory, so Pinball cannot run on it.
- The predecoder run on Willow is Pinball-G, an automatically derived variant, validated against Pinball on the standard circuit (97.80% against 97.63% at d = 5; 92.78% against 92.28% at d = 7). It is a software model.
- No experiment combines real soft readout with a predecoder. Every statement linking the two is an inference across two devices.

## I. Verification notes

**Not verifiable against JSON.**
- The coverage-law coefficients are stored in no JSON. They reproduce the census JSON within 1.4 points at p = 5e-4 and 1e-3, d = 5 to 15.
- The hardware inventory and energy estimate come from the Verilog, the Pinball paper's constants, and arithmetic.
- The burst-masking count (4 wrong in 27) is one hand-inspected configuration recorded only in RESULTS.md.
- The Pinball paper's d = 21 figure, the literature value (−6.8%), and the Rigetti readout settings come from papers.
- The stage-R gain at real f_hard (+1 to +2 points) is arithmetic on simulated tables.
- Taken from RESULTS.md without a separate JSON check: the threshold-shift gain, the law's predictions at Willow's effective p beyond the two d = 7 entries, and the leakage shares of qubits 36 and 52.

**Brief or old summary differs from JSON; JSON used.**
- Phase 6 brief: oracle share in the mild regime 15% to 28%; JSON maximum 29.8%.
- Phase 8 brief: 7% to 8% of 1s decay during readout; JSON has 6.6% predicted, 8.1% fitted. The brief's soft-decoding gain "8% to 11%" is 7.1% to 11.5% over 6 to 26 rounds in the JSON.
- Old summary: d = 7 wrong-window rate 1.2e-5; JSON (25M shots) 2.0e-5.
- Old summary: 12,125 extra errors for partial forwarding; JSON has 12,158 errors against 67.
- Old summary's wrong-window counts for stage R and stage U at d = 7 were not located in the JSON in this pass and are not quoted.
