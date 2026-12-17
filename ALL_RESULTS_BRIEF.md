# Pinball project, phases 1 to 8, in one page

Pinball is a small circuit beside the qubits that fixes the easy error-correction cases itself and forwards the hard ones to the full decoder; "coverage" is the share it handles alone. The project set out to learn whether the analog confidence behind each qubit readout ("soft information") could make Pinball more accurate or let it handle more. It ended with a different finding: soft information is a weak lever, and on real hardware the larger issue is that a rule-based predecoder covers far fewer cases than standard simulations suggest, while keeping its accuracy. Sources: simulation (phases 1 to 6), Google Willow data (phase 7), Rigetti Ankaa-2 analog readout data (phases 7, 8). Details and labels: ALL_RESULTS_SUMMARY.md.

| Question | Answer | One number |
|---|---|---|
| Does soft information make Pinball more accurate? | A little, where it is already accurate | 30% fewer wrong answers at distance 5 (simulation) |
| Does it let Pinball resolve more, safely? | A few points of coverage | +3 to +4 points at distance 15 (simulation) |
| What is the ceiling for fixing misreads? | Low; most hard cases are not misreads | 52% coverage against 39% (simulation) |
| What decides how much is forwarded? | Two faults landing close together | coverage = exp(−80.9 · d^3.32 · p^1.95) (simulation) |
| Where is accuracy lost? | At the seams between windows, not in Pinball's rules | 3.5x error rate when windows are stitched (simulation) |
| What does the computation cost? | Almost nothing; the energy is in forwarding | forwarding about 20x the logic (estimate) |
| Does soft information help more with worse readout, or in a BP predecoder? | No | best gain +4.4 points; BP converges less often (simulation) |
| How many real misreads carry a warning? | Few | 85% carry none at a 1% false-alarm rate (Ankaa-2) |
| Can the analog signal name the error type? | Only partly | 4 flags in 5 come with no warning (Ankaa-2) |
| How does a Pinball-style predecoder do on Willow? | Accurate, low coverage | 46% coverage at distance 7; error rate x1.004 (Willow) |
| Where does the Rigetti leakage come from? | Undetermined; in effect one qubit | 2.8x more likely after reading a 1 (Ankaa-2) |

**Simulation against hardware.**
- Coverage: standard simulation says 96% and 89% at distances 5 and 7; Willow gives 80% and 46%. A simulation fitted to the device gives 83% and 52%, still 3 to 6 points high, cause unknown.
- Accuracy cost of the predecoder: no worse on Willow than simulated (x1.05 and x1.004 at distances 5 and 7).
- Whole runs the predecoder decides alone at distance 7: 76% in standard simulation, 22% on Willow.
- Misreads with no warning: simulations assumed 0% to 60%; Ankaa-2 shows 67% to 86%. Readout error: 0.1% to 2% assumed, 3% to 5% measured.
- Soft information in the full decoder: 7% to 11.5% fewer logical errors on Ankaa-2, at least as good as the nearest simulation.

**Four roles for soft information.**
1. Safety veto for the rescue stage: works in simulation (without it only 79% of rescues are right), but at real warning rates it would also block most good rescues.
2. Characterization: its usefulness depends on readout time relative to qubit lifetime; on Ankaa-2 (lifetime 14 times the readout) over half of misreads are decays that look confident.
3. Soft decoding in the full decoder: real, 7% to 11.5% on Ankaa-2; sending confidence only for forwarded windows is untested.
4. Leakage flag from the second readout voltage: clear on one of four check qubits; no decoding benefit shown yet.

**Two best-supported directions.**
- A simulation-to-hardware study of predecoder coverage and continuous operation: it rests on real Willow data with the full decoder reproduced exactly, and the public data can also answer its main open question (the 3 to 6 point gap).
- Soft information as a measured negative for predecoding with one positive use (the full decoder): simulation and real data agree, and the remaining idea, confidence only for forwarded windows, can be tested in simulation with the measured readout model.

**Limits.** Simulations use simplified noise; Willow stops at distance 7 with one distance-7 patch and no analog readout. The Rigetti data are one device with 8 qubits, and the Willow predecoder is an automatically derived variant validated against Pinball, so no experiment combines real soft readout with a predecoder.
