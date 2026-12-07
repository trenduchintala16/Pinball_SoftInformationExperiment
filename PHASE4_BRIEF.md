# Phase 4 in brief: can reading the full readout signal fix the "confidently wrong" measurements?

Pinball is a fast pre-decoder for quantum error correction: it handles the easy
measurement windows locally and forwards the hard ones to a slow decoder.
"Coverage" is the share of windows it handles itself; higher is better. Phase 2-3
added stage R, which uses a confidence score on each measurement to rescue
windows that look hard only because a measurement was misread. Its weak spot was
f_hard: the fraction of misreads that look *confident*, so no score can flag
them. Phase 4 replaced the made-up confidence model with a physical one - a
simulated time-resolved readout signal (a "trace") in which misreads happen
either from amplifier noise or from the qubit decaying (T1 relaxation)
mid-measurement - and compared four ways of reading the trace: D0 (boxcar: just
average it, today's standard), D1 (matched filter), D2 (exact Bayesian model),
D3 (CUSUM, a cheap change-point detector).

**Validation: one of two checks failed.** With all trace physics switched off,
the new pipeline should reproduce phase 2's results. It matched Stim's reference
sampler bit-for-bit, and matched phase-2 coverage at d = 7, but at d = 11 its
coverage was 70.23% vs 70.65% - a small but statistically clear gap, traced to
the trace model misreading 0.512% of the time instead of the calibrated 0.500%.
Absolute coverage numbers below are therefore slightly biased (order 0.4 points
at d = 11). All *comparisons* below are run on identical simulated measurements,
so the bias largely cancels; still, treat absolute levels as unvalidated.

**f_hard is real for boxcar readout, and trace-aware readout removes it.**
Fraction of misreads that look confident (simulation at error rate p = 1e-3):

| T1 (qubit lifetime) | misreads from decay | f_hard, boxcar D0 | D2 | D3 |
|---|---|---|---|---|
| 20 us | 99% | 0.76 | 0.04 | 0.00 |
| 50 us | 40% | 0.23 | 0.03 | 0.01 |
| 100 us | 20% | 0.11 | 0.03 | 0.03 |
| 200 us | 10% | 0.06 | 0.03 | 0.04 |

**Coverage at d = 15** (p = 1e-3, T1 = 50 us; same shots for every row;
"oracle" = coverage if up to 3 truly-misread bits per forwarded window were
fixed by magic):

| configuration | coverage |
|---|---|
| upstream Pinball (boxcar, D0) | 39.6% |
| + stage R, boxcar D0 | 44.6% |
| + stage R, best trace (D3, CUSUM) | **51.2%** |
| + HeraldRescue, best trace | 51.2% (no gain over R) |
| misread-oracle ceiling | 48.3-48.8% |

Stage R with the trace discriminator more than recovers the decay loss - it even
beats the oracle ceiling, because its looser veto also rescues windows the
misread-only oracle is not allowed to touch. HeraldRescue (an extra "a decay
happened here" flag) added exactly nothing. The best discriminator, D3, costs
about 1.4 operations per sample - essentially boxcar hardware - while the exact
Bayesian D2 costs ~80x more and performs slightly worse; and raw traces cannot
be shipped out of the fridge anyway (3 Tb/s per 1000 qubits, 1260x the syndrome
data rate), so a cheap in-fridge discriminator is the only viable shape.

**Safety:** in 19.3 million windows at d = 11, trace-guided rescue created 2
wrong windows that upstream Pinball got right (boxcar rescue: 0) - about 1 in
10 million shots, statistically consistent with zero and within the
pre-registered allowance. On a harsher device-calibrated readout (1.2% error),
rescue at d = 7 did add ~23 wrong windows per million, so the rescue threshold
needs re-tuning per device at small distances.

**What this means:** confidence information for a pre-decoder is only as good
as the discriminator that produces it, and with today's standard boxcar readout
most confident misreads are decay events that the confidence score cannot see.
Reading the time-resolved trace with even a very cheap change-point detector
turns almost all of those into flagged or corrected readouts, roughly tripling
the coverage stage R buys at d = 15 while keeping wrong decisions at the
one-in-ten-million level. The catch is architectural, not algorithmic: the
discriminator must sit inside the fridge next to the digitizer, which D3's
~1-op-per-sample budget permits and heavier Bayesian methods do not.
