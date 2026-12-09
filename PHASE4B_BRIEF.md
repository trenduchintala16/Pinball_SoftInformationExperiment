# Phase 4b in brief: a fair comparison of readout discriminators

Pinball is a fast pre-decoder: it resolves easy measurement windows itself and forwards hard ones to a slow decoder. "Coverage" is the share it resolves. Stage R rescues windows that look hard only because a readout was misread; it may blame a readout only if the discriminator (the circuit that turns the readout signal into a bit) flags it. Phase 4 said a cheap trace-aware discriminator (D3, CUSUM) beat even the exact Bayesian one (D2). Phase 4b checks that at equal false-alarm rate (FPR: the share of *correct* readouts a discriminator flags). All numbers are simulation at error rate p = 1e-3.

**Validation: now passes.** The phase-4 miss came from the finite library of simulated readouts (its realized error was 0.5126% instead of 0.5000%), not from the calibration formula. Libraries are now built with exact shares of misreads. New pipeline vs reference coverage: 92.398% vs 92.390% at d = 7 and 70.637% vs 70.646% at d = 11, both within 0.3 standard errors `[trace T1=inf, D0]`.

**Phase 4 compared discriminators at very different false-alarm rates.** At its threshold, boxcar (D0) flagged 7% of correct readouts, D2 29% and D3 49%. Flagging half of everything is why D3 seemed to miss nothing. At equal FPR they are close `[trace T1=50]`:

| discriminator | misread rate | misreads caught at FPR 0.1% | at FPR 1% |
|---|---|---|---|
| D0 boxcar | 0.500% | 15% | 56% |
| D3-K8 CUSUM | 0.484% | 19% | 59% |
| D2 exact Bayes | 0.454% | 17% | 61% |

D2 has the fewest misreads at every qubit lifetime T1, as theory requires. At low FPR D3 catches a slightly larger share only because it makes more misreads and the extra ones are easy to flag.

**Stage R at equal FPR (1%, the best of the three tested)** `[trace T1=50, Dk, FPR=1e-2]`. Coverage without rescue -> with rescue; traffic = how much less is forwarded than with boxcar and no rescue:

| | d = 7 | d = 11 | d = 15 |
|---|---|---|---|
| D0 | 92.38 -> 92.82%, 1.06x | 70.55 -> 72.41%, 1.07x | 39.30 -> 42.33%, 1.05x |
| D3-K8 | 92.54 -> 92.98%, 1.09x | 71.06 -> 73.01%, 1.09x | 40.06 -> 43.25%, 1.07x |
| D2 | 92.77 -> 93.20%, 1.12x | 71.80 -> 73.68%, 1.12x | 41.12 -> 44.23%, 1.09x |

The rescue adds the same amount with every discriminator (+3.0 to +3.2 points at d = 15), and 97% of rescues have a real misread behind them. Phase 4's 51% at d = 15 reproduces (50.9%) only at D3's 49% false-alarm rate, where 37% of rescues blame a readout that was read correctly; that is also why it exceeded the "oracle" ceiling (coverage if true misreads were known). At equal FPR nothing exceeds the ceiling. How much the rescue gains is set by the false-alarm rate allowed, not by the discriminator.

**What a better discriminator buys without any rescue** (D0 -> D2; LER = logical error rate with the slow decoder alone, d = 7):

| T1 | misread rate | LER | coverage at d = 15 |
|---|---|---|---|
| 20 us `[trace T1=20]` | 0.50 -> 0.30% | -34% | 38.4 -> 47.2% |
| 50 us `[trace T1=50]` | 0.50 -> 0.45% | -8% | 39.3 -> 41.1% |
| 100 us `[trace T1=100]` | 0.50 -> 0.46% | -10% | 39.5 -> 41.1% |

The benefit is large when the qubit lifetime is short and modest otherwise.

**Safety.** At d = 11, in 20 million windows, rescue at 1% FPR created 0 new wrong windows with each of D0, D3-K8 and D2 (95% bound: 1.5 per 10 million) `[trace T1=50, Dk, FPR=1e-2]`.

**Device-calibrated readout** (1.2% error, T1 = 23 us) `[device]`. At d = 7 the phase-4 setting added 8 to 17 wrong windows per million. At FPR 0.3% or lower the added wrong windows are too few to distinguish from zero (at most 4 in 4 million), but the rescue then gains only +0.3 points of coverage instead of +3. Wrong windows fall in step with the number of rescues; no threshold makes a rescue at d = 7 safer, only rarer. At FPR up to 3% the slow decoder would have been wrong on about as many of those same windows. At d = 11 there were none in 1 million.

**Verdict on compute (Q5): "compute matters", but only a little.** By the rule fixed in advance, D3-K8 is not enough: its d = 15 coverage is 0.92 points below D2's (limit 0.5). The benefit saturates at D2c-K8, the Bayesian model run on 8 partial sums of the trace: about 2x the operations of a boxcar, one multiplier, 0.42 points below D2. The full D2 costs 107x and is not needed. The in-fridge reader needs a small fixed-function block, not heavy compute.

**Changes to phase-4 claims.** Confirmed: boxcar's confident-misread fractions; the d = 15 baseline numbers; heralds add nothing; rescue is safe at d = 11. Corrected: validation; "trace-aware readout removes confident misreads" (only at 29-49% false alarms); the 51% coverage. Withdrawn: "D3 is the best discriminator and D2 slightly worse"; "trace-aware readout triples what the rescue buys"; "boxcar-cost hardware suffices".

Full tables: RESULTS.md, section "Phase 4b". Predictions written beforehand: docs/phase4b_predictions.md (the Q5 verdict was predicted wrongly).
