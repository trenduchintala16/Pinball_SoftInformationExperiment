# Phase 9 part B summary (simulation: rotated surface code memory, SI1000 p = 1e-3)

## Validation: hard MWPM logical error rate per window

| d | readout model | shots | errors | this pipeline | DEM-level reference (phases 1-3 method) | difference / se |
|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 12000000 | 7649 | 6.374e-04 | 6.310e-04 +- 1.3e-05 | +0.4 |

## Logical error rate per window, every decoder on identical shots

| d | model | f_hard at FPR 1% / 3% | hard everywhere | soft everywhere: full / 1 bit / 2 bits / 1 bit one-sided | Pinball + hard | Pinball + soft on forwarded: full / 1 / 2 / one-sided | Pinball+R + hard | Pinball+R + soft on forwarded: full / 1 / 2 / one-sided |
|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 0.29 / 0.08 | 6.374e-04 | 5.347e-04 / 5.494e-04 / 5.372e-04 / 5.909e-04 | 7.739e-04 | 7.043e-04 / 7.167e-04 / 7.068e-04 / 7.430e-04 | 7.746e-04 | 7.052e-04 / 7.175e-04 / 7.077e-04 / 7.438e-04 |

## Soft gain, where the errors are, and what forwarded-only keeps

| d | model | soft-everywhere gain over hard, full precision [95%] (z) | 1 bit keeps | 2 bits keep | one-sided 1 bit keeps | forwarded share of windows (Pinball / +R) | hard-MWPM errors inside forwarded windows | soft-on-forwarded-only keeps, of soft-everywhere gain: full [95%] / 1 bit | same with Pinball+R: full |
|---|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 16.1% [14.9, 17.4] (z = 22.9) | 86% [82, 90] | 98% [95, 100] | 45% [40, 50] | 2.4% / 2.3% | 62.8% [62, 64] | 68% [64, 72] / 65% [61, 69] | 68% [64, 71] |

## Traffic (bits per logical qubit per round, one basis) and ratio to hard Pinball

| d | model | hard everywhere | hard Pinball | soft everywhere 1 bit: fixed / sparse | Pinball + 1 bit on forwarded: fixed / sparse / entropy (ratio to hard Pinball) | Pinball + 2 bits: fixed / sparse / entropy (ratio) | Pinball + one-sided 1 bit: sparse (ratio) | Pinball + full precision (8 bits) (ratio) | suspicious share of forwarded readouts, 1 bit / 2 bits |
|---|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 12 | 0.29 | 24 / 17.3 | 0.57 / 0.42 / 0.35 (x2.00 / x1.47 / x1.21) | 0.86 / 0.54 / 0.44 (x3.00 / x1.88 / x1.55) | 0.40 (x1.40) | 2.6 (x9) | 3.3% / 9.0% |

Shots, soft-decoded share, core-hours: gauss_f0 d=5: 12000000 shots, 100% soft-decoded (phi = 1.0), 3.07 core-h

