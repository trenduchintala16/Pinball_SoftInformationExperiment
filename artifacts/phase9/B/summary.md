# Phase 9 part B summary (simulation: rotated surface code memory, SI1000 p = 1e-3)

## Validation: hard MWPM logical error rate per window

| d | readout model | shots | errors | this pipeline | DEM-level reference (phases 1-3 method) | difference / se |
|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 12000000 | 7649 | 6.374e-04 | 6.310e-04 +- 1.3e-05 | +0.4 |
| 5 | gauss_f0.5 | 12000000 | 7649 | 6.374e-04 | 6.310e-04 +- 1.3e-05 | +0.4 |
| 5 | gauss_f0.85 | 12000000 | 7649 | 6.374e-04 | 6.310e-04 +- 1.3e-05 | +0.4 |
| 5 | trace_T1_50 | 12000000 | 7589 | 6.324e-04 | 6.310e-04 +- 1.3e-05 | +0.1 |
| 7 | gauss_f0 | 6000000 | 695 | 1.158e-04 | 1.169e-04 +- 3.8e-06 | -0.2 |
| 7 | gauss_f0.5 | 4615000 | 542 | 1.174e-04 | 1.169e-04 +- 3.8e-06 | +0.1 |
| 7 | gauss_f0.85 | 3547500 | 414 | 1.167e-04 | 1.169e-04 +- 3.8e-06 | -0.0 |

## Logical error rate per window, every decoder on identical shots

| d | model | f_hard at FPR 1% / 3% | hard everywhere | soft everywhere: full / 1 bit / 2 bits / 1 bit one-sided | Pinball + hard | Pinball + soft on forwarded: full / 1 / 2 / one-sided | Pinball+R + hard | Pinball+R + soft on forwarded: full / 1 / 2 / one-sided |
|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 0.29 / 0.08 | 6.374e-04 | 5.347e-04 / 5.494e-04 / 5.372e-04 / 5.909e-04 | 7.739e-04 | 7.043e-04 / 7.167e-04 / 7.068e-04 / 7.430e-04 | 7.746e-04 | 7.052e-04 / 7.175e-04 / 7.077e-04 / 7.438e-04 |
| 5 | gauss_f0.5 | 0.64 / 0.52 | 6.374e-04 | 5.948e-04 / 6.036e-04 / 5.965e-04 / 6.184e-04 | 7.739e-04 | 7.455e-04 / 7.531e-04 / 7.472e-04 / 7.622e-04 | 7.743e-04 | 7.460e-04 / 7.536e-04 / 7.477e-04 / 7.627e-04 |
| 5 | gauss_f0.85 | 0.88 / 0.83 | 6.374e-04 | 6.338e-04 / 6.366e-04 / 6.356e-04 / 6.362e-04 | 7.739e-04 | 7.721e-04 / 7.740e-04 / 7.731e-04 / 7.733e-04 | 7.739e-04 | 7.721e-04 / 7.740e-04 / 7.731e-04 / 7.733e-04 |
| 5 | trace_T1_50 | 0.44 / 0.30 | 6.324e-04 | 5.666e-04 / 5.741e-04 / 5.665e-04 / 6.022e-04 | 7.684e-04 | 7.229e-04 / 7.279e-04 / 7.233e-04 / 7.468e-04 | 7.692e-04 | 7.239e-04 / 7.290e-04 / 7.242e-04 / 7.478e-04 |
| 7 | gauss_f0 | 0.29 / 0.08 | 1.158e-04 | 9.183e-05 / 9.317e-05 / 9.317e-05 / 1.040e-04 | 1.197e-04 | 9.767e-05 / 9.867e-05 / 9.917e-05 / 1.083e-04 | 1.193e-04 | 9.767e-05 / 9.883e-05 / 9.917e-05 / 1.083e-04 |
| 7 | gauss_f0.5 | 0.64 / 0.52 | 1.174e-04 | 1.055e-04 / 1.066e-04 / 1.060e-04 / 1.122e-04 | 1.216e-04 | 1.109e-04 / 1.120e-04 / 1.114e-04 / 1.166e-04 | 1.211e-04 | 1.107e-04 / 1.118e-04 / 1.112e-04 / 1.161e-04 |
| 7 | gauss_f0.85 | 0.88 / 0.83 | 1.167e-04 | 1.136e-04 / 1.139e-04 / 1.133e-04 / 1.139e-04 | 1.209e-04 | 1.178e-04 / 1.181e-04 / 1.175e-04 / 1.178e-04 | 1.209e-04 | 1.178e-04 / 1.181e-04 / 1.175e-04 / 1.178e-04 |

## Soft gain, where the errors are, and what forwarded-only keeps

| d | model | soft-everywhere gain over hard, full precision [95%] (z) | 1 bit keeps | 2 bits keep | one-sided 1 bit keeps | forwarded share of windows (Pinball / +R) | hard-MWPM errors inside forwarded windows | soft-on-forwarded-only keeps, of soft-everywhere gain: full [95%] / 1 bit | same with Pinball+R: full |
|---|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 16.1% [14.9, 17.4] (z = 22.9) | 86% [82, 90] | 98% [95, 100] | 45% [40, 50] | 2.4% / 2.3% | 62.8% [62, 64] | 68% [64, 72] / 65% [61, 69] | 68% [64, 71] |
| 5 | gauss_f0.5 | 6.7% [5.7, 7.6] (z = 13.2) | 79% [72, 86] | 96% [91, 101] | 45% [36, 53] | 2.4% / 2.3% | 62.8% [62, 64] | 67% [59, 73] / 62% [53, 70] | 66% [59, 73] |
| 5 | gauss_f0.85 | 0.6% [-0.0, 1.2] (z = 1.8) | 23% [-220, 157] | 51% [-171, 179] | 35% [-90, 176] | 2.4% / 2.4% | 62.8% [62, 64] | 51% [-111, 162] / -10% [-500, 602] | 51% [-111, 162] |
| 5 | trace_T1_50 | 10.4% [9.4, 11.5] (z = 18.5) | 89% [85, 93] | 100% [97, 103] | 46% [40, 52] | 2.4% / 2.3% | 63.4% [62, 64] | 69% [64, 74] / 69% [64, 74] | 69% [64, 73] |
| 7 | gauss_f0 | 20.7% [16.2, 24.8] (z = 8.3) | 94% [82, 107] | 94% [87, 102] | 49% [36, 65] | 7.6% / 7.0% | 91.4% [89, 93] | 92% [85, 98] / 93% [86, 100] | 90% [84, 97] |
| 7 | gauss_f0.5 | 10.1% [6.1, 14.5] (z = 4.6) | 91% [66, 118] | 96% [80, 113] | 44% [18, 73] | 7.6% / 7.3% | 91.7% [89, 94] | 89% [77, 97] / 88% [74, 96] | 87% [75, 96] |
| 7 | gauss_f0.85 | 2.7% [-0.0, 5.5] (z = 1.8) | 91% [-18, 300] | 109% [32, 250] | 91% [-25, 400] | 7.6% / 7.5% | 92.0% [89, 95] | 100% [58, 167] / 100% [57, 167] | 100% [58, 167] |

## Traffic (bits per logical qubit per round, one basis) and ratio to hard Pinball

| d | model | hard everywhere | hard Pinball | soft everywhere 1 bit: fixed / sparse | Pinball + 1 bit on forwarded: fixed / sparse / entropy (ratio to hard Pinball) | Pinball + 2 bits: fixed / sparse / entropy (ratio) | Pinball + one-sided 1 bit: sparse (ratio) | Pinball + full precision (8 bits) (ratio) | suspicious share of forwarded readouts, 1 bit / 2 bits |
|---|---|---|---|---|---|---|---|---|---|
| 5 | gauss_f0 | 12 | 0.29 | 24 / 17.3 | 0.57 / 0.42 / 0.35 (x2.00 / x1.47 / x1.21) | 0.86 / 0.54 / 0.44 (x3.00 / x1.88 / x1.55) | 0.40 (x1.40) | 2.6 (x9) | 3.3% / 9.0% |
| 5 | gauss_f0.5 | 12 | 0.29 | 24 / 16.9 | 0.57 / 0.41 / 0.33 (x2.00 / x1.42 / x1.14) | 0.86 / 0.46 / 0.38 (x3.00 / x1.60 / x1.33) | 0.39 (x1.37) | 2.6 (x9) | 2.1% / 4.5% |
| 5 | gauss_f0.85 | 12 | 0.29 | 24 / 16.6 | 0.57 / 0.40 / 0.31 (x2.00 / x1.38 / x1.10) | 0.86 / 0.43 / 0.35 (x3.00 / x1.51 / x1.23) | 0.39 (x1.36) | 2.6 (x9) | 1.3% / 2.9% |
| 5 | trace_T1_50 | 12 | 0.29 | 24 / 16.9 | 0.57 / 0.41 / 0.33 (x2.00 / x1.42 / x1.16) | 0.86 / 0.49 / 0.41 (x3.00 / x1.72 / x1.42) | 0.40 (x1.38) | 2.6 (x9) | 2.3% / 6.4% |
| 7 | gauss_f0 | 24 | 1.82 | 48 / 32.4 | 3.65 / 2.48 / 2.18 (x2.00 / x1.36 / x1.19) | 5.47 / 3.31 / 2.79 (x3.00 / x1.82 / x1.53) | 2.34 (x1.28) | 16.4 (x9) | 3.0% / 8.7% |
| 7 | gauss_f0.5 | 24 | 1.82 | 48 / 31.2 | 3.65 / 2.38 / 2.07 (x2.00 / x1.30 / x1.14) | 5.47 / 2.76 / 2.40 (x3.00 / x1.51 / x1.32) | 2.29 (x1.26) | 16.4 (x9) | 1.9% / 4.4% |
| 7 | gauss_f0.85 | 24 | 1.82 | 48 / 30.4 | 3.65 / 2.32 / 2.00 (x2.00 / x1.27 / x1.10) | 5.47 / 2.57 / 2.23 (x3.00 / x1.41 / x1.22) | 2.26 (x1.24) | 16.4 (x9) | 1.2% / 2.8% |

Shots, soft-decoded share, core-hours: gauss_f0 d=5: 12000000 shots, 100% soft-decoded (phi = 1.0), 3.07 core-h; gauss_f0.5 d=5: 12000000 shots, 100% soft-decoded (phi = 1.0), 3.25 core-h; gauss_f0.85 d=5: 12000000 shots, 100% soft-decoded (phi = 1.0), 3.43 core-h; trace_T1_50 d=5: 12000000 shots, 100% soft-decoded (phi = 1.0), 3.42 core-h; gauss_f0 d=7: 6000000 shots, 100% soft-decoded (phi = 1.0), 7.36 core-h; gauss_f0.5 d=7: 4615000 shots, 100% soft-decoded (phi = 1.0), 8.08 core-h (stopped: deadline); gauss_f0.85 d=7: 3547500 shots, 100% soft-decoded (phi = 1.0), 8.07 core-h (stopped: deadline)

