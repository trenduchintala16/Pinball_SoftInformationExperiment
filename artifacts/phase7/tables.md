### T1. Per-block coverage on real Willow data (C1)

All patches, both bases, all 15 round counts (1 to 250) pooled; blocks of d rounds. Range = lowest and highest (patch, basis).

| d | patches x bases | prior | convention | per-block coverage | range over patches and bases | forwarded blocks | first / middle / last block | stages |
|---|---|---|---|---|---|---|---|---|
| 3 | 18 | SI1000 | (i) observable-connected | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | SI1000 | (ii) all detectors | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | RL-tuned | (i) observable-connected | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | RL-tuned | (ii) all detectors | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 5 | 8 | SI1000 | (i) observable-connected | 80.02% | 78.1% to 82.4% | 19.98% | 83.8% / 79.9% / 77.1% | 9 |
| 5 | 8 | SI1000 | (ii) all detectors | 66.12% | 64.1% to 68.8% | 33.88% | 73.4% / 65.7% / 66.3% | 9 |
| 5 | 8 | RL-tuned | (i) observable-connected | 80.09% | 77.9% to 82.8% | 19.91% | 83.9% / 80.0% / 77.2% | 9, 10 |
| 5 | 8 | RL-tuned | (ii) all detectors | 66.16% | 64.1% to 69.0% | 33.84% | 73.5% / 65.7% / 66.4% | 9, 10 |
| 7 | 2 | SI1000 | (i) observable-connected | 45.96% | 45.2% to 46.7% | 54.04% | 51.0% / 44.7% / 57.9% | 9, 10 |
| 7 | 2 | SI1000 | (ii) all detectors | 24.70% | 24.6% to 24.8% | 75.30% | 30.5% / 22.7% / 45.5% | 9, 10 |
| 7 | 2 | RL-tuned | (i) observable-connected | 46.03% | 45.2% to 46.8% | 53.97% | 51.1% / 44.7% / 58.0% | 10, 11 |
| 7 | 2 | RL-tuned | (ii) all detectors | 24.86% | 24.9% to 24.9% | 75.14% | 30.7% / 22.9% / 45.7% | 10, 11 |

### T2. Sim-to-real table: per-block coverage (C2)

Pinball-G rules from the SI1000 prior in every column. Real and the rungs use the same circuits and 50,000 shots per configuration. `syndrome` was run for rounds 1 to 70 only (6 of 15 round counts); the matching real number is in the last column.

| d | convention | real Willow | `uniform` | `si1000` | `fit` | real minus `fit` (points) | `syndrome` (rounds <= 70) | real (rounds <= 70) |
|---|---|---|---|---|---|---|---|---|
| 3 | (i) | 100.00% | 100.00% | 100.00% | 100.00% | +0.00 (per patch and basis +0.00 +- 0.00, n = 18; range +0.0 to +0.0) | 100.00% | 100.00% |
| 3 | (ii) | 100.00% | 100.00% | 100.00% | 100.00% | +0.00 (per patch and basis +0.00 +- 0.00, n = 18; range +0.0 to +0.0) | 100.00% | 100.00% |
| 5 | (i) | 80.02% | 72.63% | 96.44% | 83.28% | -3.26 (per patch and basis -3.26 +- 0.28, n = 8; range -4.6 to -2.4) | 82.59% | 80.70% |
| 5 | (ii) | 66.12% | 56.03% | 93.28% | 71.03% | -4.91 (per patch and basis -4.91 +- 0.27, n = 8; range -6.1 to -4.1) | 70.56% | 68.01% |
| 7 | (i) | 45.96% | 27.95% | 88.58% | 52.27% | -6.31 (per patch and basis -6.31 +- 0.85, n = 2; range -7.2 to -5.5) | 52.88% | 50.36% |
| 7 | (ii) | 24.70% | 11.30% | 79.28% | 30.38% | -5.68 (per patch and basis -5.68 +- 0.13, n = 2; range -5.8 to -5.6) | 33.29% | 31.49% |

### T3. Coverage by run length, convention (i), SI1000 prior

| d | source | 10 | 13 | 30 | 50 | 90 | 130 | 170 | 210 | 250 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | real Willow | 81.1% | 83.3% | 79.3% | 80.8% | 78.0% | 79.8% | 79.7% | 80.3% | 80.7% |
| 5 | `fit` | 84.2% | 85.8% | 83.4% | 83.3% | 83.3% | 83.2% | 83.2% | 83.2% | 83.2% |
| 5 | `si1000` | 96.7% | 97.0% | 96.5% | 96.5% | 96.4% | 96.4% | 96.4% | 96.4% | 96.4% |
| 7 | real Willow | 59.3% | 50.2% | 50.4% | 50.9% | 42.3% | 45.9% | 45.6% | 45.4% | 46.6% |
| 7 | `fit` | 63.9% | 55.2% | 57.5% | 56.0% | 51.7% | 52.0% | 52.2% | 51.1% | 51.4% |
| 7 | `si1000` | 91.8% | 89.7% | 90.0% | 89.5% | 88.4% | 88.5% | 88.5% | 88.2% | 88.3% |

### T4. Accuracy: Pinball-G + MWPM against MWPM alone, same shots (C1, C2)

Rounds 10, 13, 30; all patches; both bases; 50,000 shots per configuration. LER per cycle = mean over configurations of (1 - (1 - 2 LER)^(1/rounds)) / 2 (the leaderboard's definition), in units of 1e-3. Discordant = shots where exactly one of the two is wrong. MWPM uses the prior named in the column; the Pinball-G rules use the SI1000 prior except in the RL row.

| d | source | prior (MWPM) | convention | runs fully resolved | wrong-resolved rate | MWPM error rate on those same runs | LER/cycle MWPM | LER/cycle Pinball-G + MWPM | ratio | discordant: P-G wrong / MWPM wrong | z |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | real Willow | SI1000 | (i) | 100.00% | 15.37% (415,116) | 14.50% | 9.947 | 10.729 | 1.079 +- 0.001 | 99,549 / 75,818 | +56.7 |
| 3 | real Willow | RL-tuned | (i) | 100.00% | 15.41% (416,147) | 14.02% | 9.517 | 10.762 | 1.131 +- 0.001 | 126,107 / 88,365 | +81.5 |
| 3 | real Willow | SI1000 | (ii) | 100.00% | 15.37% (415,116) | 14.50% | 9.947 | 10.729 | 1.079 +- 0.001 | 99,549 / 75,818 | +56.7 |
| 3 | `uniform` | SI1000 | (i) | 100.00% | 14.29% (385,741) | 13.57% | 9.102 | 9.691 | 1.065 +- 0.001 | 95,641 / 76,385 | +46.4 |
| 3 | `si1000` | SI1000 | (i) | 100.00% | 2.97% (80,178) | 2.38% | 1.381 | 1.730 | 1.253 +- 0.003 | 27,531 / 11,652 | +80.2 |
| 3 | `fit` | SI1000 | (i) | 100.00% | 13.08% (353,229) | 11.89% | 7.885 | 8.849 | 1.122 +- 0.001 | 97,573 / 65,382 | +79.7 |
| 3 | `syndrome` | SI1000 | (i) | 100.00% | 12.46% (336,300) | 11.51% | 7.434 | 8.192 | 1.102 +- 0.001 | 92,097 / 66,643 | +63.9 |
| 3 | `fit` | rung's own DEM | (i) | 100.00% | 13.08% (353,229) | 11.70% | 7.742 | 8.849 | 1.143 +- 0.001 | 101,551 / 64,270 | +91.6 |
| 3 | `fit` | SI1000 | (ii) | 100.00% | 13.08% (353,229) | 11.89% | 7.885 | 8.849 | 1.122 +- 0.001 | 97,573 / 65,382 | +79.7 |
| 5 | real Willow | SI1000 | (i) | 50.24% | 4.49% (27,060) | 3.74% | 6.219 | 6.539 | 1.051 +- 0.001 | 8,932 / 4,416 | +39.1 |
| 5 | real Willow | RL-tuned | (i) | 50.45% | 4.82% (29,181) | 3.71% | 6.013 | 6.486 | 1.079 +- 0.001 | 11,664 / 4,929 | +52.3 |
| 5 | real Willow | SI1000 | (ii) | 33.50% | 3.31% (13,293) | 2.67% | 6.219 | 6.415 | 1.031 +- 0.001 | 4,642 / 2,066 | +31.5 |
| 5 | `uniform` | SI1000 | (i) | 40.67% | 8.12% (39,627) | 6.63% | 10.686 | 11.286 | 1.056 +- 0.001 | 13,812 / 6,536 | +51.0 |
| 5 | `si1000` | SI1000 | (i) | 88.86% | 0.39% (4,165) | 0.20% | 0.284 | 0.382 | 1.346 +- 0.009 | 2,458 / 468 | +36.8 |
| 5 | `fit` | SI1000 | (i) | 56.72% | 3.96% (26,977) | 3.07% | 4.602 | 4.987 | 1.084 +- 0.001 | 10,694 / 4,612 | +49.2 |
| 5 | `syndrome` | SI1000 | (i) | 54.40% | 4.16% (27,179) | 3.09% | 4.773 | 5.234 | 1.097 +- 0.001 | 11,459 / 4,476 | +55.3 |
| 5 | `fit` | rung's own DEM | (i) | 56.72% | 3.96% (26,977) | 3.09% | 4.619 | 4.998 | 1.082 +- 0.001 | 9,331 / 3,370 | +52.9 |
| 5 | `fit` | SI1000 | (ii) | 39.45% | 3.09% (14,643) | 2.30% | 4.602 | 4.858 | 1.056 +- 0.001 | 6,126 / 2,383 | +40.6 |
| 7 | real Willow | SI1000 | (i) | 22.00% | 0.64% (421) | 0.56% | 3.661 | 3.676 | 1.004 +- 0.001 | 89 / 38 | +4.5 |
| 7 | real Willow | RL-tuned | (i) | 22.05% | 0.62% (411) | 0.54% | 3.547 | 3.563 | 1.005 +- 0.001 | 101 / 45 | +4.6 |
| 7 | real Willow | SI1000 | (ii) | 9.99% | 0.33% (100) | 0.28% | 3.661 | 3.666 | 1.001 +- 0.000 | 23 / 8 | +2.7 |
| 7 | `uniform` | SI1000 | (i) | 10.86% | 2.14% (697) | 2.06% | 11.030 | 11.040 | 1.001 +- 0.000 | 134 / 109 | +1.6 |
| 7 | `si1000` | SI1000 | (i) | 75.73% | 0.02% (43) | 0.01% | 0.056 | 0.061 | 1.078 +- 0.016 | 22 / 2 | +4.1 |
| 7 | `fit` | SI1000 | (i) | 26.92% | 0.53% (424) | 0.45% | 2.673 | 2.691 | 1.007 +- 0.001 | 128 / 66 | +4.5 |
| 7 | `syndrome` | SI1000 | (i) | 25.01% | 0.60% (447) | 0.51% | 2.852 | 2.872 | 1.007 +- 0.001 | 118 / 55 | +4.8 |
| 7 | `fit` | rung's own DEM | (i) | 26.92% | 0.53% (424) | 0.44% | 2.623 | 2.642 | 1.007 +- 0.001 | 103 / 33 | +6.0 |
| 7 | `fit` | SI1000 | (ii) | 12.78% | 0.32% (124) | 0.28% | 2.673 | 2.678 | 1.002 +- 0.001 | 35 / 19 | +2.2 |

### T4b. The same by round count, real Willow and `fit`, SI1000 prior, convention (i)

| d | source | rounds | runs fully resolved | wrong-resolved rate | MWPM error rate on those runs | LER/cycle MWPM (1e-3) | LER/cycle P-G + MWPM (1e-3) | ratio |
|---|---|---|---|---|---|---|---|---|
| 3 | real Willow | 10 | 100.00% | 9.18% (82,594 of 900,000) | 8.50% | 9.284 | 10.098 | 1.088 |
| 3 | real Willow | 13 | 100.00% | 11.84% (106,543 of 900,000) | 10.99% | 9.512 | 10.353 | 1.088 |
| 3 | real Willow | 30 | 100.00% | 25.11% (225,979 of 900,000) | 24.00% | 11.044 | 11.737 | 1.063 |
| 3 | `fit` | 10 | 100.00% | 7.96% (71,617 of 900,000) | 7.17% | 7.700 | 8.623 | 1.120 |
| 3 | `fit` | 13 | 100.00% | 10.28% (92,562 of 900,000) | 9.24% | 7.832 | 8.821 | 1.126 |
| 3 | `fit` | 30 | 100.00% | 21.01% (189,050 of 900,000) | 19.26% | 8.123 | 9.103 | 1.121 |
| 5 | real Willow | 10 | 66.19% | 2.96% (7,835 of 264,762) | 2.40% | 5.670 | 6.085 | 1.073 |
| 5 | real Willow | 13 | 58.60% | 3.82% (8,946 of 234,411) | 3.11% | 5.769 | 6.138 | 1.064 |
| 5 | real Willow | 30 | 25.94% | 9.91% (10,279 of 103,745) | 8.59% | 7.219 | 7.393 | 1.024 |
| 5 | `fit` | 10 | 71.31% | 2.59% (7,395 of 285,230) | 1.99% | 4.440 | 4.905 | 1.105 |
| 5 | `fit` | 13 | 63.93% | 3.35% (8,565 of 255,713) | 2.58% | 4.576 | 5.000 | 1.093 |
| 5 | `fit` | 30 | 34.94% | 7.88% (11,017 of 139,748) | 6.16% | 4.790 | 5.057 | 1.056 |
| 7 | real Willow | 10 | 36.27% | 0.52% (190 of 36,272) | 0.45% | 3.157 | 3.184 | 1.008 |
| 7 | real Willow | 13 | 26.17% | 0.63% (166 of 26,173) | 0.57% | 3.443 | 3.458 | 1.004 |
| 7 | real Willow | 30 | 3.56% | 1.83% (65 of 3,556) | 1.60% | 4.381 | 4.385 | 1.001 |
| 7 | `fit` | 10 | 42.14% | 0.42% (178 of 42,139) | 0.37% | 2.521 | 2.547 | 1.010 |
| 7 | `fit` | 13 | 31.73% | 0.48% (152 of 31,729) | 0.39% | 2.625 | 2.649 | 1.009 |
| 7 | `fit` | 30 | 6.88% | 1.37% (94 of 6,878) | 1.24% | 2.873 | 2.877 | 1.001 |

### T5. Coverage law (C3), convention (i), SI1000 prior

Effective p = the scale of the shipped SI1000 prior (p = 1e-3) at which its mean detection fraction equals the patch's measured one (30-round run). Law = exp(-80.9 d^3.32 p^1.95), fitted in phases 1 to 5 on the standard circuit with isolated d-round windows; indicative only.

| d | patch | basis | detection fraction, real | effective p | law | measured, real | measured, `fit` | measured, `si1000` (law at p = 1e-3: see below) |
|---|---|---|---|---|---|---|---|---|
| 5 | q4_7 | X | 7.03% | 2.13e-03 | 90.1% | 82.4% | 84.9% | 96.4% |
| 5 | q4_7 | Z | 6.95% | 2.11e-03 | 90.3% | 80.9% | 84.9% | 96.5% |
| 5 | q6_5 | X | 7.59% | 2.32e-03 | 88.4% | 80.8% | 83.3% | 96.4% |
| 5 | q6_5 | Z | 7.65% | 2.33e-03 | 88.3% | 80.0% | 83.4% | 96.5% |
| 5 | q6_9 | X | 7.96% | 2.42e-03 | 87.5% | 79.6% | 82.0% | 96.4% |
| 5 | q6_9 | Z | 8.52% | 2.61e-03 | 85.6% | 79.0% | 82.2% | 96.5% |
| 5 | q8_7 | X | 8.06% | 2.45e-03 | 87.2% | 78.1% | 82.7% | 96.4% |
| 5 | q8_7 | Z | 7.87% | 2.39e-03 | 87.7% | 79.4% | 82.8% | 96.5% |
| 7 | q6_7 | X | 7.98% | 2.34e-03 | 68.2% | 46.7% | 52.1% | 88.5% |
| 7 | q6_7 | Z | 7.95% | 2.33e-03 | 68.4% | 45.2% | 52.4% | 88.7% |

Law at p = 1e-3: d = 5: 97.6%, d = 7: 93.0%.

### T6. Forwarded blocks, real Willow against the `fit` rung (C4, C5), convention (i) observable-connected detectors, SI1000 prior

Mean over configurations (patch, basis, rounds >= 10; autocorrelation rounds >= 13) +- standard error. Difference = real minus `fit`, paired by configuration, averaged within each (patch, basis) first; z = difference / its standard error across (patch, basis) units (d = 7 has one patch, so its z is across the two bases x round counts and is weaker evidence).

| quantity | d | real Willow | `fit` rung | real minus `fit` | z |
|---|---|---|---|---|---|
| forwarded share of blocks | 5 | 19.86% +- 0.17 | 16.51% +- 0.12 | +3.35% +- 0.28 | +11.9 |
| forwarded share of blocks | 7 | 52.74% +- 0.81 | 46.43% +- 0.66 | +6.31% +- 0.32 | +20.0 |
| residual flags per forwarded block (mean) | 5 | 1.226 +- 0.0023 | 1.2 +- 0.00075 | +0.0256 +- 0.0087 | +2.9 |
| residual flags per forwarded block (mean) | 7 | 1.817 +- 0.0085 | 1.712 +- 0.0053 | +0.105 +- 0.0047 | +22.2 |
| forwarded blocks with 3 or more residual flags | 5 | 1.652% +- 0.026 | 1.219% +- 0.012 | +0.432% +- 0.079 | +5.5 |
| forwarded blocks with 3 or more residual flags | 7 | 18.27% +- 0.37 | 14.65% +- 0.24 | +3.61% +- 0.18 | +19.6 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 5 | 62.65% +- 0.071 | 62.53% +- 0.056 | +0.127% +- 0.24 | +0.5 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 7 | 48.48% +- 0.062 | 47.79% +- 0.042 | +0.691% +- 0.05 | +13.8 |
| forwarded blocks with a burst (z > 5, empirical z) | 5 | 4.516% +- 0.084 | 3.662% +- 0.053 | +0.854% +- 0.27 | +3.2 |
| forwarded blocks with a burst (z > 5, empirical z) | 7 | 7.27% +- 0.24 | 5.179% +- 0.15 | +2.09% +- 0.1 | +20.3 |
| resolved blocks with a burst (empirical z) | 5 | 2.646% +- 0.052 | 2.113% +- 0.039 | +0.533% +- 0.17 | +3.2 |
| resolved blocks with a burst (empirical z) | 7 | 4.803% +- 0.19 | 3.379% +- 0.13 | +1.42% +- 0.072 | +19.8 |
| forwarded blocks with a burst (z > 5, binomial z) | 5 | 25.63% +- 0.32 | 22.9% +- 0.28 | +2.73% +- 0.15 | +18.0 |
| forwarded blocks with a burst (z > 5, binomial z) | 7 | 41.65% +- 1.1 | 32.63% +- 0.87 | +9.02% +- 0.24 | +37.4 |
| resolved blocks with a burst (binomial z) | 5 | 16.77% +- 0.25 | 14.64% +- 0.22 | +2.13% +- 0.18 | +11.6 |
| resolved blocks with a burst (binomial z) | 7 | 31.38% +- 1 | 24.22% +- 0.81 | +7.16% +- 0.23 | +30.9 |
| burst length, consecutive flagged rounds (mean, empirical z) | 5 | 1.937 +- 0.0097 | 1.737 +- 0.0062 | +0.2 +- 0.016 | +12.3 |
| burst length, consecutive flagged rounds (mean, empirical z) | 7 | 1.914 +- 0.022 | 1.686 +- 0.012 | +0.228 +- 0.011 | +19.8 |
| bursts lasting 5 or more flagged rounds (empirical z) | 5 | 4.428% +- 0.11 | 2.034% +- 0.047 | +2.39% +- 0.17 | +14.0 |
| bursts lasting 5 or more flagged rounds (empirical z) | 7 | 4.355% +- 0.22 | 1.753% +- 0.071 | +2.6% +- 0.16 | +16.4 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 5 | 22.48 +- 1.6 | 0.4875 +- 0.046 | +22 +- 1.2 | +17.7 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 7 | 47.16 +- 7.4 | 0.6214 +- 0.12 | +46.5 +- 7.3 | +6.4 |
| spread of residual rate across checks (sd / mean) | 5 | 1.07 +- 0.0023 | 1.039 +- 0.00071 | +0.0311 +- 0.0065 | +4.8 |
| spread of residual rate across checks (sd / mean) | 7 | 0.7984 +- 0.0021 | 0.7592 +- 0.001 | +0.0391 +- 0.0021 | +18.4 |
| spread of raw detection rate across checks (sd / mean) | 5 | 0.2974 +- 0.0038 | 0.2381 +- 0.0018 | +0.0594 +- 0.0097 | +6.1 |
| spread of raw detection rate across checks (sd / mean) | 7 | 0.2721 +- 0.0035 | 0.2262 +- 0.00073 | +0.0459 +- 0.0039 | +11.7 |
| same-detector autocorrelation, lag 1 | 5 | 0.1458 +- 0.00038 | 0.1452 +- 0.00058 | +0.000637 +- 0.0014 | +0.5 |
| same-detector autocorrelation, lag 1 | 7 | 0.1476 +- 0.00032 | 0.1262 +- 1.7e-05 | +0.0214 +- 0.00032 | +66.0 |
| lag 2 | 5 | 0.003134 +- 7e-05 | -5.254e-06 +- 1.5e-05 | +0.00314 +- 0.00013 | +23.6 |
| lag 2 | 7 | 0.003815 +- 0.00015 | 9.283e-06 +- 1.4e-05 | +0.00381 +- 0.00015 | +25.3 |
| lags 3 to 10 (mean) | 5 | 0.001461 +- 5.9e-05 | 1.539e-06 +- 7.6e-06 | +0.00146 +- 0.00012 | +12.5 |
| lags 3 to 10 (mean) | 7 | 0.001765 +- 0.00011 | 6.521e-07 +- 8e-06 | +0.00176 +- 0.00011 | +15.9 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 5 | 1.128% +- 0.024 | 0.9238% +- 0.012 | +0.204% +- 0.07 | +2.9 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 7 | 0.601% +- 0.015 | 0.437% +- 0.0064 | +0.164% +- 0.012 | +14.2 |
| C5: same, as a share of forwarded blocks that have a burst | 5 | 24.95% +- 0.19 | 25.34% +- 0.16 | -0.391% +- 0.41 | -1.0 |
| C5: same, as a share of forwarded blocks that have a burst | 7 | 8.417% +- 0.21 | 8.593% +- 0.21 | -0.177% +- 0.12 | -1.5 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 5 | 9.87% +- 0.099 | 10.5% +- 0.11 | -0.625% +- 0.25 | -2.6 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 7 | 2.799% +- 0.099 | 3.326% +- 0.097 | -0.527% +- 0.067 | -7.9 |
| C5: forwarded blocks resolved after masking (binomial z) | 5 | 7.766% +- 0.1 | 7.077% +- 0.1 | +0.689% +- 0.15 | +4.6 |
| C5: forwarded blocks resolved after masking (binomial z) | 7 | 4.16% +- 0.071 | 3.192% +- 0.049 | +0.968% +- 0.044 | +22.0 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 5 | 30.3% +- 0.15 | 30.9% +- 0.22 | -0.593% +- 0.67 | -0.9 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 7 | 10.11% +- 0.21 | 9.912% +- 0.2 | +0.198% +- 0.084 | +2.3 |
| C5 control (binomial z) | 5 | 13.78% +- 0.068 | 14.03% +- 0.11 | -0.255% +- 0.46 | -0.6 |
| C5 control (binomial z) | 7 | 4.051% +- 0.084 | 4.092% +- 0.094 | -0.0414% +- 0.045 | -0.9 |

### T6b. Forwarded blocks, real Willow against the `fit` rung (C4, C5), convention (ii) all detectors, SI1000 prior

Mean over configurations (patch, basis, rounds >= 10; autocorrelation rounds >= 13) +- standard error. Difference = real minus `fit`, paired by configuration, averaged within each (patch, basis) first; z = difference / its standard error across (patch, basis) units (d = 7 has one patch, so its z is across the two bases x round counts and is weaker evidence).

| quantity | d | real Willow | `fit` rung | real minus `fit` | z |
|---|---|---|---|---|---|
| forwarded share of blocks | 5 | 33.24% +- 0.29 | 28.29% +- 0.23 | +4.94% +- 0.24 | +20.3 |
| forwarded share of blocks | 7 | 73.25% +- 1.1 | 67.58% +- 0.99 | +5.67% +- 0.22 | +25.8 |
| residual flags per forwarded block (mean) | 5 | 1.411 +- 0.0023 | 1.35 +- 0.0018 | +0.0605 +- 0.0025 | +24.5 |
| residual flags per forwarded block (mean) | 7 | 2.534 +- 0.03 | 2.277 +- 0.021 | +0.256 +- 0.011 | +23.1 |
| forwarded blocks with 3 or more residual flags | 5 | 7.469% +- 0.07 | 5.704% +- 0.05 | +1.77% +- 0.076 | +23.2 |
| forwarded blocks with 3 or more residual flags | 7 | 41.63% +- 0.91 | 34.43% +- 0.69 | +7.2% +- 0.29 | +24.9 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 5 | 60.8% +- 0.068 | 60.33% +- 0.061 | +0.475% +- 0.11 | +4.4 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 7 | 47.19% +- 0.095 | 46.76% +- 0.047 | +0.437% +- 0.062 | +7.1 |
| forwarded blocks with a burst (z > 5, empirical z) | 5 | 4.342% +- 0.08 | 3.527% +- 0.051 | +0.815% +- 0.26 | +3.1 |
| forwarded blocks with a burst (z > 5, empirical z) | 7 | 6.898% +- 0.23 | 4.892% +- 0.15 | +2.01% +- 0.096 | +20.8 |
| resolved blocks with a burst (empirical z) | 5 | 2.357% +- 0.046 | 1.909% +- 0.035 | +0.448% +- 0.15 | +3.0 |
| resolved blocks with a burst (empirical z) | 7 | 3.899% +- 0.16 | 2.785% +- 0.1 | +1.11% +- 0.06 | +18.6 |
| forwarded blocks with a burst (z > 5, binomial z) | 5 | 24.92% +- 0.3 | 22.29% +- 0.27 | +2.63% +- 0.14 | +18.4 |
| forwarded blocks with a burst (z > 5, binomial z) | 7 | 40.29% +- 1 | 31.48% +- 0.84 | +8.81% +- 0.24 | +37.5 |
| resolved blocks with a burst (binomial z) | 5 | 15.34% +- 0.23 | 13.52% +- 0.2 | +1.82% +- 0.19 | +9.5 |
| resolved blocks with a burst (binomial z) | 7 | 27.13% +- 0.91 | 21.08% +- 0.73 | +6.05% +- 0.21 | +29.2 |
| burst length, consecutive flagged rounds (mean, empirical z) | 5 | 1.937 +- 0.0097 | 1.737 +- 0.0062 | +0.2 +- 0.016 | +12.3 |
| burst length, consecutive flagged rounds (mean, empirical z) | 7 | 1.914 +- 0.022 | 1.686 +- 0.012 | +0.228 +- 0.011 | +19.8 |
| bursts lasting 5 or more flagged rounds (empirical z) | 5 | 4.428% +- 0.11 | 2.034% +- 0.047 | +2.39% +- 0.17 | +14.0 |
| bursts lasting 5 or more flagged rounds (empirical z) | 7 | 4.355% +- 0.22 | 1.753% +- 0.071 | +2.6% +- 0.16 | +16.4 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 5 | 22.48 +- 1.6 | 0.4875 +- 0.046 | +22 +- 1.2 | +17.7 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 7 | 47.16 +- 7.4 | 0.6214 +- 0.12 | +46.5 +- 7.3 | +6.4 |
| spread of residual rate across checks (sd / mean) | 5 | 1.073 +- 0.0016 | 1.037 +- 0.00062 | +0.0356 +- 0.0025 | +14.1 |
| spread of residual rate across checks (sd / mean) | 7 | 0.7983 +- 0.0014 | 0.7597 +- 0.00028 | +0.0387 +- 0.0014 | +27.4 |
| spread of raw detection rate across checks (sd / mean) | 5 | 0.3008 +- 0.0028 | 0.2386 +- 0.0018 | +0.0623 +- 0.0029 | +21.3 |
| spread of raw detection rate across checks (sd / mean) | 7 | 0.2741 +- 0.0023 | 0.2267 +- 0.00029 | +0.0474 +- 0.0024 | +19.6 |
| same-detector autocorrelation, lag 1 | 5 | 0.1458 +- 0.00038 | 0.1452 +- 0.00058 | +0.000637 +- 0.0014 | +0.5 |
| same-detector autocorrelation, lag 1 | 7 | 0.1476 +- 0.00032 | 0.1262 +- 1.7e-05 | +0.0214 +- 0.00032 | +66.0 |
| lag 2 | 5 | 0.003134 +- 7e-05 | -5.254e-06 +- 1.5e-05 | +0.00314 +- 0.00013 | +23.6 |
| lag 2 | 7 | 0.003815 +- 0.00015 | 9.283e-06 +- 1.4e-05 | +0.00381 +- 0.00015 | +25.3 |
| lags 3 to 10 (mean) | 5 | 0.001461 +- 5.9e-05 | 1.539e-06 +- 7.6e-06 | +0.00146 +- 0.00012 | +12.5 |
| lags 3 to 10 (mean) | 7 | 0.001765 +- 0.00011 | 6.521e-07 +- 8e-06 | +0.00176 +- 0.00011 | +15.9 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 5 | 0.7534% +- 0.015 | 0.6113% +- 0.0059 | +0.142% +- 0.045 | +3.2 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 7 | 0.269% +- 0.0047 | 0.1864% +- 0.0018 | +0.0826% +- 0.0046 | +18.1 |
| C5: same, as a share of forwarded blocks that have a burst | 5 | 17.42% +- 0.15 | 17.54% +- 0.15 | -0.119% +- 0.18 | -0.7 |
| C5: same, as a share of forwarded blocks that have a burst | 7 | 4.052% +- 0.19 | 3.963% +- 0.2 | +0.0888% +- 0.062 | +1.4 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 5 | 7.317% +- 0.077 | 7.971% +- 0.11 | -0.654% +- 0.11 | -6.1 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 7 | 1.455% +- 0.094 | 1.778% +- 0.095 | -0.323% +- 0.043 | -7.6 |
| C5: forwarded blocks resolved after masking (binomial z) | 5 | 5.38% +- 0.065 | 4.921% +- 0.069 | +0.459% +- 0.11 | +4.1 |
| C5: forwarded blocks resolved after masking (binomial z) | 7 | 1.875% +- 0.027 | 1.445% +- 0.013 | +0.43% +- 0.023 | +18.6 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 5 | 21.67% +- 0.16 | 22.15% +- 0.21 | -0.48% +- 0.55 | -0.9 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 7 | 4.811% +- 0.24 | 4.734% +- 0.21 | +0.077% +- 0.054 | +1.4 |
| C5 control (binomial z) | 5 | 10.17% +- 0.073 | 10.51% +- 0.098 | -0.343% +- 0.34 | -1.0 |
| C5 control (binomial z) | 7 | 1.999% +- 0.1 | 2.143% +- 0.099 | -0.143% +- 0.028 | -5.1 |

### T7. Patch-to-patch spread of the forwarded share, convention (i), SI1000 prior, all rounds pooled

| d | source | lowest (patch, basis) | highest | sd across (patch, basis) | n |
|---|---|---|---|---|---|
| 5 | real Willow | 17.6% | 21.9% | 1.24 points | 8 |
| 5 | `fit` | 15.1% | 18.0% | 1.05 points | 8 |
| 7 | real Willow | 53.3% | 54.8% | 0.73 points | 2 |
| 7 | `fit` | 47.6% | 47.9% | 0.13 points | 2 |

### T8. Detection fraction by round within 250-round runs (all detectors)

| d | source | rounds 2 to 10 | rounds 120 to 130 | rounds 240 to 249 |
|---|---|---|---|---|
| 3 | real Willow | 6.31% | 6.31% | 6.35% |
| 3 | `fit` | 6.47% | 6.48% | 6.48% |
| 5 | real Willow | 7.37% | 7.36% | 7.39% |
| 5 | `fit` | 7.51% | 7.50% | 7.50% |
| 7 | real Willow | 7.74% | 7.76% | 7.78% |
| 7 | `fit` | 7.81% | 7.83% | 7.81% |

### R1. Leaked share at the final readout against run length (D3)

Rigetti Ankaa-2, stability-8, 100,000 shots per run length. Check qubits: phase 8 classifier (off-axis cluster posterior > 0.5). All qubits: classifier-free off-axis tail (readouts more than 3 cluster widths off the axis on the side of the off-axis cluster; a pure two-cluster readout gives 0.135%).


**no reset** (`s8`)

| qubit | role | measure | 4 rounds | 6 rounds | 8 rounds | 10 rounds | 12 rounds | 14 rounds | 16 rounds | 18 rounds | 20 rounds | 22 rounds | 24 rounds | 26 rounds | slope per round |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| q36 | check | classifier | 0.12% | 0.13% | 0.24% | 0.20% | 0.18% | 0.24% | 0.25% | 0.29% | 0.35% | 0.34% | 0.31% | 0.24% | +0.008 +- 0.002 points |
| q36 | check | off-axis tail | 0.24% | 0.23% | 0.26% | 0.25% | 0.24% | 0.25% | 0.24% | 0.26% | 0.26% | 0.25% | 0.28% | 0.27% | +0.0015 +- 0.0005 points |
| q38 | check | classifier | 0.01% | 0.01% | 0.00% | 0.00% | 0.02% | 0.00% | 0.00% | 0.03% | 0.00% | 0.00% | 0.00% | 0.00% | -0.000 +- 0.000 points |
| q38 | check | off-axis tail | 0.15% | 0.15% | 0.16% | 0.15% | 0.17% | 0.15% | 0.15% | 0.16% | 0.17% | 0.13% | 0.19% | 0.16% | +0.0004 +- 0.0006 points |
| q50 | check | classifier | 1.63% | 2.12% | 2.35% | 2.79% | 3.28% | 3.84% | 3.91% | 4.35% | 4.06% | 4.60% | 4.15% | 4.02% | +0.122 +- 0.018 points |
| q50 | check | off-axis tail | 0.63% | 0.77% | 0.78% | 0.74% | 0.81% | 0.78% | 0.82% | 0.81% | 0.84% | 0.80% | 0.75% | 0.71% | +0.0024 +- 0.0024 points |
| q52 | check | classifier | 0.26% | 0.23% | 0.19% | 0.22% | 0.30% | 0.19% | 0.19% | 0.19% | 0.13% | 0.21% | 0.33% | 0.25% | +0.000 +- 0.002 points |
| q52 | check | off-axis tail | 0.26% | 0.25% | 0.23% | 0.24% | 0.21% | 0.24% | 0.26% | 0.25% | 0.23% | 0.22% | 0.23% | 0.25% | -0.0003 +- 0.0007 points |
| q37 | data | off-axis tail | 2.28% | 2.23% | 2.70% | 0.54% | 3.51% | 2.51% | 2.55% | 2.96% | 3.06% | 2.29% | 2.48% | 2.15% | +0.0155 +- 0.0311 points |
| q43 | data | off-axis tail | 0.24% | 0.27% | 0.30% | 0.27% | 0.27% | 0.33% | 0.27% | 0.30% | 0.32% | 0.32% | 0.27% | 0.23% | +0.0004 +- 0.0013 points |
| q45 | data | off-axis tail | 0.42% | 0.40% | 0.39% | 0.42% | 0.36% | 0.39% | 0.37% | 0.37% | 0.40% | 0.40% | 0.34% | 0.41% | -0.0010 +- 0.0010 points |
| q51 | data | off-axis tail | 3.66% | 2.93% | 3.37% | 3.36% | 3.98% | 3.64% | 3.74% | 4.09% | 4.12% | 4.12% | 4.13% | 3.98% | +0.0415 +- 0.0106 points |

**with unconditional reset** (`s8r`)

| qubit | role | measure | 4 rounds | 8 rounds | 12 rounds | 16 rounds | 20 rounds | 24 rounds | slope per round |
|---|---|---|---|---|---|---|---|---|---|
| q36 | check | classifier | 0.26% | 0.19% | 0.12% | 0.13% | 0.23% | 0.16% | -0.003 +- 0.003 points |
| q36 | check | off-axis tail | 0.28% | 0.23% | 0.20% | 0.22% | 0.22% | 0.21% | -0.0028 +- 0.0013 points |
| q38 | check | classifier | 0.00% | 0.00% | 0.00% | 0.01% | no cluster | 0.00% | +0.000 +- 0.000 points |
| q38 | check | off-axis tail | 0.20% | 0.17% | 0.17% | 0.20% | 0.18% | 0.14% | -0.0019 +- 0.0011 points |
| q50 | check | classifier | 1.64% | 2.15% | 2.51% | 2.55% | 2.41% | 2.33% | +0.030 +- 0.017 points |
| q50 | check | off-axis tail | 0.69% | 0.68% | 0.69% | 0.53% | 0.60% | 0.54% | -0.0080 +- 0.0028 points |
| q52 | check | classifier | 0.21% | 0.14% | 0.08% | 0.12% | 0.08% | 0.16% | -0.003 +- 0.003 points |
| q52 | check | off-axis tail | 0.21% | 0.21% | 0.19% | 0.19% | 0.16% | 0.17% | -0.0024 +- 0.0007 points |
| q37 | data | off-axis tail | 2.35% | 2.20% | 2.13% | 2.07% | 1.92% | 1.97% | -0.0200 +- 0.0033 points |
| q43 | data | off-axis tail | 0.21% | 0.23% | 0.22% | 0.24% | 0.22% | 0.24% | +0.0010 +- 0.0007 points |
| q45 | data | off-axis tail | 0.37% | 0.32% | 0.35% | 0.34% | 0.36% | 0.37% | +0.0006 +- 0.0014 points |
| q51 | data | off-axis tail | 3.40% | 3.81% | 3.47% | 3.40% | 3.42% | 3.52% | -0.0042 +- 0.0102 points |

### R2. Check qubits: leaked share by round, rates, onset, lifetime (D3, D4)

Mean over run lengths (+- standard error over run lengths; s8 12 runs, s8r 6 runs). HMM = three-state hidden Markov fit (0, 1, leaked) with the fitted clusters as emissions. Raw = thresholded classifier: clearly not leaked at round r (posterior < 0.1), leaked at r+1 (posterior > 0.5); sustained = leaked at r+1 and r+2.

| qubit | reset | leaked share, round 1 / 5 / 15 / last (classifier) | onset after 0 (HMM) | onset after 1 (HMM) | ratio HMM | ratio raw [95% CI] | ratio raw, sustained [95% CI] | stays leaked per round (HMM) | returns to 0 / to 1 | steady-state leaked share (HMM) | raw lifetimes: 1 / 2 / 3+ rounds |
|---|---|---|---|---|---|---|---|---|---|---|---|
| q36 | no | 0.08% / 0.19% / 0.24% / 0.24% | 0.085% | 1.108% | 13.5 +- 0.8 | 4.08 [3.98, 4.18] | 5.75 [4.84, 6.84] | 0.41 +- 0.016 | 0.02 / 0.57 | 0.79% | 30,172 / 781 / 33 |
| q38 | no | 0.01% / 0.01% / 0.01% / 0.00% | 0.011% | 0.797% | 409.0 +- 2.7e+02 | 2.77 [2.40, 3.19] | 1.35 [0.08, 21.55] | 0.21 +- 0.013 | 0.00 / 0.79 | 0.40% | 824 / 2 / 0 |
| q50 | no | 0.85% / 2.54% / 4.11% / 4.02% | 1.105% | 3.060% | 2.8 +- 0.046 | 2.42 [2.40, 2.43] | 2.90 [2.85, 2.95] | 0.66 +- 0.0041 | 0.07 / 0.27 | 5.32% | 304,502 / 56,821 / 18,995 |
| q52 | no | 0.15% / 0.23% / 0.19% / 0.25% | 0.164% | 1.106% | 7.1 +- 0.61 | 2.73 [2.67, 2.80] | 3.30 [2.81, 3.88] | 0.35 +- 0.01 | 0.04 / 0.60 | 0.83% | 31,690 / 693 / 25 |
| q36 | yes | 0.08% / 0.22% / 0.14% / 0.16% | 0.129% | 1.028% | 9.0 +- 1.1 | 4.83 [4.65, 5.02] | 9.64 [7.09, 13.10] | 0.31 +- 0.0074 | 0.22 / 0.47 | 0.55% | 11,843 / 278 / 10 |
| q38 | yes | 0.00% / 0.00% / 0.00% / 0.00% | 0.037% | 0.437% | 64.8 +- 29 | 3.52 [2.35, 5.27] | n/a | 0.17 +- 0.018 | 0.14 / 0.69 | 0.18% | 93 / 0 / 0 |
| q50 | yes | 0.74% / 2.08% / 2.44% / 2.33% | 1.320% | 2.723% | 2.1 +- 0.057 | 2.36 [2.33, 2.38] | 2.53 [2.45, 2.61] | 0.45 +- 0.0099 | 0.24 / 0.31 | 3.18% | 114,008 / 14,780 / 3,020 |
| q52 | yes | 0.15% / 0.14% / 0.13% / 0.16% | 0.206% | 0.752% | 4.0 +- 0.43 | 2.69 [2.58, 2.80] | 2.38 [1.67, 3.40] | 0.21 +- 0.016 | 0.26 / 0.53 | 0.48% | 9,734 / 136 / 1 |

### R3. Neighbour effect: flag rate on each check while a check qubit is leaked, minus while it is clearly not, same round index (D4)

Points (percentage points of flag rate) +- standard error, pooled over run lengths. Lag 0 = the detector closing in the same round; lag 1 = the next round.

| leaked qubit | reset | on q36, lag 0 / 1 | on q38, lag 0 / 1 | on q50, lag 0 / 1 | on q52, lag 0 / 1 | leaked readouts |
|---|---|---|---|---|---|---|
| q36 | no | +6.8 +- 0.2 / +0.8 +- 0.3 | +8.1 +- 0.3 / +6.8 +- 0.3 | +5.5 +- 0.3 / +5.5 +- 0.3 | +4.8 +- 0.3 / +4.5 +- 0.3 | 34,796 |
| q50 | no | +4.0 +- 0.1 / +5.1 +- 0.1 | +3.3 +- 0.1 / +4.3 +- 0.1 | +0.3 +- 0.1 / -4.0 +- 0.1 | +2.7 +- 0.1 / +3.2 +- 0.1 | 538,490 |
| q52 | no | +4.5 +- 0.2 / +5.1 +- 0.3 | +7.4 +- 0.3 / +8.8 +- 0.3 | +7.2 +- 0.3 / +5.2 +- 0.3 | +12.4 +- 0.3 / +6.1 +- 0.3 | 35,918 |
| q36 | yes | -0.4 +- 0.4 / +5.3 +- 0.4 | +9.9 +- 0.4 / +7.0 +- 0.4 | +8.7 +- 0.4 / +6.2 +- 0.4 | +4.5 +- 0.4 / +4.9 +- 0.4 | 13,546 |
| q50 | yes | +7.5 +- 0.1 / +10.5 +- 0.1 | +5.1 +- 0.1 / +7.6 +- 0.1 | -1.6 +- 0.1 / -3.2 +- 0.1 | +4.8 +- 0.1 / +6.7 +- 0.1 | 169,917 |
| q52 | yes | +6.9 +- 0.5 / +7.4 +- 0.5 | +7.9 +- 0.5 / +10.7 +- 0.5 | +8.1 +- 0.5 / +7.5 +- 0.5 | +6.7 +- 0.5 / +6.3 +- 0.5 | 10,813 |
