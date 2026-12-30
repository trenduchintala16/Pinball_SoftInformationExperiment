# Phase 11 tables

Ratios only where MWPM has at least 200 errors. Brackets: 95% paired bootstrap intervals. A block over time counts as a logical error at that clock. All designs of a point see the same blocks.

## Gate G1 (dedicated run, 176,650,000 new blocks, MWPM 550 errors)

| number | phase 10 | phase 11 | difference in combined standard errors | result |
|---|---|---|---|---|
| baseline_ratio | 12.931 [12.168, 13.734] | 12.816 [11.847, 13.965] | -0.17 | pass |
| cap14_ratio | 5.983 [5.645, 6.373] | 6.000 [5.560, 6.491] | +0.06 | pass |
| no_rescan_excess_removed | 0.281 [0.267, 0.295] | 0.288 [0.269, 0.307] | +0.56 | pass |
| team8_ratio | 9.793 [9.214, 10.385] | 9.551 [8.823, 10.393] | -0.48 | pass |
| formula_more_errors | 0.027 [0.023, 0.030] | 0.027 [0.022, 0.031] | +0.01 | pass |

G1: pass

- confidence sampler check, base_conf0: excess removed 29.4% [27, 31] on 88,350,000 blocks (phase 10: 30.0% [28, 32]); 28.8% of wrong readouts look confident, 1.54% of readouts flagged
- confidence sampler check, base_conf85: excess removed 3.0% [2, 4] on 88,350,000 blocks (phase 10: 3.7% [3, 5]); 88.5% of wrong readouts look confident, 1.08% of readouts flagged

## G1 again on the main pass (329,300,000 blocks, MWPM 1017)

| number | phase 10 | phase 11 | z | result |
|---|---|---|---|---|
| baseline_ratio | 12.931 [12.168, 13.734] | 13.059 [12.294, 13.914] | +0.22 | pass |
| cap14_ratio | 5.983 [5.645, 6.373] | 6.153 [5.815, 6.541] | +0.65 | pass |
| no_rescan_excess_removed | 0.281 [0.267, 0.295] | 0.266 [0.252, 0.280] | -1.48 | pass |
| team8_ratio | 9.793 [9.214, 10.385] | 9.915 [9.342, 10.509] | +0.29 | pass |
| formula_more_errors | 0.027 [0.023, 0.030] | 0.024 [0.021, 0.027] | -1.20 | pass |

## Gate G2

Cap never reached equals MWPM exactly: pass (900,000 blocks over five points, three pass styles, plain / perturbed / formula).

## Part A: pilot (20,000,000 blocks, d = 11, p = 1e-3, cap 14, one copy)

| pass style | errors, no time limit | errors at SFQ 20 GHz | blocks left above 14 flags | mean cycles (blocks above 14 flags) | errors at cap 10, no limit |
|---|---|---|---|---|---|
| full Promatch (rescan after each match) | 362 | 362 | 0 | 18.0 | 778 |
| no rescan | 337 | 337 | 0 | 15.5 | 571 |
| one scan only, then hand over | 337 | 362 | 25 | 15.5 | 556 |

MWPM: 51 errors. Paired differences:

- full minus nr (none): +25 [-5, 55]
- full minus ss (none): +25 [-5, 55]
- nr minus ss (none): +0 [0, 0]
- full minus nr (SFQ 20 GHz): +25 [-5, 55]
- full minus ss (SFQ 20 GHz): +0 [-32, 32]
- nr minus ss (SFQ 20 GHz): -25 [-35, -16]

**Chosen: no rescan.** no rescan has the fewest errors at SFQ 20 GHz (337).

## d = 11, p = 0.001

329,300,000 blocks (329,300,000 with the confidence rungs), stopped by target after 75 min; MWPM 1017 errors (3.09e-06 per block); flags per block mean 20.8, 99.99th percentile 47; 96.0% above 10 flags, 84.2% above 14.

### Ladder (B1)

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 13,281 | 13.06x [12.29, 13.91] | 0% [0, 0] | 13,281 | 13.06x [12.29, 13.91] | 0.4% / 0 / 0 / 0 | 99.25% |
| + single pass | 10,018 | 9.85x [9.30, 10.45] | 27% [25, 28] | 10,018 | 9.85x [9.30, 10.45] | 2.9e-06 / 0 / 0 / 0 | 98.54% |
| + cap 14 | 5,602 | 5.51x [5.21, 5.84] | 63% [62, 64] | 5,602 | 5.51x [5.21, 5.84] | 96.0% / 0 / 0 / 0 | 99.58% |
| + team of 8 | 4,612 | 4.53x [4.29, 4.80] | 71% [70, 72] | 4,612 | 4.53x [4.29, 4.80] | 96.0% / 0 / 0 / 0 | 99.80% |
| + formula (= full combination) | 4,616 | 4.54x [4.29, 4.80] | 71% [70, 72] | 4,616 | 4.54x [4.29, 4.80] | 96.0% / 0 / 0 / 0 | 99.80% |

- full combination + confidence bit, 29% of wrong readouts look confident (329,300,000 blocks): 3,755 errors against 4,616 for the full combination on the same blocks (MWPM 1017): -861 [-935, -789], excess removed 23.9% [22, 26]; ratio to MWPM 3.69x [3.49, 3.91] against 4.54x; measured share of wrong readouts that look confident 28.8%
- full combination + confidence bit, 88.5% look confident (329,300,000 blocks): 4,545 errors against 4,616 for the full combination on the same blocks (MWPM 1017): -71 [-116, -28], excess removed 2.0% [1, 3]; ratio to MWPM 4.47x [4.22, 4.73] against 4.54x; measured share of wrong readouts that look confident 88.5%

### Leave one out (B2)

| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |
|---|---|---|---|---|---|
| full combination | 4,616 | 4.54x [4.29, 4.80] | | | |
| without single pass (full Promatch) | 4,751 | 4.67x [4.42, 4.94] | +135 [34, 238] | 4% [1, 6] | 0 |
| without cap 14 (cap 10) | 8,392 | 8.25x [7.77, 8.77] | +3,776 [3626, 3929] | 51% [50, 53] | 0 |
| without the team (one copy) | 5,607 | 5.51x [5.22, 5.84] | +991 [911, 1072] | 22% [20, 23] | 0 |
| without the formula (table) | 4,612 | 4.53x [4.29, 4.80] | -4 [-9, 0] | -0% [-0, 0] | 0 |

### Do the levers add up?

| lever | alone on the baseline: excess errors times | inside the full combination: times | inside / alone |
|---|---|---|---|
| single pass | 0.734 [0.720, 0.748] | 0.964 [0.937, 0.991] | 1.31 [1.27, 1.35] |
| cap 14 | 0.427 [0.417, 0.438] | 0.488 [0.474, 0.502] | 1.14 [1.11, 1.18] |
| team of 8 | 0.739 [0.730, 0.748] | 0.784 [0.769, 0.799] | 1.06 [1.04, 1.08] |
| formula | 1.026 [1.022, 1.029] | 1.001 [1.000, 1.003] | 0.98 [0.97, 0.98] |

Full combination: excess times 0.293 [0.284, 0.303]; product of the four single factors 0.238 [0.229, 0.247]; ratio 1.23 [1.19, 1.27] -> **overlap** (had the single gains multiplied, the full combination would be at 3.87x MWPM).

### Grid (B3): single pass, formula; ratio to MWPM, no time limit (= SFQ unless marked)

| cap | N = 1 | N = 4 | N = 8 |
|---|---|---|---|
| 10 | 10.07x [9.49, 10.71] | 8.64x [8.15, 9.17] | 8.25x [7.77, 8.77] |
| 12 | 7.39x [6.97, 7.86] | 6.41x [6.04, 6.80] | 6.12x [5.78, 6.50] |
| 14 | 5.51x [5.22, 5.84] | 4.76x [4.51, 5.04] | 4.54x [4.29, 4.80] |
| 16 (reference) | 4.07x [3.86, 4.30] (does not fit: 84.2% of blocks over time at 20 GHz) | - | 3.33x [3.16, 3.52] (does not fit: 84.2% of blocks over time at 20 GHz) |

Share of the N = 8 gain reached by N = 4: cap 10: 79%, cap 12: 77%, cap 14: 77%

### All designs of the main point

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| base: full, cap 10, N = 1, table | 13,281 | 13.06x [12.29, 13.91] | 0% [0, 0] | 13,281 | 13.06x [12.29, 13.91] | 0.4% / 0 / 0 / 0 | 99.25% |
| S_c10: nr, cap 10, N = 1, table | 10,018 | 9.85x [9.30, 10.45] | 27% [25, 28] | 10,018 | 9.85x [9.30, 10.45] | 2.9e-06 / 0 / 0 / 0 | 98.54% |
| S_c14: nr, cap 14, N = 1, table | 5,602 | 5.51x [5.21, 5.84] | 63% [62, 64] | 5,602 | 5.51x [5.21, 5.84] | 96.0% / 0 / 0 / 0 | 99.58% |
| S_c14_n8: nr, cap 14, N = 8, table | 4,612 | 4.53x [4.29, 4.80] | 71% [70, 72] | 4,612 | 4.53x [4.29, 4.80] | 96.0% / 0 / 0 / 0 | 99.80% |
| FULL: nr, cap 14, N = 8, formula | 4,616 | 4.54x [4.29, 4.80] | 71% [70, 72] | 4,616 | 4.54x [4.29, 4.80] | 96.0% / 0 / 0 / 0 | 99.80% |
| LOO_pass: full, cap 14, N = 8, formula | 4,751 | 4.67x [4.42, 4.94] | 70% [69, 70] | 4,751 | 4.67x [4.42, 4.94] | 96.0% / 0 / 0 / 0 | 99.89% |
| LOO_cap: nr, cap 10, N = 8, formula | 8,392 | 8.25x [7.77, 8.77] | 40% [39, 41] | 8,392 | 8.25x [7.77, 8.77] | 3.9e-06 / 0 / 0 / 0 | 99.36% |
| LOO_team: nr, cap 14, N = 1, formula | 5,607 | 5.51x [5.22, 5.84] | 63% [61, 64] | 5,607 | 5.51x [5.22, 5.84] | 96.0% / 0 / 0 / 0 | 99.58% |
| FULL_conf0: nr, cap 14, N = 8, formula, confidence f_hard = 0.0 | 3,755 | 3.69x [3.49, 3.91] | 78% [77, 79] | 3,755 | 3.69x [3.49, 3.91] | 96.0% / 0 / 0 / 0 | - |
| FULL_conf85: nr, cap 14, N = 8, formula, confidence f_hard = 0.85 | 4,545 | 4.47x [4.22, 4.73] | 71% [70, 72] | 4,545 | 4.47x [4.22, 4.73] | 96.0% / 0 / 0 / 0 | - |
| full_c14: full, cap 14, N = 1, table | 6,258 | 6.15x [5.81, 6.54] | 57% [56, 58] | 6,258 | 6.15x [5.81, 6.54] | 96.0% / 0 / 0 / 0 | 99.77% |
| full_c10_n8: full, cap 10, N = 8, table | 10,084 | 9.92x [9.34, 10.51] | 26% [25, 27] | 10,084 | 9.92x [9.34, 10.51] | 0.5% / 0 / 0 / 0 | 99.66% |
| full_c10_F: full, cap 10, N = 1, formula | 13,596 | 13.37x [12.59, 14.24] | -3% [-3, -2] | 13,596 | 13.37x [12.59, 14.24] | 0.4% / 0 / 0 / 0 | 99.25% |
| G_c10_n1: nr, cap 10, N = 1, formula | 10,240 | 10.07x [9.49, 10.71] | 25% [23, 26] | 10,240 | 10.07x [9.49, 10.71] | 2.9e-06 / 0 / 0 / 0 | 98.54% |
| G_c10_n4: nr, cap 10, N = 4, formula | 8,788 | 8.64x [8.15, 9.17] | 37% [35, 38] | 8,788 | 8.64x [8.15, 9.17] | 3.6e-06 / 0 / 0 / 0 | 99.18% |
| G_c12_n1: nr, cap 12, N = 1, formula | 7,519 | 7.39x [6.97, 7.86] | 47% [46, 48] | 7,519 | 7.39x [6.97, 7.86] | 96.0% / 0 / 0 / 0 | 99.22% |
| G_c12_n4: nr, cap 12, N = 4, formula | 6,521 | 6.41x [6.04, 6.80] | 55% [54, 56] | 6,521 | 6.41x [6.04, 6.80] | 96.0% / 0 / 0 / 0 | 99.56% |
| G_c12_n8: nr, cap 12, N = 8, formula | 6,225 | 6.12x [5.78, 6.50] | 58% [56, 59] | 6,225 | 6.12x [5.78, 6.50] | 96.0% / 0 / 0 / 0 | 99.65% |
| G_c14_n4: nr, cap 14, N = 4, formula | 4,844 | 4.76x [4.51, 5.04] | 69% [68, 70] | 4,844 | 4.76x [4.51, 5.04] | 96.0% / 0 / 0 / 0 | 99.76% |
| R_c16_n1: nr, cap 16, N = 1, formula | 4,138 | 4.07x [3.86, 4.30] | 75% [74, 75] | 277,186,493 | does not fit | 96.0% / 84.2% / 84.2% / 84.2% | 99.77% |
| R_c16_n8: nr, cap 16, N = 8, formula | 3,391 | 3.33x [3.16, 3.52] | 81% [80, 81] | 277,186,493 | does not fit | 96.0% / 84.2% / 84.2% / 84.2% | 99.89% |
| full_c16: full, cap 16, N = 1, table | 4,295 | 4.22x [4.00, 4.46] | 73% [72, 74] | 277,186,493 | does not fit | 96.0% / 84.2% / 84.2% / 84.2% | 99.87% |
| ss_c14: ss, cap 14, N = 1, table | 5,595 | 5.50x [5.20, 5.83] | 63% [62, 64] | 5,934 | 5.83x [5.52, 6.18] | 96.0% / 1.0e-06 / 1.0e-06 / 1.0e-06 | 99.58% |

## d = 9, p = 0.001

58,950,000 blocks (58,950,000 with the confidence rungs), stopped by target after 4 min; MWPM 1082 errors (1.84e-05 per block); flags per block mean 11.4, 99.99th percentile 32; 53.9% above 10 flags, 23.1% above 14.

### Ladder (B1)

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 3,916 | 3.62x [3.43, 3.82] | 0% [0, 0] | 3,916 | 3.62x [3.43, 3.82] | 1.7e-04 / 0 / 0 / 0 | 99.69% |
| + single pass | 3,785 | 3.50x [3.31, 3.69] | 5% [2, 7] | 3,785 | 3.50x [3.31, 3.69] | 1.7e-08 / 0 / 0 / 0 | 99.46% |
| + cap 14 | 1,851 | 1.71x [1.64, 1.78] | 73% [71, 75] | 1,851 | 1.71x [1.64, 1.78] | 53.9% / 0 / 0 / 0 | 99.82% |
| + team of 8 | 1,607 | 1.49x [1.43, 1.54] | 81% [80, 83] | 1,607 | 1.49x [1.43, 1.54] | 53.9% / 0 / 0 / 0 | 99.91% |
| + formula (= full combination) | 1,607 | 1.49x [1.43, 1.54] | 81% [80, 83] | 1,607 | 1.49x [1.43, 1.54] | 53.9% / 0 / 0 / 0 | 99.91% |

- full combination + confidence bit, 29% of wrong readouts look confident (58,950,000 blocks): 1,454 errors against 1,607 for the full combination on the same blocks (MWPM 1082): -153 [-182, -123], excess removed 29.1% [24, 34]; ratio to MWPM 1.34x [1.30, 1.39] against 1.49x; measured share of wrong readouts that look confident 28.8%
- full combination + confidence bit, 88.5% look confident (58,950,000 blocks): 1,600 errors against 1,607 for the full combination on the same blocks (MWPM 1082): -7 [-23, 9], excess removed 1.3% [-2, 4]; ratio to MWPM 1.48x [1.43, 1.54] against 1.49x; measured share of wrong readouts that look confident 88.5%

### Leave one out (B2)

| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |
|---|---|---|---|---|---|
| full combination | 1,607 | 1.49x [1.43, 1.54] | | | |
| without single pass (full Promatch) | 1,536 | 1.42x [1.37, 1.47] | -71 [-103, -40] | -16% [-24, -8] | 0 |
| without cap 14 (cap 10) | 3,189 | 2.95x [2.80, 3.10] | +1,582 [1493, 1671] | 75% [73, 77] | 0 |
| without the team (one copy) | 1,851 | 1.71x [1.64, 1.78] | +244 [209, 281] | 32% [28, 35] | 0 |
| without the formula (table) | 1,607 | 1.49x [1.43, 1.54] | +0 [0, 0] | 0% [0, 0] | 0 |

## d = 13, p = 0.001

1,012,850,000 blocks (253,225,000 with the confidence rungs), stopped by deadline after 150 min; MWPM 469 errors (4.63e-07 per block); flags per block mean 34.4, 99.99th percentile 68; 100.0% above 10 flags, 99.7% above 14.

### Ladder (B1)

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 22,999 | 49.04x [44.99, 54.03] | 0% [0, 0] | 22,999 | 49.04x [44.99, 54.03] | 3.9% / 0 / 0 / 0 | 97.86% |
| + single pass | 12,952 | 27.62x [25.38, 30.32] | 45% [44, 46] | 12,952 | 27.62x [25.38, 30.32] | 7.8e-05 / 0 / 0 / 0 | 95.57% |
| + cap 14 | 7,230 | 15.42x [14.17, 16.86] | 70% [69, 71] | 7,230 | 15.42x [14.17, 16.86] | 100.0% / 0 / 0 / 0 | 98.30% |
| + team of 8 | 5,918 | 12.62x [11.58, 13.85] | 76% [75, 76] | 5,918 | 12.62x [11.58, 13.85] | 100.0% / 0 / 0 / 0 | 99.23% |
| + formula (= full combination) | 5,958 | 12.70x [11.65, 13.94] | 76% [75, 76] | 5,958 | 12.70x [11.65, 13.94] | 100.0% / 0 / 0 / 0 | 99.23% |

- full combination + confidence bit, 29% of wrong readouts look confident (253,225,000 blocks): 1,070 errors against 1,477 for the full combination on the same blocks (MWPM 126): -407 [-456, -357], excess removed 30.1% [27, 33]; measured share of wrong readouts that look confident 28.8%
- full combination + confidence bit, 88.5% look confident (253,225,000 blocks): 1,485 errors against 1,477 for the full combination on the same blocks (MWPM 126): +8 [-23, 39], excess removed -0.6% [-3, 2]; measured share of wrong readouts that look confident 88.5%

### Leave one out (B2)

| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |
|---|---|---|---|---|---|
| full combination | 5,958 | 12.70x [11.65, 13.94] | | | |
| without single pass (full Promatch) | 8,641 | 18.42x [16.86, 20.19] | +2,683 [2520, 2852] | 33% [31, 35] | 0 |
| without cap 14 (cap 10) | 11,046 | 23.55x [21.63, 25.76] | +5,088 [4918, 5265] | 48% [47, 49] | 0 |
| without the team (one copy) | 7,277 | 15.52x [14.25, 16.97] | +1,319 [1220, 1419] | 19% [18, 21] | 0 |
| without the formula (table) | 5,918 | 12.62x [11.58, 13.85] | -40 [-56, -25] | -1% [-1, -0] | 0 |

## d = 11, p = 0.0007

1,465,050,000 blocks (366,300,000 with the confidence rungs), stopped by deadline after 90 min; MWPM 514 errors (3.51e-07 per block); flags per block mean 14.7, 99.99th percentile 38; 77.1% above 10 flags, 48.2% above 14.

### Ladder (B1)

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 5,826 | 11.33x [10.44, 12.36] | 0% [0, 0] | 5,826 | 11.33x [10.44, 12.36] | 1.6e-04 / 0 / 0 / 0 | 99.85% |
| + single pass | 4,503 | 8.76x [8.07, 9.54] | 25% [23, 27] | 4,503 | 8.76x [8.07, 9.54] | 6.3e-08 / 0 / 0 / 0 | 99.73% |
| + cap 14 | 1,880 | 3.66x [3.39, 3.96] | 74% [73, 76] | 1,880 | 3.66x [3.39, 3.96] | 77.1% / 0 / 0 / 0 | 99.94% |
| + team of 8 | 1,545 | 3.01x [2.80, 3.24] | 81% [79, 82] | 1,545 | 3.01x [2.80, 3.24] | 77.1% / 0 / 0 / 0 | 99.97% |
| + formula (= full combination) | 1,545 | 3.01x [2.80, 3.24] | 81% [79, 82] | 1,545 | 3.01x [2.80, 3.24] | 77.1% / 0 / 0 / 0 | 99.97% |

- full combination + confidence bit, 29% of wrong readouts look confident (366,300,000 blocks): 307 errors against 370 for the full combination on the same blocks (MWPM 124): -63 [-82, -45], excess removed 25.6% [19, 32]; measured share of wrong readouts that look confident 21.0%
- full combination + confidence bit, 88.5% look confident (366,300,000 blocks): 358 errors against 370 for the full combination on the same blocks (MWPM 124): -12 [-24, -1], excess removed 4.9% [0, 10]; measured share of wrong readouts that look confident 87.3%

### Leave one out (B2)

| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |
|---|---|---|---|---|---|
| full combination | 1,545 | 3.01x [2.80, 3.24] | | | |
| without single pass (full Promatch) | 1,539 | 2.99x [2.79, 3.23] | -6 [-54, 43] | -1% [-5, 4] | 0 |
| without cap 14 (cap 10) | 3,652 | 7.11x [6.56, 7.72] | +2,107 [2002, 2211] | 67% [65, 69] | 0 |
| without the team (one copy) | 1,880 | 3.66x [3.39, 3.96] | +335 [290, 381] | 25% [22, 27] | 0 |
| without the formula (table) | 1,545 | 3.01x [2.80, 3.24] | +0 [0, 0] | 0% [0, 0] | 0 |

## d = 11, p = 0.0005

1,176,200,000 blocks (294,050,000 with the confidence rungs), stopped by deadline after 45 min; MWPM 45 errors (3.83e-08 per block) -> OPERATIONAL; flags per block mean 10.6, 99.99th percentile 31; 46.0% above 10 flags, 17.7% above 14.

### Ladder (B1)

| design | errors, no time limit | ratio to MWPM | excess removed vs baseline | errors at SFQ 20 GHz | ratio at SFQ 20 GHz | over time: FPGA / 20 / 50 / 90 GHz | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 505 | operational; 1.00 of baseline [1.00, 1.00] | 0% [0, 0] | 505 | - | 5.7e-06 / 0 / 0 / 0 | 99.96% |
| + single pass | 399 | operational; 0.79 of baseline [0.73, 0.85] | 23% [17, 29] | 399 | - | 2.6e-09 / 0 / 0 / 0 | 99.94% |
| + cap 14 | 146 | operational; 0.29 of baseline [0.25, 0.34] | 78% [74, 82] | 146 | - | 46.0% / 0 / 0 / 0 | 99.99% |
| + team of 8 | 108 | operational; 0.21 of baseline [0.18, 0.25] | 86% [83, 89] | 108 | - | 46.0% / 0 / 0 / 0 | 100.00% |
| + formula (= full combination) | 108 | operational; 0.21 of baseline [0.18, 0.25] | 86% [83, 89] | 108 | - | 46.0% / 0 / 0 / 0 | 100.00% |

- full combination + confidence bit, 29% of wrong readouts look confident (294,050,000 blocks): 22 errors against 25 for the full combination on the same blocks (MWPM 17): -3 [-8, 1], excess removed 37.5% [-20, 117]; measured share of wrong readouts that look confident 14.9%
- full combination + confidence bit, 88.5% look confident (294,050,000 blocks): 25 errors against 25 for the full combination on the same blocks (MWPM 17): +0 [0, 0], excess removed 0.0% [0, 0]; measured share of wrong readouts that look confident 86.4%

### Leave one out (B2)

| design | errors | ratio to MWPM | minus full combination | lever removes, inside the full combination | over time at 20 GHz |
|---|---|---|---|---|---|
| full combination | 108 | operational; 0.21 of baseline [0.18, 0.25] | | | |
| without single pass (full Promatch) | 109 | operational; 0.22 of baseline [0.18, 0.26] | +1 [-8, 10] | 2% [-14, 15] | 0 |
| without cap 14 (cap 10) | 315 | operational; 0.62 of baseline [0.57, 0.68] | +207 [176, 240] | 77% [71, 82] | 0 |
| without the team (one copy) | 146 | operational; 0.29 of baseline [0.25, 0.34] | +38 [25, 52] | 38% [27, 48] | 0 |
| without the formula (table) | 108 | operational; 0.21 of baseline [0.18, 0.25] | +0 [0, 0] | 0% [0, 0] | 0 |

## Part C: verdict

Best design that fits at an SFQ clock without the confidence bit: **S_c14_n8** (nr, cap 14, N = 8, table).

- d11_p1e-3: 4,612 errors, MWPM 1,017, ratio 4.53x [4.29, 4.80] -> Design is not viable
- d11_p1e-3_FULL: 4,616 errors, MWPM 1,017, ratio 4.54x [4.29, 4.80] -> Design is not viable
- d11_p0.0007: 1,545 errors, MWPM 514, ratio 3.01x [2.80, 3.24] -> marginal
- d13_p0.001: 5,918 errors, MWPM 469, ratio 12.62x [11.58, 13.85] -> Design is not viable
- d9_p0.001: 1,607 errors, MWPM 1,082, ratio 1.49x [1.43, 1.54] -> Design is viable
- d11_p0.0005: 108 errors, MWPM 45, 0.21 of baseline [0.18, 0.25] -> operational (MWPM has fewer than 200 errors): no ratio, no verdict
- d = 11 to d = 13: 4.53x to 12.62x, factor 2.78 [2.50, 3.09] -> still growing

## Part D: hardware

### D1 state (bits; phase 10 layout, sized for the 99.99th percentile flag count)

| d | flags sized for | working arrays per copy | edge table | path table | N = 1 formula | N = 8 formula, all per copy | N = 8 formula, one shared edge table | N = 8 with path table (shared tables) |
|---|---|---|---|---|---|---|---|---|
| 9 | 32 | 3,072 | 15,560 | 320,000 | 18,632 | 149,056 | 40,136 | 360,136 |
| 11 | 47 | 4,559 | 29,048 | 1,036,800 | 33,607 | 268,856 | 65,520 | 1,102,320 |
| 13 | 68 | 7,548 | 48,680 | 2,765,952 | 56,228 | 449,824 | 109,064 | 2,875,016 |

| area, mm^2 (N = 8, formula, all per copy / shared edge table / with path table) | dense_2.4um2_per_bit | our_estimate_5um2_per_bit | standard_625um2_per_bit |
|---|---|---|---|
| d = 9 | 0.358 / 0.0963 / 0.864 | 0.745 / 0.201 / 1.8 | 93.2 / 25.1 / 225 |
| d = 11 | 0.645 / 0.157 / 2.65 | 1.34 / 0.328 / 5.51 | 168 / 40.9 / 689 |
| d = 13 | 1.08 / 0.262 / 6.9 | 2.25 / 0.545 / 14.4 | 281 / 68.2 / 1.8e+03 |

### D2 exact-matcher work (full combination, main point)

- measured: flags handed to the exact matcher per block (copy 0): mean 13.33, 99.99th percentile 14, largest 14; largest over the 8 copies: 14
- measured: predecoder cycles (blocks above 14 flags, copy 0): mean 15.5, 99.99th percentile 47, largest 384; slowest copy: mean 15.5, largest 384
- measured: pairings examined per block, all 8 copies: mean 991,904
- model: 10 flags: 945 pairings, 4 additions + 1 comparison each, 456 / 6 / 2 / 1 ns; 12 flags: 10,395 pairings, 5 additions + 1 comparison each, 5,016 / 63 / 25 / 14 ns; 14 flags: 135,135 pairings, 6 additions + 1 comparison each, 65,208 / 815 / 326 / 181 ns; 16 flags: 2,027,025 pairings, 7 additions + 1 comparison each, 978,120 / 12,226 / 4,891 / 2,717 ns (FPGA / 20 / 50 / 90 GHz)
- model on measured blocks, whole block (slowest copy): mean 59,881 / 749 / 299 / 166 ns; largest 66,744 / 834 / 334 / 185 ns (window 960 ns)

### D3 weight precision (316,825,000 blocks, MWPM 1003 errors; edge weights 4.15 to 8.23)

| bits | distinct weight levels used | team of 8: errors | change vs unquantized | one copy: errors | change | ties between copies with different answers | bits for a total weight |
|---|---|---|---|---|---|---|---|
| unquantized | | 4,462 | | 5,315 | | 0 | |
| 3 | 4 | 4,641 | +4.0% [+2.5, +5.5] | 5,581 | +5.0% [+3.7, +6.3] | 261 | 8 |
| 4 | 8 | 4,499 | +0.8% [-0.2, +1.9] | 5,379 | +1.2% [+0.2, +2.2] | 141 | 9 |
| 6 | 15 | 4,459 | -0.1% [-0.6, +0.4] | 5,303 | -0.2% [-0.7, +0.2] | 28 | 11 |
| 8 | 23 | 4,456 | -0.1% [-0.4, +0.1] | 5,311 | -0.1% [-0.3, +0.1] | 8 | 13 |

Referee charging a Step 3 pair with the formula's estimate instead of the true path weight: 4,461 errors against 4,462 (-1); a Step 3 pair exists in 432 blocks, the answer changes in 1.

### D4 referee (full combination, main pass)

8 total weights, 7 comparisons per block. Of 277,186,488 blocks above 14 flags: all 8 copies have the same weight in 99.34%; the lowest weight is shared by two or more copies in 99.931%; the winner is not the unperturbed copy in 0.253%; the lowest weight is shared by copies with different answers in 0 blocks.

## Part E (exploratory): hand over by groups (177,180,000 blocks, MWPM 597 errors)

Full combination on these blocks: 2,483 errors (4.16x [3.88, 4.49]); one copy 3,004.

| T (typical edge weights) | handed over untouched | flags left: mean / largest | groups: mean | largest group: mean / max | grouped weight = one-piece weight | team of 8: errors | ratio to MWPM | over the full combination | one copy: errors | one-piece matcher on the same leftovers (reference), team of 8 | over time at 20 GHz |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2.5 | 85.5% | 21.5 / 55 | 6.4 | 7.7 / 14 | 99.914% | 29,001 | 48.58x [44.91, 52.70] | 11.68 [11.24, 12.15] | 31,040 | 1,211 | 0 |
| 3.5 | 44.5% | 18.6 / 44 | 3.8 | 9.9 / 14 | 99.996% | 3,053 | 5.11x [4.77, 5.50] | 1.23 [1.19, 1.27] | 4,141 | 1,761 | 0 |
| 4.5 | 14.9% | 15.8 / 37 | 2.4 | 11.1 / 14 | 100.000% | 2,231 | 3.74x [3.50, 4.01] | 0.90 [0.88, 0.92] | 2,706 | 2,185 | 0 |

## Compute

339 core-hours in the stored runs.

- gate/d11_p0.001: 176,650,000 blocks, 12.3 min on 45 processes
- pilot/d11_p0.001: 20,000,000 blocks, 0.6 min on 46 processes
- main/d11_p0.001: 329,300,000 blocks, 75.2 min on 46 processes
- point/d9_p0.001: 58,950,000 blocks, 3.7 min on 46 processes
- point/d11_p0.0005: 1,176,200,000 blocks, 45.2 min on 46 processes
- point/d13_p0.001: 1,012,850,000 blocks, 150.4 min on 46 processes
- point/d11_p0.0007: 1,465,050,000 blocks, 90.4 min on 46 processes
- hw/d11_p0.001: 316,825,000 blocks, 24.5 min on 46 processes
- groups/d11_p0.001: 177,180,000 blocks, 40.4 min on 46 processes
