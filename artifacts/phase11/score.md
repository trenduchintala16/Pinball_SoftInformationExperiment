# Phase 11: predictions against results

88 hits out of 95 scored predictions (0 could not be scored). By part: gates 11 of 11; A 8 of 9; B1 main 10 of 10; B2 5 of 5; B3 12 of 12; combine 2 of 2; timing 7 of 7; weights 2 of 2; B1 other 10 of 13; C 5 of 6; D 12 of 13; E 3 of 4; throughput 1 of 1.

| part | prediction | predicted | range | result | outcome |
|---|---|---|---|---|---|
| gates | G1_baseline_ratio | 12.9 | [12, 13.9] | 12.82 | hit |
| gates | G1_baseline_ratio passes | True | - | True | hit |
| gates | G1_cap14_ratio | 6 | [5.5, 6.5] | 6 | hit |
| gates | G1_cap14_ratio passes | True | - | True | hit |
| gates | G1_no_rescan_excess_removed | 0.28 | [0.24, 0.32] | 0.2877 | hit |
| gates | G1_no_rescan_excess_removed passes | True | - | True | hit |
| gates | G1_team8_ratio | 9.8 | [9, 10.6] | 9.551 | hit |
| gates | G1_team8_ratio passes | True | - | True | hit |
| gates | G1_formula_more_errors | 0.027 | [0.018, 0.036] | 0.02653 | hit |
| gates | G1_formula_more_errors passes | True | - | True | hit |
| gates | G2 equals MWPM exactly | True | - | True | hit |
| A | MWPM errors in the pilot | 63 | [45, 82] | 51 | hit |
| A | errors, no time limit, full | 380 | [320, 440] | 362 | hit |
| A | errors at SFQ 20 GHz, full | 380 | [320, 440] | 362 | hit |
| A | errors, no time limit, no_rescan | 300 | [240, 360] | 337 | hit |
| A | errors at SFQ 20 GHz, no_rescan | 300 | [240, 360] | 337 | hit |
| A | errors, no time limit, single_scan | 295 | [235, 355] | 337 | hit |
| A | errors at SFQ 20 GHz, single_scan | 700 | [340, 1850] | 362 | hit |
| A | one scan only: blocks left above 14 flags | 400 | [100, 1500] | 25 | miss |
| A | chosen style | no rescan | - | no rescan | hit |
| B1 main | ratio to MWPM, baseline | 12.9 | [12, 13.9] | 13.06 | hit |
| B1 main | ratio to MWPM, plus_single_pass | 9.7 | [8.8, 10.6] | 9.851 | hit |
| B1 main | ratio to MWPM, plus_cap14 | 4.8 | [4, 5.6] | 5.508 | hit |
| B1 main | ratio to MWPM, plus_team8 | 3.8 | [2.9, 4.8] | 4.535 | hit |
| B1 main | ratio to MWPM, plus_formula_FULL | 3.9 | [2.9, 5] | 4.539 | hit |
| B1 main | excess removed by the full combination | 0.76 | [0.66, 0.84] | 0.7065 | hit |
| B1 main | ratio to MWPM, FULL_plus_confidence_29pct | 3.2 | [2.4, 4.2] | 3.692 | hit |
| B1 main | excess removed against the full combination, FULL_plus_confidence_29pct | 0.25 | [0.12, 0.38] | 0.2392 | hit |
| B1 main | ratio to MWPM, FULL_plus_confidence_88.5pct | 3.8 | [2.8, 4.9] | 4.469 | hit |
| B1 main | excess removed against the full combination, FULL_plus_confidence_88.5pct | 0.03 | [-0.02, 0.09] | 0.01973 | hit |
| B2 | ratio to MWPM, without_single_pass | 4.6 | [3.6, 5.8] | 4.672 | hit |
| B2 | ratio to MWPM, without_cap14_(cap10) | 7.6 | [6.4, 9] | 8.252 | hit |
| B2 | ratio to MWPM, without_team_(N1) | 4.9 | [4, 5.7] | 5.513 | hit |
| B2 | ratio to MWPM, without_formula_(table) | 3.8 | [2.9, 4.8] | 4.535 | hit |
| B2 | largest single contribution | cap 14 | - | cap 14 | hit |
| B3 | cap 10, N = 1 | 9.9 | [7.92, 11.88] | 10.07 | hit |
| B3 | cap 10, N = 4 | 8.1 | [6.48, 9.72] | 8.641 | hit |
| B3 | cap 10, N = 8 | 7.6 | [6.08, 9.12] | 8.252 | hit |
| B3 | cap 12, N = 1 | 6.8 | [5.44, 8.16] | 7.393 | hit |
| B3 | cap 12, N = 4 | 5.6 | [4.48, 6.72] | 6.412 | hit |
| B3 | cap 12, N = 8 | 5.2 | [4.16, 6.24] | 6.121 | hit |
| B3 | cap 14, N = 1 | 4.9 | [3.92, 5.88] | 5.513 | hit |
| B3 | cap 14, N = 4 | 4.1 | [3.28, 4.92] | 4.763 | hit |
| B3 | cap 14, N = 8 | 3.9 | [3.12, 4.68] | 4.539 | hit |
| B3 | cap 16 (no time limit), N = 1 | 3.4 | [2.72, 4.08] | 4.069 | hit |
| B3 | cap 16 (no time limit), N = 8 | 2.8 | [2.24, 3.36] | 3.334 | hit |
| B3 | share of the N = 8 gain reached by N = 4 (cap 14) | 0.8 | [0.65, 0.92] | 0.7699 | hit |
| combine | g(FULL) / product of single gains | 1.08 | [0.9, 1.35] | 1.234 | hit |
| combine | statement | overlap | - | overlap | hit |
| timing | full combination, share over time, FPGA 250 MHz | 0.96 | [0.9, 0.99] | 0.9595 | hit |
| timing | full combination, share over time, SFQ 20 GHz | 0 | [0, 1e-07] | 0 | hit |
| timing | full combination, share over time, SFQ 50 GHz | 0 | [0, 1e-07] | 0 | hit |
| timing | full combination, share over time, SFQ 90 GHz library | 0 | [0, 1e-07] | 0 | hit |
| timing | baseline, share over time, FPGA | 0.001 | [0.0003, 0.004] | 0.003839 | hit |
| timing | cap 16, share over time at 90 GHz | 0.85 | [0.6, 0.97] | 0.8417 | hit |
| weights | baseline: winner's weight equals MWPM's | 0.9925 | [0.991, 0.994] | 0.9925 | hit |
| weights | full combination: winner's weight equals MWPM's | 0.999 | [0.998, 0.9997] | 0.998 | hit |
| B1 other | d9_p0.001: baseline ratio | 3.44 | [3.2, 3.7] | 3.619 | hit |
| B1 other | d9_p0.001: full combination ratio | 1.4 | [1.2, 1.55] | 1.485 | hit |
| B1 other | d13_p0.001: MWPM errors | 330 | [200, 520] | 469 | hit |
| B1 other | d13_p0.001: baseline ratio | 37 | [28, 48] | 49.04 | miss |
| B1 other | d13_p0.001: full combination ratio | 8.5 | [5, 14] | 12.7 | hit |
| B1 other | d11_p0.0007: MWPM errors | 200 | [110, 340] | 514 | miss |
| B1 other | d11_p0.0007: baseline ratio | 11 | [7, 15] | 11.33 | hit |
| B1 other | d11_p0.0007: full combination ratio | 2.2 | [1.4, 3.4] | 3.006 | hit |
| B1 other | d13_p0.001 operational | False | - | False | hit |
| timing | d = 13: full combination, share over time at 20 GHz | 0 | [0, 1e-06] | 0 | hit |
| B1 other | d11_p0.0005 operational | True | - | True | hit |
| B1 other | d11_p0.0005: MWPM errors | 15 | [6, 28] | 45 | miss |
| B1 other | d11_p0.0005: baseline errors / MWPM errors | 11 | [5, 25] | 11.22 | hit |
| B1 other | d11_p0.0005: full combination errors / baseline errors | 0.17 | [0.1, 0.3] | 0.2139 | hit |
| C | verdict at d = 11, p = 1e-3 | marginal | - | not viable | miss |
| C | best design ratio at d = 11, p = 1e-3 | 3.8 | [2.9, 4.8] | 4.535 | hit |
| C | verdict at d = 11, p = 7e-4 | marginal | - | marginal | hit |
| C | best design ratio at d = 11, p = 7e-4 | 2.2 | [1.4, 3.4] | 3.006 | hit |
| C | d = 11 to d = 13 | still growing | - | still growing | hit |
| C | best design is the full combination without the formula | S_c14_n8 | - | S_c14_n8 | hit |
| D | state bits per copy without path table, d = 11 | 3.361e+04 | [3e+04, 3.7e+04] | 3.361e+04 | hit |
| D | state bits, 8 copies, d = 11 | 2.689e+05 | [2.4e+05, 2.96e+05] | 2.689e+05 | hit |
| D | flags handed to the exact matcher: mean (predicted for blocks above 14 flags) | 13.6 | [13.2, 13.9] | 13.62 | hit |
| D | flags handed to the exact matcher: 99.99th percentile | 14 | [14, 14] | 14 | hit |
| D | flags handed to the exact matcher: largest | 14 | [14, 14] | 14 | hit |
| D | predecoder cycles, mean | 10 | [5, 16] | 15.47 | hit |
| D | predecoder cycles, largest | 400 | [150, 900] | 384 | hit |
| D | all 8 copies have the same weight (share of blocks above 14 flags) | 0.994 | [0.985, 0.998] | 0.9934 | hit |
| D | lowest weight shared by copies with different answers (share) | 0 | [0, 1e-05] | 0 | hit |
| D | change in logical errors at 8 bits | 0 | [-0.03, 0.03] | -0.001345 | hit |
| D | change in logical errors at 6 bits | 0.01 | [-0.03, 0.06] | -0.0006723 | hit |
| D | change in logical errors at 4 bits | 0.15 | [0, 0.6] | 0.008292 | hit |
| D | change in logical errors at 3 bits | 0.6 | [0.1, 3] | 0.04012 | miss |
| E | Part E was run | True | - | True | hit |
| E | grouped weight equals one-piece weight, largest T | 0.999 | [0.99, 1] | 1 | hit |
| E | grouped weight equals one-piece weight, smallest T | 0.97 | [0.85, 0.999] | 0.9991 | miss |
| E | errors with group hand-over / full combination (best T) | 0.7 | [0.45, 0.95] | 0.8985 | hit |
| throughput | blocks per second per core, main point | 1200 | [500, 2500] | 1587 | hit |
