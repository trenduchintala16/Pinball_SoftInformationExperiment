# Phase 10: predictions against results

66 hits, 34 misses, 0 not scored. Predictions were committed before any phase 10 code or run (commit f9d1651).

| part | prediction | predicted | range | result | hit |
|---|---|---|---|---|---|
| A | A3 identical pre-match set vs upstream (upstream-order mode) | 0.995 | [0.99, 1] | 1 | yes |
| A | A3 identical logical outcome vs upstream | 0.9999 | [0.999, 1] | 1 | yes |
| A | A4 Step-1-only share, d=11, p=1e-4, direct sampling | 0.997 | [0.994, 0.999] | 0.9948 | yes |
| A | A4 mean latency in ns, d=11, prompt cycle definition | 30 | [22, 42] | 29.49 | yes |
| A | A4 Step-1-only share, d=13, p=1e-4, direct sampling | 0.996 | [0.993, 0.9985] | 0.9985 | yes |
| A | A4 mean latency in ns, d=13, prompt cycle definition | 30 | [22, 42] | 28.09 | yes |
| A | A4 Step 1 gate (d=13 predicted marginal, it passed clearly) | pass for d = 11, marginal for d = 13 | - | d=11 pass, d=13 pass | yes |
| A | A4 flags after predecoding at most 10 in every block | True | - | True | yes |
| A | A4 latency gate passes with the prompt's cycle definition | False | - | False | yes |
| A | A5 cap never reached equals MWPM exactly | True | - | True | yes |
| A | A4 Table 2 reproduced (not attempted: needs 1e8 shots per bucket) | False | - | False | yes |
| C1 | mean flags per block, d=7, p=0.0003 | 1.1 | [0.825, 1.375] | 1.629 | NO |
| C1 | mean flags per block, d=7, p=0.0005 | 1.8 | [1.35, 2.25] | 2.701 | NO |
| C1 | mean flags per block, d=7, p=0.001 | 3.5 | [2.625, 4.375] | 5.331 | NO |
| C1 | mean flags per block, d=9, p=0.0003 | 2.3 | [1.725, 2.875] | 3.482 | NO |
| C1 | mean flags per block, d=9, p=0.0005 | 3.8 | [2.85, 4.75] | 5.771 | NO |
| C1 | mean flags per block, d=9, p=0.001 | 7.3 | [5.475, 9.125] | 11.38 | NO |
| C1 | mean flags per block, d=11, p=0.0003 | 4.1 | [3.075, 5.125] | 6.371 | NO |
| C1 | mean flags per block, d=11, p=0.0005 | 6.8 | [5.1, 8.5] | 10.56 | NO |
| C1 | mean flags per block, d=11, p=0.001 | 13 | [9.75, 16.25] | 20.83 | NO |
| C1 | mean flags per block, d=13, p=0.001 | 21 | [15.75, 26.25] | 34.4 | NO |
| C1 | share of blocks above 10 flags, d=7, p=1e-3 | 0.007 | [0.002, 0.02] | 0.05725 | NO |
| C1 | share of blocks above 10 flags, d=9, p=1e-3 | 0.15 | [0.08, 0.25] | 0.5387 | NO |
| C1 | share of blocks above 10 flags, d=11, p=1e-3 | 0.73 | [0.6, 0.85] | 0.9595 | NO |
| C1 | share of blocks above 10 flags, d=13, p=1e-3 | 0.99 | [0.97, 1] | 0.9997 | yes |
| C1 | mean cycles per block (all blocks), cap 10, d=9, p=1e-3 | 1.5 | [0.7, 4] | 6.369 | NO |
| C1 | mean cycles per block (all blocks), cap 10, d=11, p=1e-3 | 12 | [6, 25] | 18.56 | yes |
| C1 | 99th percentile cycles, d=11 | 60 | [30, 120] | 97 | yes |
| C1 | 99.99th percentile cycles, d=11 | 250 | [120, 500] | 260 | yes |
| C1 | largest cycle count seen, d=11 | 800 | [300, 3000] | 716 | yes |
| C1 | mean cycles per block (all blocks), cap 10, d=13, p=1e-3 | 35 | [18, 70] | 40.89 | yes |
| C1 | 99th percentile cycles, d=13 | 150 | [75, 300] | 192 | yes |
| C1 | 99.99th percentile cycles, d=13 | 500 | [250, 1000] | 451 | yes |
| C1 | largest cycle count seen, d=13 | 1500 | [500, 5000] | 1128 | yes |
| C1 | paper regime share above 10 flags, d11_p1e-4 | 3e-05 | [5e-06, 0.0002] | 3.143e-05 | yes |
| C1 | paper regime share above 10 flags, d13_p1e-4 | 0.0003 | [5e-05, 0.002] | 0.0005033 | yes |
| C1 | paper regime share above 10 flags, d11_p5e-4 | 0.04 | [0.01, 0.15] | 0.07348 | yes |
| C1 | paper regime share above 10 flags, d13_p5e-4 | 0.3 | [0.12, 0.55] | 0.3565 | yes |
| C2 | errors / MWPM, cap 10, no cycle limit, d7, p=1e-3 | 1 | [0.98, 1.05] | 1.207 | NO |
| C2 | errors / MWPM, cap 10, no cycle limit, d9, p=1e-3 | 1.3 | [1.05, 2] | 3.443 | NO |
| C2 | errors / MWPM, cap 10, no cycle limit, d11, p=1e-3 | 3 | [1.5, 8] | 12.93 | NO |
| C2 | errors / MWPM, cap 10, no cycle limit, d13, p=1e-3 (MWPM has fewer than 200 errors here) | 20 | [5, 100] | 37.27 | yes |
| C2 | errors / MWPM, cap6, no cycle limit, d=11, p=1e-3 | 6 | [2.5, 20] | 34.16 | NO |
| C2 | errors / MWPM, cap10, no cycle limit, d=11, p=1e-3 | 3 | [1.5, 8] | 12.93 | NO |
| C2 | errors / MWPM, cap12, no cycle limit, d=11, p=1e-3 | 2.2 | [1.2, 5] | 8.882 | NO |
| C2 | errors / MWPM, cap14, no cycle limit, d=11, p=1e-3 | 1.6 | [1.1, 3.5] | 5.983 | NO |
| C2 | errors / MWPM, cap16, no cycle limit, d=11, p=1e-3 | 1.3 | [1.02, 2.5] | 4.124 | NO |
| C2 | error rate with timeouts, cap 10, 240 cycles, d=11, p=1e-3 | 0.00013 | [1.5e-05, 0.001] | 0.0002039 | yes |
| C2 | share over budget at 1,000 cycles, cap 10, d=11, p=1e-3 | 0 | [0, 1e-07] | 0 | yes |
| C2 | share over budget at 240 cycles, cap 10, d=9, p=1e-3 | 1e-06 | [0, 2e-05] | 2.356e-06 | yes |
| C2 | share over budget at 240 cycles, cap 10, d=11, p=1e-3 | 0.00012 | [1e-05, 0.001] | 0.000164 | yes |
| C2 | share over budget at 240 cycles, cap 10, d=13, p=1e-3 | 0.002 | [0.0002, 0.02] | 0.003891 | yes |
| C2 | errors without timeouts fall as the cap rises (points with enough errors) | True | - | True | yes |
| C3 | best cap, FPGA 250 MHz, d=11, p=1e-3 | 10 | - | 6 | NO |
| C3 | best cap, SFQ 20 GHz, d=11, p=1e-3 | 14 | - | 14 | yes |
| C3 | best cap, SFQ 50 GHz, d=11, p=1e-3 | 14 | - | 14 | yes |
| C3 | best cap, SFQ 90 GHz library, d=11, p=1e-3 | 14 | - | 14 | yes |
| C3 | cap 16 fits at 90 GHz | False | - | False | yes |
| C3 | errors / MWPM at the best cap, FPGA, d=11, p=1e-3 | 300 | [5, 2000] | 112.4 | yes |
| C3 | errors / MWPM at the best cap, 90 GHz, d=11, p=1e-3 | 1.6 | [1.1, 3.5] | 5.983 | NO |
| C4 | verdict | speed matters | - | speed matters | yes |
| C4 | factor from FPGA to 90 GHz at d=11, p=1e-3 (best cap, matcher time included) | 50 | [3, 1000] | 18.79 | yes |
| D | D1 total bits with path table, d=11 | 1.08e+06 | [1.04e+06, 1.3e+06] | 1070407 | yes |
| D | D1 total bits without path table, d=11 | 4e+04 | [1.5e+04, 1.2e+05] | 33607 | yes |
| D | D1 total bits with path table, d=13 | 2.84e+06 | [2.77e+06, 3.3e+06] | 2822180 | yes |
| D | D1 total bits without path table, d=13 | 6.5e+04 | [2.5e+04, 2e+05] | 56228 | yes |
| D | D1 path table share of bits, d=11 | 0.97 | [0.9, 0.995] | 0.9686 | yes |
| D | D2 change in logical errors with the estimate (d=11, p=1e-3) | none resolved | - | +348, 95% [307, 392] | NO |
| D | D2 estimate agrees with table, share of pairs (d=11) | 0.97 | [0.9, 0.998] | 0.776 | NO |
| D | D3 area mm2, d=13, with path table, dense | 6.8 | [6.5, 8] | 6.773 | yes |
| D | D3 area mm2, d=13, with path table, standard | 1770 | [1700, 2100] | 1764 | yes |
| D | D3 area mm2, d=13, without path table, dense | 0.16 | [0.05, 0.5] | 0.1349 | yes |
| D | D3 area mm2, d=13, without path table, standard | 41 | [15, 130] | 35.14 | yes |
| B | errors / MWPM, full_promatch, d=11, p=1e-3 | 3 | [1.5, 8] | 12.93 | NO |
| B | errors / MWPM, no_stranded_flag_rule, d=11, p=1e-3 | 20 | [5, 100] | 71.17 | yes |
| B | errors / MWPM, no_rescan, d=11, p=1e-3 | 4 | [1.5, 12] | 9.579 | yes |
| B | errors / MWPM, no_early_stop, d=11, p=1e-3 | 30 | [8, 150] | 42.13 | yes |
| B | errors / MWPM, phase 5 partial forwarding, d=11, p=1e-3 (chain-run shots) | 180 | [120, 260] | 200.7 | yes |
| B | order, most harmful first | phase5_partial_forwarding > no_early_stop > no_stranded_flag_rule > no_rescan > full_promatch | - | phase5_partial_forwarding > no_stranded_flag_rule > no_early_stop > full_promatch > no_rescan | NO |
| B | rule that carries the safety (d=11, p=1e-3) | early stop first, stranded-flag rule second, rescan least | - | stranded-flag rule first; removing the rescan does not raise errors | NO |
| K1 | share resolved by Pinball, d=11, p=1e-3 | 0.71 | [0.69, 0.73] | 0.7068 | yes |
| K1 | share of blocks where Promatch predecodes in the chain | 0.25 | [0.17, 0.29] | 0.2895 | yes |
| K1 | chain errors / Promatch-alone errors | 0.9 | [0.7, 1.02] | 0.9797 | yes |
| K1 | chain errors / Pinball-then-MWPM errors | 2.7 | [1.4, 8] | 13.29 | NO |
| K1 | mean cycles of blocks reaching Promatch / mean over blocks Promatch alone acts on | 1.3 | [1.05, 2] | 1.313 | yes |
| K2 | share of excess errors removed by a team of 8, d=11, p=1e-3 | 0.4 | [0.1, 0.7] | 0.263 | yes |
| K2 | winner weight equals MWPM's, N=1 (blocks above 10 flags) | 0.97 | [0.9, 0.995] | 0.9925 | yes |
| K2 | winner weight equals MWPM's, N=8 | 0.99 | [0.95, 0.999] | 0.9966 | yes |
| E | E1 stranded flags at start with a misread path | 0.35 | [0.2, 0.55] | 0.2792 | yes |
| E | E1 Step 3 uses with a misread path | 0.4 | [0.2, 0.6] | 0.4116 | yes |
| E | E1 Step 4 uses with a misread path | 0.2 | [0.08, 0.4] | 0.1249 | yes |
| E | E1 Promatch failures with a misread path (at a stranded or Step 3/4 flag) (anywhere in the block: 0.422) | 0.25 | [0.1, 0.5] | 0.2965 | yes |
| E | E2 oracle cut in excess errors, d=11, p=1e-3 | 0.3 | [0.1, 0.5] | 0.2988 | yes |
| E | E2 oracle change in Step 3 uses | -0.35 | [-0.6, -0.15] | -0.8095 | NO |
| E | E2 oracle change in Step 4 uses | -0.2 | [-0.45, -0.05] | -0.6244 | NO |
| E | E2 oracle change in mean cycles | 0.03 | [-0.05, 0.15] | 0.005064 | yes |
| E | E3 stop rule passes | True | - | True | yes |
| F | share of oracle gain kept, model f_hard = 0 | 0.6 | [0.35, 0.85] | 1.005 | NO |
| F | share of oracle gain kept, model f_hard = 0.5 | 0.3 | [0.12, 0.5] | 0.5425 | NO |
| F | share of oracle gain kept, model f_hard = 0.85 | 0.08 | [-0.05, 0.2] | 0.1229 | yes |
