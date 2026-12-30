# Phase 12: predictions against results

Predictions were committed before any decoder code was written or run. **21 of 45 right**.

| item | predicted (range) | measured | right |
|---|---|---|---|
| G1 MWPM reproduces phase 11 | True | True (-0.44 standard errors) | yes |
| G2 every correction valid | True | True | yes |
| G3 outcome agreement with the reference at least 99.5% | True | True | yes |
| G3 ldpc error rate within 2 standard errors of mine (V1b, V2c, V3a) | False | False (differences in standard errors: -72.0, -33.3) | yes |
| G4 union-find error rate falls d = 7, 9, 11 | True | True | yes |
| ratio to MWPM, d = 11, p = 1e-3, V1a_equal_peel (a_eq_peel) | 5.0 [3.0, 9.0] | 4.758099 | yes |
| ratio to MWPM, d = 11, p = 1e-3, V1a_4bit_peel (a_q4_peel) | 3.0 [2.0, 4.5] | 1.293737 | **no** |
| ratio to MWPM, d = 11, p = 1e-3, V1a_3bit_peel (a_q3_peel) | 3.1 [2.0, 4.8] | 1.432685 | **no** |
| ratio to MWPM, d = 11, p = 1e-3, V1a_2bit_peel (a_q2_peel) | 3.6 [2.2, 6.0] | 2.769618 | yes |
| ratio to MWPM, d = 11, p = 1e-3, V1a_full_peel (a_full_peel) | 3.0 [2.0, 4.5] | 1.228222 | **no** |
| ratio to MWPM, d = 11, p = 1e-3, V1b_full_peel (b_full_peel) | 2.9 [1.9, 4.5] | 2.735781 | yes |
| ratio to MWPM, d = 11, p = 1e-3, V1a_4bit_match (a_q4_match) | 2.5 [1.6, 4.0] | 1.093593 | **no** |
| ratio to MWPM, d = 11, p = 1e-3, V1a_equal_match (a_eq_match) | 4.0 [2.3, 7.5] | 1.113031 | **no** |
| ratio to MWPM, d = 11, p = 1e-3, pulse_friendly (a_q3_match) | 2.5 [1.6, 4.0] | 1.087113 | **no** |
| pulse-friendly decoder is V1(a), 4 bits, V3(b) | a_q4_match | a_q3_match (runner-up a_q4_match) | **no** |
| ratio to MWPM, pulse-friendly, d9_p1e-3 | 2.0 [1.4, 3.0] | 1.068298 | **no** |
| ratio to MWPM, pulse-friendly, d13_p1e-3 | 3.1 [1.8, 5.5] | 1.125 | **no** |
| ratio to MWPM, pulse-friendly, d11_p7e-4 | 2.6 [1.6, 4.5] | 1.180077 | **no** |
| share of peeling errors removed by matching inside clusters (a, 4 bits) | 0.15 [0.03, 0.35] | 0.154702 | yes |
| 4 bits within 5% of full precision (a, peeling) | within 5% | 1.0533 | **no** |
| equal lengths make 1.3 to 2.5 times the errors of 4 bits (a, peeling) | [1.3, 2.5] | 3.6778 | **no** |
| smallest-first (b) within 15% of all-at-once (a) and not worse (full precision, peeling) | [0.85, 1.0] | 2.2274 (order c (ties together): 0.981) | **no** |
| verdict_p1e-3 | marginal | clears the bar | **no** |
| verdict_p7e-4 | marginal | clears the bar | **no** |
| trend d = 11 to 13 | still growing | level | **no** |
| ratio(13) / ratio(11) of the pulse-friendly decoder | 1.25 [1.0, 1.7] | 1.0349 | yes |
| union-find's growth 11 to 13 smaller than Promatch's (2.8) | True | True | yes |
| union-find below Promatch full combination at d = 13 (12.7; different blocks) | True | True | yes |
| union-find below Promatch full combination at d = 9 (1.49; different blocks) | False | True | **no** |
| growth steps, equal lengths, mean | 3.0 [2.0, 4.5] | 1.667247 | **no** |
| growth steps, equal lengths, 99.99th percentile | 8 [6, 11] | 4 | **no** |
| growth steps, equal lengths, largest | 11 [8, 14] | 10 | yes |
| clusters per block, mean | 8.0 [6.0, 10.0] | 10.180559 (pulse-friendly lengths (q3)) | **no** |
| flags per cluster, mean | 2.5 [2.1, 3.2] | 2.045664 (pulse-friendly lengths (q3)) | **no** |
| flags per cluster, 99.99th percentile | 14 [9, 22] | 10 (pulse-friendly lengths (q3)) | yes |
| flags per cluster, largest | 30 [18, 50] | 30 (pulse-friendly lengths (q3)) | yes |
| cluster diameter in links, mean | 1.8 [1.2, 2.6] | 1.234708 (pulse-friendly lengths (q3)) | yes |
| cluster diameter in links, 99.99th percentile | 9 [6, 13] | 9 (pulse-friendly lengths (q3)) | yes |
| cluster diameter in links, largest | 16 [10, 24] | 21 (pulse-friendly lengths (q3)) | yes |
| pairings per block, mean | 100 [10, 100000] | 60911432.69284 (pulse-friendly lengths (q3)) | **no** |
| share of blocks above 135,135 pairings | 0.0003 [2e-05, 0.003] | 0.000175 (pulse-friendly lengths (q3)) | yes |
| state bits at d = 11, equal lengths (growth and peeling) | 12000 [8000, 20000] | 16653 | yes |
| share of blocks with a vertex race (equal lengths) | 0.5 [0.2, 0.8] | 0.151335 | **no** |
| share of blocks with three or more clusters joined at one place in one step (equal lengths) | 0.05 [0.01, 0.2] | 0.727544 | **no** |
| d = 15: not run or operational | not run or operational | operational | yes |
