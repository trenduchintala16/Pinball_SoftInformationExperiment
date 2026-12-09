| discriminator | adds | MACs | compares | lookups | ops/readout | x D0 | multipliers | state bits | latency after window |
|---|---|---|---|---|---|---|---|---|---|
| D0 (boxcar) | 105 | 0 | 2 | 0 | 107 | 1.0 | 0 | 19 | 1 cycles (4 ns) |
| D1 (matched filter) | 0 | 105 | 2 | 0 | 107 | 1.0 | 1 | 27 | 3 cycles (12 ns) |
| D3K4 (CUSUM, K = 4) | 113 | 4 | 8 | 1 | 126 | 1.2 | 1 | 127 | 6 cycles (24 ns) |
| D3K8 (CUSUM, K = 8) | 121 | 8 | 12 | 1 | 142 | 1.3 | 1 | 235 | 7 cycles (28 ns) |
| D2cK8 (Bayes on 8 sub-sums) | 115 | 80 | 3 | 10 | 208 | 1.9 | 1 | 329 | 8 cycles (32 ns) |
| D2cK16 (Bayes on 16 sub-sums) | 123 | 288 | 3 | 18 | 432 | 4.0 | 3 | 577 | 9 cycles (36 ns) |
| D2cK32 (Bayes on 32 sub-sums) | 139 | 1088 | 3 | 34 | 1264 | 11.8 | 11 | 1073 | 10 cycles (40 ns) |
| D2 (exact Bayes (path sum)) | 107 | 11235 | 3 | 107 | 11452 | 107.0 | 107 | 3317 | 11 cycles (44 ns) |
