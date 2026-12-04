| discriminator | adds/sample | MACs/sample | LUT/sample | amortized ops/sample | state bits (b=12) | latency (samples) | end of window |
|---|---|---|---|---|---|---|---|
| D0 boxcar | 1 | 0 | 0 | 1.02 | 19 | 106 | 1 compare (sign), 1 LUT or multiply (confidence) |
| D1 matched | 0 | 1 | 0 | 1.02 | 27 | 106 | 1 compare, 1 LUT or multiply |
| D2 hmm (exact path-sum) | 0 | 107 | 0 | 109.06 | 2889 | 113 | 107 LUT exp + 107 adds (log-sum-exp), 2 compares |
| D2f hmm2 (2-state fwd-bwd) | 4 | 8 | 4 | 16.02 | 1324 | 211 | normalize, 1 compare; herald needs 2 more running sums |
| D3 cusum K=4 | 1 | 0 | 0 | 1.20 | 135 | 109 | 4 mult + 4 add at sub-window ends; 3 shift+sub+compare, 1 compare vs H, 2 sign checks, 1 LUT |
| D3 cusum K=8 | 1 | 0 | 0 | 1.39 | 243 | 110 | 8 mult + 8 add at sub-window ends; 7 shift+sub+compare, 1 compare vs H, 2 sign checks, 1 LUT |

| qubits | syndrome rate | raw traces, peak, 8 bit | raw, peak, 12 bit | raw (ancillas, cycle avg, 12 bit) / syndrome | soft output (6 b/readout) |
|---|---|---|---|---|---|
| 1000 | 500.00 Mb/s | 2.00 Tb/s | 3.00 Tb/s | 1260x | 3.00 Gb/s |
| 10000 | 5.00 Gb/s | 20.00 Tb/s | 30.00 Tb/s | 1260x | 30.00 Gb/s |
