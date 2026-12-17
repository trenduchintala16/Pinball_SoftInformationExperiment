# Phase 9 synthesis

| scheme | bits per readout: fixed / entropy / sparse (24-check frame) [real] | soft gain retained, real `s8` | real `s8r` | simulated d = 7, confidence everywhere, share of full-precision gain (gauss_f0, gauss_f0.5, gauss_f0.85, trace_T1_50) | simulated, confidence on Pinball-forwarded windows only, share of full-precision-everywhere gain | traffic added to hard Pinball, sparse / fixed (simulated d = 7, mean over models) |
|---|---|---|---|---|---|---|
| hard bit only (zero-bit control) | 1 / 1.00 / 1.21 | -2% [-7, 2] | 37% [29, 44] | 0% | 0% | +0% |
| 1 extra bit, one-sided comparator (position chosen on training half) | 2 / 1.24 / 1.50 | 79% [75, 82] (comp_0.75) | 78% [71, 85] (comp_0.5) | 49% [36, 65]; 44% [18, 73]; 91% [-25, 400]; 44% [22, 67] | 47% [34, 62]; 42% [17, 70]; 100% [0, 489]; 35% [13, 57] | +26% / +100% |
| 1 extra bit, one-sided, MI position | 2 / 1.23 / 1.49 | 78% [74, 81] | 79% [73, 86] | 49% [36, 65]; 44% [18, 73]; 91% [-25, 400]; 44% [22, 67] | 47% [34, 62]; 42% [17, 70]; 100% [0, 489]; 35% [13, 57] | +26% / +100% |
| 1 extra bit, symmetric (MI thresholds) | 2 / 1.56 / 1.88 | 93% [90, 96] | 90% [85, 96] | 94% [82, 107]; 91% [66, 118]; 91% [-18, 300]; 87% [67, 105] | 88% [75, 100]; 80% [54, 106]; 91% [0, 300]; 73% [49, 92] | +31% / +100% |
| 2 extra bits (MI thresholds) | 3 / 2.27 / 3.26 | 97% [95, 99] | 97% [93, 101] | 94% [87, 102]; 96% [80, 113]; 109% [32, 250]; 92% [78, 105] | 85% [76, 95]; 85% [65, 103]; 109% [25, 300]; 79% [61, 94] | +59% / +200% |
| 3 extra bits (MI) | 4 / 3.11 / 4.95 | 99% [98, 101] | 99% [96, 102] | not run | not run | not run |
| 4 extra bits (MI) | 5 / 4.03 / 6.88 | 100% [99, 101] | 98% [96, 100] | not run | not run | not run |
| full precision | 8 (assumed word) | 100% [100, 100] | 100% [100, 100] | 100%; 100%; 100%; 100% | 92% [85, 98]; 89% [77, 97]; 100% [58, 167]; 85% [74, 94] | +800% / +800% |

## Lookup: which simulated row represents today's hardware

| row | misreads with no warning at FPR 1% | at FPR 3% | readout error | soft gain over hard, d = 5 | d = 7 | d = 9 |
|---|---|---|---|---|---|---|
| Ankaa-2, qubit 50, known states (phase 8) | 0.855 | 0.667 | 3% to 5% | real `s8`: 8.8% (different code) | | |
| simulated gauss_f0 | 0.29 | 0.08 | 0.50% | 16.1% (z = 22.9) | 20.7% (z = 8.3) | 26.0% (z = 3.4) |
| simulated gauss_f0.5 | 0.64 | 0.52 | 0.50% | 6.7% (z = 13.2) | 10.1% (z = 4.6) | 10.0% (z = 1.8) |
| simulated gauss_f0.85 | 0.88 | 0.83 | 0.50% | 0.6% (z = 1.8) | 2.7% (z = 1.8) | 2.1% (z = 0.6) |
| simulated trace_T1_50 | 0.44 | 0.30 | 0.50% | 10.4% (z = 18.5) | 13.8% (z = 5.3) | 24.0% (z = 3.8) |

## Decision-rule inputs

```
{
 "real_best_retained_k1": {
  "value": 0.9270549809471965,
  "lo": 0.8988029403430106,
  "hi": 0.955731087980756,
  "num_sum": 11921.0,
  "den_sum": 12859.0,
  "num_z": 36.07601748922415,
  "den_z": 38.954801303262215
 },
 "real_best_retained_k2": {
  "value": 1.0000777665448324,
  "lo": 0.9737906864089279,
  "hi": 1.0274973733973582,
  "num_sum": 12860.0,
  "den_sum": 12859.0,
  "num_z": 38.91891421393961,
  "den_z": 38.51497942467069
 },
 "real_mi_k2": {
  "value": 0.9694377478808617,
  "lo": 0.9496483951232378,
  "hi": 0.9912126093401988,
  "num_sum": 12466.0,
  "den_sum": 12859.0,
  "num_z": 36.400682563224194,
  "den_z": 37.48061400812454
 },
 "sim_fwd_only_retained|gauss_f0": {
  "value": 0.9166666666666666,
  "lo": 0.8536546527885661,
  "hi": 0.9782647794807632,
  "num": 132.0,
  "den": 144.0
 },
 "sim_fwd_only_retained|gauss_f0.5": {
  "value": 0.8909090909090909,
  "lo": 0.7735849056603774,
  "hi": 0.9677547363031234,
  "num": 49.0,
  "den": 55.0
 },
 "sim_fwd_only_retained_pooled_f0_f0.5": 0.9095477386934674,
 "sim_gain_f0.85_d5": {
  "relative": 0.005621649888874362,
  "relative_ci": [
   -0.00026087044991250364,
   0.011843651053818497
  ],
  "z": 1.8111105926369726,
  "resolved": false
 },
 "sim_gain_f0.85_d7": {
  "relative": 0.026570048309178744,
  "relative_ci": [
   -5.506607929515106e-05,
   0.05542182587161579
  ],
  "z": 1.8461159474047701,
  "resolved": false
 },
 "sim_gain_f0.85_d9": {
  "relative": 0.021052631578947368,
  "relative_ci": [
   -0.043980738362760834,
   0.08696707471506959
  ],
  "z": 0.6361568040181301,
  "resolved": false
 },
 "sim_sparse_traffic_added_1bit": [
  0.35853438774063306,
  0.3033858054323273,
  0.2693676125624454,
  0.3101115436417073
 ],
 "sim_sparse_traffic_added_2bit": [
  0.817092566523555,
  0.512981026487643,
  0.4065076871913935,
  0.6390506554867471
 ]
}
```
