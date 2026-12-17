# Phase 9 synthesis

| scheme | bits per readout: fixed / entropy / sparse (24-check frame) [real] | soft gain retained, real `s8` | real `s8r` | simulated d = 7, confidence everywhere, share of full-precision gain (gauss_f0) | simulated, confidence on Pinball-forwarded windows only, share of full-precision-everywhere gain | traffic added to hard Pinball, sparse / fixed (simulated d = 7, mean over models) |
|---|---|---|---|---|---|---|
| hard bit only (zero-bit control) | 1 / 1.00 / 1.21 | -2% [-7, 2] | 37% [29, 44] | 0% | 0% | +0% |
| 1 extra bit, one-sided comparator (position chosen on training half) | 2 / 1.24 / 1.50 | 79% [75, 82] (comp_0.75) | 78% [71, 85] (comp_0.5) | 49% [36, 65] | 47% [34, 62] | +28% / +100% |
| 1 extra bit, one-sided, MI position | 2 / 1.23 / 1.49 | 78% [74, 81] | 79% [73, 86] | 49% [36, 65] | 47% [34, 62] | +28% / +100% |
| 1 extra bit, symmetric (MI thresholds) | 2 / 1.56 / 1.88 | 93% [90, 96] | 90% [85, 96] | 94% [82, 107] | 88% [75, 100] | +36% / +100% |
| 2 extra bits (MI thresholds) | 3 / 2.27 / 3.26 | 97% [95, 99] | 97% [93, 101] | 94% [87, 102] | 85% [76, 95] | +82% / +200% |
| 3 extra bits (MI) | 4 / 3.11 / 4.95 | 99% [98, 101] | 99% [96, 102] | not run | not run | not run |
| 4 extra bits (MI) | 5 / 4.03 / 6.88 | 100% [99, 101] | 98% [96, 100] | not run | not run | not run |
| full precision | 8 (assumed word) | 100% [100, 100] | 100% [100, 100] | 100% | 92% [85, 98] | +800% / +800% |

## Lookup: which simulated row represents today's hardware

| row | misreads with no warning at FPR 1% | at FPR 3% | readout error | soft gain over hard, d = 5 | d = 7 | d = 9 |
|---|---|---|---|---|---|---|
| Ankaa-2, qubit 50, known states (phase 8) | 0.855 | 0.667 | 3% to 5% | real `s8`: 8.8% (different code) | | |
| simulated gauss_f0 | 0.29 | 0.08 | 0.50% | 16.1% (z = 22.9) | 20.7% (z = 8.3) | n/a |
| simulated gauss_f0.5 | 0.64 | 0.52 | 0.50% | 6.7% (z = 13.2) | n/a | n/a |
| simulated gauss_f0.85 | 0.88 | 0.83 | 0.50% | 0.6% (z = 1.8) | n/a | n/a |
| simulated trace_T1_50 | 0.44 | 0.30 | 0.50% | 10.4% (z = 18.5) | n/a | n/a |

## Decision-rule inputs

```
{
 "real_best_retained_k1": {
  "value": 0.9270549809471965,
  "lo": 0.8991365893923747,
  "hi": 0.9564756750442905,
  "num_sum": 11921.0,
  "den_sum": 12859.0,
  "num_z": 37.62547532027761,
  "den_z": 39.62377756508917
 },
 "real_best_retained_k2": {
  "value": 1.0000777665448324,
  "lo": 0.973839660296815,
  "hi": 1.0268778555648657,
  "num_sum": 12860.0,
  "den_sum": 12859.0,
  "num_z": 39.287710694606105,
  "den_z": 40.03466946352962
 },
 "real_mi_k2": {
  "value": 0.9694377478808617,
  "lo": 0.9482372396463973,
  "hi": 0.9887463503335565,
  "num_sum": 12466.0,
  "den_sum": 12859.0,
  "num_z": 37.25741843726687,
  "den_z": 38.25766326403827
 },
 "sim_fwd_only_retained|gauss_f0": {
  "value": 0.9166666666666666,
  "lo": 0.8536546527885661,
  "hi": 0.9782647794807632,
  "num": 132.0,
  "den": 144.0
 },
 "sim_fwd_only_retained_pooled_f0_f0.5": 0.9166666666666666,
 "sim_gain_f0.85_d5": {
  "relative": 0.005621649888874362,
  "relative_ci": [
   -0.00026087044991250364,
   0.011843651053818497
  ],
  "z": 1.8111105926369726,
  "resolved": false
 },
 "sim_sparse_traffic_added_1bit": [
  0.35853438774063306
 ],
 "sim_sparse_traffic_added_2bit": [
  0.817092566523555
 ]
}
```
