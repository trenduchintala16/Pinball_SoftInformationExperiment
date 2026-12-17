# Phase 8 pre-registration (real analog readout data, Rigetti Ankaa-2)

Written 2026-12-16, before any analysis script for parts B, C or D2 was run, and committed before
those parts. Not to be revised after results; the assessment goes in RESULTS.md.

## What had already been seen when this was written (disclosure)

Part A (data description) necessarily came first. At the time of writing I had seen:

- the Zenodo file list and the published text files (`lep_*.txt`, `defect_rates_per_round*.txt`,
  `figS4d_t1_time_fitting.csv`), so the paper's logical error probabilities, with and without soft
  information, and its detection fractions (about 0.28 to 0.33 per ancilla) are **known, not predicted**;
- the HDF5 tree of `fast_feedback_raw_data.h5` and `stability_9_raw_data.h5` (the two stability-8
  files were still downloading);
- for qubit 50 calibration only: the mean and standard deviation of the soft values per prepared
  state, and the hard-bit error rates (prepared 0 read 1: 3.28%; prepared 1 read 0: 5.34%). The
  cluster centres are about 1.97 apart with per-axis standard deviation about 0.48, so about 4.1 widths.

So the form of the soft value (a complex I/Q number per readout) and the raw 1-to-0 / 0-to-1 hard
asymmetry of qubit 50 (1.63) are observations, not predictions. Nothing about confidence scores,
misread geometry, f_hard, leakage, flags, information content, or my own decoding had been computed.

A structural fact also seen in part A: the only known-state calibration in the record is for
**qubit 50** (10,000 shots per prepared state). "Per qubit" results for B2 will therefore be one
supervised number (qubit 50) plus model-based estimates for the other qubits.

## Predictions

| # | Quantity | Prediction | Reasoning |
|---|---|---|---|
| P1 | Form of soft value | One complex number (I + iQ) per readout; hard bit = linear discriminant in the I/Q plane. Thresholding reproduces the hard bits at >= 99.9%. | Seen in part A (dtype complex64); paper says LDA. The agreement rate is the prediction. |
| P2 | f_hard, qubit 50, FPR 1%, both directions pooled, no prep correction | **0.70** (range 0.60 to 0.80) | Pure Gaussian overlap at 4.1 widths gives 0.65; decay and preparation errors sit in the wrong cluster and add confident misreads. |
| P3 | f_hard, qubit 50, FPR 3% | **0.45** (range 0.35 to 0.58) | Gaussian overlap alone gives 0.35. |
| P4 | Direction split of f_hard | prepared-1-read-0 is harder than prepared-0-read-1 by at least 0.10 at both FPRs (e.g. 0.75 vs 0.62 at 1%) | Decay early in the readout lands in the 0 cluster. |
| P5 | f_hard after preparation-error correction | lower by 0.05 to 0.20 than uncorrected | Preparation / thermal errors of 1 to 2% are, by construction, confident "misreads". |
| P6 | Misread asymmetry (1-to-0)/(0-to-1) | 1.63 for hard bits (already seen). Prediction: the T1 model (T1 = 13 us, readout 964 ns) predicts a decay-induced excess of 2 to 4 percentage points, i.e. it accounts for the whole observed excess of 2.1 points within a factor 2. | P(decay during readout) = 7%, roughly half of those are read as 0. |
| P7 | Leakage-like population | Calibration (qubit 50, single readout): < 0.5%, not distinguishable from zero. QEC runs: a third cluster visible in the I/Q plane on at least 2 of the 4 (or 5) ancillas, population 0.5 to 3% and growing with round number. | Paper reports leakage build-up under repeated readout and rising detection fractions. |
| P8 | Flag enrichment, P(flag given a contributing readout flagged at FPR 1%) / P(flag given none flagged) | **1.5** (range 1.3 to 1.8), pooled over ancillas, stability-8 without resets. At FPR 3%: **1.35** (1.2 to 1.6). | Baseline flag rate about 0.30; perhaps 40% of flagged readouts are wrong, and a wrong readout flips its detector. |
| P9 | Information beyond the hard bit: conditional mutual information I(soft bin ; flags built from that readout given hard bit) | **0.005 bits per readout** (range 0.002 to 0.02); shuffled baseline below 0.0005. For flags in the following 1 to 3 rounds not containing the readout: below 0.001 bits, i.e. not clearly above baseline. | A few percent of readouts move the flag probability by about 0.15. |
| P10 | Soft decoding | Soft per-shot reweighting lowers the logical error probability in every round count; relative reduction 5 to 12% (paper: 0.2485 to 0.2275 at 9 rounds, an 8% reduction, known). My absolute hard-MWPM numbers within 0.01 of `lep_mwpm.txt`. | Published result; the prediction is that an independent reimplementation reproduces it. |
| P11 | Error types | Noise-like (borderline) misreads are the majority (50 to 70% of qubit-50 misreads); decay-like 15 to 35%; leakage-like < 5%; the I/Q value alone cannot identify leakage on qubit 50 calibration. | 4.1-width separation is a low signal-to-noise readout. |
| P12 | Time structure | Cluster centres drift by less than 0.2 widths across a 100,000-shot group; drift between days (May vs July data) is larger than within a run. | Typical slow drift. |
| P13 | Readout memory | P(second reading differs from first) in `double_measurement` is larger after a first reading of 1 than after 0 (decay in the 500 ns gap plus second readout), by 5 to 10 points. | T1. |

## Decision rules

- An effect is "present" only if it differs from its shuffle / permutation null by more than 3 standard
  errors **and** exceeds the stated resolution floor: 0.02 for a probability difference, 0.05 cluster
  widths for a centre shift, 2x the shuffled baseline for an information measure.
- f_hard is reported with binomial (Wilson) intervals; with about 330 and 530 misreads on qubit 50 the
  resolution is about +-0.05. Differences smaller than that are "not resolved".
- A prediction counts as correct if the measured value falls in the stated range.
