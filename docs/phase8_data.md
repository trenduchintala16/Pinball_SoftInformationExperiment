# Phase 8, part A: the data

Source: Zenodo concept DOI 10.5281/zenodo.13961129 (resolves to record 15364358), data for Caune et al.,
"Demonstrating real-time and low-latency quantum error correction with superconducting qubits"
(arXiv:2410.05202), Rigetti Ankaa-2. Downloaded 2026-12-16 with `real_soft/download.py`; every file's md5
matches the record (`artifacts/phase8/A/zenodo_files.json`). Raw files are in `real_soft/data/` (gitignored).

## Files

Total 1.229 GB (18 files), under the 20 GB limit, so everything was downloaded.

| File | Size | Used here as |
|---|---|---|
| `stability_8_without_resets_raw_data.h5` | 740.8 MB | key `s8`: main dataset, 12 groups |
| `stability_8_with_resets_raw_data.h5` | 344.1 MB | key `s8r`: 6 groups with unconditional reset |
| `stability_9_raw_data.h5` | 130.2 MB | key `s9`: one 9-qubit group |
| `fast_feedback_raw_data.h5` | 5.6 MB | key `ff`: 8 small groups + `reference_data` (the only known-state data) |
| `decoder_timings_each_repetition.csv` | 7.7 MB | not used |
| `lep_*.txt` (6 files), `defect_rates_per_round*.txt` (2) | < 2 kB each | published values to compare against |
| `figS4c_*.csv` (2), `figS4d_t1_time_fitting.csv`, `fig4b_*.csv`, `mean_decoding_time.txt` | < 14 kB each | `figS4d` used as a check |

## What the experiment is

- **Code**: an 8-qubit *stability experiment* on a 2x2 patch of the rotated surface code ("stability-8"). Four
  ancilla qubits (36, 38, 50, 52) each measure a two-qubit Z-type check on four data qubits (37, 43, 45, 51).
  The four checks multiply to the identity; the "logical observable" is the parity of the four first-round
  ancilla readouts, and the decoder must say whether that parity was corrupted. It is **not** a
  distance-3 memory experiment, and there is no logical qubit.
- **Rounds** (confirmed from the data, group attribute `rounds`): `s8` has 4, 6, ..., 26 rounds; `s8r` has
  4, 8, ..., 24; `s9` has 28; `ff` has 2 to 9. The paper's files label a group by `rounds - 1` (the number of
  detector layers), so "5 to 25 decoding rounds" is rounds 6 to 26.
- **Shots**: 100,000 per group in `s8`, `s8r`, `s9`; 1,000 per group in `ff`; 10,000 per setting in `reference_data`.
- **Dates**: `s9` 2024-05-09; `s8` and `s8r` 2024-06-14 (14:04 to 14:45 UTC, back to back); `ff` and its
  reference data 2024-07-17.
- **Readout** (from the paper): 964 ns readout pulse plus 336 ns ring-down; a round takes about 1.7 us.
  Sublattice median T1 = 13.2 us, T2 = 10.6 us; ancilla readout fidelity median 93.3%; CZ fidelity median
  97.3%. Mid-circuit readout amplitudes were deliberately lowered to limit measurement-induced leakage.
- **Reset**: `s8`, `s9`, `ff` do not reset ancillas between rounds; `s8r` applies an unconditional reset
  (stim `R`) after each ancilla readout.
- **How the authors used soft values**: a linear discriminant (scikit-learn) trained on 50,000 prepared-0 and
  50,000 prepared-1 shots per qubit gives P(0|z), P(1|z); the hard bit is the larger; for soft decoding the
  weight of each measurement-error edge is replaced per shot by -log[P(z|1-b)/P(z|b)] on a matching graph
  whose other weights come from flag correlations ("pairwise correlation method"). The training shots are
  **not** in the record.

## HDF5 layout

Full trees with every shape, dtype and attribute are in `artifacts/phase8/A/tree_<file>.txt` (1,248 lines).
All QEC groups share one layout; one representative is shown, then the per-file differences.

```
circuit_<k>/                                   one group per number of rounds
  qubit_mapping        (8, 3) int64            columns: coord0, coord1, qubit_index   [(9, 3) in s9]
  result/
    @rounds, @use_resets, @utc_time_taken, @running_time, @distance=2, @code_type='Rotated X and Z',
    @2q gate='CZ', @selected_qubits, @measured_qubits (list of qubit IDs per measurement layer)
    [ff only: @conditional_qubit=50]  [s9 only: @pauli_basis='X', @dd_*='NONE', @half stability=False]
    decoder_shot_results (shots, 8..12) int32  FPGA registers; column 0 = logical correction   [not in s8r, s9]
      @decoder_registers = ['DASR', 'DSR', 'MGUEVCNTR_0', ..., 'SYNG_0_lower', ...]
    hard_measurements/
      36, 38, 50, 52   (shots, rounds) uint8   ancillas, one column per round
      37, 43, 45, 51   (shots, 1) uint8        data qubits, final readout only
    soft_measurements/
      same names and shapes, dtype complex64
    time               (shots,) int32          [ff only]
  stim_circuits/
    stim_circuit_0     scalar string           noiseless circuit with DETECTOR / OBSERVABLE_INCLUDE
session_data/  experiment_description, qpu_name ('Ankaa-2'), utc_time
```

Differences:

- `ff`: 1,000 shots per group; qubit 50 has `rounds + 1` columns (the extra one is the second measurement
  M2 after the conditional gate, not part of the stim circuit); plus
  `reference_data/{delays/delay_0..12, measurement_fidelity/{zeros,ones}, double_measurement/{zeros,ones}}`,
  each with `program` (Quil text) and `result/{hard,soft}_measurements/50` of shape (10000, 1) or (10000, 2).
  Delays are 0 to 9.6 us in 0.8 us steps. `double_measurement` has a 500 ns delay between the two readouts.
- `s9`: 9 qubits; a fifth ancilla (44, centre) with 28 columns. Qubit 44 does not enter any detector.
- `s8r`: no `decoder_shot_results`.

## Q1. What a soft measurement is

**One complex number per readout: the integrated readout voltage, I + iQ.** Not a time trace.

It has been rotated before storage so that the discriminating direction is the real axis:

- **The hard bit is exactly `Re(z) > c`** with one constant c per qubit and group. In `ff`, `s8`, `s8r` QEC
  groups c = 0 (the values are also recentred). In `s9` c is a non-zero constant per qubit (-0.92 to +0.89).
  In `ff/reference_data` c = -1.026 for qubit 50: the same frame as the QEC groups but not recentred (shifting
  by 1.026 maps the reference cluster centres, -1.90 and +0.18, onto the QEC ones, -0.88 and +1.17).
- The two computational states have the same mean imaginary part, so **Im(z) carries no information about
  0 versus 1**. It is the orthogonal quadrature; it is what makes a third (leakage) cluster visible.
- Units are arbitrary and differ per qubit (cluster width 0.17 to 0.52).

The stored threshold is not midway between the fitted cluster centres: on qubit 50 it sits 0.35 cluster
widths toward cluster 0. This is what a linear discriminant does when the prepared-1 training set includes
shots that decayed during readout (their mean is pulled toward 0).

## Sanity check: thresholding reproduces the hard bits

Rule: `hard = (Re z > c)`, c found by exact scan (`artifacts/phase8/A/exact_threshold_agreement.json`).

| File | Qubits with 100.0000% agreement | Exceptions |
|---|---|---|
| `ff` QEC groups (8) and `reference_data` (190,000 readouts) | all 8 | none |
| `s8` (12 groups, 18.0M ancilla readouts per ancilla) | 37, 38, 43, 45, 50, 51, 52 | q36: one block of 225 shots in the 8-round group and one of 166 shots in the 26-round group |
| `s8r` (6 groups) | 43, 45, 51, 52 | q36, q38, q50: one block of 182 to 224 shots each in some groups; q37: 108 shots in the 12-round group |
| `s9` (1 group) | 37, 43, 45, 50, 51 | q36, q38, q44, q52: one to three blocks of about 2,342 shots each (2.3% to 7.0% of shots) |

Outside these blocks agreement is exact (zero disagreements). Inside a block the number of soft values above
threshold equals the number of hard 1s exactly, but position-by-position agreement is only about 50%: the
block holds the right readouts in the wrong order (block sizes correspond to a fixed buffer, e.g.
2,342 shots x 28 rounds = 65,576 values). `artifacts/phase8/A/mismatched_shot_blocks.json` lists them. **Shots in
these blocks are excluded from every analysis in parts C and D** (at most 0.23% of shots in any `s8` group, at most
0.4% in `s8r`, about 14% in `s9`).

For comparison, a linear discriminant trained by me on the qubit-50 `measurement_fidelity` shots agrees with the
stored hard bits on only 98.9% of the reference readouts, because its boundary sits at the cluster midpoint
rather than at the stored threshold; the stored classifier was trained on calibration data that is not in the record.

## Measurement ordering and detectors

- Record order was resolved from the stim circuit and `qubit_mapping` (stim index -> coordinate -> qubit ID)
  and agrees with the `measured_qubits` attribute in every group: each round `[36, 38, 52, 50]`, final round
  `[36, 38, 52, 50, 51, 43, 45, 37]` (`s9`: `[36, 38, 52, 50, 44]`, final adds `[51, 43, 45, 37]`).
- **No reset (`s8`, `s9`, `ff`)**: detector = readout of round t XOR readout of round t-2 on the same ancilla
  (the ancilla is not reset, so its readout is the running parity; round 2 alone is the first detector).
  A pure classification error on readout t flags the detectors of rounds **t and t+2**. A real ancilla flip flags
  two **consecutive** rounds. The two kinds of error therefore leave different flag patterns.
- **With reset (`s8r`)**: detector = readout t XOR readout t-1; a classification error flags rounds t and t+1.
- Data-qubit final readouts are in the record but are **not used by any detector**.
- Number of detectors is 4 x (rounds - 1) in all files.

## Ambiguities and limits

1. **Known states exist for one qubit only.** `reference_data` covers qubit 50, 10,000 shots per setting, taken
   on 2024-07-17. Every "known answer" result (part B) is for qubit 50 on that day. For the other qubits the
   cluster model is fitted without labels to the QEC readouts.
2. The classifier training data and its parameters are not in the record; only its output (the rotated value
   and the hard bit) is.
3. The paper gives Fig. S4e (confusion matrix) and S4f only as plots, with no numbers in the text or files.
   Fig. S4d is reproduced exactly from the `delays` hard bits (largest difference 0.0004).
4. The integration window and filter are not stated (pulse length 964 ns is).
5. `decoder_shot_results` column 0 takes values 0, 1, 2 as documented; the other registers are undocumented.
6. The reordered-buffer blocks above are an artefact of the stored data, not of the device.
7. One device (Ankaa-2), three dates; drift between dates is confounded with the change of experiment.
