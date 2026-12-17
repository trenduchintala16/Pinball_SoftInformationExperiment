# Phase 7, D1: readout settings stated in the Rigetti paper

Source: Caune et al., "Demonstrating real-time and low-latency quantum error correction with superconducting
qubits", arXiv:2410.05202v1 (only version; main text, Methods VIII.3, Supplementary Appendices A to F), read
from the arXiv HTML on 2026-12-16. The Zenodo record (10.5281/zenodo.13961129) describes file structure only
and adds no device parameter. Every quote below was checked against the HTML text. Nothing here is inferred;
where the paper gives no value the entry says "not stated".

| Item | Stated? | Value and where |
|---|---|---|
| Readout pulse duration | **Stated**, with two slightly different numbers | Methods VIII.3: "measurement pulse length was 964 ns with additional 336 ns ring down time". Fig. 2 caption: layer (j) "in ~948 ns with an additional 336 ns ring down time". The paper does not reconcile 964 and 948 ns. |
| Ring-down after readout | **Stated** | 336 ns (both places above). Appendix D: "Mid-circuit measurements are followed by ring-down delays (included in measurement times), which allow the resonators to decay back to their ground state before the start of the following round". |
| Readout shortened for mid-circuit use | **Stated**, relative only | Appendix A: "shortening the duration of the readout process by approximately a factor of two compared to standard circuit-end readout". The end-of-circuit duration is not given. |
| Integration window | Not stated | |
| Resonator photon number during readout | **Not stated** | Appendix F writes the steady-state photon number formula with "n0 a constant proportional to the drive's power" but gives no number, and that passage concerns the reset drive, not the readout. |
| Readout drive power or amplitude | **Not stated as a number** | Appendix A, qualitative: readout amplitudes were reduced "below an experimentally deduced threshold"; "for each ancilla qubit used in this study's stability circuits, these threshold amplitudes were measured and used as upper bounds". No amplitude, power, or threshold value is given. |
| Dispersive shift | **Stated for one qubit that is not in the experiment** | Appendix F, Fig. 5 caption (Qubit 76, reset calibration): "The separation between the two dips is about 2χ/(2π) ≈ -5 MHz". Not stated for qubits 36, 38, 50, 52 or the data qubits. |
| Resonator linewidth | **Stated as typical, and for Qubit 76** | Appendix F: "typical values are T1 ≈ 15 µs and κ/2π ≈ 3 MHz"; Fig. 5: "the FWHM of each Lorentzian is κ/(2π) ≈ 3 MHz". Not stated per experiment qubit. |
| Qubit T1 (and T2) | **Stated as medians** | Methods VIII.3: "The sublattice had a median T1 of 13.2 µs and a median T2 of 10.6 µs". Per-qubit values are not stated. (Appendix F separately says "typical" T1 ≈ 15 µs.) |
| Active reset in the main experiments | **Stated: none** | Fig. 2 caption: "Note that ancilla qubits are not reset between rounds." |
| Active reset in the supplementary runs | **Stated: unconditional reset (DDROP)** | Appendix F: "unconditional resets apply the same pulse sequence regardless of the qubit's state"; the double-drive reset of population protocol drives the qubit and its resonator together. Fig. 6: stability-8 "with and without using unconditional resets after each syndrome extraction round". Calibration shown for Qubit 76: 1.5 µs drives in the spectroscopy, fitted decay constant 0.31 µs, steady-state excited population 0.045. The reset duration used inside the stability-8 runs is **not stated**. Not evaluated with the FPGA decoder. The paper notes DDROP was not adapted to "resetting transmons in higher excited states". |
| Which qubits are read every round | **Stated** | Methods VIII.3: sublattice "qubits 36, 37, 38, 43, 45, 50, 51, and 52. Qubits 36, 38, 50 and 52 were used as the ancilla qubits". |
| Which qubits are read only at the end | **Stated in general, qubit numbers implied** | Appendix D: "All rounds are identical besides the last in which the data qubits are also measured." The data qubits are the other four (37, 43, 45, 51); the paper does not list them as such. |
| Readout fidelity | **Stated** | Ancilla median 93.3% (mid-circuit optimised); device median 94.7%. |
| Two-qubit gate | **Stated** | CZ, median length 104 ns, median interleaved randomized-benchmarking fidelity 97.3%. Appendix A: leakage is one of four CZ error channels in the error budget, measured by leakage randomized benchmarking; the text gives no number for it. |
| Round duration | **Stated** | Fig. 2 caption: "approximately 1.7 µs". |

## What the paper says about leakage and the readout

- Appendix A: readout pulses optimised for end-of-circuit fidelity "were observed to cause a large
  accumulation of leakage to the second-excited state of the repeatedly measured transmons when running the
  stability circuits over multiple rounds".
- Appendix A, Fig. 1(b), Qubit 52: prepare the excited state, send a test readout pulse, wait, then read with
  a three-state classifier. Below an amplitude threshold the population stays in the first excited state;
  "there exists an amplitude threshold above which the apparent population rapidly begins to more evenly
  distribute across the three states". The authors relate this to strong resonator drives exciting the
  transmon "to states above their Josephson potential wells".
- The published runs use amplitudes below those thresholds, chosen so that "each mid-circuit measurement
  would avoid this error mechanism".
- Main text, section IV: a "slight increase in defect rates as further measurement rounds are performed,
  most likely due to a combination of leakage and heating effects".

So the authors themselves identify readout-induced leakage as a mechanism on this device at higher readout
power, and state that the published data were taken below the threshold. They do not quantify the residual
leakage in the published runs or attribute it to readout or gates. The paper does not mention a third
cluster in the readout plane; that observation is from phase 8.

## Consequence for the analysis

With no photon number, no per-qubit dispersive shift, and no readout amplitude, the photon-number
dependence of measurement-induced transitions cannot be tested against this dataset. Part D therefore
relies on indirect tests (conditional onset, reset versus no reset, check versus data qubits).
