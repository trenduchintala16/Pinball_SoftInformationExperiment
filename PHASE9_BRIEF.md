# Phase 9 brief: how many bits of readout confidence does the full decoder need?

**Limits.** One real device (Rigetti Ankaa-2) with 8 qubits, running a small stability experiment, not a surface
code. The surface code and the predecoder are simulated, with readout ten times better than the real device.
**No experiment combines real analog readout with a surface-code predecoder.**

Terms: *hard bit* = the 0/1 result of a readout. *Confidence* = how far the analog value was from the decision
threshold. *Soft decoding* = letting the full decoder trust borderline readouts less. *Soft gain* = logical
errors removed by soft decoding at full analog precision. *Forwarded window* = a block of rounds the predecoder
(Pinball) cannot resolve and sends to the full decoder. *Width* = spread of one readout cluster. *f_hard* = share
of misreads that give no warning.

**Baseline check: passed.** The phase 8 decoder, rerun on all 24 data groups, reproduces every phase 8 number
exactly. On the half of the shots held out for testing, soft decoding removes 8.8% of logical errors without
resets and 5.3% with resets (phase 8: 7% to 11.5%). Everything below was fitted on the other half.

**Gain kept against bits (real data, Ankaa-2).** Share of the soft gain kept when each readout sends its hard bit
plus k bits of confidence [95% interval]:

| extra bits | best scheme | no resets | with resets | average bits per readout: fixed / ideal compression |
|---|---|---|---|---|
| 1, one comparator on the 1 side | 0.5 to 0.75 widths above the threshold | 79% [75, 82] | 78% [71, 85] | 2 / 1.24 |
| 1, symmetric | thresholds chosen by mutual information, about 0.7 widths either side | **93% [90, 96]** | **90% [85, 96]** | 2 / 1.56 |
| 2 | mutual information | 97% [95, 99] | 97% [93, 101] | 3 / 2.27 |
| 3 / 4 | mutual information | 99% / 100% | 99% / 98% | 4 / 3.11, 5 / 4.03 |

- **One bit is enough.** The quantizer matters: at one bit, evenly spaced thresholds keep 74% to 83%.
- **One-sided comparator:** it keeps about four fifths of the gain, 85% [82, 88] of what the symmetric bit keeps,
  so it is not within 10% of it. It is the cheapest option: a quarter of a bit per readout after compression.
- **Sparse sending** (hard bit always, plus an address for each borderline readout): 1.9 bits per readout for
  the symmetric bit and 1.5 for the one-sided bit in a 24-check frame. On this device it saves little, because
  13% of readouts are borderline.
- **A better readout model is worth more than more bits.** Modelling decay during readout adds a third to the
  soft gain without resets (8.8% to 11.7%). With resets, simply giving 1s and 0s different trust, with no
  confidence bits at all, beats full-precision confidence under the simple model (7.6% fewer errors than hard
  decoding against 5.3%); confidence then adds 2 points more. A leakage flag from the second voltage adds
  nothing without resets.

**Simulation: confidence only for forwarded windows** (surface code, error rate 1e-3, distance 7 unless stated):

| readout model (f_hard at 1% false alarms) | soft gain, every window | kept if confidence is sent for forwarded windows only | kept with 1 bit instead of full precision | traffic added to Pinball's, 1 bit: sparse / fixed |
|---|---|---|---|---|
| Gaussian (0.29) | 20.7% | 92% [85, 98] | 94% | +36% / +100% |
| trace model, T1 = 50 us (0.44) | 13.8% | 85% [74, 94] | 87% | +31% / +100% |
| Gaussian (0.64) | 10.1% | 89% [77, 97] | 91% | +30% / +100% |
| Gaussian (0.88) | 2.7%, not resolved from zero | not measurable | not measurable | +27% / +100% |

- Pinball forwards 7.6% of windows at distance 7, and those hold 91% of the full decoder's errors, so confidence
  for forwarded windows alone captures about nine tenths of the gain. At distance 5 only 63% of the errors are in
  forwarded windows and two thirds of the gain is kept. Distance 9 (few events) is consistent: 95% of errors in forwarded windows.
- With pure Gaussian readout, Pinball plus one bit on forwarded windows makes 15% fewer logical errors than the
  full decoder on every window with hard bits, while sending a tenth of the bits (2.5 against 24 per round).
- The rescue stage (stage R) changes neither the error rate nor the traffic by more than a few percent.

**Which simulated row is today's hardware?** Ankaa-2 has f_hard 0.855, which matches the last row, where soft
decoding buys 1% to 3% and is not resolved from zero. But the same device shows an 8.8% real gain, because its
readout error (3% to 5%) is ten times the simulated 0.5%. The lookup by f_hard alone is therefore pessimistic,
and a simulation with the device's readout error was not run.

**Recommended operating point.** One extra bit per readout, from two comparators about 0.7 widths either side of
the threshold, sent as a sparse list for forwarded windows only. Hardware per readout: two comparators beyond the
one that makes the hard bit, no stored bits; four weights per qubit in the decoder. With one comparator only,
put it 0.5 to 0.75 widths above the threshold. First, at no cost in bits, give the decoder separate weights for
0s and 1s from a fitted readout model.

**Verdict under the pre-registered rule: "not worth including"**, because the simulated gain at f_hard 0.85 is
not resolved from zero; every other condition of the rule was met (1 bit keeps 93% on real data; forwarded-only
keeps 91% at distance 7; sparse traffic +27% to +36%). Predictions: 6 of 16 right, 3 half right; I
under-predicted what one bit keeps (65% predicted, 93% measured) and predicted the opposite verdict.

**Is this worth a section in a paper?** Yes as a short section, with care about what it rests on. The real-data
result is solid and useful to hardware designers: one bit of confidence keeps nine tenths of the soft-decoding
gain on Ankaa-2, and hard-bit-aware weights are worth as much as the confidence itself. The predecoder half is
simulation only, depends strongly on how many misreads carry a warning, and at the real device's warning rate
shows no resolved gain, so it should be presented as a design estimate, not a demonstrated benefit.

Details: RESULTS.md "Phase 9"; figure `artifacts/phase9/plots/B4_ler_vs_bits_d7.png`; rerun with `./run_phase9.sh`.
