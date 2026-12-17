# Phase 8, D1: physical effects that could leave a signature in the integrated soft value

Written before any D2 test, and before parts B and C were run. Committed before D2.

## What was known about the data when this was written (disclosure)

From part A only: each soft value is one complex number per readout. In the stored frame the hard
bit is exactly `Re(z) > c` (c = 0 in the error-correction groups), so the real axis is the
discriminating axis ("along") and the imaginary axis is the orthogonal quadrature ("across"). For a
handful of qubits I had seen per-hard-bit means and standard deviations (the two states have the
same mean imaginary part; real and imaginary widths are similar, about 0.44 vs 0.48 on qubit 50).
Known-state calibration exists only for qubit 50. Detectors in the no-reset runs are
`m[t] xor m[t-2]` on one ancilla. Nothing else had been computed.

## Sources read

- Caune et al., arXiv:2410.05202 (main text, Methods, Appendices A to F): readout pulse 964 ns plus
  336 ns ring-down; median T1 13.2 us, T2 10.6 us on the sublattice; ancilla readout fidelity median
  93.3%; readout amplitudes were lowered for mid-circuit use because end-of-circuit pulses "cause a
  large accumulation of leakage to the second-excited state"; detection fractions rise slowly with
  round, attributed to "leakage and heating"; soft decoding uses a linear discriminant on z = (I, Q).
- Krantz et al., arXiv:1904.06560, Sec. V: Gaussian clusters in the I/Q plane, overlap error set by
  the signal-to-noise ratio; decay during readout puts a 1 on the wrong side of the threshold;
  residual and thermal resonator photons shift and dephase the qubit; readout stops being
  non-demolition above a critical photon number.
- Walter et al., arXiv:1701.06933: error budget split into overlap error, decay during the
  integration window (1 - exp(-t/T1)), and measurement-induced mixing; decay explained 76% of the
  excited-state error there.
- Heinsoo et al., arXiv:1801.07904: multiplexed readout crosstalk shows up mainly as dephasing of
  untargeted qubits; assignment cross-correlations up to 0.2%; below-diagonal confusion entries are
  decay, above-diagonal are measurement-induced excitation.
- Sank et al., arXiv:1606.05721 (and Khezri et al., arXiv:2212.05097, abstract only):
  measurement-induced transitions to the second and higher excited states at specific photon
  numbers; these appear as an arc of outlying I/Q points away from both calibrated clusters.
- Pattison et al., arXiv:2107.13589: soft-outcome model with amplitude damping; the state-1
  distribution acquires a non-Gaussian shoulder toward state 0.
- Not read: Gambetta et al. 2007 (optimal readout filters); I gave the fetcher a wrong identifier.
  Its content (a decay at time t in a boxcar-integrated readout of length T lands at a fraction
  about t/T of the way from cluster 0 to cluster 1) is standard and is restated by Pattison.

## Hypotheses

Notation: "along" = position on the line through the two cluster centres in units of cluster width;
"across" = the orthogonal coordinate. "Flag" = detection event.

| # | Effect | (a) Mechanism | (b) Signature in this dataset | (c) Test |
|---|---|---|---|---|
| H1a | Isotropic Gaussian noise | Amplifier noise adds equally to both quadratures of the integrated signal. Each state gives a round Gaussian blob. | Core of each cluster has equal along and across widths; no along-across correlation. | Robust (trimmed) covariance of each cluster core per qubit; ratio of principal widths with bootstrap interval. |
| H1b | Decay during readout lies on the segment | A qubit that decays at time t contributes state-1 signal before t and state-0 signal after. The integral lands a fraction about t/T from cluster 0 to cluster 1, with the same noise. | Prepared-1 shots show a flat shoulder between the clusters; its weight is about T_int/T1 (about 7%); across-coordinate of shoulder points is distributed like the cluster's. No matching shoulder for prepared 0. | Qubit 50 calibration: fit Gaussian + Gaussian + (uniform segment convolved with Gaussian); compare shoulder weight with T1 from `delays`; KS test of across-coordinate of between-cluster points against cluster points. Other qubits: unsupervised version of the same fit on error-correction data. |
| H1c | Position along the segment encodes the decay time | Same mechanism: late decays sit near cluster 1, early ones near cluster 0. | In `double_measurement` (prepared 1): the nearer the first reading sits to cluster 0, the more likely the second reading is 0; a first reading in the middle of the segment should be followed by 0 almost always (the decay already happened), unlike a noise excursion from cluster 1 to the middle (which should be followed by 1). | P(second = 0) vs along-position of the first reading, for prepared 1 and prepared 0; in no-reset error-correction runs, P(flag at t+1) vs along-position at t. |
| H1d | Leakage lies off the segment | The second excited state shifts the resonator by a different amount, giving a third cluster generally not collinear with the other two. | A small third cluster displaced across the axis (or beyond cluster 1 along it); population grows with round; a qubit found there tends to stay there in the next round and its detectors fire at about 50%. | 3-component mixture per qubit; persistence P(outlier at t+1 given outlier at t) vs population; flag rate around outlier readouts; growth with round. |
| H2 | Unequal widths, non-Gaussian tails | State-dependent resonator response, decay (H1b), measurement-induced excitation, and thermal population make the two distributions differ. | Width of cluster 1 differs from cluster 0; excess kurtosis; a 0-to-1 shoulder much weaker than the 1-to-0 shoulder. | Core widths per state with bootstrap; tail weights from the mixture fit, both directions. |
| H3a | Memory: residual photons shift the next readout | If the resonator has not emptied after the 336 ns ring-down, the next integration starts from a state-dependent field. | Cluster centre at round t depends on the hard bit at round t-1 (shift of a fraction of a width), given the hard bit at t. | Trimmed cluster centres at t split by previous hard bit; shift in widths; shuffle previous-round bits across shots for the null. Also `double_measurement`: second-reading centres split by first reading. |
| H3b | Memory: first readout differs from later ones | The first readout starts from an empty resonator and a cold qubit; later ones may see heating or a steady-state field. | Cluster centres and widths at round 1 differ from rounds >= 2; slow change with round. | Centre and width vs round index per qubit. |
| H3c | Measurement-induced transitions | Readout drive excites 0 to 1 or 1 to 2 at certain photon numbers. | In `double_measurement`: a confident 0 followed by a confident 1 more often than thermal excitation allows; rising outlier population with number of readouts. | P(second differs given confident first), both directions; outlier population vs round with and without reset. |
| H4a | Readout crosstalk: centre shift with neighbour state | Multiplexed tones overlap spectrally, so a neighbour's state-dependent response leaks into this qubit's integrated signal. | Cluster centre of qubit A shifts by a small fraction of a width depending on the simultaneous hard bit of qubit B. | Trimmed centre of A split by B's bit, all pairs; permutation null by shuffling B across shots. |
| H4b | Correlated noise between simultaneously read qubits | Shared amplifier chain or common-mode pickup adds the same noise to several channels. | Non-zero correlation of residuals (value minus own cluster centre) between qubits in the same round. | Correlation matrix of residuals, across and along, with shuffle null. |
| H5 | Slow drift | Amplifier gain and phase, qubit frequency and two-level-system fluctuations move the clusters over minutes. | Centres or widths change across shots in file order within a group, and between groups and days; the stored threshold no longer sits midway. | Centres per block of shots; threshold offset from the midpoint; change between groups. |
| H6a | Predictive: decay-like value now, flag next round | Without reset, a decay during readout t leaves the ancilla in a state different from the reported one (or the same, depending on when it decayed), which shows up as a flag in the next detector that does not contain this readout. | P(flag at detector t+1, which is m[t+1] xor m[t-1]) depends on the soft value at t even given the hard bit. | Conditional flag rates and conditional mutual information for flags not built from the readout. |
| H6b | Predictive: leakage-like value now, flags for several rounds | A leaked ancilla gives random or stuck readouts and disturbs its neighbours through the CZ gates until it relaxes. | Elevated flag rate on the same ancilla and on neighbouring ancillas for 1 to 3 rounds after an outlier readout. | Flag rate vs lag after an outlier readout, same and neighbouring ancillas, compared with matched non-outlier readouts. |
| H7 | Rare multi-qubit events | Cosmic-ray or phonon bursts, or control glitches, degrade many qubits at once. | More shots with several low-confidence or outlier readouts than independence predicts; blocks of consecutive shots with abnormal statistics. | Distribution of the per-shot count of low-confidence readouts vs a per-qubit shuffle across shots; scan of block statistics in file order. |
| H8 | Across-quadrature carries state-independent information | The orthogonal quadrature is discarded by the threshold, but a common gain or phase fluctuation moves both quadratures. | Across-coordinate of a readout correlates with its misread probability (flag rate) beyond what the along-coordinate explains. | Flag rate vs across-coordinate at fixed along-coordinate; conditional mutual information with and without the across-coordinate. |
| H9 | Reset changes the readout distribution | The unconditional reset pulse (two drives) leaves photons or fails to empty the qubit. | With-reset groups have shifted or broadened clusters, and a different outlier population, relative to no-reset groups. | Compare fitted cluster parameters and outlier populations between the two files (different days, so drift is a confound; stated as such). |
| H10 | Stored hard bit and soft value disagree | The real-time classifier or the data path glitches. | Shots where the stored hard bit is not the thresholded soft value. | Count and locate them (part A found a block in one with-reset group). |

## Which hypotheses need two dimensions

The soft value is two-dimensional, so all of the above are testable in principle. H1a, H1d and H8 would
be untestable with a single projected number.

## Limits known in advance

Known states exist only for qubit 50, so decay geometry (H1b, H1c) is tested with labels on one qubit
and without labels on the others. The no-reset and with-reset runs were taken on different days.
