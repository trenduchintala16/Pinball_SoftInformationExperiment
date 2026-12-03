# Time-like false positives in Pinball and soft-information gating

This fork of [aknapen/Pinball](https://github.com/aknapen/Pinball) (HPCA 2026,
arXiv:2512.09807) tests two hypotheses about the predecoder's most common
primitive, the time-like clear (`Predecoder._clear_measurement_errors`),
which fires whenever the same ancilla's syndrome is active in two
consecutive rounds, clears both bits, and applies no data correction:

- **H1.** The rate at which Pinball mis-resolves a window via a time-like
  false positive grows polynomially with d (roughly d^3 p^2), so a floor
  that is "slight" at d = 7 may dominate at d >= 15 where the code's own
  LER is exponentially small.
- **H2.** A per-readout confidence derived from analog IQ readout (soft
  information, Pattison et al. arXiv:2107.13589; Ali et al.
  arXiv:2403.00706) can block a large fraction of those false positives at
  small cost in true positives.

All new code lives in new files (`src/ground_truth.py`,
`src/soft_readout.py`, `src/predecoders_soft.py`, `src/instrumented.py`,
`experiments/timelike_census.py`, `experiments/timelike_gate_sweep.py`,
`experiments/ler_softgate.py`, `experiments/make_plots.py`, `tests/`);
the upstream sources are unmodified.

**TL;DR.** Time-like false-positive *firings* do grow as ~d^3 (H1's
premise), but windows mis-resolved because of them *fall* steeply with d
(slope ~ -8 at p = 1e-3, zero events in 2M shots at d = 11) because
dangerous coincidences almost always leave residual syndromes and get
forwarded to MWPM -- H1's floor does not exist, and mis-resolutions decay
faster than the code's own LER. The soft gate works exactly as a
classifier (≈90% of FP matches blocked for ≈1% of TPs at threshold
0.001) but recovers only ~20-40% of Pinball's end-to-end LER excess at
d = 3-5 and nothing at d >= 7, because most of Pinball's wrong windows
are caused by its space-like/edge primitives, not the time-like clear --
H2 is confirmed at the firing level and rejected as an LER fix.

## Setup

- Hardware: 96 CPUs (`cpu_count() = 96`), experiments use 95 worker
  processes, mirroring upstream's multiprocessing layout.
- Python 3.12 conda environment (upstream's pinned `numba` does not build
  on Python 3.14), `pip install -r requirements.txt` unchanged.
- Upstream smoke test reproduced:
  `cd experiments && python3 logical_error_rate.py -d 3 -e 0.001 -p Pinball -n 10000`
  gave LER 4.3e-3 with 100% L1 coverage in 4.5 s.
- Tests: `pytest tests/` (6 tests) verify among other things that
  `PinballSoftGate(threshold=0)` and the instrumented wrappers reproduce
  upstream `Pinball` **bit for bit** on identical samples at
  (d, p) in {(3, 1e-3), (5, 1e-3), (7, 2e-3)}.

## Ground truth for measurement errors (`src/ground_truth.py`)

Every DEM error instruction of the memory-X circuit (SI1000 noise, qLDPC
`SI1000NoiseModel`) is classified once per distance (the instruction list
is independent of p) by its X-detector footprint:

| class | definition |
|---|---|
| `pure_meas` | single-component instruction flipping exactly {D(a,r), D(a,r+1)}, no data-qubit entry, no observable flip: an effective readout flip of ancilla a at round r |
| `timelike_benign` | *decomposed composite* instruction (e.g. targets `D4 L0 ^ D0 L0`) whose net X footprint is a time-like pair and whose observable crossings cancel; the physical fault is a data error, the readout was faithful, but clearing the pair with no correction is still logically correct |
| `timelike_obs` | time-like footprint with a *net* (odd-parity) observable flip; **verified empty** in every DEM studied (d = 3..15) |
| `spacelike`, `boundary`, `spacetime`, `hook`, `z_only`, `other` | as in the paper's taxonomy |

A shot's misread readouts are the (a, r) sites hit by an odd number of
`pure_meas` instructions.

Two classification pitfalls worth recording:

1. **Observable flips must be counted by parity.** A decomposed
   instruction like `D4 L0 ^ D0 L0` (two boundary edges) *looks* like a
   time-like edge that flips the observable, but the two L0 crossings
   cancel. Treating `any(L0)` as a flip wrongly predicts that Pinball
   mis-corrects every such clear; upstream's own `l1_statistics.py`
   (99.998 % L1 accuracy at d = 9, p = 1e-3) refutes that, and the parity
   rule reproduces upstream behavior exactly.
2. **The DEM merges non-readout faults into the time-like edge.** The
   per-site `pure_meas` probability is ~7.5p, not the 5p readout flip:
   reset errors (2p) and ancilla faults share the footprint. This matters
   for the soft model below.

## Soft-information model (`src/soft_readout.py`)

Readout is modeled as a projected 1D Gaussian soft outcome z ~ N(+mu, 1)
thresholded at 0, with mu calibrated per p so that the misclassification
probability Phi(-mu) equals the SI1000 measurement-flip probability **5p**
(qLDPC 0.2.6 `qldpc/circuits/noise_model.py`, line 609:
`readout_error=p * 5`). For each shot, correct readouts draw z from the
correct-side truncated Gaussian and misread readouts (per ground truth)
from the wrong side, so hard outcomes stay exactly what the DEM sample
produced. Confidence of misread = P(misclassified | z) =
1 / (1 + exp(2 mu |z|)) in (0, 0.5].

Limitations (also in the module docstring): no amplitude damping, no
leakage, symmetric unit-variance clusters; and because the DEM's
time-like edge (~7.5p) includes ~2.5p of reset/ancilla faults that real
soft information could *not* flag (the readout itself is confident), this
model over-credits soft information; measured benefits are upper bounds.

## Soft-gated Pinball (`src/predecoders_soft.py`)

`PinballSoftGate(d, batch, threshold)` overrides only
`_clear_measurement_errors`: the time-like primitive fires only when the
confidence-of-misread of the round i-1 readout exceeds `threshold`.
`threshold = 0` reproduces upstream Pinball bit for bit (pytest-verified).

One structural caveat found while testing: at **edge ancillas** (odd rows,
column 0; even rows, last column) a *blocked* time-like pattern is not
forwarded -- the edge primitive consumes the two leftover bits in
consecutive rounds with two cancelling data corrections, so the window
resolves exactly as if the clear had fired. At d = 3 *every* X ancilla is
an edge ancilla. Gating is therefore only meaningful at bulk ancillas.

## Experiment 1: false-positive census (`experiments/timelike_census.py`)

Grid: d in {3, 5, 7, 9, 11, 15} x p in {1e-4, 2e-4, 5e-4, 1e-3}, upstream
(hard) Pinball, one window = d+1 detector rounds, every time-like firing
checked against ground truth. Shots per point: 500 k (d <= 7), 2 M
(d = 9, 11), 1 M (d = 15) -- the census is cheap enough that the planned
200 k was raised, not lowered. Runtimes per point: 1-19 s (d <= 7),
66-242 s (d = 9, 11), 272-292 s (d = 15); whole census ~25 min of the
3 h budget.

**Time-like false positives per window** (and FP share of all time-like
firings):

| d | p=1e-4 | p=2e-4 | p=5e-4 | p=1e-3 |
|---|---|---|---|---|
| 3 | 7.04e-4 (7.4%) | 1.33e-3 (7.0%) | 3.71e-3 (7.9%) | 7.57e-3 (8.4%) |
| 5 | 3.45e-3 (7.1%) | 6.81e-3 (7.2%) | 1.75e-2 (7.5%) | 3.62e-2 (8.1%) |
| 7 | 9.92e-3 (7.3%) | 1.96e-2 (7.3%) | 5.00e-2 (7.7%) | 1.02e-1 (8.2%) |
| 9 | 2.14e-2 (7.4%) | 4.30e-2 (7.5%) | 1.09e-1 (7.8%) | 2.21e-1 (8.3%) |
| 11 | 3.99e-2 (7.5%) | 8.04e-2 (7.6%) | 2.01e-1 (7.9%) | 4.10e-1 (8.4%) |
| 15 | 1.05e-1 (7.7%) | 2.09e-1 (7.8%) | 5.21e-1 (8.0%) | 1.06e+0 (8.5%) |

Log-log slope of FP rate vs d: **+3.11, +3.14, +3.08, +3.07** for
p = 1e-4 ... 1e-3. The d^3 growth hypothesized in H1 is exactly what the
firing counts do (sites ~ d^2 per round x d rounds). The FP *fraction*
is flat at 7-8.5% of all time-like firings.

**But the false positives are overwhelmingly harmless.** 84-99% of FPs
(rising toward low p) are `timelike_benign` DEM errors: data faults whose
decomposed footprint happens to be a time-like pair with cancelling
observable crossings, which the time-like clear resolves *correctly*.
They are false positives only in the readout sense (the readout was
faithful), not in the correction sense. The remaining FPs are genuine
coincidences (boundary/space-like/spacetime/hook errors overlapping the
two detectors, or measurement errors at a misaligned offset).

**Mis-resolved windows per shot** (count in parentheses; `<` entries are
95% CL upper bounds from zero observed events):

| d | p=1e-4 | p=2e-4 | p=5e-4 | p=1e-3 |
|---|---|---|---|---|
| 3 | 2.40e-5 (12) | 1.60e-4 (80) | 9.14e-4 (457) | 3.71e-3 (1854) |
| 5 | <6.0e-6 (0) | 4.0e-6 (2) | 4.40e-5 (22) | 3.80e-4 (190) |
| 7 | <6.0e-6 (0) | <6.0e-6 (0) | <6.0e-6 (0) | 1.20e-5 (6) |
| 9 | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) | 5.0e-7 (1) |
| 11 | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) | <1.5e-6 (0) |
| 15 | <3.0e-6 (0) | <3.0e-6 (0) | <3.0e-6 (0) | <3.0e-6 (0) |

At p = 1e-3 the fitted log-log slope over d = 3..9 is **-8.0**: the
mis-resolved-window rate *decreases* steeply with distance, the opposite
of H1's d^3 p^2 floor. The mechanism is Pinball's own forwarding filter:
a coincidence that fools the time-like primitive almost always leaves
residual syndromes elsewhere in the window, so the window is flagged
complex and sent to MWPM (forwarded fraction at p = 1e-3: 0% at d = 3
up to 60.5% at d = 15). H1's d^3 p^2 extrapolation would predict a
mis-resolution rate of ~3e-3 per window at d = 15, p = 1e-3; the measured
95% upper bound is 3e-6 -- three orders of magnitude lower.

**Time-like FPs are also not the dominant cause of the mis-resolutions
that do happen.** Among resolved-wrongly windows, the share containing at
least one time-like FP is 8-12% at d = 3, 20-27% at d = 5, and 17% at
d = 7 (p = 1e-3). The primitive sets that fired in wrong windows are
dominated by `space_edge` / `space_bulk` (+combinations): the greedy
space-like pairing and edge-boundary choices, not the time-like clear.
See `artifacts/census/*.json` for full breakdowns and
`artifacts/plots/census_misresolved_vs_d.png`,
`artifacts/plots/census_fp_rate_vs_d.png`.

## Experiment 2: gate sweep (`experiments/timelike_gate_sweep.py`)

Grid: d in {3, 5, 7, 9} x p in {2e-4, 5e-4, 1e-3}, 200 k shots per point,
12 thresholds in [0, 0.5] (0 = upstream Pinball, 0.5 = time-like primitive
disabled), identical samples and identical synthetic analog readouts
across thresholds. Runtimes 1-161 s per point (~11 min total).

**The gate is an excellent classifier of its own firing opportunities**,
as the Gaussian model predicts: at threshold 0.001 it blocks 89-97% of
false-positive pattern matches while losing only ~1% of true positives,
across every (d, p).

**Best threshold under the <= 2 pp coverage-drop constraint:**

| d | p | best t | coverage (t=0 -> best) | wrong windows (t=0 -> best) | FP blocked | TP lost |
|---|---|---|---|---|---|---|
| 3 | 2e-4 | 0.001 | 100.00 -> 100.00% | 39 -> 36 | 97.4% | 1.0% |
| 3 | 5e-4 | 0.001 | 100.00 -> 100.00% | 158 -> 148 | 93.2% | 1.1% |
| 3 | 1e-3 | 0.001 | 100.00 -> 100.00% | 743 -> 691 | 88.8% | 0.9% |
| 5 | 2e-4 | 0 (no gate) | -- | 1 -> 1 | -- | -- |
| 5 | 5e-4 | 0.001 | 99.36 -> 98.60% | 9 -> 8 | 94.2% | 1.1% |
| 5 | 1e-3 | 0.001 | 97.59 -> 96.38% | 56 -> 44 | 89.7% | 0.9% |
| 7 | all | 0 (no gate) | -- | 0/0/4 unchanged | -- | -- |
| 9 | all | 0 (no gate) | -- | 0 unchanged | -- | -- |

Reading the d = 5, p = 1e-3 threshold curve in full
(`artifacts/gate_sweep/d=5_e=0.0010.json`): wrong windows drop 56 -> 44
(-21%) already at t = 0.001 and never improve further; every larger
threshold only erodes coverage (97.6% at t = 0 down to 78.0% with the
primitive disabled) and eventually *increases* wrong windows (62 at
t = 0.5), because blocked true positives leave measurement-error syndromes
that the space-like primitives then mis-pair. Fully disabling the
time-like primitive is strictly worse than hard Pinball -- the primitive,
false positives included, is a large net win.

Three structural reasons cap the gate's usefulness:

1. Most blocked FPs were `timelike_benign`, i.e. clears that were already
   correct; blocking them costs coverage (bulk ancillas) or is a no-op
   (edge ancillas, where the edge primitive consumes the pattern with
   cancelling corrections).
2. The mis-resolutions that remain are mostly caused by space-like/edge
   primitives, which the gate does not touch.
3. At d >= 7 there is almost nothing left to fix (wrong windows are
   already at the 1e-5 level or below), so the best threshold under the
   coverage constraint is 0: *do not gate*.

Plots: `artifacts/plots/sweep_fp_vs_tp.png`,
`artifacts/plots/sweep_coverage_vs_accuracy.png`.

## Experiment 3: end-to-end logical error rate (`experiments/ler_softgate.py`)

Run because Experiment 2 found a meaningful (-21%) mis-resolution drop at
d = 5, p = 1e-3. All three schemes decode the *same* shots (paired
comparison). Threshold t = 0.001 everywhere -- the per-point best at
d = 3, 5; at d = 7 the sweep's best was 0 (no gate), so the d = 7 rows
measure what uniform deployment of the gate would cost there. Shot counts
were sized for >= 100 errors where feasible, capped at 10 M per point.

| d | p | shots | Pinball+MWPM | SoftGate+MWPM | MWPM-only | Pinball excess | gap closed by gate |
|---|---|---|---|---|---|---|---|
| 3 | 2e-4 | 2 M | 1.60e-4 (319) | 1.51e-4 (302) | 1.37e-4 (274) | +16% | 38% |
| 3 | 5e-4 | 2 M | 9.27e-4 (1853) | 8.86e-4 (1772) | 7.88e-4 (1576) | +18% | 29% |
| 3 | 1e-3 | 2 M | 3.60e-3 (7198) | 3.40e-3 (6807) | 3.07e-3 (6140) | +17% | 37% |
| 5 | 2e-4 | 10 M | 8.4e-6 (84) | 8.5e-6 (85) | 5.1e-6 (51) | +65% | 0% (within noise) |
| 5 | 5e-4 | 4 M | 9.85e-5 (394) | 9.38e-5 (375) | 7.95e-5 (318) | +24% | 25% |
| 5 | 1e-3 | 4 M | 7.75e-4 (3098) | 7.50e-4 (3000) | 6.48e-4 (2593) | +19% | 19% |
| 7 | 2e-4 | 10 M | 0 errors in any scheme (stated cap reached) | | | -- | -- |
| 7 | 5e-4 | 10 M | 7.2e-6 (72) | 6.8e-6 (68) | 6.5e-6 (65) | +11% | ~50% (within 1 sigma) |
| 7 | 1e-3 | 5 M | 1.15e-4 (576) | 1.12e-4 (561) | 1.09e-4 (546) | +5% | ~50% (within 1.5 sigma) |

(Parenthesized values are raw logical-error counts; +X% is Pinball+MWPM
relative to MWPM-only.)

The success criterion -- SoftGate+MWPM matching or beating MWPM-only in
the regime of the paper's slight increase -- is **not met**. The gate
reliably recovers ~20-40% of Pinball's LER excess at d = 3-5 at
negligible coverage cost there, but never closes the gap, because most of
the excess comes from space-like/edge mis-pairings, not from time-like
false positives (Experiment 1). At d = 5, p = 2e-4, where Pinball's
*relative* excess is largest (+65%), the gate does nothing measurable --
consistent with the census, which attributes the d = 5 low-p wrong
windows mainly to non-time-like primitives. At d = 7 the uniform
t = 0.001 gate also costs 1.3-4.7 pp of coverage (92.4% -> 87.7% at
p = 1e-3), confirming the sweep's verdict that gating should simply be
off at d >= 7.

A useful reference point from the paired data: Pinball's end-to-end
excess over MWPM-only *shrinks* with distance at p = 1e-3 (+17% at d = 3,
+19% at d = 5, +5% at d = 7), as the forwarding filter absorbs an
ever-larger share of the dangerous windows.

Plot: `artifacts/plots/ler_vs_p.png`.

## Conclusions

**H1 -- rejected in its conclusion, confirmed in its premise.** Time-like
false-positive *firings* do grow polynomially exactly as hypothesized:
their per-window rate scales as ~d^3.1 at every p (site count x rounds x
coincidence probability), and the FP share of all time-like firings is a
steady 7-8.5%. But the quantity that matters -- windows Pinball resolves
locally *and wrongly* -- moves in the opposite direction: at p = 1e-3 it
falls from 3.7e-3 (d = 3) to 5e-7 (d = 9) with log-log slope -8.0, and is
bounded below 1.5e-6 / 3e-6 at d = 11 / 15 (2 M / 1 M shots, zero events).
H1's d^3 p^2 floor would predict ~3e-3 at d = 15, p = 1e-3 -- three
orders of magnitude above the measured bound. The mis-resolution rate
also falls *faster* than the code's own LER (MWPM-only slope over the
same range is about -3.9), so there is no crossover at large d: Pinball's
mis-resolutions become relatively less important, not more. Two
mechanisms explain this: (i) 84-99% of time-like FPs fire on
`timelike_benign` DEM errors that the clear resolves correctly by
construction; (ii) genuinely dangerous coincidences almost always leave
residual syndromes, so the window is flagged complex and forwarded to
MWPM -- the forwarding filter is what kills the floor. The cost of that
protection appears instead as *coverage*, which collapses at large d and
high p (60.5% of windows forwarded at d = 15, p = 1e-3), eroding the
bandwidth savings Pinball exists to provide -- but that is a throughput
effect, not an error floor.

**H2 -- confirmed as a classifier, rejected as an LER fix.** The
soft-information gate does precisely what was hypothesized at the firing
level: at threshold 0.001 it blocks 89-97% of false-positive time-like
matches for ~1% of true positives, uniformly across (d, p). It reduces
mis-resolved windows by 7% (d = 3) to 21% (d = 5) at < 1.3 pp coverage
cost, and recovers ~20-40% of Pinball's end-to-end LER excess at d = 3-5.
It does not, and structurally cannot, bring Pinball+MWPM to MWPM-only
parity, because (i) the majority of Pinball's mis-resolutions are caused
by the space-like/edge primitives the gate does not touch (only 8-27% of
wrong windows contain any time-like FP), (ii) most blocked FPs were
benign clears, so blocking them buys nothing and costs coverage at bulk
ancillas, and (iii) at edge ancillas a blocked pattern is silently
consumed by the edge primitive with cancelling corrections, so the gate
has no effect there at all (at d = 3, every X ancilla is an edge
ancilla). At d >= 7 the optimal policy under a 2 pp coverage budget is to
not gate at all. These numbers are, moreover, *upper bounds* on the
benefit: the synthetic soft model credits the gate with flagging the
~2.5p/7.5p of time-like edges caused by reset/ancilla faults, which real
IQ soft information cannot see.

**Bottom line.** Pinball's time-like primitive is not the weak point the
hypotheses assumed: its false positives are mostly benign, its dangerous
coincidences are caught by the forwarding filter, and its contribution to
the paper's slight LER increase at d <= 7, p <= 1e-3 is secondary to the
greedy space-like/edge primitives. Readout soft information, if added to
Pinball, would be better spent gating or re-ranking the *space-like*
primitives (or recovering coverage at large d) than gating the time-like
clear.

## Compute budget

Total experiment wall time ~70 min on 96 CPUs (95 workers), inside the
3 h budget; shot counts were *raised* above the plan (census 500 k-2 M
vs the planned 200 k) rather than shrunk, and d = 15 was kept.
Per-point runtimes and exact shot counts are in every JSON under
`artifacts/` and in the tables above.

## Commands run

Environment (upstream's pinned numba needs Python < 3.14):

```bash
conda create -n pinball python=3.12 -y
conda run -n pinball pip install -r requirements.txt
conda run -n pinball python -m pytest tests/        # 6 passed
cd experiments
conda run -n pinball python3 logical_error_rate.py -d 3 -e 0.001 -p Pinball -n 10000   # upstream smoke test, 4.5 s
```

Experiment 1 (census; ~25 min total):

```bash
conda run -n pinball python3 timelike_census.py -d 3 5 7 -n 500000      # 1-19 s/point
conda run -n pinball python3 timelike_census.py -d 9 11 -n 2000000      # 66-242 s/point
conda run -n pinball python3 timelike_census.py -d 15 -n 1000000        # 272-292 s/point
```

Experiment 2 (gate sweep; ~11 min total):

```bash
conda run -n pinball python3 timelike_gate_sweep.py                     # d 3 5 7 9, p 2e-4 5e-4 1e-3, 200k shots, 12 thresholds
```

Experiment 3 (end-to-end LER; ~21 min total):

```bash
conda run -n pinball python3 ler_softgate.py -d 3 -e 0.0002 0.0005 0.001 -n 2000000  -t 0.001   # 2-5 s/point
conda run -n pinball python3 ler_softgate.py -d 5 -e 0.0005 0.001       -n 4000000  -t 0.001   # 48-76 s/point
conda run -n pinball python3 ler_softgate.py -d 5 -e 0.0002             -n 10000000 -t 0.001   # 59 s
conda run -n pinball python3 ler_softgate.py -d 7 -e 0.001              -n 5000000  -t 0.001   # 305 s
conda run -n pinball python3 ler_softgate.py -d 7 -e 0.0002 0.0005      -n 10000000 -t 0.001   # 292-460 s
```

Plots:

```bash
conda run -n pinball python3 make_plots.py
```

---

# Phase 2 (branch `soft-rescue`)

Phase 2 asks three questions on top of the phase-1 infrastructure:
**(A)** of the space-like/edge firings that produce wrong windows, how
many involved a misread -- can confidence fix accuracy at all;
**(B)** can confidence be used the other way, to resolve *more* windows
locally (coverage, Pinball's real weakness at large d and p); and
**(C)** do the Part B conclusions survive a readout model calibrated
from published, measured parameters.

**The `f_hard` robustness knob.** Phase 1's headline confidence numbers
(~90% of false time-like matches blocked for ~1% of true ones) are a
property of the synthetic Gaussian model, in which every misread is
near-threshold *by construction* -- they are optimistic upper bounds,
not hardware findings. `src/soft_readout.py` now takes `f_hard`: the
fraction of misreads whose analog value is drawn from the mirrored
*confident* wrong-cluster distribution (decay during readout, leakage),
carrying no confidence signal at all. `f_hard = 0` is bit-identical to
phase 1 (pytest-enforced); every phase-2 experiment reports
f_hard in {0, 0.3, 0.6}. All phase-1 confidence numbers should be read
as f_hard = 0.

## Part A: are misreads involved in Pinball's wrong windows?

`experiments/wrong_window_census.py` decodes with a fully instrumented
upstream-equivalent Pinball (`src/instrumented_detail.py`,
pytest-verified bit-for-bit, firing log provably accounts for every
correction) and audits each firing in every wrong window against the
sampled DEM errors touching its consumed detectors. A firing is
*mismatched* when those errors are not of the class the primitive is
designed for; it *involves a misread* when a PURE_MEAS error touches its
consumed detectors. Shots were sized for >= 300 wrong windows per point
where phase-1 rates allowed (see table; the d = 5, p = 2e-4 and
d = 7, p <= 5e-4 points are capped; d = 7, p = 2e-4 produced a single
wrong window in 30 M shots and is reported only for completeness).

| d | p | shots | wrong | % with misread involved | mismatched-primitive windows (share with misread) |
|---|---|---|---|---|---|
| 3 | 2e-4 | 2 M | 282 | **41%** | edge 205 (56%), bulk 111 (46%), spacetime 53 (43%), timelike 27 (4%) |
| 3 | 5e-4 | 0.4 M | 336 | **35%** | edge 255 (46%), bulk 128 (49%), spacetime 50 (42%), timelike 38 (5%) |
| 3 | 1e-3 | 0.1 M | 355 | **38%** | edge 259 (50%), bulk 141 (48%), spacetime 50 (34%), timelike 38 (11%) |
| 5 | 2e-4 | 30 M | 128 | **31%** | edge 114 (30%), bulk 110 (35%), spacetime 28 (32%), timelike 12 (0%) |
| 5 | 5e-4 | 8 M | 443 | **42%** | edge 390 (41%), bulk 374 (41%), spacetime 125 (40%), timelike 62 (13%) |
| 5 | 1e-3 | 1 M | 368 | **48%** | edge 300 (44%), bulk 315 (48%), spacetime 124 (31%), timelike 67 (21%) |
| 7 | 2e-4 | 30 M | 1 | 0% | (single event) |
| 7 | 5e-4 | 40 M | 52 | **60%** | edge 47 (49%), bulk 49 (63%), spacetime 24 (29%), timelike 9 (11%) |
| 7 | 1e-3 | 25 M | 492 | **62%** | edge 408 (51%), bulk 443 (58%), spacetime 270 (37%), timelike 106 (19%) |

(Window counts per primitive overlap: a wrong window usually has several
mismatched firings. The parenthesized share is, within windows where
that primitive mismatched, the fraction where a misread touched it.)

Two surprises relative to phase 1:

1. **Misreads are involved in far more wrong windows than the time-like
   view suggested** -- 31-48% at d = 3-5 and 60-62% at d = 7, vs the
   8-27% of wrong windows containing a time-like false positive. The
   misreads enter through the *space-like and edge* primitives: a
   misread deletes or displaces one flag of a real pattern, and the
   greedy spatial pairing then consumes the leftovers wrongly.
2. **The involvement grows with d**: pure data-chain blunders
   increasingly leave residuals and get forwarded, while
   misread-assisted mispairings still resolve cleanly (and wrongly).

At the firing level, misreads touch 30-50% of mismatched `space_bulk`
firings and 22-46% of mismatched `space_edge` firings -- both far above
the 25% bar the task set for trying confidence gates, so both gates were
swept (`experiments/edge_gate_sweep.py --primitive edge|bulk`).

Edge-flag confidence distributions (d = 5, p = 1e-3, histograms in
`artifacts/wrong_census/*.json`): among *matched* (boundary-caused) edge
firings, 5.5% of flags have confidence-of-misread > 0.01; among
*mismatched* ones, 33% (f_hard = 0), 25% (0.3), 17% (0.6). The
distributions separate, but weakly -- most mismatched edge firings fire
on flags whose readouts were fine (the misread sat on a *neighboring*
detector of the chain), which bounds what flag-local gating can do.

**Edge gate** (`--primitive edge`; fire on an isolated flag only if
its readout's |z| exceeds a threshold; the final, data-derived detector
round is never gated): a real but modest accuracy lever. At the best
2 pp-coverage-budget threshold (z ~ 1.0-1.5):

| d | p | wrong (z=0 -> gated) | coverage cost | at f_hard=0.6 |
|---|---|---|---|---|
| 3 | 1e-3 | 1423 -> 1263 (-11%) | -0.40 pp | 1423 -> 1335 (-6%) |
| 5 | 1e-3 | 371 -> 330 (-11%) | -0.96 pp | 371 -> 348 (-6%) |
| 5 | 5e-4 | 54 -> 47 (-13%) | -0.32 pp | 54 -> 51 (-6%) |
| 7 | 1e-3 | 34 -> 32 at z=1.0 (statistics thin) | -1.8 pp | 34 -> 31 |

**Bulk space-like gate** (`--primitive bulk`; fire only if BOTH flags'
readouts look confident) is the strongest accuracy lever found -- and a
cautionary tale:

| d | p | wrong (z=0 -> z=0.5) | coverage cost | at f_hard=0.6 |
|---|---|---|---|---|
| 3 | 1e-3 | 1444 -> 1486 (**worse**, and 2x-3x worse at higher z) | none (100% coverage) | worse still |
| 5 | 5e-4 | 54 -> 39 (**-28%**) | -0.05 pp | 54 -> 46 (-15%) |
| 5 | 1e-3 | 360 -> 253 (**-30%**) | -0.11 pp | 360 -> 314 (-13%) |
| 7 | 1e-3 | 34 -> 23 (-32%) | -0.31 pp | 34 -> 31 (-9%) |

At d = 3 every blocked bulk pair falls through to the edge primitive
(every ancilla is an edge ancilla), which "resolves" it with a wrong
correction: coverage stays 100% and accuracy *degrades*. At d >= 5
blocked suspicious pairs mostly leave residuals and are forwarded, so a
gentle gate (z = 0.5, i.e. only near-threshold flags blocked) removes
~30% of wrong windows at ~0.1 pp coverage -- degrading gracefully to
~13% at f_hard = 0.6.

**Part A conclusion.** Yes, misreads are deeply involved in Pinball's
wrong windows (31-62%, growing with d), and confidence can meaningfully
reduce them: the bulk gate alone removes ~30% of wrong windows at d >= 5
for ~0.1 pp of coverage at f_hard = 0 (optimistic model), and still ~13%
at f_hard = 0.6 -- the benefit shrinks roughly linearly in (1 - f_hard)
and would hit zero only at f_hard = 1. The edge gate is weaker (~11%,
~6% at f_hard = 0.6) because most wrong edge firings consume flags whose
own readout was fine. Two caveats: none of this touches the ~40-60% of
wrong windows with no misread involved, and at d = 3 gating actively
backfires. Phase 1's conclusion stands in refined form: accuracy was
never Pinball's weakness (wrong windows are at the 1e-5 level by d = 7),
so these gates are secondary to Part B.

## Part B: soft rescue for coverage

Stage R (derivation in [docs/rescue_patterns.md](docs/rescue_patterns.md),
implementation `src/predecoders_rescue.py`): after the standard pass,
residual flag pairs matching one of the five P-plus-misread shapes
(R1-R5) are resolved with P's correction when the hypothesized misread
readout's confidence exceeds `rescue_threshold` (both of them, for R3's
two-misread pattern). One extra pipeline stage, one pass, conflict-free
(flags in more than one candidate match stay active). The moved flag
must be observed -- an unconfirmed single-flag rescue would false-fire
on ~40% of leftover flags at threshold 0.01. `rescue_threshold = 1.0`
reproduces upstream bit for bit (pytest).

Grid: d in {5, 7, 9, 11, 15} x p in {5e-4, 1e-3, 2e-3} x f_hard in
{0, 0.3, 0.6} x 10 thresholds; shots 500 k / 500 k / 300 k / 200 k /
100 k by distance (runtimes 9-60 s per point -- the one-standard-pass +
cheap-residual-replay structure makes the sweep inexpensive).

**Coverage gained at the safe threshold t = 0.001** (wrong-window counts
in parentheses; "true" = share of rescues whose hypothesized misread was
real per ground truth):

| d | p | upstream cov | f_hard=0 | f_hard=0.3 | f_hard=0.6 | bandwidth (f_hard=0) |
|---|---|---|---|---|---|---|
| 5 | 1e-3 | 97.57% | +0.32 pp (197->201, 95%) | +0.22 pp | +0.13 pp | 41x -> 47x |
| 7 | 1e-3 | 92.43% | +1.42 pp (10->11, 95%) | +1.00 pp | +0.62 pp | 13.2x -> 16.2x |
| 9 | 1e-3 | 83.50% | +3.46 pp (0->0, 95%) | +2.46 pp | +1.55 pp | 6.1x -> 7.7x |
| 11 | 1e-3 | 70.76% | +6.10 pp (0->0, 95%) | +4.34 pp | +2.79 pp | 3.4x -> 4.3x |
| 15 | 1e-3 | 39.25% | **+10.67 pp** (0->0, 95%) | +7.28 pp | **+4.62 pp** | 1.6x -> 2.0x |
| 9 | 2e-3 | 51.35% | +7.74 pp (3->6, 91%) | +5.87 pp | +4.23 pp | 2.1x -> 2.4x |
| 11 | 2e-3 | 27.92% | +9.24 pp (0->0, 91%) | +6.85 pp | +4.94 pp | 1.4x -> 1.6x |
| 15 | 2e-3 | 3.30% | +4.25 pp (0->0, 91%) | +2.93 pp | +1.97 pp | 1.0x -> 1.1x |

(Full tables incl. p = 5e-4 and all thresholds in
`artifacts/rescue/*.json`; plots
`artifacts/plots/rescue_coverage_vs_wrong.png`,
`rescue_gain_vs_d.png`.)

The gain *grows* with d and p -- it is largest exactly where Pinball is
weakest, because an O(1) fraction of forwarded windows at large d are a
clean primitive pattern broken by one misread. At d = 15, p = 1e-3 the
rescue recovers 10.7 pp of coverage (39.3% -> 49.9%) and lifts the
bandwidth reduction from 1.6x to 2.0x at f_hard = 0; still +4.6 pp and
1.9x at f_hard = 0.6.

Three honesty notes:

1. **Threshold 0 (no confidence at all) gives even bigger coverage
   gains** (+13.8 pp at d = 15, p = 1e-3), because the two-flag
   residual shape is already highly specific. But its ~24% false-rescue
   fraction visibly damages accuracy where that can be measured
   (d = 7, p = 1e-3: wrong 10 -> 17; d = 9, p = 2e-3: 3 -> 9). The
   confidence veto's real job is *safety*: at t = 0.001 the false
   fraction drops to ~5% and wrong-window counts stay statistically
   unchanged, at the cost of ~20-30% of the coverage gain. A hard
   (confidence-free) stage R is a tempting simplification that this
   data does not support at the accuracy-relevant distances.
2. At p = 2e-3 and d <= 7 (dense residuals, Pinball already failing),
   rescue at any threshold worsened the wrong count beyond our
   significance cap; the safe choice there is no rescue.
3. At d = 15, p = 2e-3 upstream coverage is 3.3% -- Pinball is not
   useful there with or without rescue.

**End-to-end LER** (`experiments/ler_rescue.py`, paired samples,
t = 0.005, 1 M shots per point except 8 M at d = 7, p = 5e-4):

| d | p | f_hard | Pinball+MWPM | Rescue+MWPM | MWPM-only | coverage |
|---|---|---|---|---|---|---|
| 3 | 5e-4 | 0 | 9.32e-4 (932) | 9.32e-4 (932) | 7.58e-4 | 100% -> 100% |
| 3 | 1e-3 | 0 | 3.46e-3 (3462) | 3.46e-3 (3462) | 2.88e-3 | 100% -> 100% |
| 5 | 5e-4 | 0 | 1.08e-4 (108) | 1.08e-4 (108) | 8.2e-5 | 99.37 -> 99.45% |
| 5 | 1e-3 | 0 | 7.78e-4 (778) | 7.78e-4 (778) | 6.33e-4 | 97.62 -> 97.92% |
| 7 | 5e-4 | 0 | 8.63e-6 (69) | 8.50e-6 (68) | 8.38e-6 | 97.96 -> 98.35% |
| 7 | 1e-3 | 0 | 1.21e-4 (121) | 1.20e-4 (120) | 1.15e-4 | 92.42 -> 93.80% |
| 7 | 5e-4 | 0.6 | 6.13e-6 (49) | 6.13e-6 (49) | 5.75e-6 | 97.96 -> 98.10% |
| 7 | 1e-3 | 0.6 | 1.27e-4 (127) | 1.29e-4 (129) | 1.19e-4 | 92.43 -> 92.99% |

The acceptance criterion holds: **rescue never worsens LER** (identical
or paired-within-noise error counts at every point and both f_hard
values; the worst case is +2 errors on 127 at d = 7, p = 1e-3,
f_hard = 0.6). At d = 3 the rescue is a no-op (coverage is already
100%); the coverage benefit appears from d = 5 up and grows from there.

**Part B conclusion.** Soft rescue is the right way around to use
readout confidence in Pinball. At the safe threshold it recovers
coverage exactly where Pinball loses it -- +1.4 pp at d = 7 up to
**+10.7 pp at d = 15** (p = 1e-3, f_hard = 0), lifting the worst-case
bandwidth reduction from 1.6x to 2.0x -- at zero measurable LER cost.
The gain survives pessimistic soft information at reduced size:
**+4.6 pp at d = 15 under f_hard = 0.6** (the confidence-free t = 0
variant gains even more coverage but measurably hurts accuracy where
that is testable, so confidence is the safety mechanism, not the
engine). Hardware cost: one extra pipeline stage reusing the existing
neighbor links, plus one |z|-threshold comparator per readout.

## Part C: calibrated readout model

Source: Ali et al., *Reducing the error rate of a superconducting
logical qubit using analog readout information*, arXiv:2403.00706,
Phys. Rev. Applied 22, 044031 (2024) -- Surface-13, 17-transmon device
(QuTech/Riverlane). What it provides, and what it cannot:

- average single-shot readout assignment error **eps_RO = 1.2%**
  (their Appendix A; multiplexed: 1.6%);
- the readout PDFs are fitted as two/three-Gaussian mixtures (their
  Fig. 2c, Appendix E.1) but **no numeric means/sigma/SNR are
  published**, so the Gaussian separation must be derived from eps_RO
  (approximation, as anticipated by the task);
- **no quantitative SNR-limited vs T1-limited split** is reported, so
  f_hard = 0.5 is used as the stated placeholder. A physics estimate
  supports that order: 420 ns readout integration against average
  T1 = 23 us gives a ~0.9% chance a |1> decays during the first half of
  the window, i.e. ~0.4-0.5 of eps_RO is relaxation-limited.

Calibrated model: f_hard_cal = 0.5, eps_snr = eps_RO x 0.5 = 0.6%,
mu_cal = -Phi^-1(0.006) = 2.512 -- slightly *less* discriminating than
the invented model's mu (2.576 at p = 1e-3), with half the misreads
additionally carrying no signal. The Stim measurement channel stays at
SI1000's 5p: the hardware experiment is a d = 3 device whose physical
rates sit far above our simulated regime, and rescaling the circuit to
eps_RO = 1.2% would change the decoding problem itself; Part C imports
the *quality of the analog signal*, not the device's error rate (the
mismatch is documented in `experiments/calibrated_rerun.py`).

Rerun of the Part B flagship point, d = 7, p = 1e-3 (2 M shots,
rescue t = 0.001; `artifacts/calibrated/`):

| variant | coverage | wrong windows | bandwidth | rescues/window (true) |
|---|---|---|---|---|
| upstream Pinball | 92.42% | 35 | 13.2x | -- |
| rescue, invented model (f_hard = 0) | 93.85% (+1.43 pp) | 43 | 16.3x | 0.0150 (95.5%) |
| **rescue, calibrated** | **93.21% (+0.79 pp)** | 39 | **14.7x** | 0.0084 (90.2%) |
| edge gate z = 1.0, invented | 90.63% | 31 | 10.7x | -- |
| edge gate z = 1.0, calibrated | 90.65% | 35 | 10.7x | -- |

And the d = 5, p = 1e-3 point (rescue t = 0.005): upstream 742 wrong,
97.61% coverage; calibrated rescue +0.15 pp coverage, wrong 747
(unchanged within noise); edge gate: wrong 700 (invented) vs 696
(calibrated), both at ~1 pp coverage cost.

**Part C conclusion.** The rescue's coverage gain survives calibration
at roughly **55% of the invented-model value** (+0.79 pp vs +1.43 pp at
d = 7, p = 1e-3), with rescues still 90% true and no significant
accuracy change (35 -> 39 wrong out of 2 M is ~1 sigma). Extrapolating
that ratio to the d = 15 headline suggests ~+6 pp of real coverage --
between the f_hard = 0.3 and 0.6 rows of the Part B table, as expected
since the calibrated model is essentially (mu ~ invented, f_hard = 0.5).
The Part A edge gate, by contrast, loses its (already small) accuracy
benefit at d = 7 under calibration and is not worth its coverage cost;
the d = 5 edge-gate benefit (-6%) does survive. The main unknown
remains f_hard: it is a placeholder, and the published record simply
does not pin it down -- any hardware deployment should measure the
SNR/T1 split first.

## Phase-2 conclusions

**A.** Misreads ARE deeply involved in Pinball's wrong windows -- 31%
at d = 5, p = 2e-4 rising to ~62% at d = 7, p = 1e-3 -- but through the
space-like/edge primitives, not the time-like primitive phase 1
studied. Confidence can remove a meaningful slice of them: the bulk
space-like gate cuts wrong windows ~30% at d >= 5 for ~0.1 pp of
coverage at f_hard = 0, degrading to ~13% at f_hard = 0.6, and
*backfiring* at d = 3 where blocked pairs fall through to the edge
primitive. Still, wrong windows are at the 1e-5 level by d = 7, so this
is polish, not need: accuracy remains the thing Pinball already does
well.

**B.** The productive use of confidence is the reverse one: rescuing
forwarded windows. One extra conflict-free stage matching the five
derived P-plus-misread residual shapes, vetoed by readout confidence,
recovers coverage that grows exactly where Pinball collapses: +1.4 pp
(d = 7) to **+10.7 pp (d = 15)** at p = 1e-3 under the optimistic model,
**+4.6 pp at f_hard = 0.6**, bandwidth 1.6x -> 2.0x, with end-to-end
LER unchanged at every measurable point. The confidence veto is the
safety mechanism (t = 0 rescues more but measurably mis-corrects);
the coverage engine is the pattern shape itself.

**C.** Under a model calibrated to the only published numbers available
(Ali et al.: eps_RO = 1.2%; f_hard = 0.5 as a stated placeholder backed
by a T1 estimate), the rescue keeps ~55% of its optimistic coverage
gain (+0.79 pp of the +1.43 pp at d = 7, p = 1e-3; extrapolated ~+6 pp
at d = 15) with rescues still 90% true and no accuracy change. The
Part B conclusion survives calibration; the edge gate largely does not.
The decisive unmeasured quantity is the SNR-limited vs decay-limited
split of real readout error.

## Phase-2 compute and commands

Total phase-2 simulation time ~172 min of the 4 h budget (96 CPUs, 95
workers): Part A census 35 min, edge/bulk gate sweeps 55 min each,
rescue sweep 5 min, rescue LER 17 min, calibrated reruns 4 min. Nothing
was dropped or shrunk; per-point shots and runtimes are recorded in
every JSON under `artifacts/`.

```bash
conda run -n pinball python -m pytest tests/              # 16 passed
cd experiments
conda run -n pinball python3 wrong_window_census.py        # Part A
conda run -n pinball python3 edge_gate_sweep.py --primitive edge
conda run -n pinball python3 edge_gate_sweep.py --primitive bulk
conda run -n pinball python3 rescue_coverage.py            # Part B sweep
conda run -n pinball python3 ler_rescue.py -d 3 5 -e 0.0005 0.001 -n 1000000 -t 0.005 --f_hard 0.0   # + d 7 runs, + f_hard 0.6 (see log)
conda run -n pinball python3 calibrated_rerun.py -d 7 -e 0.001 --rescue-t 0.001 --edge-z 1.0 -n 2000000   # Part C (+ d 5)
conda run -n pinball python3 make_plots_phase2.py
```

<!-- PHASE3:BEGIN -->

# Phase 3 (branch `unknown-stage`)

_All phase-3 experiments complete; generated 2026-12-03 15:39 PST by `summarize_phase3.py`._

Design: [docs/unknown_stage.md](docs/unknown_stage.md). Predictions and decision rules, fixed before launch: [docs/phase3_preregistration.md](docs/phase3_preregistration.md). All stage-R/U numbers use the synthetic soft-readout model unless marked calibrated (D5); f_hard = 0 is the optimistic extreme. Interpretation against the pre-registered rules is added by hand after all experiments finish.

## Assessment (hand-written 2026-12-03, after all of D1-D5 finished)

**Status.** All five experiments ran to their full shot targets. D3 ran 30 M shots in 1.37 h and D4 ran 2 M runs in 0.54 h, so neither hit its time cap. No step failed. **No conclusion below depends on a pending experiment.** The pre-registered best-U selection found **no** configuration that met the d = 7 safety constraint. D3-D5 therefore used the pre-registered fallback: u = 0.01, k_max = 2, use_R, tiebreak none.

**Labels.** `[syn f=x]` marks a number from the synthetic soft-readout model at f_hard = x. These numbers are optimistic. `[cal]` marks a number from the D5 calibrated model (mu = 2.512, f_hard = 0.5). Even that model's f_hard is a placeholder. Census and oracle numbers use ground truth and do not depend on confidence.

**Q1. What is forwarded at d = 15, p = 1e-3, and what is the ceiling?**
- Upstream forwards 60.3% of windows, matching phase 2's 60.75%.
- The largest window class is `multi_cluster` (38.7%, predicted >= 30%).
- After that come collision 14.5%, `other` 14.2%, and single_P_plus_misread 11.0%.
- Data-only chains are 9.0% and multi-misread or misread-multi patterns are 12.5%.
- At cluster level, `other` (23.2%) is entirely one misread plus one data error. The pre-registration guessed this residual was mostly a flag consumed by the edge primitive, but the split is 15.7% non-R shape and 7.5% edge-consumed, so that guess was wrong.
- **Oracle ceiling.** Un-flip only the true misreads, k <= 3, require the correct logical class:
  - This recovers 20.7% of forwarded windows, which is a coverage ceiling of **52.0%** against upstream's 39.7%.
  - The pre-registered prediction was 30-55%, so the ceiling is lower than predicted.
  - Removing the locality restriction or un-flipping every misread adds at most 0.1 pp.
  - k <= 1 alone reaches 17.2% of forwarded windows.
- **The misread route is nearly exhausted.** About 79% of forwarded windows at d = 15 contain no misread pattern that P1-P5 can absorb. These are mostly multi-cluster windows, collisions and data chains. R(0.001) alone already reaches 50.0% `[syn f=0]`, which closes 84% of the gap to the ceiling. At `[syn f=0.6]` R reaches 44.0%, closing 37% of the gap.

**Q2. Does stage U recover substantially more than R, safely?** Pre-registered verdict: **"more coverage, not safely."**
- **Coverage gain over R** at d = 15, p = 1e-3 (selected U vs R(0.001); both differences far above the resolution floor):

  | f_hard | U | R | gain | vs the 52.0% ceiling |
  |---|---|---|---|---|
  | 0 `[syn]` | 56.3% | 50.0% | +6.3 pp | above |
  | 0.3 `[syn]` | 53.1% | 46.7% | +6.4 pp | above |
  | 0.6 `[syn]` | 50.0% | 44.0% | +6.0 pp | 2.0 pp below |

  The two coverage conditions of the decision rule hold (>= 2 pp, and >= 25% of R's own gain).
- **The gain is not misread recovery.**
  - A misread-recovery method cannot exceed the oracle ceiling, yet U does at f_hard = 0 and 0.3.
  - Only 32-37% of U's applied unknown sets match the true misread set `[syn]`. For R the match rate is 90%.
  - The loosest grid point (u = 0.001, k = 3) reaches 64.5% `[syn f=0]`, 12.5 pp above the ceiling, with a true-set match rate of 16%.
  - U mostly finds false but locally consistent explanations. Their correctness depends on whether the implied timelike flips land in the right logical class.
- **The safety condition fails, and is resolved.**
  - At d = 7, p = 1e-3, f_hard = 0.6, pooled over 5.5 M shots, upstream makes 99 wrong windows.
  - R adds 11 new wrong windows. The selected U adds 1,201 (98 + 1,103).
  - The best of all 72 U configs is the strictest: u = 0.3, k = 1, no R. It still adds 38 new wrong windows, which is +38% over upstream and more than R's 11. It also covers less than R does: 92.8% vs 93.1%.
  - So no U threshold in the grid meets the safety constraint or even matches R's safety.
- **Zero-wrong counts at d >= 9 are not evidence of safety.** D2 found zero new wrong windows at d >= 9, but on only 100-300 k shots. The 95% upper bounds there are 1e-5 to 3e-5. D3 below is the real test.
- **R itself at d = 7.** With 5 M shots R(0.001) makes a small number of new wrong windows that is resolved from zero: 11 against upstream's 99, a rate of about 2e-6 per window `[syn f=0.6]`. Phase 2's statement that LER is unchanged at d <= 7 should be read as holding only at phase 2's sample sizes.
- **Other predictions.**
  - Tiebreak "confidence" changes nothing: there were 0 ambiguous windows.
  - At u = 0.01, k = 1 gives 78% of the k = 3 gain over R, and k = 3 adds 0.2 pp over k = 2. At u = 0.001, k = 3 adds 1.7-2.6 pp, so "k = 3 adds < 1 pp" holds only at the selected u.
  - Search cost is mean 4-11 candidates per searched window (the median was not recorded). The maximum is 1,654 subsets at k = 2, under the 2^12 limit.

**Q3. Safety at d = 11 and continuous operation.**
- **D3** (d = 11, p = 1e-3, 30 M shots, `[syn f=0.6]`):
  - Upstream makes 2 wrong windows, a rate of 6.7e-8.
  - **R adds 0.** Its 95% upper bound is **1.0e-7** per window, 300x tighter than phase 2's 3e-5. This meets the 3e-6 criterion and the 1e-7 stretch goal.
  - **U adds 21**, a rate of 7.0e-7 with 95% upper bound 1.0e-6. That technically passes the pre-registered 3e-6 criterion. But it is a resolved nonzero excess, about 10x upstream's own wrong count, against a predicted 0-3.
  - Only 31.6% of U's applied sets were the true misreads.
  - Bottom line: R inherits Pinball's self-protection at d = 11, and U does not.
- **D4** (d = 7, p = 1e-3, W = 5, `[syn f=0.6]`): continuous operation changed the picture substantially.
  - **Spliced frame (the specified carry-forward).** Every predecoder is much worse than continuous MWPM-only (8.9e-5): upstream 3.2e-4 (3.6x), R 3.3e-4 (3.8x), U 1.19e-3 (13.4x).
  - The excess comes from windowing, not from R or U. 98% of upstream's errors occur in runs that mix resolved and forwarded windows, as pre-registered.
  - **Raw-history fallback.** Upstream and R return to 1.04x MWPM-only. The cost is that the fallback ships the full history unless all five windows resolve, which happens in only 38-39% of runs. In the isolated evaluation, 92-93% of windows resolve.
  - **U fails the survival test under both evaluations.** Spliced: 11,864 errors vs upstream's 3,184. Raw fallback: 1,744 vs 919. Both differences are resolved. U is already 2.6x worse than upstream in the isolated evaluation.
  - **R vs upstream** is +4.7% spliced and +0.4% under raw fallback. The saved JSON has no paired discordant count, so the resolution floor cannot be applied exactly. The spliced difference would be unresolved only if almost every error run were discordant.
- **D5** (calibrated, `[cal]`):
  - U keeps 78% (d = 11) and 76% (d = 15) of its `[syn f=0]` coverage gain over upstream, above the predicted 40-70%.
  - That gain includes the false-explanation coverage: U_cal reaches 52.4% at d = 15, above the 52.2% ceiling.
  - At d = 11, U_cal makes 3 new wrong windows in 2 M shots. The Poisson 95% interval excludes zero, so the prediction "unresolved from zero" fails at d = 11. At d = 15 it makes 0 in 1 M.
  - R_cal adds no new wrong windows at either distance.

**Bottom line.**
- At d = 15, p = 1e-3, a misread-aware method can gain at most about 12 pp of coverage, from 39.7% to 52.0%. R already captures most of that at f_hard = 0 `[syn]`.
- Stage U's extra +6 pp comes mainly from accepting false explanations. U measurably creates wrong windows at d = 7 (every config tested) and at d = 11 (selected config; 21 in 30 M). Under continuous operation it is the worst variant.
- R(0.001) holds a 1e-7 bound at d = 11 `[syn f=0.6]`.
- Continuous operation with a spliced frame is a problem for every predecoder, upstream included. It needs a design fix, such as a raw-history fallback or overlapping windows, before any predecoder coverage figure translates into an LER-neutral bandwidth saving.

## D1. What is in the forwarded windows (`experiments/forwarded_census.py`)

Window-level label = lowest-order ground-truth explanation of the residual (definitions in `src/forwarded_census.py`). Fractions are of forwarded windows.

| d | p | shots | upstream cov | fwd | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | multi_cluster | capped (>8) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 300,000 | 95.37% | 4.6% | 16.3% | 25.5% | 15.8% | 0.9% | 3.4% | 9.0% | 27.0% | 2.2% | 0.00% |
| 11 | 0.0005 | 200,000 | 91.38% | 8.6% | 17.3% | 24.2% | 14.7% | 0.8% | 3.7% | 9.6% | 25.2% | 4.4% | 0.00% |
| 15 | 0.0005 | 100,000 | 78.38% | 21.6% | 17.6% | 22.0% | 12.6% | 0.7% | 3.6% | 9.0% | 23.3% | 11.3% | 0.00% |
| 9 | 0.001 | 300,000 | 83.46% | 16.5% | 14.2% | 22.1% | 13.9% | 1.5% | 6.0% | 10.9% | 23.4% | 8.0% | 0.00% |
| 11 | 0.001 | 200,000 | 70.64% | 29.4% | 14.4% | 20.3% | 11.4% | 1.3% | 5.8% | 10.8% | 20.6% | 15.4% | 0.00% |
| 15 | 0.001 | 100,000 | 39.73% | 60.3% | 11.0% | 14.5% | 8.1% | 0.9% | 4.5% | 8.0% | 14.2% | 38.7% | 0.28% |

Cluster-level classes (fraction of residual clusters) and the split of `other`:

| d | p | single_P_plus_misread | collision | chain2 | chain3plus | misread_multi | multi_misread | other | other: M1D1 1-flag (edge ate partner) | other: M1D1 non-R |
|---|---|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 16.7% | 26.2% | 16.1% | 0.9% | 3.4% | 9.2% | 27.5% | 14.5% | 13.0% |
| 11 | 0.0005 | 18.1% | 25.2% | 15.5% | 0.9% | 3.9% | 10.0% | 26.3% | 11.1% | 15.3% |
| 15 | 0.0005 | 19.7% | 24.8% | 14.0% | 0.8% | 4.0% | 10.2% | 26.5% | 8.4% | 18.1% |
| 9 | 0.001 | 15.4% | 24.0% | 15.1% | 1.6% | 6.4% | 11.9% | 25.5% | 13.7% | 11.8% |
| 11 | 0.001 | 16.8% | 24.0% | 13.5% | 1.6% | 6.8% | 12.8% | 24.4% | 10.7% | 13.7% |
| 15 | 0.001 | 17.9% | 23.4% | 13.3% | 1.5% | 7.3% | 13.4% | 23.2% | 7.5% | 15.7% |

**Oracle ceiling** (un-flip only TRUE misreads; recoverable AND in the correct logical class). Restricted = stage U's candidate region + weight cap (perfect-confidence ceiling of stage U). Fractions of forwarded windows; the coverage ceiling is upstream coverage plus those windows.

| d | p | restricted k<=1 | k<=2 | k<=3 | unrestricted k<=3 | un-flip all misreads | coverage ceiling (restricted k<=3) | size-0 decompositions |
|---|---|---|---|---|---|---|---|---|
| 9 | 0.0005 | 25.8% | 26.5% | 26.5% | 26.6% | 26.5% | 96.60% | 0 |
| 11 | 0.0005 | 26.8% | 27.6% | 27.7% | 27.7% | 27.6% | 93.76% | 0 |
| 15 | 0.0005 | 26.0% | 27.5% | 27.6% | 27.7% | 27.5% | 84.35% | 0 |
| 9 | 0.001 | 23.9% | 25.3% | 25.4% | 25.6% | 25.3% | 87.66% | 0 |
| 11 | 0.001 | 23.3% | 25.4% | 25.6% | 25.7% | 25.5% | 78.16% | 0 |
| 15 | 0.001 | 17.2% | 20.3% | 20.7% | 20.8% | 20.7% | 52.22% | 0 |

![census](artifacts/phase3/plots/d1_census.png)

## D2. Stage U sweep (`experiments/unknown_sweep.py`)

Synthetic confidence model (optimistic; read every row with its f_hard). Paired samples: upstream, R and U see identical windows, so `new wrong` = n_wrong(variant) - n_wrong(upstream) is exactly the wrong windows the variant created. Oracle ceiling = restricted k<=3, same samples.

**Selected best U** (pre-registered rule, `artifacts/phase3/best_u.json`): u = 0.01, k_max = 2, use_R = True, tiebreak = none -- source: fallback (no config met the d=7 safety constraint).

| d | p | f_hard | shots | upstream cov (wrong) | R(0.001) cov (new wrong) | selected U cov (new wrong, true%) | max-cov U with new wrong <= R's | oracle ceiling | U share of oracle gap |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.0 | 500,000 | 97.96% (1) | 98.34% (0) | 98.55% (11, 53%) | 98.39% [u=0.3 k=2 R=1 none] | 98.46% | 118% |
| 9 | 0.0005 | 0.0 | 300,000 | 95.35% (0) | 96.41% (0) | 96.82% (0, 50%) | 97.17% [u=0.001 k=2 R=1 none] | 96.62% | 116% |
| 11 | 0.0005 | 0.0 | 200,000 | 91.39% (0) | 93.47% (0) | 94.15% (0, 47%) | 94.82% [u=0.001 k=3 R=0 none] | 93.79% | 115% |
| 15 | 0.0005 | 0.0 | 100,000 | 78.31% (0) | 83.67% (0) | 85.24% (0, 47%) | 86.84% [u=0.001 k=3 R=1 none] | 84.36% | 115% |
| 7 | 0.0005 | 0.3 | 500,000 | 97.96% (1) | 98.23% (0) | 98.44% (2, 55%) | 98.39% [u=0.03 k=3 R=1 none] | 98.46% | 97% |
| 9 | 0.0005 | 0.3 | 300,000 | 95.35% (0) | 96.07% (0) | 96.54% (0, 53%) | 96.93% [u=0.001 k=3 R=0 none] | 96.62% | 93% |
| 11 | 0.0005 | 0.3 | 200,000 | 91.39% (0) | 92.80% (0) | 93.61% (0, 53%) | 94.34% [u=0.001 k=3 R=1 none] | 93.79% | 92% |
| 15 | 0.0005 | 0.3 | 100,000 | 78.31% (0) | 81.94% (0) | 83.84% (0, 51%) | 85.55% [u=0.001 k=3 R=1 none] | 84.36% | 91% |
| 7 | 0.0005 | 0.6 | 500,000 | 97.96% (1) | 98.11% (0) | 98.30% (9, 48%) | 98.15% [u=0.3 k=2 R=1 none] | 98.46% | 69% |
| 9 | 0.0005 | 0.6 | 300,000 | 95.35% (0) | 95.77% (0) | 96.19% (0, 47%) | 96.61% [u=0.001 k=3 R=0 none] | 96.62% | 66% |
| 11 | 0.0005 | 0.6 | 200,000 | 91.39% (0) | 92.25% (0) | 93.02% (0, 49%) | 93.79% [u=0.001 k=3 R=1 none] | 93.79% | 68% |
| 15 | 0.0005 | 0.6 | 100,000 | 78.31% (0) | 80.40% (0) | 82.25% (0, 47%) | 84.13% [u=0.001 k=3 R=1 none] | 84.36% | 65% |
| 7 | 0.001 | 0.0 | 500,000 | 92.45% (10) | 93.87% (1) | 94.98% (117, 40%) | -- | 94.30% | 136% |
| 9 | 0.001 | 0.0 | 300,000 | 83.53% (0) | 86.98% (0) | 89.15% (5, 37%) | 87.37% [u=0.3 k=3 R=1 none] | 87.75% | 133% |
| 11 | 0.001 | 0.0 | 200,000 | 70.69% (0) | 76.92% (0) | 80.46% (1, 37%) | 83.83% [u=0.001 k=2 R=0 none] | 78.11% | 132% |
| 15 | 0.001 | 0.0 | 100,000 | 39.25% (0) | 49.97% (0) | 56.26% (0, 35%) | 64.47% [u=0.001 k=3 R=1 none] | 51.98% | 134% |
| 7 | 0.001 | 0.3 | 500,000 | 92.45% (10) | 93.45% (0) | 94.63% (112, 39%) | -- | 94.30% | 117% |
| 9 | 0.001 | 0.3 | 300,000 | 83.53% (0) | 85.99% (0) | 88.31% (2, 38%) | 88.34% [u=0.003 k=1 R=0 none] | 87.75% | 113% |
| 11 | 0.001 | 0.3 | 200,000 | 70.69% (0) | 75.04% (0) | 78.92% (0, 37%) | 82.79% [u=0.001 k=2 R=1 none] | 78.11% | 111% |
| 15 | 0.001 | 0.3 | 100,000 | 39.25% (0) | 46.72% (0) | 53.12% (0, 37%) | 61.55% [u=0.001 k=3 R=1 none] | 51.98% | 109% |
| 7 | 0.001 | 0.6 | 500,000 | 92.45% (10) | 93.09% (0) | 94.18% (98, 32%) | -- | 94.30% | 93% |
| 9 | 0.001 | 0.6 | 300,000 | 83.53% (0) | 85.12% (0) | 87.31% (3, 33%) | 85.51% [u=0.3 k=3 R=1 none] | 87.75% | 90% |
| 11 | 0.001 | 0.6 | 200,000 | 70.69% (0) | 73.52% (0) | 77.22% (0, 30%) | 82.02% [u=0.001 k=3 R=1 none] | 78.11% | 88% |
| 15 | 0.001 | 0.6 | 100,000 | 39.25% (0) | 43.99% (0) | 49.99% (0, 32%) | 58.80% [u=0.001 k=3 R=1 none] | 51.98% | 84% |

Ablation at d = 15, p = 1e-3 (coverage %, new wrong in parentheses), u = 0.001 and u = 0.01:

| f_hard | u | use_R | k=1 none | k=2 none | k=3 none | k=2 confidence | ambiguous fwd (k=2) | mean candidates | mean / max brute cost (k=2) |
|---|---|---|---|---|---|---|---|---|---|
| 0.0 | 0.001 | False | 55.03 (0) | 61.40 (0) | 64.01 (0) | 61.40 (0) | 0 | 11.3 | 84 / 1654 |
| 0.0 | 0.001 | True | 57.91 (0) | 62.67 (0) | 64.47 (0) | 62.67 (0) | 0 | 9.9 | 68 / 1379 |
| 0.0 | 0.01 | False | 51.74 (0) | 55.09 (0) | 55.90 (0) | 55.09 (0) | 0 | 5.4 | 23 / 562 |
| 0.0 | 0.01 | True | 54.35 (0) | 56.26 (0) | 56.65 (0) | 56.26 (0) | 0 | 4.6 | 18 / 407 |
| 0.3 | 0.001 | False | 53.45 (0) | 58.95 (0) | 61.21 (0) | 58.95 (0) | 0 | 10.8 | 79 / 1276 |
| 0.3 | 0.001 | True | 55.37 (0) | 59.79 (0) | 61.55 (0) | 59.79 (0) | 0 | 9.9 | 68 / 1276 |
| 0.3 | 0.01 | False | 49.67 (0) | 52.04 (0) | 52.61 (0) | 52.04 (0) | 0 | 4.9 | 20 / 379 |
| 0.3 | 0.01 | True | 51.60 (0) | 53.12 (0) | 53.44 (0) | 53.12 (0) | 0 | 4.4 | 17 / 277 |
| 0.6 | 0.001 | False | 51.84 (0) | 56.67 (0) | 58.62 (0) | 56.67 (0) | 0 | 10.4 | 74 / 1177 |
| 0.6 | 0.001 | True | 53.04 (0) | 57.12 (0) | 58.80 (0) | 57.12 (0) | 0 | 9.8 | 67 / 1541 |
| 0.6 | 0.01 | False | 47.32 (0) | 48.94 (0) | 49.27 (0) | 48.94 (0) | 0 | 4.5 | 17 / 326 |
| 0.6 | 0.01 | True | 48.82 (0) | 49.99 (0) | 50.22 (0) | 49.99 (0) | 0 | 4.2 | 16 / 326 |

D2x (d = 7, 5 M-shot safety supplement), new wrong windows vs upstream for R(0.001) and the selected U:

| p | f_hard | shots | upstream wrong | R new wrong | selected-U new wrong | selected-U coverage |
|---|---|---|---|---|---|---|
| 0.0005 | 0.0 | 5,000,000 | 10 | 0 | 85 | 98.57% |
| 0.0005 | 0.3 | 5,000,000 | 10 | 1 | 69 | 98.45% |
| 0.0005 | 0.6 | 5,000,000 | 10 | 0 | 66 | 98.32% |
| 0.001 | 0.0 | 5,000,000 | 89 | 9 | 1148 | 94.97% |
| 0.001 | 0.3 | 5,000,000 | 89 | 11 | 1079 | 94.57% |
| 0.001 | 0.6 | 5,000,000 | 89 | 11 | 1103 | 94.16% |

![coverage](artifacts/phase3/plots/d2_coverage_vs_d.png)

## D3. Safety at scale (`experiments/safety_at_scale.py`)

d = 11, p = 0.001, f_hard = 0.6, **30,000,000 shots** (1.37 h, shot target reached). U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| variant | coverage | wrong | new wrong vs upstream | 95% upper bound on new-wrong rate |
|---|---|---|---|---|
| upstream | 70.688% | 2 | -- | 2.43e-07 (total) |
| R | 73.477% | 2 | 0 | 9.99e-08 |
| U | 77.160% | 23 | 21 | 1.01e-06 |

U detail: {'applied': 1104652, 'true_frac': 0.31603527626800115, 'size_hist': [0, 922186, 182466, 0], 'capped': 130, 'max_brute_cost': 379}; R detail: {'rescues': 1142889, 'true_frac': 0.8996569220632975}.

## D4. Continuous operation (`experiments/continuous_ler.py`, `src/sliding_windows.py`)

d = 7, p = 0.001, W = 5, f_hard = 0.6: 2,000,000 continuous runs and 10,000,000 isolated windows. Per-logical-window LER (error counts in parentheses). *Spliced frame* = the specified carry-forward (resolved windows' corrections in the frame, MWPM on forwarded windows only); *raw fallback* = MWPM on the whole raw history if anything is forwarded.

| decoder | isolated | continuous, spliced frame | continuous, raw fallback | errors in mixed runs | coverage iso / cont |
|---|---|---|---|---|---|
| MWPM only | 1.19e-04 (1191) | 8.85e-05 (885) | same | -- | -- |
| upstream + MWPM | 1.24e-04 (1241) | 3.19e-04 (3184) | 9.19e-05 (919) | 3109 | 92.42% / 73.71% |
| R + MWPM | 1.25e-04 (1249) | 3.34e-04 (3335) | 9.23e-05 (923) | 3254 | 93.07% / 74.17% |
| U + MWPM | 3.26e-04 (3258) | 1.19e-03 (11864) | 1.74e-04 (1744) | 10921 | 94.15% / 76.13% |

![continuous](artifacts/phase3/plots/d4_continuous.png)

## D5. Calibrated readout model (`experiments/calibrated_unknown.py`)

Calibrated: mu = 2.512, f_hard = 0.5 (Ali et al.; f_hard is a placeholder). Same samples decoded with the invented model at f_hard = 0 and 0.6. U config: {'u_threshold': 0.01, 'k_max': 2, 'use_R': True, 'tiebreak': 'none', 'source': 'fallback (no config met the d=7 safety constraint)'}.

| d | shots | upstream | R_cal | U_cal | R_inv_fh0 | U_inv_fh0 | R_inv_fh0.6 | U_inv_fh0.6 | oracle ceiling | U gain retained (cal / inv f_hard=0) |
|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 2,000,000 | 70.62% (0) | 74.02% (0) | 78.29% (3) | 76.79% (0) | 80.42% (3) | 73.44% (0) | 77.12% (1) | 78.02% | 78% |
| 15 | 1,000,000 | 39.53% (0) | 45.28% (0) | 52.39% (0) | 50.22% (0) | 56.37% (0) | 44.21% (0) | 50.27% (0) | 52.19% | 76% |

(cells: coverage (new wrong vs upstream; upstream cell shows its own wrong count))


<!-- PHASE3:END -->
