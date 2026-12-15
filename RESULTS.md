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

# Phase 4 assessment (hand-written 2026-12-07, after E0-E5 finished)

This section sits outside the PHASE4 markers so summarize_phase4.py cannot overwrite it. Every number below was checked against the JSON in `artifacts/phase4/` (the auto-generated section below regenerates byte-identical from them). All six experiments completed (rc = 0); E3 was stopped by its 1.5 h cap at 19,280,000 of 20,000,000 planned shots (96%) and is treated as complete. Nothing else is partial or pending.

## Validation gate

- **(a) PASS.** With perfect readout, the m2d pipeline's detectors and observable equal Stim's detector sampler seed for seed: 1,000,000 / 1,000,000 identical shots at both d = 7 and d = 11.
- **(b) SPLIT - FAIL at d = 11.** T1 = inf, D0 hard bits vs the phase-2 DEM pipeline (two-sample, pre-registered criterion |z| < 3):

  | d | shots/side | DEM coverage | trace T1=inf D0 coverage | diff | z | wrong windows | verdict |
  |---|---|---|---|---|---|---|---|
  | 7 | 1,000,000 | 92.390 +- 0.027% | 92.309 +- 0.027% | -0.081 pp | -2.18 | 20 vs 20 (z = 0) | PASS |
  | 11 | 300,000 | 70.646 +- 0.083% | 70.231 +- 0.084% | -0.415 pp | -3.52 | 0 vs 0 (z = 0) | **FAIL** |

- **Diagnosis (from existing data only; nothing re-run).** The trace pipeline's measured misread rate is 0.51249% (d = 11) / 0.51235% (d = 7) against the 0.5000% calibration target - a +2.5% relative excess that is ~27 sigma on the ~2.3e8 measurements behind the d = 11 number, and also visible in E0's T1 = inf Monte Carlo (err 0.512% / 0.513% vs the analytic 0.500%). A slightly-high misread rate forwards more windows, and the deficit grows with d exactly as seen (-0.08 pp at d = 7, -0.42 pp at d = 11). Wrong-window rates agree at both d. So the failure looks like a small calibration bias of the sampled trace library against its analytic target, not a structural decode error - but that is a diagnosis, not a demonstration.
- **Consequence - label policy.** Per the gate, numbers downstream of the pipeline are **UNVALIDATED PIPELINE** in the following specific sense: absolute coverage levels, and any comparison of a `[trace ...]` number against a `[syn ...]` (phase 1-3) or DEM number, carry an unquantified bias of order -0.4 pp at d = 11 (larger at d = 15). Comparisons *within* the trace pipeline - discriminator vs discriminator, R vs its own upstream, HR vs R, device vs SI1000 - are paired on identical true measurement records (same stim seeds across T1, discriminators, and predecoders), so the bias cancels to first order; those are the numbers the Q1-Q4 answers rest on.

## Answers to Q1-Q4 (vs docs/phase4_predictions.md)

Q1-Q4 are quoted from the phase-4 task brief; phase4.md itself was never committed to the repo (the wording below is recovered verbatim from the launch-session transcript).

### Q1. f_hard as an output of the physics, as a function of T1/T_RO

`[trace, E0, p = 1e-3, gu = 0]` Effective f_hard (misreads with conf <= 0.001) and the decay-limited share of misreads (D0 column; T_RO = 420 ns):

| T1 (us) | T1/T_RO | decay share of misreads | f_hard D0 | D1 | D2 | D3K8 |
|---|---|---|---|---|---|---|
| 20 | 48 | 0.99 | 0.756 | 0.775 | 0.038 | 0.000 |
| 50 | 119 | 0.40 | 0.225 | 0.257 | 0.034 | 0.012 |
| 100 | 238 | 0.20 | 0.111 | 0.129 | 0.033 | 0.032 |
| 200 | 476 | 0.10 | 0.060 | 0.071 | 0.032 | 0.040 |
| inf | - | 0.00 | 0.008 | 0.009 | 0.009 | 0.009 |

- For boxcar integration (D0), f_hard is a real, large output of the physics: phase 1-3's invented knob values (0.3-0.6) correspond to T1/T_RO between ~50 and ~120. **P1 confirmed** on every D0 point (0.756 vs ~0.75 predicted at T1 = 20; 0.225 vs 0.23; 0.111 vs 0.10-0.15; 0.060 vs 0.05-0.08; 0.008 vs 0.01). Decay share 0.399 at T1 = 50, p = 1e-3 (predicted 0.36-0.42); at p = 5e-4 it is 0.800, a hair above the predicted 0.71-0.79. The QEC-context X-ancilla decay share matches E0 within 0.01 (0.40 vs 0.40 at T1 = 50) `[trace T1=50, E2]`, and the fresh-frame control drops it to 0.09 (predicted 0.04-0.10).
- For trace-aware discriminators, f_hard is nearly flat in T1 at 0.01-0.04 (D2) - decay stops producing *confident* misreads. **P2 confirmed**: D0 0.225/0.545 (p = 1e-3 / 5e-4, predicted 0.20-0.26 / 0.48-0.58), D2 0.034/0.084 (0.02-0.07 / 0.04-0.10), D3K8 0.012/0.028 (0.01-0.06 / 0.03-0.08; the 0.028 is marginally below range). The structural bound (calibrated confidence implies f_hard <= ~0.2 at p = 1e-3) holds: D0 violates it (0.225), D2/D3K8 respect it, exactly as predicted.
- **P7 confirmed**: turning on thermal excitation (Gamma_up = 1/(5 ms), 1/(1 ms)) moves misread rate, decay share and f_hard by < 0.012 each `[trace T1=50, E0 gu points]`.

### Q2. Misread-rate and f_hard reduction vs boxcar, and the price

`[trace, E0, p = 1e-3]`
- **Raw misread rate (Q2a):** D2 cuts it vs D0 by 8.9% at T1 = 50 us (0.452% vs 0.496%; predicted ~10%) and by 41% at T1 = 20 us (0.301% vs 0.513%; predicted ~45%). D1 (matched filter) cuts 4.4% at T1 = 50; D3K8 only 3.0% at T1 = 50 but 37% at T1 = 20. On the device library D2 cuts 7.4% (1.106% vs 1.194%) `[device, E0]`.
- **Effective f_hard (Q2b):** D0 0.225 -> D2 0.034 (6.6x) -> D3K8 0.012 (19x) at T1 = 50 us; at T1 = 20 us, D0 0.756 -> D3K8 0.000.
- **The price of calibration (predicted, confirmed):** the veto's pass rate on *correct* readouts rises from 0.067 (D0) to 0.286 (D2) and 0.487 (D3K8) at T1 = 50, p = 1e-3 (predicted ~0.07 / ~0.29 / ~0.45). An honest confidence cannot rule out an early decay, so a calibrated discriminator is necessarily more permissive - this is what later shows up as non-misread rescues and the 2 new wrong windows in E3.
- **Heralds:** in QEC context at d = 11, T1 = 50 `[trace T1=50, E2]`, herald precision for "this readout is misread" is 0.17 (D2) and 0.26 (D3K8) - under P4's predicted 0.3 - with transition precision 0.48/0.47 and recall-on-decay-misreads 0.10/0.00 (E0): the herald fires mostly on late, correctly-read decays, as predicted.

### Q3. How much of stage R's coverage gain does that recover, with wrong windows unchanged?

Best trace discriminator per the pre-registered rule (highest R(0.001) coverage at d = 11, p = 1e-3, T1 = 50, safety side-condition met, no 0.1-pp tie): **D3K8** (77.47% vs D2's 76.94%; new wrong 0 for both).

`[trace, E2, p = 1e-3, T1 = 50]` R's gain over D0-upstream on identical shots:

| d | gain D0 | gain D3K8 (best) | gain D0 at T1=inf | recovery (D3K8) | misread-oracle ceiling (D0) |
|---|---|---|---|---|---|
| 7 | +0.71 pp | +1.57 pp | +1.00 pp | 2.98 | - |
| 11 | +3.06 pp | +6.67 pp | +4.24 pp | 3.05 | - |
| 15 | +5.05 pp | +11.64 pp | +7.10 pp | 3.21 | 48.33% |

- D0-upstream coverage at d = 15 is 39.59% (predicted 39.7 +- 1.5, same as phase 3's DEM value) - but see the validation gate: the absolute level is UNVALIDATED PIPELINE; the gains are paired.
- **P3 outcome: ranges for D0 confirmed, best-trace gain exceeds the prediction.** Predicted best gain +5 to +9 pp at d = 15, T1 = 50; measured +10.39 (D2) and +11.64 (D3K8). The pre-registered recovery fraction (gain_best - gain_D0)/(gain_D0,inf - gain_D0) is **3.2** - not merely >= 0.5 ("possibly above 1"): the trace discriminator does not just recover the decay-limited loss, it beats the T1 = inf D0 baseline, because it both removes ~9% of misreads upstream and passes 7x more correct readouts through the veto. At T1 = 20, D2's *upstream alone* beats D0 upstream by +6.1 pp at d = 11 (predicted >= 2 pp).
- **Against the oracle ceiling** (upstream coverage if an oracle un-flipped up to 3 *true misreads* per forwarded window, correct class only): at d = 15, T1 = 50, R+D0 (44.64%) sits 3.7 pp below the D0 ceiling (48.33%), while R+D3K8 (51.24%) *exceeds* its own ceiling (48.76%). That is not a contradiction: the ceiling bounds misread-driven rescue only, and with the permissive calibrated veto ~37% of D3K8-R's rescues fire on residuals not caused by a true misread (rescue true fraction 0.629 vs 0.880 for D0-R) yet still resolve the window. The same mechanism is why safety needed E3.
- **"Wrong windows unchanged" holds at d >= 11 but not exactly at d = 7:** at d = 11 and 15 (100k-300k shots) every configuration has 0 wrong windows; at d = 7 (1M shots) D2-R/D3K8-R add 5-6 wrong windows vs their own upstream at T1 = 20-50 (e.g. 12 -> 18), where D0-R adds 0. See E3 for the at-scale answer.
- **Rescue true fraction:** D0-R 0.880 (predicted ~0.85); D2-R 0.696, D3K8-R 0.629 (predicted 0.65-0.80; D3K8 marginally below).

**Safety at scale (E3, d = 11, p = 1e-3, T1 = 50, 19.28M shots - cap-stopped at 96% of plan):** new wrong windows vs own upstream: D0-R 0, D1-R 0, D2-R 2, D3K8-R 2 (predicted D0 0-2, trace 0-5). The 2-count excess is 2-vs-0 discordant pairs (rate 1.0e-7/shot, 95% upper bound 3.8e-7/shot) - **not a resolved excess** under the pre-registered rule (McNemar p ~ 0.5). Upstream-with-D2-hard-bits makes no more wrong windows than D0 upstream (1 vs 1). HR adds nothing beyond R. **P5 confirmed.**

**Headline decision rule: SUPPORTED at T1 = 50 us (and at 20 and 100 us), p = 1e-3, d = 15.** The best trace discriminator's R gain exceeds D0's by +6.59 pp (resolved; paired McNemar z ~ 90 on the underlying coverages), which is 321% >= 50% of the D0 decay loss (2.05 pp), and E3 shows no resolved new-wrong-window excess. At p = 5e-4 the recovery formula degenerates at T1 = 20 (the infeasible-calibration point has *more* rescue headroom than T1 = inf, so the denominator flips sign); at T1 = 50-100 recovery is 1.9-2.3. All of this is within-pipeline and unaffected by the validation caveat to first order.

**P4 (HeraldRescue) confirmed - HR does NOT beat R.** HR - R = +0.00 pp at every d = 15 point (and <= +0.02 pp everywhere else); in E3 HR's counts equal R's exactly. The predicted mechanism (herald fires on late decays D2 already reads correctly; confidence already flags the ambiguous early ones) matches the measured herald recall-on-decay-misreads of 0.10/0.00. The herald is not worth its wire.

### Q4. Cost per sample and data rates (E5, analytic - input to the SFQ argument, not a costing)

- **D3K8 (cusum), the best QEC performer, is nearly free:** 1 add/sample, 1.39 amortized ops/sample, 243 state bits/qubit, latency 110 samples vs boxcar's 106. The exact HMM path-sum (D2) costs ~107 MACs/sample and 2889 state bits - about 80x D3K8 - for *less* coverage at d = 15 (and its 2-state approximation D2f still needs 16 ops/sample). The accuracy ranking and the cost ranking are inverted, which is the practical headline.
- **Raw traces cannot leave the fridge:** at 1000 qubits, raw 12-bit traces peak at 3.0 Tb/s, 1260x the 500 Mb/s syndrome rate (8-bit: 2.0 Tb/s). In-fridge discrimination with a 6-bit soft output is 3.0 Gb/s - 6x the syndrome rate. The discriminator must live next to the ADC; D3K8's budget fits that constraint, D2's does not.

### Device-calibrated point (E4) `[device]` (SI1000 circuit noise at p = 1e-3; readout 1.2%, T1 = 23 us, s/sigma = 0.250)

- Upstream D0 coverage falls to 85.48% at d = 7 and 51.95% at d = 11, i.e. -6.96 pp and -18.85 pp vs the SI1000 T1 = 50 point. **P6's direction confirmed, magnitude under-predicted ~2x** (predicted -3 / -10 pp).
- The best trace discriminator recovers +2.46 pp of upstream coverage at d = 11 (D2, 54.41%; predicted 1-3 pp) and R's gain is much larger than at the SI1000 point (+13.24 pp D2-R at d = 11 vs +6.14 pp at T1 = 50), as predicted - more misreads, more to rescue.
- **Safety caveat at small d:** on the device library at d = 7 (1M shots), D2-R adds 23 and D3K8-R adds 24 new wrong windows vs their own upstreams (D0-R adds 8, D1-R 3); at d = 11, 300k shots, all zero. With device-grade (1.2%) readout the permissive veto's wrong-rescue cost is no longer negligible at small distance; a per-device re-tune of the rescue threshold t would be needed before using R below d ~ 9. This conclusion rests on one 1M-shot point and is not covered by a pre-registered prediction.

### Prediction scorecard

P1 confirmed (decay share at p = 5e-4 marginally above range). P2 confirmed (D3K8 at 5e-4 marginally below). P3: D0 ranges confirmed; best-trace gain *exceeded* the predicted range and recovery landed at ~3x, not ~1x. P4 confirmed in both outcome and mechanism. P5 confirmed. P6 direction confirmed, coverage-drop magnitude under-predicted ~2x. P7 confirmed. The one failed gate is E1(b) at d = 11 (above); no Q1-Q4 conclusion rests on a pending or failed *experiment*, but every absolute coverage level inherits the UNVALIDATED PIPELINE caveat.

<!-- PHASE4 START -->
# Phase 4 (branch `trace-readout`): time-resolved readout

**All experiments present.** Generated by summarize_phase4.py. The hand-written assessment against docs/phase4_predictions.md is in the 'Phase 4 assessment' section above (kept outside these markers).

Labels: `[trace T1=x, Dk]` trace-model results, `[device]` E4, `[syn f=x]` phase 1-3 numbers. Pre-registration: docs/phase4_predictions.md (committed before launch). Model: src/trace_readout.py, src/discriminators.py, src/measurement_pipeline.py, src/predecoders_trace.py.

## Pre-registered predictions vs measured (auto-generated)

| prediction | predicted | measured |
|---|---|---|
| P1 decay share D0, T1=50, p=1e-3 | 0.36-0.42 | 0.399 |
| P1 decay share D0, T1=50, p=5e-4 | 0.71-0.79 | 0.800 |
| P2 f_hard D0, T1=50, p=1e-3 / 5e-4 | 0.20-0.26 / 0.48-0.58 | 0.225 / 0.545 |
| P2 f_hard D2, T1=50, p=1e-3 / 5e-4 | 0.02-0.07 / 0.04-0.10 | 0.034 / 0.084 |
| P2 f_hard D3K8, T1=50, p=1e-3 / 5e-4 | 0.01-0.06 / 0.03-0.08 | 0.012 / 0.028 |
| P3 D0 upstream coverage d=15 p=1e-3 T1=50 | 39.7 +- 1.5 | 39.59% |
| P3 R gain D0, T1=50 | +3.5 to +6.5 pp | +5.05 pp |
| P3 R gain best trace (D1/D2/D3K8), T1=50 | +5 to +9 pp | +5.50 / +10.39 / +11.64 pp |
| P4 HR - R coverage (D2, D3K8), d=15 T1=50 | < 0.3 pp | +0.00 / +0.00 pp |
| P3 R gain D0, T1=inf | +4.5 to +8.5 pp | +7.10 pp |
| P5 new wrong windows (R / HR) at d=11, E3 | D0-R 0-2; trace R 0-5 | D0 0/0; D1 0/0; D2 2/2; D3K8 2/2 |

## E0. Discriminator characterization

Calibration (boxcar, threshold 0, state-averaged error = 5p unless infeasible):

| point | T1/T_RO | s/sigma | feasible | P(err\|0) | P(err\|1) | decay floor | library vs direct max\|z\| |
|---|---|---|---|---|---|---|---|
| device | 55 | 0.250 | True | 0.777% | 1.623% | 0.430% | 1.80 |
| p=0.0005_T1=100_gu=0 | 238 | 0.306 | True | 0.151% | 0.349% | 0.099% | 1.69 |
| p=0.0005_T1=200_gu=0 | 476 | 0.297 | True | 0.201% | 0.299% | 0.050% | 1.30 |
| p=0.0005_T1=20_gu=0 | 48 | 0.290 | False | 0.250% | 1.233% | 0.494% | 2.16 |
| p=0.0005_T1=50_gu=0 | 119 | 0.339 | True | 0.052% | 0.448% | 0.198% | 2.59 |
| p=0.0005_T1=None_gu=0 | inf | 0.290 | True | 0.250% | 0.250% | 0.000% | 2.10 |
| p=0.001_T1=100_gu=0 | 238 | 0.274 | True | 0.402% | 0.598% | 0.099% | 2.17 |
| p=0.001_T1=200_gu=0 | 476 | 0.270 | True | 0.451% | 0.549% | 0.050% | 2.01 |
| p=0.001_T1=20_gu=0 | 48 | 0.396 | True | 0.006% | 0.994% | 0.494% | 1.37 |
| p=0.001_T1=50_gu=0.0002 | 119 | 0.284 | True | 0.305% | 0.695% | 0.200% | 1.05 |
| p=0.001_T1=50_gu=0.001 | 119 | 0.285 | True | 0.313% | 0.687% | 0.208% | 0.87 |
| p=0.001_T1=50_gu=0 | 119 | 0.283 | True | 0.303% | 0.697% | 0.198% | 1.45 |
| p=0.001_T1=None_gu=0 | inf | 0.266 | True | 0.500% | 0.500% | 0.000% | 1.01 |

Per discriminator (`[trace T1=x, Dk]`; t = 0.001; 'pass|correct' = P(conf > t | correct readout), the veto's false-pass rate):

| point | disc | err\|0 | err\|1 | misread | decay share | f_hard eff | f_hard (decay / noise) | pass\|correct | sum conf / misreads | herald prec / rec (transition) | herald rec on decay misreads |
|---|---|---|---|---|---|---|---|---|---|---|---|
| device | D0 | 0.764% | 1.623% | 1.194% | 0.36 | 0.168 | 0.45 / 0.01 | 0.155 | 0.68 | - / 0.00 | 0.00 |
| device | D0L | 0.797% | 1.591% | 1.194% | 0.36 | 0.002 | 0.00 / 0.00 | 0.588 | 1.01 | - / 0.00 | 0.00 |
| device | D1 | 0.707% | 1.588% | 1.148% | 0.39 | 0.192 | 0.48 / 0.01 | 0.144 | 0.65 | - / 0.00 | 0.00 |
| device | D2 | 0.788% | 1.424% | 1.106% | 0.34 | 0.006 | 0.01 / 0.00 | 0.526 | 1.00 | 0.59 / 0.15 | 0.04 |
| device | D2f | 0.791% | 1.423% | 1.107% | 0.34 | 0.003 | 0.00 / 0.00 | 0.574 | 1.04 | 0.58 / 0.15 | 0.03 |
| device | D3K4 | 0.821% | 1.516% | 1.169% | 0.34 | 0.002 | 0.00 / 0.00 | 0.589 | 1.01 | 0.53 / 0.12 | 0.00 |
| device | D3K8 | 0.806% | 1.471% | 1.139% | 0.34 | 0.002 | 0.00 / 0.00 | 0.590 | 1.02 | 0.55 / 0.13 | 0.00 |
| p=0.0005_T1=100_gu=0 | D0 | 0.156% | 0.343% | 0.250% | 0.39 | 0.241 | 0.60 / 0.01 | 0.035 | 0.64 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D0L | 0.156% | 0.343% | 0.250% | 0.39 | 0.061 | 0.15 / 0.01 | 0.272 | 1.04 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D1 | 0.139% | 0.333% | 0.236% | 0.43 | 0.273 | 0.62 / 0.01 | 0.031 | 0.60 | - / 0.00 | 0.00 |
| p=0.0005_T1=100_gu=0 | D2 | 0.154% | 0.292% | 0.223% | 0.37 | 0.071 | 0.18 / 0.01 | 0.140 | 1.00 | 0.39 / 0.31 | 0.17 |
| p=0.0005_T1=100_gu=0 | D2f | 0.154% | 0.292% | 0.223% | 0.37 | 0.059 | 0.15 / 0.01 | 0.171 | 1.05 | 0.39 / 0.30 | 0.16 |
| p=0.0005_T1=100_gu=0 | D3K4 | 0.243% | 0.289% | 0.266% | 0.28 | 0.054 | 0.18 / 0.01 | 0.308 | 1.05 | 0.35 / 0.26 | 0.00 |
| p=0.0005_T1=100_gu=0 | D3K8 | 0.235% | 0.275% | 0.255% | 0.28 | 0.056 | 0.18 / 0.01 | 0.304 | 1.05 | 0.37 / 0.28 | 0.00 |
| p=0.0005_T1=200_gu=0 | D0 | 0.198% | 0.303% | 0.250% | 0.21 | 0.132 | 0.59 / 0.01 | 0.045 | 0.81 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D0L | 0.198% | 0.303% | 0.250% | 0.21 | 0.063 | 0.28 / 0.00 | 0.158 | 1.02 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D1 | 0.176% | 0.281% | 0.228% | 0.23 | 0.154 | 0.62 / 0.01 | 0.040 | 0.79 | - / 0.00 | 0.00 |
| p=0.0005_T1=200_gu=0 | D2 | 0.183% | 0.268% | 0.225% | 0.21 | 0.062 | 0.26 / 0.01 | 0.094 | 1.00 | 0.23 / 0.26 | 0.18 |
| p=0.0005_T1=200_gu=0 | D2f | 0.183% | 0.268% | 0.225% | 0.21 | 0.058 | 0.25 / 0.01 | 0.104 | 1.02 | 0.23 / 0.26 | 0.18 |
| p=0.0005_T1=200_gu=0 | D3K4 | 0.281% | 0.266% | 0.273% | 0.15 | 0.068 | 0.42 / 0.00 | 0.151 | 1.02 | 0.19 / 0.22 | 0.00 |
| p=0.0005_T1=200_gu=0 | D3K8 | 0.272% | 0.256% | 0.264% | 0.16 | 0.071 | 0.43 / 0.00 | 0.143 | 1.03 | 0.20 / 0.23 | 0.00 |
| p=0.0005_T1=20_gu=0 | D0 | 0.247% | 1.249% | 0.748% | 0.67 | 0.387 | 0.57 / 0.01 | 0.057 | 0.39 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D0L | 0.338% | 1.142% | 0.740% | 0.65 | 0.004 | 0.00 / 0.01 | 0.524 | 1.00 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D1 | 0.224% | 1.254% | 0.739% | 0.70 | 0.425 | 0.60 / 0.01 | 0.052 | 0.36 | - / 0.00 | 0.00 |
| p=0.0005_T1=20_gu=0 | D2 | 0.309% | 0.969% | 0.639% | 0.60 | 0.010 | 0.01 / 0.00 | 0.467 | 1.00 | 0.73 / 0.25 | 0.02 |
| p=0.0005_T1=20_gu=0 | D2f | 0.313% | 0.971% | 0.642% | 0.60 | 0.002 | 0.00 / 0.00 | 0.528 | 1.07 | 0.73 / 0.25 | 0.02 |
| p=0.0005_T1=20_gu=0 | D3K4 | 0.321% | 1.052% | 0.686% | 0.60 | 0.002 | 0.00 / 0.00 | 0.534 | 1.01 | 0.70 / 0.21 | 0.00 |
| p=0.0005_T1=20_gu=0 | D3K8 | 0.319% | 1.017% | 0.668% | 0.60 | 0.001 | 0.00 / 0.00 | 0.533 | 1.00 | 0.71 / 0.23 | 0.00 |
| p=0.0005_T1=50_gu=0 | D0 | 0.052% | 0.438% | 0.245% | 0.80 | 0.545 | 0.68 / 0.01 | 0.013 | 0.26 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D0L | 0.052% | 0.438% | 0.245% | 0.80 | 0.041 | 0.05 / 0.01 | 0.381 | 1.06 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D1 | 0.047% | 0.447% | 0.247% | 0.82 | 0.578 | 0.70 / 0.02 | 0.011 | 0.23 | - / 0.00 | 0.00 |
| p=0.0005_T1=50_gu=0 | D2 | 0.083% | 0.322% | 0.202% | 0.70 | 0.084 | 0.12 / 0.00 | 0.203 | 0.99 | 0.61 / 0.38 | 0.13 |
| p=0.0005_T1=50_gu=0 | D2f | 0.082% | 0.321% | 0.202% | 0.70 | 0.050 | 0.07 / 0.00 | 0.287 | 1.09 | 0.61 / 0.37 | 0.12 |
| p=0.0005_T1=50_gu=0 | D3K4 | 0.154% | 0.313% | 0.234% | 0.58 | 0.031 | 0.05 / 0.00 | 0.417 | 1.04 | 0.58 / 0.33 | 0.00 |
| p=0.0005_T1=50_gu=0 | D3K8 | 0.146% | 0.304% | 0.225% | 0.59 | 0.028 | 0.04 / 0.00 | 0.438 | 1.03 | 0.60 / 0.35 | 0.00 |
| p=0.0005_T1=None_gu=0 | D0 | 0.255% | 0.250% | 0.252% | 0.00 | 0.009 | 0.00 / 0.01 | 0.055 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D0L | 0.257% | 0.248% | 0.253% | 0.00 | 0.008 | 0.00 / 0.01 | 0.056 | 1.01 | - / - | - |
| p=0.0005_T1=None_gu=0 | D1 | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D2 | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | - / - | - |
| p=0.0005_T1=None_gu=0 | D2f | 0.227% | 0.227% | 0.227% | 0.00 | 0.009 | 0.00 / 0.01 | 0.050 | 0.99 | 0.00 / - | - |
| p=0.0005_T1=None_gu=0 | D3K4 | 0.343% | 0.234% | 0.289% | 0.00 | 0.008 | 0.00 / 0.01 | 0.053 | 0.99 | 0.00 / - | - |
| p=0.0005_T1=None_gu=0 | D3K8 | 0.333% | 0.227% | 0.280% | 0.00 | 0.009 | 0.00 / 0.01 | 0.053 | 1.00 | 0.00 / - | - |
| p=0.001_T1=100_gu=0 | D0 | 0.407% | 0.591% | 0.499% | 0.20 | 0.111 | 0.51 / 0.01 | 0.086 | 0.82 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D0L | 0.407% | 0.591% | 0.499% | 0.20 | 0.029 | 0.13 / 0.00 | 0.328 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D1 | 0.371% | 0.560% | 0.466% | 0.22 | 0.129 | 0.54 / 0.01 | 0.079 | 0.80 | - / 0.00 | 0.00 |
| p=0.001_T1=100_gu=0 | D2 | 0.389% | 0.531% | 0.460% | 0.20 | 0.033 | 0.14 / 0.01 | 0.197 | 1.00 | 0.31 / 0.21 | 0.14 |
| p=0.001_T1=100_gu=0 | D2f | 0.389% | 0.530% | 0.459% | 0.20 | 0.027 | 0.11 / 0.01 | 0.232 | 1.03 | 0.30 / 0.20 | 0.13 |
| p=0.001_T1=100_gu=0 | D3K4 | 0.488% | 0.536% | 0.512% | 0.17 | 0.027 | 0.14 / 0.00 | 0.345 | 1.02 | 0.26 / 0.17 | 0.00 |
| p=0.001_T1=100_gu=0 | D3K8 | 0.473% | 0.523% | 0.498% | 0.17 | 0.032 | 0.17 / 0.00 | 0.333 | 1.02 | 0.27 / 0.18 | 0.00 |
| p=0.001_T1=200_gu=0 | D0 | 0.458% | 0.560% | 0.509% | 0.10 | 0.060 | 0.53 / 0.01 | 0.095 | 0.90 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D0L | 0.458% | 0.560% | 0.509% | 0.10 | 0.041 | 0.34 / 0.01 | 0.168 | 1.00 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D1 | 0.412% | 0.519% | 0.465% | 0.11 | 0.071 | 0.57 / 0.01 | 0.087 | 0.90 | - / 0.00 | 0.00 |
| p=0.001_T1=200_gu=0 | D2 | 0.420% | 0.508% | 0.464% | 0.10 | 0.032 | 0.25 / 0.01 | 0.145 | 1.00 | 0.17 / 0.21 | 0.15 |
| p=0.001_T1=200_gu=0 | D2f | 0.420% | 0.509% | 0.464% | 0.10 | 0.030 | 0.24 / 0.01 | 0.156 | 1.01 | 0.17 / 0.21 | 0.15 |
| p=0.001_T1=200_gu=0 | D3K4 | 0.540% | 0.522% | 0.531% | 0.08 | 0.038 | 0.40 / 0.01 | 0.177 | 0.99 | 0.13 / 0.16 | 0.00 |
| p=0.001_T1=200_gu=0 | D3K8 | 0.519% | 0.508% | 0.513% | 0.08 | 0.040 | 0.43 / 0.01 | 0.169 | 1.00 | 0.15 / 0.18 | 0.00 |
| p=0.001_T1=20_gu=0 | D0 | 0.006% | 1.020% | 0.513% | 0.99 | 0.756 | 0.77 / 0.01 | 0.003 | 0.06 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D0L | 0.054% | 0.861% | 0.457% | 0.94 | 0.008 | 0.01 / 0.00 | 0.478 | 0.99 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D1 | 0.005% | 1.052% | 0.528% | 0.99 | 0.775 | 0.78 / 0.00 | 0.002 | 0.05 | - / 0.00 | 0.00 |
| p=0.001_T1=20_gu=0 | D2 | 0.067% | 0.535% | 0.301% | 0.88 | 0.038 | 0.04 / 0.00 | 0.352 | 0.99 | 0.85 / 0.51 | 0.06 |
| p=0.001_T1=20_gu=0 | D2f | 0.069% | 0.537% | 0.303% | 0.88 | 0.002 | 0.00 / 0.00 | 0.487 | 1.13 | 0.85 / 0.51 | 0.05 |
| p=0.001_T1=20_gu=0 | D3K4 | 0.125% | 0.556% | 0.341% | 0.81 | 0.004 | 0.01 / 0.00 | 0.495 | 1.00 | 0.83 / 0.46 | 0.00 |
| p=0.001_T1=20_gu=0 | D3K8 | 0.102% | 0.547% | 0.324% | 0.83 | 0.000 | 0.00 / 0.00 | 0.506 | 0.99 | 0.84 / 0.48 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D0 | 0.296% | 0.692% | 0.494% | 0.41 | 0.236 | 0.57 / 0.01 | 0.066 | 0.64 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D0L | 0.296% | 0.692% | 0.494% | 0.41 | 0.017 | 0.04 / 0.00 | 0.462 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D1 | 0.266% | 0.671% | 0.469% | 0.44 | 0.267 | 0.59 / 0.01 | 0.060 | 0.61 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D2 | 0.301% | 0.593% | 0.447% | 0.39 | 0.037 | 0.09 / 0.01 | 0.287 | 1.01 | 0.49 / 0.23 | 0.09 |
| p=0.001_T1=50_gu=0.0002 | D2f | 0.302% | 0.593% | 0.447% | 0.39 | 0.022 | 0.05 / 0.00 | 0.376 | 1.06 | 0.49 / 0.23 | 0.09 |
| p=0.001_T1=50_gu=0.0002 | D3K4 | 0.325% | 0.669% | 0.497% | 0.36 | 0.019 | 0.05 / 0.00 | 0.472 | 1.03 | 0.39 / 0.15 | 0.00 |
| p=0.001_T1=50_gu=0.0002 | D3K8 | 0.315% | 0.653% | 0.484% | 0.36 | 0.015 | 0.04 / 0.00 | 0.487 | 1.03 | 0.41 / 0.16 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D0 | 0.314% | 0.700% | 0.507% | 0.41 | 0.233 | 0.55 / 0.01 | 0.064 | 0.62 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D0L | 0.314% | 0.700% | 0.507% | 0.41 | 0.025 | 0.06 / 0.00 | 0.458 | 1.00 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D1 | 0.283% | 0.680% | 0.482% | 0.44 | 0.269 | 0.59 / 0.01 | 0.059 | 0.59 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D2 | 0.316% | 0.601% | 0.459% | 0.39 | 0.045 | 0.11 / 0.00 | 0.293 | 0.99 | 0.51 / 0.22 | 0.09 |
| p=0.001_T1=50_gu=0.001 | D2f | 0.317% | 0.600% | 0.459% | 0.39 | 0.028 | 0.06 / 0.00 | 0.383 | 1.04 | 0.50 / 0.22 | 0.08 |
| p=0.001_T1=50_gu=0.001 | D3K4 | 0.339% | 0.679% | 0.509% | 0.36 | 0.025 | 0.06 / 0.00 | 0.479 | 1.00 | 0.42 / 0.15 | 0.00 |
| p=0.001_T1=50_gu=0.001 | D3K8 | 0.331% | 0.662% | 0.497% | 0.36 | 0.023 | 0.06 / 0.00 | 0.487 | 1.00 | 0.44 / 0.17 | 0.00 |
| p=0.001_T1=50_gu=0 | D0 | 0.304% | 0.689% | 0.496% | 0.40 | 0.225 | 0.55 / 0.01 | 0.067 | 0.65 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D0L | 0.304% | 0.689% | 0.496% | 0.40 | 0.015 | 0.03 / 0.00 | 0.454 | 1.02 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D1 | 0.276% | 0.672% | 0.474% | 0.43 | 0.257 | 0.59 / 0.01 | 0.061 | 0.61 | - / 0.00 | 0.00 |
| p=0.001_T1=50_gu=0 | D2 | 0.310% | 0.595% | 0.452% | 0.38 | 0.034 | 0.08 / 0.01 | 0.286 | 1.00 | 0.48 / 0.23 | 0.10 |
| p=0.001_T1=50_gu=0 | D2f | 0.310% | 0.596% | 0.453% | 0.38 | 0.020 | 0.04 / 0.01 | 0.375 | 1.05 | 0.49 / 0.23 | 0.10 |
| p=0.001_T1=50_gu=0 | D3K4 | 0.381% | 0.606% | 0.493% | 0.33 | 0.014 | 0.04 / 0.00 | 0.475 | 1.03 | 0.45 / 0.20 | 0.00 |
| p=0.001_T1=50_gu=0 | D3K8 | 0.371% | 0.591% | 0.481% | 0.34 | 0.012 | 0.03 / 0.00 | 0.487 | 1.02 | 0.47 / 0.21 | 0.00 |
| p=0.001_T1=None_gu=0 | D0 | 0.512% | 0.513% | 0.513% | 0.00 | 0.008 | 0.00 / 0.01 | 0.104 | 0.98 | - / - | - |
| p=0.001_T1=None_gu=0 | D0L | 0.512% | 0.513% | 0.513% | 0.00 | 0.008 | 0.00 / 0.01 | 0.104 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D1 | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D2 | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | - / - | - |
| p=0.001_T1=None_gu=0 | D2f | 0.468% | 0.460% | 0.464% | 0.00 | 0.009 | 0.00 / 0.01 | 0.095 | 0.99 | 0.00 / - | - |
| p=0.001_T1=None_gu=0 | D3K4 | 0.574% | 0.477% | 0.525% | 0.00 | 0.007 | 0.00 / 0.01 | 0.105 | 1.00 | 0.00 / - | - |
| p=0.001_T1=None_gu=0 | D3K8 | 0.565% | 0.462% | 0.514% | 0.00 | 0.009 | 0.00 / 0.01 | 0.093 | 1.00 | 0.00 / - | - |

Plots: `artifacts/phase4/plots/e0_fhard_vs_T1.png`, `artifacts/phase4/plots/e0_calibration_p1e-3_T1_50.png`.

## E1. Pipeline validation

- (b) d=11, 300,000 shots: upstream coverage DEM 70.646% vs trace T1=inf D0 70.231% (z = -3.52); wrong windows 0 vs 0 (z = 0.00) -> **FAIL**. For information, R(0.001): 76.80% `[syn f=0]` vs 74.50% `[trace T1=inf, D0]`.
- (b) d=7, 1,000,000 shots: upstream coverage DEM 92.390% vs trace T1=inf D0 92.309% (z = -2.18); wrong windows 20 vs 20 (z = 0.00) -> **PASS**. For information, R(0.001): 93.83% `[syn f=0]` vs 93.29% `[trace T1=inf, D0]`.
- (a) d=11: 1,000,000 / 1,000,000 shots have identical detectors and observable -> **PASS**
- (a) d=7: 1,000,000 / 1,000,000 shots have identical detectors and observable -> **PASS**

## E2. Coverage and safety `[trace T1=x, Dk]`

| point | disc | cov up | cov R | cov HR | R gain vs D0 up (pp, McNemar z) | wrong up / R / HR | new wrong R / HR (vs own up) | rescues/window R | R true frac | HR true frac | x misread | decay share | f_hard eff | pass\|correct | oracle ceiling |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| d=7 p=0.001 T1=20 (1000000 shots) | D0 | 92.11% | 92.30% | 92.30% | +0.19 (43.6) | 23 / 23 / 23 | 0 / 0 | 0.0020 | 0.982 | 0.982 | 0.512% | 0.99 | 0.755 | 0.003 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D1 | 91.96% | 92.14% | 92.14% | +0.03 (4.9) | 24 / 24 / 24 | 0 / 0 | 0.0019 | 0.984 | 0.984 | 0.528% | 0.99 | 0.775 | 0.002 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D2 | 93.96% | 94.91% | 94.91% | +2.80 (155.4) | 12 / 18 / 18 | 6 / 6 | 0.0099 | 0.584 | 0.582 | 0.301% | 0.88 | 0.038 | 0.352 | - |
| d=7 p=0.001 T1=20 (1000000 shots) | D3K8 | 93.78% | 94.97% | 94.98% | +2.87 (153.2) | 12 / 18 / 18 | 6 / 6 | 0.0125 | 0.547 | 0.546 | 0.324% | 0.83 | 0.000 | 0.506 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D0 | 92.44% | 93.15% | 93.15% | +0.71 (84.1) | 28 / 28 / 28 | 0 / 0 | 0.0075 | 0.881 | 0.881 | 0.495% | 0.40 | 0.224 | 0.067 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D1 | 92.63% | 93.27% | 93.27% | +0.83 (67.2) | 32 / 32 / 32 | 0 / 0 | 0.0068 | 0.878 | 0.878 | 0.473% | 0.43 | 0.257 | 0.061 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D2 | 92.82% | 93.94% | 93.94% | +1.49 (101.0) | 28 / 33 / 33 | 5 / 5 | 0.0118 | 0.698 | 0.698 | 0.451% | 0.38 | 0.034 | 0.286 | - |
| d=7 p=0.001 T1=50 (1000000 shots) | D3K8 | 92.59% | 94.02% | 94.02% | +1.57 (98.1) | 27 / 32 / 32 | 5 / 5 | 0.0151 | 0.628 | 0.628 | 0.480% | 0.34 | 0.012 | 0.487 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D0 | 92.40% | 93.25% | 93.25% | +0.85 (92.2) | 19 / 20 / 20 | 1 / 1 | 0.0090 | 0.869 | 0.869 | 0.500% | 0.20 | 0.111 | 0.086 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D1 | 92.69% | 93.45% | 93.45% | +1.04 (77.0) | 18 / 19 / 19 | 1 / 1 | 0.0081 | 0.872 | 0.872 | 0.467% | 0.22 | 0.129 | 0.078 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D2 | 92.74% | 93.74% | 93.74% | +1.33 (91.6) | 18 / 19 / 19 | 1 / 1 | 0.0106 | 0.763 | 0.763 | 0.462% | 0.20 | 0.033 | 0.197 | - |
| d=7 p=0.001 T1=100 (1000000 shots) | D3K8 | 92.42% | 93.68% | 93.68% | +1.27 (81.3) | 19 / 21 / 21 | 2 / 2 | 0.0134 | 0.686 | 0.686 | 0.500% | 0.17 | 0.031 | 0.333 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D0 | 92.28% | 93.28% | 93.28% | +1.00 (99.9) | 29 / 31 / 31 | 2 / 2 | 0.0106 | 0.868 | 0.868 | 0.512% | 0.00 | 0.008 | 0.104 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D1 | 92.68% | 93.58% | 93.58% | +1.29 (88.4) | 20 / 23 / 23 | 3 / 3 | 0.0095 | 0.869 | 0.869 | 0.464% | 0.00 | 0.009 | 0.095 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D2 | 92.68% | 93.58% | 93.58% | +1.29 (88.4) | 20 / 23 / 23 | 3 / 3 | 0.0095 | 0.869 | 0.869 | 0.464% | 0.00 | 0.009 | 0.095 | - |
| d=7 p=0.001 T1=inf (1000000 shots) | D3K8 | 92.25% | 93.24% | 93.24% | +0.96 (64.8) | 25 / 28 / 28 | 3 / 3 | 0.0105 | 0.883 | 0.883 | 0.514% | 0.00 | 0.009 | 0.093 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D0 | 69.57% | 70.35% | 70.35% | +0.78 (48.4) | 0 / 0 / 0 | 0 / 0 | 0.0110 | 0.985 | 0.985 | 0.512% | 0.99 | 0.756 | 0.003 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D1 | 69.14% | 69.87% | 69.87% | +0.29 (14.5) | 0 / 0 / 0 | 0 / 0 | 0.0104 | 0.985 | 0.985 | 0.528% | 0.99 | 0.776 | 0.002 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D2 | 75.69% | 80.00% | 80.01% | +10.42 (167.3) | 0 / 0 / 0 | 0 / 0 | 0.0546 | 0.588 | 0.587 | 0.301% | 0.88 | 0.039 | 0.352 | - |
| d=11 p=0.001 T1=20 (300000 shots) | D3K8 | 75.08% | 80.47% | 80.48% | +10.90 (167.5) | 0 / 0 / 0 | 0 / 0 | 0.0682 | 0.554 | 0.554 | 0.324% | 0.83 | 0.000 | 0.506 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D0 | 70.80% | 73.86% | 73.86% | +3.06 (95.8) | 0 / 0 / 0 | 0 / 0 | 0.0415 | 0.877 | 0.877 | 0.496% | 0.40 | 0.225 | 0.067 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D1 | 71.40% | 74.18% | 74.18% | +3.39 (80.7) | 0 / 0 / 0 | 0 / 0 | 0.0378 | 0.876 | 0.876 | 0.474% | 0.43 | 0.258 | 0.061 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D2 | 72.06% | 76.94% | 76.94% | +6.14 (118.9) | 0 / 0 / 0 | 0 / 0 | 0.0643 | 0.702 | 0.702 | 0.452% | 0.38 | 0.035 | 0.286 | - |
| d=11 p=0.001 T1=50 (300000 shots) | D3K8 | 71.29% | 77.47% | 77.47% | +6.67 (119.0) | 0 / 0 / 0 | 0 / 0 | 0.0815 | 0.631 | 0.631 | 0.480% | 0.34 | 0.012 | 0.487 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D0 | 70.87% | 74.45% | 74.45% | +3.58 (103.6) | 0 / 0 / 0 | 0 / 0 | 0.0485 | 0.868 | 0.868 | 0.499% | 0.20 | 0.111 | 0.086 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D1 | 71.81% | 75.03% | 75.03% | +4.16 (90.4) | 0 / 0 / 0 | 0 / 0 | 0.0433 | 0.866 | 0.866 | 0.466% | 0.22 | 0.129 | 0.079 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D2 | 71.95% | 76.22% | 76.22% | +5.34 (106.9) | 0 / 0 / 0 | 0 / 0 | 0.0569 | 0.759 | 0.759 | 0.460% | 0.20 | 0.033 | 0.197 | - |
| d=11 p=0.001 T1=100 (300000 shots) | D3K8 | 70.91% | 76.26% | 76.26% | +5.38 (100.6) | 0 / 0 / 0 | 0 / 0 | 0.0712 | 0.691 | 0.691 | 0.498% | 0.17 | 0.032 | 0.333 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D0 | 70.45% | 74.69% | 74.69% | +4.24 (112.8) | 0 / 0 / 0 | 0 / 0 | 0.0574 | 0.867 | 0.867 | 0.512% | 0.00 | 0.008 | 0.104 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D1 | 71.76% | 75.58% | 75.58% | +5.13 (102.5) | 0 / 0 / 0 | 0 / 0 | 0.0510 | 0.861 | 0.861 | 0.464% | 0.00 | 0.008 | 0.095 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D2 | 71.76% | 75.58% | 75.58% | +5.13 (102.5) | 0 / 0 / 0 | 0 / 0 | 0.0510 | 0.861 | 0.861 | 0.464% | 0.00 | 0.008 | 0.095 | - |
| d=11 p=0.001 T1=inf (300000 shots) | D3K8 | 70.49% | 74.66% | 74.66% | +4.22 (84.0) | 0 / 0 / 0 | 0 / 0 | 0.0565 | 0.876 | 0.876 | 0.513% | 0.00 | 0.008 | 0.093 | - |
| d=15 p=0.001 T1=20 (100000 shots) | D0 | 37.74% | 39.03% | 39.03% | +1.30 (36.0) | 0 / 0 / 0 | 0 / 0 | 0.0320 | 0.983 | 0.983 | 0.513% | 0.99 | 0.756 | 0.003 | 47.76% |
| d=15 p=0.001 T1=20 (100000 shots) | D1 | 37.11% | 38.29% | 38.29% | +0.56 (12.9) | 0 / 0 / 0 | 0 / 0 | 0.0302 | 0.986 | 0.986 | 0.529% | 0.99 | 0.776 | 0.002 | 47.39% |
| d=15 p=0.001 T1=20 (100000 shots) | D2 | 47.10% | 55.39% | 55.41% | +17.65 (126.8) | 0 / 0 / 0 | 0 / 0 | 0.1579 | 0.585 | 0.583 | 0.301% | 0.88 | 0.039 | 0.352 | 53.02% |
| d=15 p=0.001 T1=20 (100000 shots) | D3K8 | 46.18% | 56.36% | 56.38% | +18.63 (128.4) | 0 / 0 / 0 | 0 / 0 | 0.1943 | 0.545 | 0.545 | 0.324% | 0.83 | 0.000 | 0.506 | 52.39% |
| d=15 p=0.001 T1=50 (100000 shots) | D0 | 39.59% | 44.64% | 44.64% | +5.05 (71.0) | 0 / 0 / 0 | 0 / 0 | 0.1194 | 0.880 | 0.880 | 0.497% | 0.40 | 0.224 | 0.067 | 48.33% |
| d=15 p=0.001 T1=50 (100000 shots) | D1 | 40.48% | 45.09% | 45.09% | +5.50 (61.0) | 0 / 0 / 0 | 0 / 0 | 0.1072 | 0.877 | 0.877 | 0.474% | 0.43 | 0.257 | 0.061 | 48.86% |
| d=15 p=0.001 T1=50 (100000 shots) | D2 | 41.47% | 49.98% | 49.98% | +10.39 (91.0) | 0 / 0 / 0 | 0 / 0 | 0.1842 | 0.696 | 0.696 | 0.452% | 0.38 | 0.035 | 0.286 | 49.42% |
| d=15 p=0.001 T1=50 (100000 shots) | D3K8 | 40.42% | 51.24% | 51.24% | +11.64 (94.1) | 0 / 0 / 0 | 0 / 0 | 0.2330 | 0.629 | 0.629 | 0.481% | 0.34 | 0.012 | 0.487 | 48.76% |
| d=15 p=0.001 T1=100 (100000 shots) | D0 | 39.39% | 45.46% | 45.46% | +6.07 (77.9) | 0 / 0 / 0 | 0 / 0 | 0.1405 | 0.868 | 0.868 | 0.499% | 0.20 | 0.111 | 0.086 | 47.86% |
| d=15 p=0.001 T1=100 (100000 shots) | D1 | 40.74% | 46.39% | 46.39% | +7.00 (70.2) | 0 / 0 / 0 | 0 / 0 | 0.1265 | 0.865 | 0.865 | 0.465% | 0.22 | 0.129 | 0.079 | 48.79% |
| d=15 p=0.001 T1=100 (100000 shots) | D2 | 40.91% | 48.46% | 48.46% | +9.06 (82.9) | 0 / 0 / 0 | 0 / 0 | 0.1638 | 0.759 | 0.759 | 0.460% | 0.20 | 0.033 | 0.197 | 48.86% |
| d=15 p=0.001 T1=100 (100000 shots) | D3K8 | 39.46% | 48.71% | 48.71% | +9.32 (80.0) | 0 / 0 / 0 | 0 / 0 | 0.2040 | 0.689 | 0.689 | 0.498% | 0.17 | 0.032 | 0.333 | 47.92% |
| d=15 p=0.001 T1=inf (100000 shots) | D0 | 39.29% | 46.39% | 46.39% | +7.10 (84.3) | 0 / 0 / 0 | 0 / 0 | 0.1624 | 0.866 | 0.866 | 0.513% | 0.00 | 0.008 | 0.104 | 48.03% |
| d=15 p=0.001 T1=inf (100000 shots) | D1 | 41.09% | 47.63% | 47.63% | +8.34 (77.4) | 0 / 0 / 0 | 0 / 0 | 0.1441 | 0.862 | 0.862 | 0.464% | 0.00 | 0.009 | 0.095 | 49.15% |
| d=15 p=0.001 T1=inf (100000 shots) | D2 | 41.09% | 47.63% | 47.63% | +8.34 (77.4) | 0 / 0 / 0 | 0 / 0 | 0.1441 | 0.862 | 0.862 | 0.464% | 0.00 | 0.009 | 0.095 | 49.15% |
| d=15 p=0.001 T1=inf (100000 shots) | D3K8 | 39.16% | 46.17% | 46.17% | +6.88 (63.9) | 0 / 0 / 0 | 0 / 0 | 0.1614 | 0.877 | 0.877 | 0.514% | 0.00 | 0.009 | 0.093 | 47.97% |
| d=7 p=0.0005 T1=20 (1000000 shots) | D0 | 94.74% | 95.33% | 95.33% | +0.60 (77.3) | 6 / 7 / 7 | 1 / 1 | 0.0062 | 0.954 | 0.954 | 0.748% | 0.67 | 0.387 | 0.057 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D1 | 94.79% | 95.33% | 95.33% | +0.60 (52.6) | 5 / 6 / 6 | 1 / 1 | 0.0057 | 0.952 | 0.952 | 0.739% | 0.70 | 0.425 | 0.052 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D2 | 95.61% | 96.79% | 96.79% | +2.06 (124.6) | 2 / 3 / 3 | 1 / 1 | 0.0122 | 0.839 | 0.839 | 0.640% | 0.60 | 0.010 | 0.467 | - |
| d=7 p=0.0005 T1=20 (1000000 shots) | D3K8 | 95.41% | 96.72% | 96.72% | +1.98 (119.8) | 4 / 6 / 6 | 2 / 2 | 0.0135 | 0.833 | 0.833 | 0.669% | 0.60 | 0.002 | 0.533 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D0 | 97.96% | 98.06% | 98.06% | +0.10 (31.5) | 3 / 3 / 3 | 0 / 0 | 0.0010 | 0.952 | 0.952 | 0.246% | 0.80 | 0.544 | 0.013 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D1 | 97.95% | 98.04% | 98.04% | +0.08 (16.5) | 3 / 3 / 3 | 0 / 0 | 0.0009 | 0.956 | 0.956 | 0.247% | 0.82 | 0.578 | 0.011 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D2 | 98.18% | 98.43% | 98.43% | +0.47 (59.0) | 2 / 2 / 2 | 0 / 0 | 0.0026 | 0.734 | 0.733 | 0.203% | 0.70 | 0.084 | 0.203 | - |
| d=7 p=0.0005 T1=50 (1000000 shots) | D3K8 | 98.08% | 98.46% | 98.46% | +0.50 (53.9) | 2 / 2 / 2 | 0 / 0 | 0.0038 | 0.645 | 0.644 | 0.225% | 0.59 | 0.028 | 0.438 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D0 | 97.96% | 98.16% | 98.16% | +0.19 (44.0) | 1 / 1 / 1 | 0 / 0 | 0.0020 | 0.926 | 0.926 | 0.249% | 0.39 | 0.242 | 0.035 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D1 | 98.03% | 98.20% | 98.20% | +0.24 (36.4) | 1 / 1 / 1 | 0 / 0 | 0.0017 | 0.927 | 0.927 | 0.236% | 0.43 | 0.273 | 0.031 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D2 | 98.09% | 98.35% | 98.35% | +0.39 (51.3) | 1 / 1 / 1 | 0 / 0 | 0.0026 | 0.802 | 0.801 | 0.223% | 0.37 | 0.071 | 0.139 | - |
| d=7 p=0.0005 T1=100 (1000000 shots) | D3K8 | 97.95% | 98.31% | 98.31% | +0.34 (39.7) | 1 / 1 / 1 | 0 / 0 | 0.0036 | 0.711 | 0.711 | 0.256% | 0.28 | 0.056 | 0.304 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D0 | 97.96% | 98.23% | 98.23% | +0.27 (52.2) | 2 / 2 / 2 | 0 / 0 | 0.0028 | 0.930 | 0.930 | 0.252% | 0.00 | 0.009 | 0.055 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D1 | 98.08% | 98.31% | 98.31% | +0.36 (45.8) | 2 / 2 / 2 | 0 / 0 | 0.0024 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D2 | 98.08% | 98.31% | 98.31% | +0.36 (45.8) | 2 / 2 / 2 | 0 / 0 | 0.0024 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=7 p=0.0005 T1=inf (1000000 shots) | D3K8 | 97.83% | 98.13% | 98.13% | +0.17 (20.1) | 2 / 2 / 2 | 0 / 0 | 0.0031 | 0.932 | 0.932 | 0.280% | 0.00 | 0.009 | 0.053 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D0 | 79.86% | 82.50% | 82.50% | +2.64 (89.0) | 0 / 0 / 0 | 0 / 0 | 0.0322 | 0.949 | 0.949 | 0.748% | 0.67 | 0.388 | 0.057 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D1 | 79.98% | 82.39% | 82.39% | +2.53 (64.5) | 0 / 0 / 0 | 0 / 0 | 0.0294 | 0.951 | 0.951 | 0.740% | 0.70 | 0.425 | 0.052 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D2 | 82.84% | 88.23% | 88.23% | +8.37 (143.2) | 0 / 0 / 0 | 0 / 0 | 0.0624 | 0.842 | 0.842 | 0.640% | 0.60 | 0.010 | 0.467 | - |
| d=11 p=0.0005 T1=20 (300000 shots) | D3K8 | 82.14% | 88.01% | 88.01% | +8.15 (139.2) | 0 / 0 / 0 | 0 / 0 | 0.0684 | 0.839 | 0.839 | 0.668% | 0.60 | 0.001 | 0.533 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D0 | 91.22% | 91.72% | 91.72% | +0.51 (39.1) | 0 / 0 / 0 | 0 / 0 | 0.0055 | 0.953 | 0.953 | 0.245% | 0.80 | 0.546 | 0.013 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D1 | 91.17% | 91.65% | 91.65% | +0.43 (24.4) | 0 / 0 / 0 | 0 / 0 | 0.0052 | 0.956 | 0.956 | 0.246% | 0.82 | 0.579 | 0.011 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D2 | 92.04% | 93.40% | 93.41% | +2.19 (71.7) | 0 / 0 / 0 | 0 / 0 | 0.0147 | 0.734 | 0.733 | 0.202% | 0.70 | 0.084 | 0.203 | - |
| d=11 p=0.0005 T1=50 (300000 shots) | D3K8 | 91.69% | 93.67% | 93.67% | +2.45 (70.0) | 0 / 0 / 0 | 0 / 0 | 0.0213 | 0.640 | 0.639 | 0.224% | 0.59 | 0.028 | 0.438 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D0 | 91.29% | 92.26% | 92.26% | +0.97 (54.0) | 0 / 0 / 0 | 0 / 0 | 0.0106 | 0.929 | 0.929 | 0.250% | 0.39 | 0.241 | 0.035 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D1 | 91.52% | 92.39% | 92.39% | +1.10 (45.5) | 0 / 0 / 0 | 0 / 0 | 0.0094 | 0.925 | 0.925 | 0.236% | 0.43 | 0.273 | 0.031 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D2 | 91.76% | 93.08% | 93.08% | +1.79 (62.8) | 0 / 0 / 0 | 0 / 0 | 0.0142 | 0.806 | 0.805 | 0.223% | 0.37 | 0.072 | 0.139 | - |
| d=11 p=0.0005 T1=100 (300000 shots) | D3K8 | 91.21% | 93.03% | 93.03% | +1.75 (53.5) | 0 / 0 / 0 | 0 / 0 | 0.0197 | 0.715 | 0.715 | 0.255% | 0.28 | 0.057 | 0.304 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D0 | 91.22% | 92.61% | 92.61% | +1.39 (64.5) | 0 / 0 / 0 | 0 / 0 | 0.0149 | 0.920 | 0.920 | 0.253% | 0.00 | 0.008 | 0.055 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D1 | 91.67% | 92.90% | 92.90% | +1.68 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0132 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D2 | 91.67% | 92.90% | 92.90% | +1.68 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0132 | 0.922 | 0.922 | 0.227% | 0.00 | 0.009 | 0.050 | - |
| d=11 p=0.0005 T1=inf (300000 shots) | D3K8 | 90.71% | 92.25% | 92.25% | +1.04 (33.5) | 0 / 0 / 0 | 0 / 0 | 0.0167 | 0.933 | 0.933 | 0.280% | 0.00 | 0.008 | 0.053 | - |
| d=15 p=0.0005 T1=20 (100000 shots) | D0 | 55.80% | 61.21% | 61.21% | +5.41 (73.6) | 0 / 0 / 0 | 0 / 0 | 0.0908 | 0.960 | 0.960 | 0.747% | 0.67 | 0.388 | 0.057 | 70.65% |
| d=15 p=0.0005 T1=20 (100000 shots) | D1 | 56.06% | 60.95% | 60.95% | +5.14 (55.4) | 0 / 0 / 0 | 0 / 0 | 0.0832 | 0.962 | 0.962 | 0.739% | 0.70 | 0.425 | 0.051 | 70.80% |
| d=15 p=0.0005 T1=20 (100000 shots) | D2 | 61.29% | 73.24% | 73.25% | +17.44 (121.5) | 0 / 0 / 0 | 0 / 0 | 0.1768 | 0.852 | 0.852 | 0.639% | 0.60 | 0.010 | 0.467 | 73.38% |
| d=15 p=0.0005 T1=20 (100000 shots) | D3K8 | 60.01% | 72.94% | 72.95% | +17.14 (119.4) | 0 / 0 / 0 | 0 / 0 | 0.1936 | 0.847 | 0.847 | 0.668% | 0.60 | 0.001 | 0.533 | 72.68% |
| d=15 p=0.0005 T1=50 (100000 shots) | D0 | 78.27% | 79.57% | 79.57% | +1.29 (36.0) | 0 / 0 / 0 | 0 / 0 | 0.0165 | 0.962 | 0.962 | 0.245% | 0.80 | 0.545 | 0.013 | 82.67% |
| d=15 p=0.0005 T1=50 (100000 shots) | D1 | 78.19% | 79.38% | 79.38% | +1.10 (23.7) | 0 / 0 / 0 | 0 / 0 | 0.0150 | 0.961 | 0.961 | 0.247% | 0.82 | 0.578 | 0.011 | 82.65% |
| d=15 p=0.0005 T1=50 (100000 shots) | D2 | 80.13% | 83.51% | 83.51% | +5.24 (65.0) | 0 / 0 / 0 | 0 / 0 | 0.0412 | 0.738 | 0.738 | 0.202% | 0.70 | 0.084 | 0.203 | 83.56% |
| d=15 p=0.0005 T1=50 (100000 shots) | D3K8 | 79.29% | 84.23% | 84.23% | +5.96 (64.2) | 0 / 0 / 0 | 0 / 0 | 0.0601 | 0.637 | 0.637 | 0.225% | 0.59 | 0.028 | 0.438 | 83.05% |
| d=15 p=0.0005 T1=100 (100000 shots) | D0 | 78.35% | 80.87% | 80.87% | +2.52 (50.2) | 0 / 0 / 0 | 0 / 0 | 0.0313 | 0.934 | 0.934 | 0.250% | 0.39 | 0.242 | 0.035 | 82.70% |
| d=15 p=0.0005 T1=100 (100000 shots) | D1 | 78.96% | 81.22% | 81.22% | +2.86 (44.2) | 0 / 0 / 0 | 0 / 0 | 0.0279 | 0.936 | 0.936 | 0.236% | 0.43 | 0.274 | 0.031 | 83.03% |
| d=15 p=0.0005 T1=100 (100000 shots) | D2 | 79.50% | 82.85% | 82.86% | +4.50 (58.9) | 0 / 0 / 0 | 0 / 0 | 0.0414 | 0.806 | 0.805 | 0.223% | 0.37 | 0.072 | 0.140 | 83.34% |
| d=15 p=0.0005 T1=100 (100000 shots) | D3K8 | 78.17% | 82.88% | 82.88% | +4.53 (52.3) | 0 / 0 / 0 | 0 / 0 | 0.0580 | 0.712 | 0.712 | 0.255% | 0.28 | 0.056 | 0.304 | 82.62% |
| d=15 p=0.0005 T1=inf (100000 shots) | D0 | 78.39% | 81.75% | 81.75% | +3.36 (58.0) | 0 / 0 / 0 | 0 / 0 | 0.0418 | 0.928 | 0.928 | 0.253% | 0.00 | 0.009 | 0.055 | 82.64% |
| d=15 p=0.0005 T1=inf (100000 shots) | D1 | 79.30% | 82.27% | 82.27% | +3.89 (51.3) | 0 / 0 / 0 | 0 / 0 | 0.0367 | 0.926 | 0.926 | 0.228% | 0.00 | 0.009 | 0.050 | 83.10% |
| d=15 p=0.0005 T1=inf (100000 shots) | D2 | 79.30% | 82.27% | 82.27% | +3.89 (51.3) | 0 / 0 / 0 | 0 / 0 | 0.0367 | 0.926 | 0.926 | 0.228% | 0.00 | 0.009 | 0.050 | 83.10% |
| d=15 p=0.0005 T1=inf (100000 shots) | D3K8 | 77.19% | 80.91% | 80.91% | +2.52 (31.3) | 0 / 0 / 0 | 0 / 0 | 0.0467 | 0.938 | 0.938 | 0.280% | 0.00 | 0.009 | 0.053 | 81.96% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D0 | 72.98% | 75.86% | 75.86% | +2.88 (92.9) | 0 / 0 / 0 | 0 / 0 | 0.0382 | 0.867 | 0.867 | 0.333% | 0.09 | 0.058 | 0.066 | 77.26% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D1 | 73.63% | 76.25% | 76.25% | +3.27 (79.0) | 0 / 0 / 0 | 0 / 0 | 0.0347 | 0.869 | 0.869 | 0.307% | 0.10 | 0.069 | 0.060 | 77.66% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D2 | 73.56% | 77.78% | 77.78% | +4.80 (98.5) | 0 / 0 / 0 | 0 / 0 | 0.0554 | 0.666 | 0.666 | 0.332% | 0.08 | 0.015 | 0.475 | 77.58% |
| d=11 p=0.001 T1=50 frame=fresh (300000 shots) | D3K8 | 72.45% | 77.95% | 77.95% | +4.97 (93.6) | 0 / 0 / 0 | 0 / 0 | 0.0724 | 0.577 | 0.577 | 0.388% | 0.06 | 0.006 | 0.829 | 76.90% |

Recovery of stage R's decay-limited gain (gain = R coverage minus D0-upstream coverage on the same shots; recovery = (gain_k - gain_D0) / (gain_D0,T1=inf - gain_D0)):

| d | p | T1 | gain D0 | gain D1 | gain D2 | gain D3K8 | gain D0 at T1=inf | recovery D1 / D2 / D3K8 |
|---|---|---|---|---|---|---|---|---|
| 7 | 0.001 | 20 | +0.19 | +0.03 | +2.80 | +2.87 | +1.00 | -0.20 / 3.23 / 3.31 |
| 7 | 0.001 | 50 | +0.71 | +0.83 | +1.49 | +1.57 | +1.00 | 0.41 / 2.71 / 2.98 |
| 7 | 0.001 | 100 | +0.85 | +1.04 | +1.33 | +1.27 | +1.00 | 1.30 / 3.24 / 2.83 |
| 11 | 0.001 | 20 | +0.78 | +0.29 | +10.42 | +10.90 | +4.24 | -0.14 / 2.79 / 2.92 |
| 11 | 0.001 | 50 | +3.06 | +3.39 | +6.14 | +6.67 | +4.24 | 0.28 / 2.61 / 3.05 |
| 11 | 0.001 | 100 | +3.58 | +4.16 | +5.34 | +5.38 | +4.24 | 0.88 / 2.66 / 2.72 |
| 15 | 0.001 | 20 | +1.30 | +0.56 | +17.65 | +18.63 | +7.10 | -0.13 / 2.82 / 2.99 |
| 15 | 0.001 | 50 | +5.05 | +5.50 | +10.39 | +11.64 | +7.10 | 0.22 / 2.60 / 3.21 |
| 15 | 0.001 | 100 | +6.07 | +7.00 | +9.06 | +9.32 | +7.10 | 0.91 / 2.90 / 3.15 |
| 7 | 0.0005 | 20 | +0.60 | +0.60 | +2.06 | +1.98 | +0.27 | 0.00 / -4.50 / -4.26 |
| 7 | 0.0005 | 50 | +0.10 | +0.08 | +0.47 | +0.50 | +0.27 | -0.13 / 2.16 / 2.31 |
| 7 | 0.0005 | 100 | +0.19 | +0.24 | +0.39 | +0.34 | +0.27 | 0.53 / 2.43 / 1.89 |
| 11 | 0.0005 | 20 | +2.64 | +2.53 | +8.37 | +8.15 | +1.39 | 0.09 / -4.56 / -4.39 |
| 11 | 0.0005 | 50 | +0.51 | +0.43 | +2.19 | +2.45 | +1.39 | -0.09 / 1.91 / 2.21 |
| 11 | 0.0005 | 100 | +0.97 | +1.10 | +1.79 | +1.75 | +1.39 | 0.31 / 1.98 / 1.87 |
| 15 | 0.0005 | 20 | +5.41 | +5.14 | +17.44 | +17.14 | +3.36 | 0.13 / -5.87 / -5.73 |
| 15 | 0.0005 | 50 | +1.29 | +1.10 | +5.24 | +5.96 | +3.36 | -0.09 / 1.91 / 2.26 |
| 15 | 0.0005 | 100 | +2.52 | +2.86 | +4.50 | +4.53 | +3.36 | 0.41 / 2.35 / 2.39 |

Plot: `artifacts/phase4/plots/e2_coverage_vs_T1.png`.

## E3. Safety at scale (d = 11, p = 1e-3, T1 = 50 us)

d=11_p=0.001_T1=50.json: 19,280,000 shots, 1.53 h (stopped by the 1.5 h cap)

| disc | predecoder | coverage | wrong | new wrong vs own up (rate, 95% upper) | lost wrong | new wrong vs D0 up | rescue true frac |
|---|---|---|---|---|---|---|---|
| D0 | up | 70.658% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D0 | R | 73.696% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.879 |
| D0 | HR | 73.696% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.879 |
| D1 | up | 71.243% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D1 | R | 74.008% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.878 |
| D1 | HR | 74.008% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | 0.878 |
| D2 | up | 71.861% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D2 | R | 76.719% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.699 |
| D2 | HR | 76.721% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.699 |
| D3K8 | up | 71.132% | 1 | 0 (0.0e+00, 2.0e-07) | 0 | 0 | - |
| D3K8 | R | 77.300% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.630 |
| D3K8 | HR | 77.300% | 3 | 2 (1.0e-07, 3.8e-07) | 0 | 2 | 0.630 |

## E4. Device-calibrated readout `[device]` (circuit noise SI1000 at p = 1e-3; readout 1.2% at T1 = 23 us)

| point | disc | cov up | cov R | cov HR | R gain vs D0 up (pp, McNemar z) | wrong up / R / HR | new wrong R / HR (vs own up) | rescues/window R | R true frac | HR true frac | x misread | decay share | f_hard eff | pass\|correct | oracle ceiling |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| [device] d=11 (300000 shots) | D0 | 51.95% | 59.23% | 59.23% | +7.27 (147.7) | 0 / 0 / 0 | 0 / 0 | 0.1266 | 0.898 | 0.898 | 1.194% | 0.36 | 0.168 | 0.155 | - |
| [device] d=11 (300000 shots) | D1 | 53.14% | 59.93% | 59.93% | +7.97 (124.2) | 0 / 0 / 0 | 0 / 0 | 0.1169 | 0.895 | 0.895 | 1.148% | 0.39 | 0.191 | 0.144 | - |
| [device] d=11 (300000 shots) | D2 | 54.41% | 65.20% | 65.20% | +13.24 (174.7) | 0 / 0 / 0 | 0 / 0 | 0.1760 | 0.794 | 0.794 | 1.107% | 0.34 | 0.006 | 0.526 | - |
| [device] d=11 (300000 shots) | D3K8 | 53.54% | 64.93% | 64.93% | +12.98 (171.9) | 0 / 0 / 0 | 0 / 0 | 0.1866 | 0.787 | 0.787 | 1.139% | 0.34 | 0.002 | 0.590 | - |
| [device] d=7 (1000000 shots) | D0 | 85.48% | 87.68% | 87.68% | +2.20 (148.3) | 66 / 74 / 74 | 8 / 8 | 0.0246 | 0.893 | 0.893 | 1.193% | 0.36 | 0.168 | 0.155 | - |
| [device] d=7 (1000000 shots) | D1 | 85.96% | 87.98% | 87.98% | +2.50 (116.9) | 53 / 56 / 56 | 3 / 3 | 0.0226 | 0.895 | 0.895 | 1.148% | 0.39 | 0.191 | 0.144 | - |
| [device] d=7 (1000000 shots) | D2 | 86.46% | 89.59% | 89.59% | +4.11 (167.2) | 53 / 76 / 76 | 23 / 23 | 0.0347 | 0.788 | 0.788 | 1.106% | 0.34 | 0.006 | 0.526 | - |
| [device] d=7 (1000000 shots) | D3K8 | 86.10% | 89.44% | 89.44% | +3.96 (162.5) | 55 / 79 / 79 | 24 / 24 | 0.0370 | 0.781 | 0.781 | 1.139% | 0.34 | 0.002 | 0.590 | - |

## E5. Hardware cost (analytic)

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


<!-- PHASE4 END -->

<!-- PHASE4B START -->
# Phase 4b (branch `trace-readout`): fair comparison of readout discriminators

## Assessment (hand-written 2026-12-09, after B0-B6 finished)

Nothing failed and no experiment was scaled down. Pipeline status: **validated** (B0). Compute: 2.6 h wall of the 3.5 h budget, about 113 core-hours, at most 46 of 96 cores at nice 10, no GPU. No shots were reduced; B4 ran at twice the brief's shots (2M / 600k / 300k) because the timed cost allowed it. One supplementary run outside the brief's grid (B4x, FPR 0.03-0.3) is labelled as such and is not used for any pre-registered verdict.

Labels: `[trace T1=x, Dk, FPR=y]` is the trace-model readout at that T1 with discriminator Dk and stage R at matched false-alarm rate y; `[trace T1=x, Dk, P4]` is the phase-4 operating point (confidence > 0.001) re-measured in phase 4b; `[device]` is the device-calibrated readout; `[phase 4]` quotes the phase-4 write-up. All QEC numbers are at p = 1e-3.

### Q1. After recalibration, does the pipeline pass validation test (b)? **Yes.**

- **Cause of the miss.** The calibration formula is exact: 10^7 freshly generated traces per state agree with it at all 10 parameter sets (largest |z| = 1.45; at p = 1e-3, T1 = inf: 0.5018% +- 0.0016% against 0.5000%). The miss was the finite readout library. The QEC run draws readouts from a library of 2^20 traces per state, so it sees the library's realized error, which scatters by 1.0-1.4% (one sigma). The phase-4 T1 = inf library landed 2.5% high (0.5126%) `[phase 4]`. The ring-up transient is not involved.
- **Fix.** Stratified libraries: each of the four strata {transition or not} x {boxcar correct or misread} gets exactly its analytic share. The boxcar error of every new library is within 0.003% (relative) of its target; the requirement was 0.5%. Direct sampling can only resolve 0.32% (one sigma) at 10^7 traces per state, so the 0.5% claim rests on the construction, with the 10^7-trace check as a consistency test.
- **Test (a):** 1,000,000 / 1,000,000 shots identical at d = 7 and at d = 11.
- **Test (b)**, upstream coverage, DEM pipeline vs trace pipeline `[trace T1=inf, D0]`:

  | d | shots | DEM | trace | difference | z | phase 4 `[phase 4]` |
  |---|---|---|---|---|---|---|
  | 7 | 1M | 92.390% | 92.398% | +0.008 +- 0.037 pp | +0.2 | 92.390 vs 92.309, z = -2.2 |
  | 11 | 300k | 70.646% | 70.637% | -0.009 +- 0.118 pp | -0.1 | 70.646 vs 70.231, z = -3.5 (fail) |
  | 7 | 3M (new seeds) | 92.413% | 92.412% | -0.000 +- 0.022 pp | -0.0 | |
  | 11 | 1M (new seeds) | 70.654% | 70.667% | +0.012 +- 0.064 pp | +0.2 | |

  The DEM side of the first two rows reproduces the phase-4 DEM numbers exactly (same seeds), which checks that the control reproduces. Wrong-window counts agree (20 vs 15, 53 vs 45, 0 vs 0).

### Q2. At matched false-alarm rate, how do D0-D3 compare at catching misreads? **Nearly the same. Phase 4 compared them at false-alarm rates between 7% and 49%.**

- **What phase 4 actually ran** (t = 0.001; p = 1e-3, T1 = 50 us): D0 flagged 6.7% of its correct readouts, D2 28.6%, D3K8 48.6%. At T1 = 20 us: D0 0.3%, D2 35%, D3K8 51%. The f_hard values of about 0.03 for D2 and D3 were obtained by flagging a third to a half of all correct readouts.
- **At matched FPR** (TPR = share of own misreads flagged; +- 0.003 to 0.005):

  | `[trace T1=50]` | error rate | TPR at FPR 1e-4 | 1e-3 | 1e-2 | unflagged misreads per 10^4 readouts at FPR 1e-2 |
  |---|---|---|---|---|---|
  | D0 (boxcar) | 0.500% | 0.018 | 0.153 | 0.563 | 21.9 |
  | D1 (matched filter) | 0.478% | 0.020 | 0.161 | 0.552 | 21.4 |
  | D3K8 (CUSUM) | 0.484% | 0.038 | 0.195 | 0.593 | 19.7 |
  | D2cK8 | 0.466% | 0.020 | 0.165 | 0.602 | 18.5 |
  | D2 (exact) | 0.454% | 0.020 | 0.168 | 0.607 | 17.8 |

  At FPR = 1e-3 every discriminator catches only 15-20% of its misreads (14-19% at T1 = 20 us, 17-22% at 200 us). The largest spread is at T1 = 20 us and FPR = 1e-2: D2 0.495, D0 0.381, D3K8 0.239.
- **Sanity check on D2.** D2 has the lowest hard-decision error at every T1 and p, up to noise: in 81 paired comparisons the largest z against D2 is +1.2 (D2f at T1 = 100 us), and only D2f and D2cK32 come within 3 sigma of it. In the error-reject plane (unflagged misreads vs fraction of all readouts flagged), where the exact posterior is provably optimal, no discriminator beats D2 (largest z +1.0).
- **D3 does beat D2 in the brief's ROC**, beyond noise: TPR at FPR = 1e-3 is 0.195 vs 0.168 at T1 = 50 us (z = +7.0), and similarly at 100 and 200 us. This is not a bug in D2. It is a property of the score: TPR is measured over each discriminator's *own* misreads, D3 makes 7% more misreads than D2 at T1 = 50 us, and the extra ones are easy to flag. In absolute terms D2 leaves fewer unflagged misreads at every FPR (last column). This was anticipated in the pre-registration (definition 5).
- **What was wrong, and fixed.** (1) Phase 4's comparison metric: f_hard at a fixed confidence threshold ignores the false-alarm rate (Problems 2 and 3). (2) The phase-4 D3 confidence table has 0.4%-wide bins and cannot be thresholded at FPR <= 1e-3; phase 4b uses an interpolated table for sweeps. (3) A scoring bug of my own in the first B1 run: ties in the error-reject curve were broken by array order, which leaked the prepared state for coarse table scores and made D0L appear to beat D2 at T1 = 200 us (z = 5.3). With random tie-breaking it is gone; B1 was rerun before B3-B6. The first-run files are kept in `cache/phase4b/B1_first_run_tie_bug/`.
- **Calibration of the confidence.** ECE relative to the error rate, T1 = 50 us: D2 0.01, D2cK8 0.02, D3K8 0.06, D0 0.36, D1 0.40. D0 and D1 confidences ignore decay and are badly calibrated; at T1 = 20 us their ECE is 94% of the error rate.

### Q3. Stage R at matched false-alarm rate. **R gains 0.1 / 0.8 / 3.1 pp at d = 15 for FPR 1e-4 / 1e-3 / 1e-2, the same for every discriminator; 97-99% of those rescues have a real misread behind them; nothing at matched FPR exceeds the oracle.**

- d = 15, T1 = 50 us, 300k shots:

  | `[trace T1=50, Dk, FPR=y]` | upstream | R at 1e-4 | R at 1e-3 | R at 1e-2 | true rescues at 1e-2 | unrestricted oracle ceiling | phase-4 point (P4) | true rescues at P4 |
  |---|---|---|---|---|---|---|---|---|
  | D0 | 39.30% | 39.37% | 40.01% | 42.33% | 97% | 48.01% | 44.34% | 88% |
  | D3K8 | 40.06% | 40.23% | 40.96% | 43.25% | 97% | 48.42% | **50.89%** | **63%** |
  | D2cK8 | 40.69% | 40.79% | 41.46% | 43.85% | 97% | 48.85% | | |
  | D2 | 41.12% | 41.20% | 41.88% | 44.23% | 97% | 49.09% | 49.68% | 70% |

- **Problem 1 explained.** At the phase-4 point, R + D3K8 exceeds its own oracle ceiling by 2.5 pp, and 4.2% of all windows are resolved without any correct misread explanation; 37% of its rescues hypothesize a readout that was read correctly. At matched FPR <= 1e-2 no configuration exceeds its ceiling at any of the 9 grid points: at d = 15 they are 3.9-9.8 pp *below* it (0.5-1.6 pp below at d = 7), and at most 0.12% of windows are resolved outside the oracle.
- A rescue with no misread behind it is not necessarily a wrong correction. Reset and ancilla faults leave the same syndrome footprint as a misread, and the same correction fixes them. That is why the phase-4 point produced few wrong windows at d = 11. It does produce them at d = 7: 11 new wrong windows in 2M for D3K8 at P4 against 0 at FPR <= 1e-2 `[trace T1=50]`.
- **Rule HR (herald) is never better than rule R:** -0.06 pp at d = 15, FPR = 1e-2. Below FPR = 1e-2 it is unreachable, because the heralds alone flag more than 0.1% of correct readouts.
- **The gain is set by the false-alarm rate, not by the discriminator.** Supplementary run B4x (not in the brief's grid, not pre-registered; same samples) continues the sweep at d = 15, T1 = 50 us: FPR 0.03 gives +4.1 to +4.4 pp with 93% true rescues, FPR 0.1 gives +5.6 to +6.0 pp with 84%, FPR 0.3 gives +8.5 to +8.8 pp with 70%, for each of D0, D3K8, D2cK8 and D2. The phase-4 points sit on this one curve: D0 at FPR 0.07, D2 at 0.29, D3K8 at 0.49. Coverage first exceeds the oracle ceiling at FPR 0.3 (by +0.3 to +0.8 pp for D3K8, D2cK8, D2). Had 0.03 been in the brief's grid, it would have been the best matched FPR under the 90% rule.
- T1 = 20 us: R + D3K8 gains only +1.0 pp at FPR = 1e-2 (true rescues 89%), R + D2 gains +1.9 pp (94%). T1 = 100 us: +3.5 to +3.7 pp for all.

### Q4. What does a better discriminator buy with no rescue at all? **At T1 = 50-100 us, about 9% fewer misreads, 8-10% lower logical error rate and +1.6 to +1.8 pp coverage at d = 15. At T1 = 20 us, 41% fewer misreads, 34% lower logical error rate and +8.8 pp coverage.**

  | D0 -> D2, no rescue | misread rate | MWPM-only LER, d = 7 (4M shots) | upstream coverage d = 7 | d = 11 | d = 15 |
  |---|---|---|---|---|---|
  | `[trace T1=20]` | 0.500% -> 0.296% | 1.23e-4 -> 0.81e-4 (-34%, z = -11.7) | 92.21 -> 94.02% | 69.94 -> 75.84% | 38.39 -> 47.21% |
  | `[trace T1=50]` | 0.500% -> 0.454% | 1.11e-4 -> 1.02e-4 (-8%, z = -3.2) | 92.38 -> 92.79% | 70.55 -> 71.80% | 39.30 -> 41.12% |
  | `[trace T1=100]` | 0.500% -> 0.459% | 1.18e-4 -> 1.06e-4 (-10%, z = -3.8) | 92.41 -> 92.76% | 70.68 -> 71.80% | 39.50 -> 41.05% |

- The cheap discriminators each work in one regime only. D3K8 gets most of D2's benefit at T1 = 20 us (+7.9 of +8.8 pp at d = 15) and little at 100 us (+0.3 of +1.6 pp). D1 does the opposite (+1.3 of +1.6 pp at 100 us; -0.6 pp, worse than boxcar, at 20 us). D2cK8 is within 0.5 pp of D2 at all three T1.
- Upstream wrong-window rates do not get worse with better bits (d = 7, T1 = 50 us: 2.1e-5 for D0, 1.8e-5 for D2).

### Q5. Does more discriminator computation buy measurable benefit? **By the pre-registered rule the verdict is "compute matters": D3-K8's stage-R coverage at d = 15 is 0.92 pp below D2's (40.96% vs 41.88% `[trace T1=50, FPR=1e-3]`), outside the 0.5 pp tolerance, although its TPR is within 5 points at every T1; the benefit saturates at D2c-K8, which costs about twice a boxcar (80 multiply-accumulates per readout, one multiplier), so the in-fridge reader does not need heavy compute.**

- TPR clause (D3K8 minus D2 at FPR = 1e-3): -4.3, +2.7, +2.8, +3.2 points at T1 = 20, 50, 100, 200 us. Met.
- Coverage clause: -0.92 pp. Not met. The gap is almost entirely in the hard bits (upstream 40.06% vs 41.12%), not in the rescue (+0.90 vs +0.76 pp).
- Cost points (operations per readout relative to boxcar) and distance to D2 in d = 15 R coverage: D3K8 1.3x, -0.92 pp; **D2cK8 1.9x, -0.42 pp**; D2cK16 4.0x, -0.16 pp; D2cK32 11.8x, -0.08 pp; D2 107x. D2cK8 is also inside both tolerances at T1 = 20 and 100 us (upstream -0.48 and -0.41 pp).
- Caveat on the rule: 0.5 pp at d = 15 is small against the 3 pp that the rescue itself buys and the 9 pp that T1 = 20 us costs. The verdict would flip to "cheap suffices" with a 1 pp tolerance.

### Safety (B5) and the device point (B6)

- **B5** `[trace T1=50, Dk, FPR=1e-2]`, d = 11, 20,000,000 shots, paired: **0 new wrong windows** for each of D0, D3K8 and D2 (about 370,000 rescued windows each). One-sided 95% upper bound: 1.5e-7 per window. Upstream itself: 1, 0, 0 wrong windows. MWPM on the same shots: 57, 56, 49 logical errors, none of them in a rescued window.
- **B6** `[device]`, d = 7, 4,000,000 shots. New wrong windows against the same discriminator's upstream (D0 / D3K8 / D2):

  | setting | coverage gain | new wrong windows | per million | resolved from zero |
  |---|---|---|---|---|
  | FPR <= 3e-4 | <= +0.04 pp | 0 / 0 / 1 | <= 0.25 | no |
  | FPR = 1e-3 | +0.12 pp | 0 / 2 / 1 | <= 0.5 | no |
  | FPR = 3e-3 | +0.32 pp | 3 / 4 / 2 | <= 1.0 | no (upper bound 2.3 per million) |
  | FPR = 1e-2 | +0.79 pp | 9 / 10 / 7 | 1.8-2.5 | yes |
  | FPR = 3e-2 | +1.3 pp | 17 / 18 / 12 | 3.0-4.5 | yes |
  | phase-4 point (P4) | +2.2 / +3.4 / +3.1 pp | 34 / 68 / 68 | 8.5 / 17 / 17 | yes |

  So yes: FPR <= 3e-3 removes the d = 7 problem in the sense asked (new wrong windows not resolved from zero), and keeps +0.32 pp, about a tenth of the coverage the phase-4 point bought. With 2-4 events the test has little power; the honest reading is that the count falls in proportion to the number of rescued windows (2-5 wrong per 10^4 rescued windows at every setting). No threshold makes rescues at d = 7 safer per rescue; it only makes them rarer.
- Two things put that in context. First, at FPR <= 3e-2 the slow decoder would itself have been wrong on about as many of those same windows (MWPM wrong on 6 / 9 / 7 of the windows rescued at FPR = 1e-2, against R's 9 / 10 / 7), so handing them to Pinball costs no resolved accuracy; at the phase-4 point R is wrong on 34 / 68 / 68 against MWPM's 18 / 38 / 37. Second, upstream Pinball with no rescue already has 222-245 wrong windows in the same 4M shots.
- d = 11 `[device]`, 1M shots: 0 new wrong windows at every matched FPR (gain +2.6 pp at 1e-2, +4.3 to +4.6 pp at 3e-2); 1 each for D3K8 and D2 at the phase-4 point.

### Phase-4 claims: confirmed, corrected, withdrawn

**Confirmed**
- Boxcar f_hard at t = 0.001 of 0.76 / 0.23 / 0.11 / 0.06 at T1 = 20 / 50 / 100 / 200 us (re-measured: 0.756 / 0.225 / 0.113 / 0.058).
- d = 15, T1 = 50 us: upstream 39.6% (now 39.30%), R + D0 at t = 0.001 44.6% (now 44.34%), oracle ceiling 48.3-48.8% (now 48.0-49.1%).
- HeraldRescue adds nothing over R.
- Rescue at d = 11 is safe (now with a tighter bound and at a defined false-alarm rate).
- The device d = 7 safety problem at the phase-4 threshold (23 per million `[phase 4]`; 17 per million here).

**Corrected**
- "Validation test (b) fails at d = 11": it passes once the library is stratified. Phase-4 absolute coverages were biased by library noise of up to 2.6% in the misread rate; its paired comparisons were not.
- "Trace-aware discriminators cut f_hard to 0.03": true only at false-alarm rates of 29-51%. At a 1% false-alarm rate they miss 39-41% of their misreads and boxcar misses 44% `[trace T1=50]`.
- "R + D3 reaches 51.2% at d = 15": the number reproduces (50.89%), but 37% of those rescues have no misread behind them. At matched FPR = 1e-2 with 97% true rescues, R + D3K8 reaches 43.25% and R + D2 44.23%.
- "The rescue threshold needs re-tuning per device at small distances": more precisely, the wrong-window count scales with the number of rescues, and at d = 7 on the device-calibrated readout only FPR <= 3e-3 (gain +0.3 pp) keeps it unresolved.

**Withdrawn**
- "D3 (CUSUM) is the best discriminator and the exact Bayesian D2 performs slightly worse." D2 has the lowest error everywhere and the best error-reject curve; D3's lead came from running at a higher false-alarm rate.
- "Trace-aware readout roughly triples the coverage stage R buys." At matched FPR the rescue buys the same coverage with every discriminator (+3.0 to +3.2 pp at d = 15, FPR = 1e-2). What a better discriminator adds is better hard bits (Q4).
- "R beats the oracle because its looser veto rescues windows the oracle may not touch" as a favourable result. It is the signature of rescues without a misread behind them, as in phase 3.
- "A discriminator at about boxcar cost (D3) is sufficient." By the pre-registered rule it is not; about 2x boxcar (D2cK8) is.

### Predictions vs measured (docs/phase4b_predictions.md)

| | predicted | measured | |
|---|---|---|---|
| P1 phase-4 FPR, D2 `[trace T1=50]` | 8% (4-15%) | 28.6% | miss |
| P1 phase-4 FPR, D3K8 | 30% (12-55%) | 48.6% | in range |
| P1 phase-4 FPR, D0 | 10% (6-14%) | 6.7% | in range |
| P1 D3K8 at least 2x D2 | >= 2x | 1.7x | miss (direction right) |
| P1 T1 = 20 us, both above 40% | | D3K8 51%, D2 35% | half right |
| P2 TPR at FPR 1e-3: D0 / D3K8 / D2 | 0.19 / 0.22 / 0.25 | 0.153 / 0.195 / 0.168 | in range; order of D3K8 and D2 wrong |
| P2 T1 = 20 us: D2's TPR lowest, below 0.10 | | 0.192, the highest | miss |
| P3 upstream D3K8 / D2, d = 15 | 42.0 / 42.5% | 40.06 / 41.12% | miss (hard-bit gain overestimated) |
| P3 R + D3K8 / R + D2 at FPR 1e-3 | 43.2 / 43.6% | 40.96 / 41.88% | miss (below range) |
| P3 D2 minus D3K8 | +0.4 pp (0 to 1.0) | +0.92 pp | in range |
| P3 51.2% not reproduced at FPR <= 1e-2 | | highest 44.23% | hit |
| P4 true-rescue fraction at 1e-4 / 1e-3 / 1e-2 | 97 / 85 / 55% | 99 / 99 / 97% | miss at 1e-3 and 1e-2 (much better than predicted) |
| P4 true-rescue fraction at the phase-4 point, D3K8 | below 50% | 63% | miss (direction right) |
| P4 nothing above the oracle at FPR <= 1e-3 | | at d = 15 all 5-10 pp below | hit |
| P5 D2 misread rate `[trace T1=50]` | 0.36% | 0.454% | miss |
| P5 MWPM LER, d = 7, D0 -> D2 | -10 to -25% | -8% (T1 = 50), -34% (T1 = 20) | just outside |
| P5 surviving gain is mostly hard bits | | true at T1 = 20 us (8.8 vs 1.9 pp); at T1 = 50 us the rescue at FPR 1e-2 gives more (3.1 vs 1.8 pp) | mixed |
| P6 new wrong windows in B5 | 0-3 each, unresolved | 0 / 0 / 0 in 20M | hit |
| P7 device d = 7: some FPR <= 1e-3 unresolved, keeping at least half the best matched-FPR gain | | unresolved up to 3e-3, but keeping +0.32 of +1.3 pp | half right |
| Q5 verdict | cheap suffices (65%) | compute matters | miss; and it failed on the coverage clause, not on the TPR clause I had flagged |

The misses share one cause: I overestimated how much information the trace holds beyond the boxcar sum at T1 = 50 us. The exact discriminator removes only 9% of misreads there, and the low-FPR part of every ROC is nearly the same curve.

### Limits

- One trace model (single ring-up time, white Gaussian noise, at most one transition, no measurement-induced transitions). D2 is exact for that model only; on hardware its advantage over D2c could be smaller or larger.
- MWPM used the standard SI1000 matching graph for every discriminator. Re-weighting the graph per discriminator was not tested.
- B5 bounds new wrong windows at d = 11 only. d = 7 safety at matched FPR was measured in B4 (2M shots: 0 to 2 new wrong windows at FPR = 1e-2) and B6, not at 20M shots.
- The 0.5% calibration requirement is met by construction for the boxcar error. Other discriminators' error rates still carry library sampling noise of about 0.7% (one sigma), common to all experiments that share a library.

## Auto-generated tables

Pipeline status: **VALIDATED**. Pre-registration: `docs/phase4b_predictions.md`. Labels: `[trace T1=x, Dk, FPR=y]` = trace-model readout at that T1, discriminator Dk, stage R at that matched false-alarm rate; `[device]` = device-calibrated readout. All QEC numbers are at p = 1e-3 (SI1000 circuit noise) with the steady-state random Pauli frame, as in phase 4.

Q5 rule, evaluated mechanically: **compute matters**. D3K8 vs D2: largest |TPR difference| at FPR = 1e-3 over T1 = 4.3 pp (signed, by T1: 20 us -4.3, 50 us +2.7, 100 us +2.8, 200 us +3.2); R coverage difference at d = 15 = -0.92 pp. Cheapest discriminator inside both tolerances: D2cK8.

## B0. Calibration fix and validation

**Cause of the phase-4 miss.** The analytic calibration is exact. The QEC simulation draws readouts from a finite library, so its effective boxcar error is the library's realized error. A 2^20-trace library has a binomial scatter of 1.0-1.4% relative (one sigma); the phase-4 libraries scatter around their targets with both signs, and the T1 = inf library landed 2.5% high (0.5126%). The ring-up transient is not involved: the analytic formula already integrates over it.

**Fix.** Stratified libraries (`src/trace_readout_b.py`): for each prepared state the four strata {transition or not} x {boxcar correct or misread} get exactly their analytic share of the 2^21 library traces. The boxcar error is then exact to 1/L.

Boxcar (D0) assignment error, average of the two prepared states. "Direct" = 10^7 freshly generated traces per state, no library. "Library" = population value of the new library. "10^7 draws" = relative deviation seen in 10^7 uniform draws per state from the library.

| library | target (analytic) | direct, 10^7 traces/state | new library (rel. dev.) | 10^7 draws | phase-4 library |
|---|---|---|---|---|---|
| p=0.001_T1=inf | 0.5000% | 0.5018% (+0.36% +- 0.32%, z = +1.1) | 0.50001% (+0.0023%) | -0.26% | 0.5126% (+2.52%) |
| p=0.001_T1=20 | 0.5000% | 0.4989% (-0.22% +- 0.32%, z = -0.7) | 0.49999% (-0.0025%) | +0.15% | 0.5128% (+2.57%) |
| p=0.001_T1=50 | 0.5000% | 0.4977% (-0.46% +- 0.32%, z = -1.4) | 0.50001% (+0.0023%) | +0.16% | 0.4963% (-0.73%) |
| p=0.001_T1=100 | 0.5000% | 0.5000% (+0.00% +- 0.32%, z = +0.0) | 0.50001% (+0.0023%) | +0.11% | 0.4992% (-0.17%) |
| p=0.001_T1=200 | 0.5000% | 0.4995% (-0.09% +- 0.32%, z = -0.3) | 0.49999% (-0.0025%) | -0.05% | 0.5088% (+1.76%) |
| p=0.0005_T1=20 | 0.7413% | 0.7399% (-0.20% +- 0.26%, z = -0.8) | 0.74136% (+0.0019%) | +0.20% | 0.7476% (+0.84%) |
| p=0.0005_T1=50 | 0.2500% | 0.2506% (+0.22% +- 0.45%, z = +0.5) | 0.25001% (+0.0023%) | +0.97% | 0.2452% (-1.92%) |
| p=0.0005_T1=100 | 0.2500% | 0.2503% (+0.14% +- 0.45%, z = +0.3) | 0.25001% (+0.0023%) | -0.44% | 0.2498% (-0.07%) |
| p=0.0005_T1=200 | 0.2500% | 0.2489% (-0.43% +- 0.45%, z = -1.0) | 0.25001% (+0.0023%) | +0.13% | 0.2504% (+0.17%) |
| device | 1.2000% | 1.2034% (+0.29% +- 0.20%, z = +1.4) | 1.20001% (+0.0007%) | -0.04% | 1.1936% (-0.53%) |

New libraries within 0.5% of target: **True** (largest deviation 0.0025%). Direct generation consistent with the analytic value at 3 sigma: **True** (max |z| = 1.45 over 10 libraries). The p = 5e-4, T1 = 20 us row is the pre-registered infeasible point (target = the fallback total error, not 5p).

**Test (a)**, perfect readout, measurement pipeline vs Stim's detector sampler, seed for seed:

| d | identical shots | result |
|---|---|---|
| 7 | 1000000/1000000 | PASS |
| 11 | 1000000/1000000 | PASS |

**Test (b)**, T1 = inf, boxcar D0 `[trace T1=inf, D0]` vs the DEM pipeline `[SI1000 DEM]`, upstream Pinball, p = 1e-3. Two-sample test; pass = |z| < 3 on coverage and on wrong windows.

| d | run | shots | DEM coverage % | trace coverage % | difference (pp) | z | wrong windows DEM / trace | trace misread rate | result |
|---|---|---|---|---|---|---|---|---|---|
| 7 | phase-4 shot count and seeds | 1,000,000 | 92.390 +- 0.027 | 92.398 +- 0.027 | +0.008 +- 0.037 | +0.21 | 20 / 15 (z = -0.85) | 0.4998% | PASS |
| 7 | phase 4 (old library), quoted | 1,000,000 | 92.390 | 92.309 | -0.082 | -2.18 |  | 0.5124% | PASS |
| 7 | extended | 3,000,000 | 92.413 +- 0.015 | 92.412 +- 0.015 | -0.000 +- 0.022 | -0.02 | 53 / 45 (z = -0.81) | 0.5001% | PASS |
| 11 | phase-4 shot count and seeds | 300,000 | 70.646 +- 0.083 | 70.637 +- 0.083 | -0.009 +- 0.118 | -0.07 | 0 / 0 (z = +0.00) | 0.5004% | PASS |
| 11 | phase 4 (old library), quoted | 300,000 | 70.646 | 70.231 | -0.415 | -3.52 |  | 0.5125% | FAIL |
| 11 | extended | 1,000,000 | 70.654 +- 0.046 | 70.666 +- 0.046 | +0.012 +- 0.064 | +0.19 | 0 / 0 (z = +0.00) | 0.5002% | PASS |

**Pipeline status: VALIDATED** (all runs of test (b) pass).

## B1. Discriminator ROC and sanity checks (no QEC)

Flag rule R: confidence-of-misread > t. Rule HR: the same, or herald set. TPR = flagged fraction of that discriminator's own misreads; FPR = flagged fraction of its own correct readouts. 2.1M traces per prepared state. `+-` is one binomial standard error.

### p = 0.001, T1 = 20 us `[trace T1=20]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.0063 / 0.9937 | 0.5000 | 0.8530 | 0.020 +- 0.001 | 0.141 +- 0.002 | 0.381 +- 0.003 | none | 0.003 / 0.244 | 0.003 / 0.244 | 4.70e-03 (0.94) |
| D0L | 0.0538 / 0.8412 | 0.4475 | 0.9153 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.355 +- 0.003 | none | 0.478 / 0.991 | 0.478 / 0.991 | 1.91e-04 (0.04) |
| D1 | 0.0048 / 1.0248 | 0.5148 | 0.8389 | 0.018 +- 0.001 | 0.141 +- 0.002 | 0.367 +- 0.003 | none | 0.002 / 0.224 | 0.002 / 0.224 | 4.88e-03 (0.95) |
| D3K4 | 0.1277 / 0.5473 | 0.3375 | 0.8813 | 0.042 +- 0.002 | 0.182 +- 0.003 | 0.297 +- 0.004 | 5.14e-03 / 0.181 | 0.495 / 0.995 | 0.497 / 0.995 | 3.92e-04 (0.12) |
| D3K8 | 0.1010 / 0.5368 | 0.3189 | 0.8713 | 0.040 +- 0.002 | 0.148 +- 0.003 | 0.239 +- 0.004 | 5.42e-03 / 0.151 | 0.506 / 1.000 | 0.509 / 1.000 | 4.13e-04 (0.13) |
| D2cK8 | 0.0695 / 0.5455 | 0.3075 | 0.9389 | 0.032 +- 0.002 | 0.185 +- 0.003 | 0.488 +- 0.004 | 5.64e-03 / 0.149 | 0.322 / 0.954 | 0.325 / 0.954 | 1.80e-04 (0.06) |
| D2cK16 | 0.0674 / 0.5333 | 0.3003 | 0.9385 | 0.032 +- 0.002 | 0.195 +- 0.004 | 0.493 +- 0.004 | 5.76e-03 / 0.151 | 0.352 / 0.964 | 0.356 / 0.964 | 5.66e-05 (0.02) |
| D2cK32 | 0.0679 / 0.5273 | 0.2976 | 0.9392 | 0.029 +- 0.002 | 0.192 +- 0.004 | 0.494 +- 0.004 | 5.79e-03 / 0.152 | 0.353 / 0.965 | 0.357 / 0.965 | 5.84e-05 (0.02) |
| D2f | 0.0690 / 0.5276 | 0.2983 | 0.9385 | 0.031 +- 0.002 | 0.194 +- 0.004 | 0.490 +- 0.004 | 5.74e-03 / 0.154 | 0.487 / 0.998 | 0.490 / 0.998 | 4.32e-04 (0.14) |
| D2 | 0.0675 / 0.5250 | 0.2962 | 0.9395 | 0.031 +- 0.002 | 0.192 +- 0.004 | 0.495 +- 0.004 | 5.80e-03 / 0.151 | 0.352 / 0.965 | 0.355 / 0.965 | 5.89e-05 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 9876 / 1329 | -80.7 | +0.0 | -0.012 (z = -6.3) | -0.050 (z = -11.7) | -0.114 (z = -20.4) |
| D0L | 7703 / 1356 | -66.7 | +0.0 | -0.031 (z = -20.1) | -0.192 (z = -54.3) | -0.140 (z = -24.5) |
| D1 | 10483 / 1315 | -84.4 | +0.0 | -0.013 (z = -7.3) | -0.051 (z = -12.0) | -0.128 (z = -23.0) |
| D3K4 | 2842 / 1111 | -27.5 | +0.0 | +0.011 (z = +4.7) | -0.009 (z = -2.0) | -0.198 (z = -33.5) |
| D3K8 | 1847 / 896 | -18.2 | +0.0 | +0.009 (z = +3.7) | -0.043 (z = -9.2) | -0.256 (z = -44.0) |
| D2cK8 | 1176 / 702 | -10.9 | +0.0 | +0.001 (z = +0.4) | -0.006 (z = -1.3) | -0.007 (z = -1.1) |
| D2cK16 | 600 / 427 | -5.4 | +0.0 | +0.000 (z = +0.1) | +0.003 (z = +0.6) | -0.002 (z = -0.3) |
| D2cK32 | 321 / 261 | -2.5 | +0.1 | -0.002 (z = -1.0) | -0.000 (z = -0.0) | -0.000 (z = -0.1) |
| D2f | 376 / 288 | -3.4 | +0.0 | -0.000 (z = -0.2) | +0.002 (z = +0.4) | -0.004 (z = -0.7) |

### p = 0.001, T1 = 50 us `[trace T1=50]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.3030 / 0.6970 | 0.5000 | 0.9159 | 0.018 +- 0.001 | 0.153 +- 0.002 | 0.563 +- 0.003 | none | 0.067 / 0.775 | 0.067 / 0.775 | 1.81e-03 (0.36) |
| D0L | 0.3030 / 0.6970 | 0.5000 | 0.9454 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.547 +- 0.003 | none | 0.454 / 0.984 | 0.454 / 0.984 | 2.31e-04 (0.05) |
| D1 | 0.2752 / 0.6806 | 0.4779 | 0.9055 | 0.020 +- 0.001 | 0.161 +- 0.003 | 0.552 +- 0.004 | none | 0.061 / 0.747 | 0.061 / 0.747 | 1.90e-03 (0.40) |
| D3K4 | 0.3827 / 0.6122 | 0.4975 | 0.9428 | 0.042 +- 0.001 | 0.193 +- 0.003 | 0.593 +- 0.003 | 1.33e-03 / 0.100 | 0.475 / 0.986 | 0.475 / 0.986 | 2.97e-04 (0.06) |
| D3K8 | 0.3745 / 0.5935 | 0.4840 | 0.9412 | 0.038 +- 0.001 | 0.195 +- 0.003 | 0.593 +- 0.003 | 1.40e-03 / 0.103 | 0.486 / 0.986 | 0.486 / 0.986 | 3.05e-04 (0.06) |
| D2cK8 | 0.3167 / 0.6147 | 0.4657 | 0.9611 | 0.020 +- 0.001 | 0.165 +- 0.003 | 0.602 +- 0.004 | 1.61e-03 / 0.074 | 0.299 / 0.968 | 0.300 / 0.968 | 1.06e-04 (0.02) |
| D2cK16 | 0.3132 / 0.6046 | 0.4589 | 0.9613 | 0.022 +- 0.001 | 0.171 +- 0.003 | 0.607 +- 0.004 | 1.64e-03 / 0.074 | 0.292 / 0.966 | 0.292 / 0.966 | 8.43e-05 (0.02) |
| D2cK32 | 0.3121 / 0.6008 | 0.4564 | 0.9616 | 0.023 +- 0.001 | 0.173 +- 0.003 | 0.607 +- 0.004 | 1.68e-03 / 0.076 | 0.288 / 0.965 | 0.288 / 0.965 | 6.42e-05 (0.01) |
| D2f | 0.3095 / 0.5993 | 0.4544 | 0.9613 | 0.022 +- 0.001 | 0.169 +- 0.003 | 0.608 +- 0.004 | 1.68e-03 / 0.076 | 0.375 / 0.981 | 0.375 / 0.981 | 2.05e-04 (0.05) |
| D2 | 0.3092 / 0.5980 | 0.4536 | 0.9616 | 0.020 +- 0.001 | 0.168 +- 0.003 | 0.607 +- 0.004 | 1.70e-03 / 0.076 | 0.286 / 0.964 | 0.286 / 0.964 | 5.43e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4127 / 2182 | -24.5 | +0.0 | -0.002 (z = -1.6) | -0.015 (z = -4.0) | -0.045 (z = -9.1) |
| D0L | 4127 / 2182 | -24.5 | +0.0 | -0.020 (z = -19.6) | -0.168 (z = -62.0) | -0.060 (z = -12.2) |
| D1 | 1735 / 718 | -20.5 | +0.0 | -0.000 (z = -0.1) | -0.007 (z = -2.0) | -0.056 (z = -11.1) |
| D3K4 | 3924 / 2086 | -23.7 | +0.0 | +0.022 (z = +13.0) | +0.025 (z = +6.6) | -0.014 (z = -2.9) |
| D3K8 | 2980 / 1706 | -18.6 | +0.0 | +0.018 (z = +10.8) | +0.027 (z = +7.0) | -0.014 (z = -2.8) |
| D2cK8 | 1865 / 1359 | -8.9 | +0.3 | +0.000 (z = +0.2) | -0.003 (z = -0.7) | -0.005 (z = -1.0) |
| D2cK16 | 997 / 775 | -5.3 | +0.1 | +0.002 (z = +1.5) | +0.003 (z = +0.9) | -0.001 (z = -0.1) |
| D2cK32 | 571 / 454 | -3.7 | +0.0 | +0.003 (z = +2.0) | +0.005 (z = +1.2) | -0.000 (z = -0.0) |
| D2f | 124 / 91 | -2.3 | +0.0 | +0.002 (z = +1.4) | +0.001 (z = +0.2) | +0.000 (z = +0.0) |

### p = 0.001, T1 = 100 us `[trace T1=100]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.4016 / 0.5984 | 0.5000 | 0.9505 | 0.020 +- 0.001 | 0.168 +- 0.003 | 0.646 +- 0.003 | none | 0.085 / 0.887 | 0.085 / 0.887 | 8.99e-04 (0.18) |
| D0L | 0.4016 / 0.5984 | 0.5000 | 0.9631 | 0.000 +- 0.000 | 0.092 +- 0.002 | 0.607 +- 0.003 | none | 0.328 / 0.968 | 0.328 / 0.968 | 2.23e-04 (0.04) |
| D1 | 0.3640 / 0.5634 | 0.4637 | 0.9441 | 0.020 +- 0.001 | 0.174 +- 0.003 | 0.645 +- 0.003 | none | 0.078 / 0.871 | 0.078 / 0.871 | 9.22e-04 (0.20) |
| D3K4 | 0.4762 / 0.5451 | 0.5106 | 0.9637 | 0.057 +- 0.002 | 0.206 +- 0.003 | 0.668 +- 0.003 | 8.64e-04 / 0.100 | 0.345 / 0.970 | 0.345 / 0.970 | 2.52e-04 (0.05) |
| D3K8 | 0.4595 / 0.5287 | 0.4941 | 0.9629 | 0.052 +- 0.002 | 0.208 +- 0.003 | 0.673 +- 0.003 | 8.87e-04 / 0.099 | 0.333 / 0.966 | 0.333 / 0.966 | 2.35e-04 (0.05) |
| D2cK8 | 0.3892 / 0.5504 | 0.4698 | 0.9719 | 0.022 +- 0.001 | 0.171 +- 0.003 | 0.658 +- 0.003 | 1.15e-03 / 0.054 | 0.210 / 0.964 | 0.210 / 0.964 | 7.94e-05 (0.02) |
| D2cK16 | 0.3822 / 0.5387 | 0.4605 | 0.9722 | 0.017 +- 0.001 | 0.171 +- 0.003 | 0.658 +- 0.003 | 1.17e-03 / 0.052 | 0.200 / 0.963 | 0.200 / 0.963 | 6.54e-05 (0.01) |
| D2cK32 | 0.3830 / 0.5385 | 0.4608 | 0.9726 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.663 +- 0.003 | 1.16e-03 / 0.053 | 0.198 / 0.963 | 0.198 / 0.963 | 8.43e-05 (0.02) |
| D2f | 0.3818 / 0.5351 | 0.4584 | 0.9724 | 0.022 +- 0.001 | 0.177 +- 0.003 | 0.663 +- 0.003 | 1.15e-03 / 0.052 | 0.232 / 0.970 | 0.232 / 0.970 | 1.35e-04 (0.03) |
| D2 | 0.3816 / 0.5358 | 0.4587 | 0.9726 | 0.023 +- 0.001 | 0.180 +- 0.003 | 0.664 +- 0.003 | 1.16e-03 / 0.054 | 0.197 / 0.963 | 0.197 / 0.963 | 5.77e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4109 / 2377 | -21.5 | +0.0 | -0.002 (z = -1.7) | -0.012 (z = -3.2) | -0.018 (z = -3.8) |
| D0L | 4109 / 2377 | -21.5 | +0.0 | -0.023 (z = -21.1) | -0.088 (z = -25.7) | -0.057 (z = -11.9) |
| D1 | 583 / 375 | -6.7 | +0.0 | -0.003 (z = -1.7) | -0.006 (z = -1.6) | -0.019 (z = -3.9) |
| D3K4 | 4495 / 2318 | -26.4 | +0.0 | +0.034 (z = +18.0) | +0.027 (z = +6.8) | +0.004 (z = +0.9) |
| D3K8 | 3408 / 1923 | -20.3 | +0.0 | +0.029 (z = +15.5) | +0.028 (z = +7.1) | +0.009 (z = +1.9) |
| D2cK8 | 2030 / 1565 | -7.8 | +0.0 | -0.001 (z = -0.6) | -0.008 (z = -2.2) | -0.005 (z = -1.1) |
| D2cK16 | 1025 / 952 | -1.6 | +0.1 | -0.005 (z = -3.8) | -0.009 (z = -2.3) | -0.005 (z = -1.1) |
| D2cK32 | 619 / 533 | -2.5 | +0.4 | -0.001 (z = -0.7) | +0.004 (z = +1.0) | -0.001 (z = -0.1) |
| D2f | 43 / 55 | +1.2 | +0.1 | -0.001 (z = -0.7) | -0.002 (z = -0.6) | -0.000 (z = -0.1) |

### p = 0.001, T1 = 200 us `[trace T1=200]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.4508 / 0.5492 | 0.5000 | 0.9696 | 0.024 +- 0.001 | 0.172 +- 0.003 | 0.680 +- 0.003 | none | 0.094 / 0.942 | 0.094 / 0.942 | 4.65e-04 (0.09) |
| D0L | 0.4508 / 0.5492 | 0.5000 | 0.9742 | 0.000 +- 0.000 | 0.048 +- 0.001 | 0.629 +- 0.003 | none | 0.168 / 0.961 | 0.168 / 0.961 | 1.81e-04 (0.04) |
| D1 | 0.4109 / 0.5096 | 0.4603 | 0.9665 | 0.022 +- 0.001 | 0.181 +- 0.003 | 0.695 +- 0.003 | none | 0.087 / 0.932 | 0.087 / 0.932 | 4.78e-04 (0.10) |
| D3K4 | 0.5204 / 0.5084 | 0.5144 | 0.9759 | 0.066 +- 0.002 | 0.210 +- 0.003 | 0.710 +- 0.003 | 6.94e-04 / 0.093 | 0.177 / 0.962 | 0.177 / 0.962 | 1.76e-04 (0.03) |
| D3K8 | 0.5088 / 0.4941 | 0.5015 | 0.9758 | 0.066 +- 0.002 | 0.217 +- 0.003 | 0.714 +- 0.003 | 6.81e-04 / 0.096 | 0.169 / 0.962 | 0.169 / 0.962 | 2.07e-04 (0.04) |
| D2cK8 | 0.4292 / 0.5131 | 0.4711 | 0.9796 | 0.020 +- 0.001 | 0.175 +- 0.003 | 0.694 +- 0.003 | 1.00e-03 / 0.038 | 0.150 / 0.970 | 0.151 / 0.970 | 5.12e-05 (0.01) |
| D2cK16 | 0.4221 / 0.5015 | 0.4618 | 0.9797 | 0.021 +- 0.001 | 0.180 +- 0.003 | 0.700 +- 0.003 | 9.80e-04 / 0.039 | 0.146 / 0.969 | 0.146 / 0.969 | 5.37e-05 (0.01) |
| D2cK32 | 0.4176 / 0.5010 | 0.4593 | 0.9798 | 0.020 +- 0.001 | 0.185 +- 0.003 | 0.699 +- 0.003 | 1.00e-03 / 0.038 | 0.145 / 0.968 | 0.145 / 0.968 | 6.87e-05 (0.01) |
| D2f | 0.4185 / 0.4989 | 0.4587 | 0.9798 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.702 +- 0.003 | 1.00e-03 / 0.037 | 0.155 / 0.971 | 0.155 / 0.971 | 1.04e-04 (0.02) |
| D2 | 0.4182 / 0.4991 | 0.4586 | 0.9799 | 0.022 +- 0.001 | 0.184 +- 0.003 | 0.702 +- 0.003 | 9.93e-04 / 0.039 | 0.144 / 0.970 | 0.144 / 0.970 | 6.69e-05 (0.01) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 4253 / 2519 | -21.1 | +0.0 | +0.002 (z = +1.4) | -0.012 (z = -3.1) | -0.022 (z = -4.8) |
| D0L | 4253 / 2519 | -21.1 | +0.0 | -0.022 (z = -20.8) | -0.137 (z = -43.3) | -0.073 (z = -15.5) |
| D1 | 222 / 153 | -3.6 | +0.0 | +0.000 (z = +0.3) | -0.003 (z = -0.8) | -0.007 (z = -1.5) |
| D3K4 | 4825 / 2488 | -27.3 | +0.0 | +0.044 (z = +21.9) | +0.025 (z = +6.5) | +0.008 (z = +1.8) |
| D3K8 | 3762 / 1966 | -23.7 | +0.0 | +0.044 (z = +21.8) | +0.032 (z = +8.1) | +0.012 (z = +2.7) |
| D2cK8 | 2160 / 1637 | -8.5 | +0.3 | -0.002 (z = -1.7) | -0.009 (z = -2.4) | -0.008 (z = -1.6) |
| D2cK16 | 1156 / 1023 | -2.8 | +0.3 | -0.001 (z = -0.7) | -0.004 (z = -1.1) | -0.002 (z = -0.5) |
| D2cK32 | 657 / 630 | -0.8 | +0.4 | -0.002 (z = -1.3) | +0.001 (z = +0.1) | -0.003 (z = -0.6) |
| D2f | 21 / 18 | -0.5 | +0.4 | -0.000 (z = -0.2) | +0.000 (z = +0.0) | +0.000 (z = +0.1) |

### p = 0.0005, T1 = 20 us `[trace T1=20]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.2500 / 1.2327 | 0.7414 | 0.8648 | 0.014 +- 0.001 | 0.109 +- 0.002 | 0.406 +- 0.003 | none | 0.057 / 0.617 | 0.057 / 0.617 | 4.50e-03 (0.61) |
| D0L | 0.3441 / 1.1284 | 0.7363 | 0.9202 | 0.000 +- 0.000 | 0.064 +- 0.001 | 0.403 +- 0.003 | none | 0.524 / 0.996 | 0.524 / 0.996 | 1.61e-04 (0.02) |
| D1 | 0.2236 / 1.2373 | 0.7304 | 0.8510 | 0.013 +- 0.001 | 0.108 +- 0.002 | 0.389 +- 0.003 | none | 0.052 / 0.580 | 0.052 / 0.580 | 4.68e-03 (0.64) |
| D3K4 | 0.3340 / 1.0386 | 0.6863 | 0.9099 | 0.012 +- 0.001 | 0.119 +- 0.002 | 0.417 +- 0.003 | 2.72e-03 / 0.075 | 0.534 / 0.998 | 0.534 / 0.998 | 2.75e-04 (0.04) |
| D3K8 | 0.3256 / 1.0016 | 0.6636 | 0.9062 | 0.013 +- 0.001 | 0.112 +- 0.002 | 0.412 +- 0.003 | 2.90e-03 / 0.079 | 0.533 / 0.998 | 0.534 / 0.998 | 4.22e-04 (0.06) |
| D2cK8 | 0.3238 / 0.9809 | 0.6523 | 0.9438 | 0.014 +- 0.001 | 0.122 +- 0.002 | 0.492 +- 0.003 | 3.09e-03 / 0.077 | 0.443 / 0.986 | 0.443 / 0.986 | 1.49e-04 (0.02) |
| D2cK16 | 0.3206 / 0.9654 | 0.6430 | 0.9443 | 0.015 +- 0.001 | 0.127 +- 0.002 | 0.499 +- 0.003 | 3.10e-03 / 0.077 | 0.464 / 0.989 | 0.464 / 0.989 | 7.38e-05 (0.01) |
| D2cK32 | 0.3202 / 0.9600 | 0.6401 | 0.9448 | 0.017 +- 0.001 | 0.130 +- 0.002 | 0.501 +- 0.003 | 3.15e-03 / 0.076 | 0.466 / 0.990 | 0.467 / 0.990 | 1.05e-04 (0.02) |
| D2f | 0.3200 / 0.9594 | 0.6397 | 0.9447 | 0.015 +- 0.001 | 0.131 +- 0.002 | 0.502 +- 0.003 | 3.13e-03 / 0.079 | 0.528 / 0.997 | 0.529 / 0.997 | 5.70e-04 (0.09) |
| D2 | 0.3190 / 0.9590 | 0.6390 | 0.9451 | 0.015 +- 0.001 | 0.131 +- 0.002 | 0.503 +- 0.003 | 3.16e-03 / 0.078 | 0.467 / 0.990 | 0.468 / 0.990 | 1.21e-04 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 7304 / 3009 | -42.3 | +0.0 | -0.001 (z = -0.7) | -0.022 (z = -8.0) | -0.097 (z = -23.4) |
| D0L | 7146 / 3064 | -40.4 | +0.0 | -0.015 (z = -20.2) | -0.067 (z = -27.0) | -0.099 (z = -24.0) |
| D1 | 5844 / 2007 | -43.3 | +0.0 | -0.002 (z = -2.5) | -0.023 (z = -8.4) | -0.114 (z = -27.5) |
| D3K4 | 4561 / 2574 | -23.5 | +0.0 | -0.003 (z = -2.6) | -0.012 (z = -4.3) | -0.086 (z = -20.4) |
| D3K8 | 3107 / 2073 | -14.4 | +0.0 | -0.002 (z = -2.0) | -0.019 (z = -6.7) | -0.091 (z = -21.4) |
| D2cK8 | 2324 / 1763 | -8.8 | +0.0 | -0.001 (z = -0.9) | -0.009 (z = -3.2) | -0.010 (z = -2.4) |
| D2cK16 | 1204 / 1034 | -3.6 | +0.1 | +0.000 (z = +0.1) | -0.004 (z = -1.4) | -0.004 (z = -0.9) |
| D2cK32 | 645 / 596 | -1.4 | +0.3 | +0.002 (z = +1.9) | -0.002 (z = -0.5) | -0.002 (z = -0.4) |
| D2f | 341 / 311 | -1.2 | +0.4 | +0.000 (z = +0.2) | -0.000 (z = -0.1) | -0.000 (z = -0.1) |

### p = 0.0005, T1 = 50 us `[trace T1=50]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.0521 / 0.4479 | 0.2500 | 0.8653 | 0.037 +- 0.002 | 0.204 +- 0.004 | 0.428 +- 0.005 | none | 0.013 / 0.455 | 0.013 / 0.455 | 1.85e-03 (0.74) |
| D0L | 0.0521 / 0.4479 | 0.2500 | 0.9264 | 0.000 +- 0.000 | 0.000 +- 0.000 | 0.425 +- 0.005 | none | 0.382 / 0.957 | 0.382 / 0.957 | 1.97e-04 (0.08) |
| D1 | 0.0458 / 0.4522 | 0.2490 | 0.8506 | 0.037 +- 0.002 | 0.186 +- 0.004 | 0.406 +- 0.005 | none | 0.011 / 0.418 | 0.011 / 0.418 | 1.93e-03 (0.77) |
| D3K4 | 0.1534 / 0.3212 | 0.2373 | 0.9182 | 0.099 +- 0.003 | 0.328 +- 0.005 | 0.488 +- 0.005 | 1.87e-03 / 0.226 | 0.418 / 0.965 | 0.418 / 0.965 | 2.58e-04 (0.11) |
| D3K8 | 0.1415 / 0.3065 | 0.2240 | 0.9112 | 0.096 +- 0.003 | 0.318 +- 0.005 | 0.452 +- 0.005 | 2.01e-03 / 0.219 | 0.438 / 0.971 | 0.438 / 0.971 | 4.29e-04 (0.19) |
| D2cK8 | 0.0761 / 0.3341 | 0.2051 | 0.9505 | 0.048 +- 0.002 | 0.257 +- 0.005 | 0.581 +- 0.005 | 2.21e-03 / 0.161 | 0.221 / 0.924 | 0.221 / 0.924 | 1.11e-04 (0.05) |
| D2cK16 | 0.0753 / 0.3262 | 0.2007 | 0.9506 | 0.039 +- 0.002 | 0.259 +- 0.005 | 0.586 +- 0.005 | 2.27e-03 / 0.168 | 0.211 / 0.918 | 0.212 / 0.918 | 7.17e-05 (0.04) |
| D2cK32 | 0.0766 / 0.3243 | 0.2005 | 0.9515 | 0.044 +- 0.002 | 0.264 +- 0.005 | 0.590 +- 0.005 | 2.30e-03 / 0.173 | 0.206 / 0.918 | 0.207 / 0.918 | 5.89e-05 (0.03) |
| D2f | 0.0774 / 0.3236 | 0.2005 | 0.9514 | 0.043 +- 0.002 | 0.268 +- 0.005 | 0.587 +- 0.005 | 2.26e-03 / 0.172 | 0.288 / 0.949 | 0.288 / 0.949 | 2.23e-04 (0.11) |
| D2 | 0.0766 / 0.3234 | 0.2000 | 0.9519 | 0.044 +- 0.002 | 0.269 +- 0.005 | 0.591 +- 0.005 | 2.28e-03 / 0.174 | 0.203 / 0.918 | 0.204 / 0.918 | 5.01e-05 (0.03) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2996 / 898 | -33.6 | +0.0 | -0.007 (z = -2.4) | -0.065 (z = -10.4) | -0.163 (z = -22.6) |
| D0L | 2996 / 898 | -33.6 | +0.0 | -0.044 (z = -19.7) | -0.269 (z = -55.5) | -0.167 (z = -23.1) |
| D1 | 2703 / 646 | -35.5 | +0.0 | -0.007 (z = -2.4) | -0.082 (z = -13.4) | -0.185 (z = -25.7) |
| D3K4 | 2501 / 936 | -26.7 | +0.0 | +0.054 (z = +14.6) | +0.059 (z = +8.7) | -0.103 (z = -14.0) |
| D3K8 | 1801 / 794 | -19.8 | +0.0 | +0.052 (z = +13.7) | +0.049 (z = +7.2) | -0.140 (z = -18.8) |
| D2cK8 | 731 / 517 | -6.1 | +0.0 | +0.004 (z = +1.3) | -0.012 (z = -1.7) | -0.010 (z = -1.3) |
| D2cK16 | 359 / 327 | -1.2 | +0.0 | -0.005 (z = -1.8) | -0.010 (z = -1.5) | -0.006 (z = -0.8) |
| D2cK32 | 212 / 192 | -1.0 | +0.2 | +0.000 (z = +0.1) | -0.004 (z = -0.7) | -0.001 (z = -0.1) |
| D2f | 136 / 115 | -1.3 | +1.0 | -0.001 (z = -0.5) | -0.001 (z = -0.1) | -0.004 (z = -0.6) |

### p = 0.0005, T1 = 100 us `[trace T1=100]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.1511 / 0.3489 | 0.2500 | 0.9215 | 0.035 +- 0.002 | 0.253 +- 0.004 | 0.637 +- 0.005 | none | 0.035 / 0.748 | 0.035 / 0.748 | 9.25e-04 (0.37) |
| D0L | 0.1511 / 0.3489 | 0.2500 | 0.9502 | 0.000 +- 0.000 | 0.164 +- 0.004 | 0.581 +- 0.005 | none | 0.272 / 0.940 | 0.272 / 0.940 | 1.56e-04 (0.06) |
| D1 | 0.1369 / 0.3365 | 0.2367 | 0.9096 | 0.039 +- 0.002 | 0.267 +- 0.004 | 0.620 +- 0.005 | none | 0.031 / 0.713 | 0.031 / 0.713 | 9.63e-04 (0.41) |
| D3K4 | 0.2415 / 0.2913 | 0.2664 | 0.9522 | 0.120 +- 0.003 | 0.362 +- 0.005 | 0.695 +- 0.004 | 9.96e-04 / 0.192 | 0.308 / 0.948 | 0.308 / 0.948 | 2.83e-04 (0.11) |
| D3K8 | 0.2379 / 0.2794 | 0.2586 | 0.9512 | 0.115 +- 0.003 | 0.375 +- 0.005 | 0.698 +- 0.004 | 1.07e-03 / 0.197 | 0.304 / 0.945 | 0.304 / 0.945 | 2.37e-04 (0.09) |
| D2cK8 | 0.1578 / 0.3047 | 0.2312 | 0.9684 | 0.043 +- 0.002 | 0.283 +- 0.005 | 0.695 +- 0.005 | 1.34e-03 / 0.108 | 0.153 / 0.935 | 0.154 / 0.935 | 7.25e-05 (0.03) |
| D2cK16 | 0.1548 / 0.2986 | 0.2267 | 0.9688 | 0.046 +- 0.002 | 0.285 +- 0.005 | 0.703 +- 0.005 | 1.35e-03 / 0.110 | 0.143 / 0.931 | 0.143 / 0.931 | 5.30e-05 (0.02) |
| D2cK32 | 0.1538 / 0.2966 | 0.2252 | 0.9690 | 0.042 +- 0.002 | 0.289 +- 0.005 | 0.703 +- 0.005 | 1.37e-03 / 0.113 | 0.140 / 0.930 | 0.141 / 0.930 | 4.66e-05 (0.02) |
| D2f | 0.1529 / 0.2965 | 0.2247 | 0.9687 | 0.043 +- 0.002 | 0.291 +- 0.005 | 0.705 +- 0.005 | 1.36e-03 / 0.111 | 0.171 / 0.940 | 0.171 / 0.940 | 1.27e-04 (0.06) |
| D2 | 0.1527 / 0.2961 | 0.2244 | 0.9689 | 0.043 +- 0.002 | 0.290 +- 0.005 | 0.705 +- 0.005 | 1.37e-03 / 0.111 | 0.139 / 0.930 | 0.140 / 0.930 | 5.15e-05 (0.02) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2169 / 1095 | -18.8 | +0.0 | -0.008 (z = -3.0) | -0.037 (z = -5.9) | -0.068 (z = -10.2) |
| D0L | 2169 / 1095 | -18.8 | +0.0 | -0.043 (z = -20.6) | -0.126 (z = -21.4) | -0.124 (z = -18.5) |
| D1 | 847 / 331 | -15.0 | +0.0 | -0.005 (z = -1.6) | -0.023 (z = -3.6) | -0.085 (z = -12.6) |
| D3K4 | 2927 / 1166 | -27.5 | +0.0 | +0.077 (z = +20.7) | +0.072 (z = +11.0) | -0.010 (z = -1.6) |
| D3K8 | 2486 / 1050 | -24.1 | +0.0 | +0.072 (z = +19.4) | +0.085 (z = +12.9) | -0.007 (z = -1.0) |
| D2cK8 | 962 / 675 | -7.1 | +0.0 | -0.000 (z = -0.0) | -0.007 (z = -1.1) | -0.010 (z = -1.5) |
| D2cK16 | 505 / 409 | -3.2 | +0.3 | +0.003 (z = +1.0) | -0.004 (z = -0.7) | -0.002 (z = -0.4) |
| D2cK32 | 283 / 248 | -1.5 | +0.3 | -0.001 (z = -0.3) | -0.001 (z = -0.1) | -0.002 (z = -0.3) |
| D2f | 59 / 47 | -1.2 | +0.2 | -0.000 (z = -0.1) | +0.002 (z = +0.2) | -0.000 (z = -0.0) |

### p = 0.0005, T1 = 200 us `[trace T1=200]`

| disc | error % (prep 0 / prep 1) | error % (avg) | AUC (rule R) | TPR at FPR=1e-4 | TPR at FPR=1e-3 | TPR at FPR=1e-2 | herald floor FPR / TPR (rule HR) | phase-4 point (t=0.001) FPR / TPR | phase-4 point with herald FPR / TPR | ECE (ECE / error rate) |
|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.2006 / 0.2995 | 0.2500 | 0.9576 | 0.040 +- 0.002 | 0.271 +- 0.004 | 0.745 +- 0.004 | none | 0.045 / 0.872 | 0.045 / 0.872 | 4.66e-04 (0.19) |
| D0L | 0.2006 / 0.2995 | 0.2500 | 0.9691 | 0.000 +- 0.000 | 0.094 +- 0.003 | 0.726 +- 0.004 | none | 0.158 / 0.938 | 0.158 / 0.938 | 1.07e-04 (0.04) |
| D1 | 0.1807 / 0.2842 | 0.2325 | 0.9511 | 0.041 +- 0.002 | 0.288 +- 0.005 | 0.742 +- 0.004 | none | 0.040 / 0.853 | 0.040 / 0.853 | 5.02e-04 (0.22) |
| D3K4 | 0.2820 / 0.2680 | 0.2750 | 0.9713 | 0.135 +- 0.003 | 0.363 +- 0.004 | 0.768 +- 0.004 | 7.05e-04 / 0.175 | 0.151 / 0.934 | 0.151 / 0.934 | 2.47e-04 (0.09) |
| D3K8 | 0.2761 / 0.2617 | 0.2689 | 0.9717 | 0.136 +- 0.003 | 0.381 +- 0.005 | 0.792 +- 0.004 | 7.42e-04 / 0.178 | 0.143 / 0.930 | 0.143 / 0.930 | 1.83e-04 (0.07) |
| D2cK8 | 0.1937 / 0.2791 | 0.2364 | 0.9792 | 0.043 +- 0.002 | 0.298 +- 0.005 | 0.767 +- 0.004 | 1.08e-03 / 0.070 | 0.100 / 0.945 | 0.101 / 0.945 | 6.81e-05 (0.03) |
| D2cK16 | 0.1911 / 0.2727 | 0.2319 | 0.9793 | 0.045 +- 0.002 | 0.302 +- 0.005 | 0.773 +- 0.004 | 1.08e-03 / 0.068 | 0.096 / 0.943 | 0.096 / 0.943 | 8.22e-05 (0.04) |
| D2cK32 | 0.1877 / 0.2702 | 0.2290 | 0.9793 | 0.044 +- 0.002 | 0.296 +- 0.005 | 0.770 +- 0.004 | 1.10e-03 / 0.073 | 0.095 / 0.942 | 0.095 / 0.942 | 6.52e-05 (0.03) |
| D2f | 0.1882 / 0.2684 | 0.2283 | 0.9792 | 0.040 +- 0.002 | 0.296 +- 0.005 | 0.769 +- 0.004 | 1.10e-03 / 0.069 | 0.104 / 0.947 | 0.104 / 0.947 | 8.37e-05 (0.04) |
| D2 | 0.1877 / 0.2687 | 0.2282 | 0.9794 | 0.041 +- 0.002 | 0.295 +- 0.005 | 0.769 +- 0.004 | 1.08e-03 / 0.071 | 0.094 / 0.943 | 0.094 / 0.943 | 6.11e-05 (0.03) |

D2 sanity checks. Theorem violations (hard error or error-reject curve, beyond 3 sigma): **none**.

| disc k | misreads only k makes / only D2 makes | z (D2 error - k error; must be <= 0) | worst z of D2 above k on the error-reject curve (must be < 3) | TPR(k) - TPR(D2) at FPR=1e-4 | at 1e-3 | at 1e-2 |
|---|---|---|---|---|---|---|
| D0 | 2176 / 1260 | -15.6 | +0.0 | -0.001 (z = -0.4) | -0.024 (z = -3.8) | -0.025 (z = -4.1) |
| D0L | 2176 / 1260 | -15.6 | +0.0 | -0.041 (z = -20.2) | -0.201 (z = -36.9) | -0.043 (z = -7.1) |
| D1 | 327 / 147 | -8.3 | +0.0 | -0.000 (z = -0.0) | -0.007 (z = -1.1) | -0.027 (z = -4.4) |
| D3K4 | 3202 / 1238 | -29.5 | +0.0 | +0.094 (z = +25.0) | +0.068 (z = +10.6) | -0.001 (z = -0.2) |
| D3K8 | 2746 / 1037 | -27.8 | +0.0 | +0.095 (z = +25.0) | +0.086 (z = +13.1) | +0.023 (z = +3.9) |
| D2cK8 | 1115 / 768 | -8.0 | +0.0 | +0.003 (z = +0.9) | +0.003 (z = +0.5) | -0.003 (z = -0.4) |
| D2cK16 | 632 / 477 | -4.7 | +0.0 | +0.004 (z = +1.4) | +0.007 (z = +1.1) | +0.004 (z = +0.6) |
| D2cK32 | 318 / 285 | -1.3 | +0.1 | +0.003 (z = +1.2) | +0.001 (z = +0.2) | +0.000 (z = +0.1) |
| D2f | 27 / 22 | -0.7 | +0.2 | -0.001 (z = -0.2) | +0.001 (z = +0.2) | -0.000 (z = -0.1) |

### Device-calibrated library `[device]`

| disc | error % | AUC | TPR at 1e-4 | TPR at 1e-3 | TPR at 1e-2 | phase-4 point FPR / TPR |
|---|---|---|---|---|---|---|
| D0 | 1.2000 | 0.9071 | 0.009 | 0.075 | 0.419 | 0.156 / 0.835 |
| D0L | 1.1991 | 0.9341 | 0.000 | 0.013 | 0.357 | 0.589 / 0.998 |
| D1 | 1.1513 | 0.8981 | 0.009 | 0.075 | 0.419 | 0.145 / 0.811 |
| D3K4 | 1.1752 | 0.9302 | 0.008 | 0.079 | 0.428 | 0.589 / 0.998 |
| D3K8 | 1.1460 | 0.9291 | 0.009 | 0.079 | 0.431 | 0.590 / 0.998 |
| D2cK8 | 1.1353 | 0.9473 | 0.008 | 0.079 | 0.441 | 0.511 / 0.992 |
| D2cK16 | 1.1192 | 0.9478 | 0.009 | 0.079 | 0.443 | 0.525 / 0.994 |
| D2cK32 | 1.1123 | 0.9481 | 0.009 | 0.080 | 0.444 | 0.526 / 0.994 |
| D2f | 1.1102 | 0.9480 | 0.009 | 0.078 | 0.444 | 0.574 / 0.998 |
| D2 | 1.1095 | 0.9482 | 0.009 | 0.078 | 0.444 | 0.526 / 0.994 |

Theorem violations: **none**.

Plots: `artifacts/phase4b/plots/b1_roc_T1_*.png`, `b1_error_reject_T1_*.png`, `b1_reliability_T1_50.png`, `b1_phase4_operating_points.png`.

## B2. Cost per readout (analytic)

N = 105 samples of 4 ns, 12-bit samples. "Multipliers" = hardware multipliers needed when the multiply-accumulates (MACs) are spread over the window at the sample clock. D2c-K = the D2 model on K sub-window sums with K + 2 hypotheses.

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

## B3. What better readout buys the whole system (no rescue)

Hard bits only; no stage R. Paired samples: every discriminator reads the same physical traces. MWPM uses the standard SI1000 matching graph for every discriminator. z = paired (McNemar) z against D0 on the same shots; negative = fewer logical errors.

### d = 5, p = 1e-3, T1 = 20 us, 2,000,000 shots `[trace T1=20, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.0064 / 0.9934 | 0.4998 | 6.475e-04 +- 1.8e-05 (1295) | +0.0% (z = +0.0) | 97.562 | +0.000 +- 0.000 | 3.89e-04 (777) |
| D1 | 0.0048 / 1.0245 | 0.5146 | 6.660e-04 +- 1.8e-05 (1332) | +2.9% (z = +4.6) | 97.515 | -0.047 +- 0.002 | 4.00e-04 (800) |
| D3K4 | 0.1279 / 0.5473 | 0.3376 | 4.905e-04 +- 1.6e-05 (981) | -24.2% (z = -13.7) | 98.068 | +0.506 +- 0.007 | 3.07e-04 (615) |
| D3K8 | 0.1007 / 0.5369 | 0.3188 | 4.790e-04 +- 1.5e-05 (958) | -26.0% (z = -14.9) | 98.116 | +0.554 +- 0.006 | 3.05e-04 (610) |
| D2cK8 | 0.0692 / 0.5457 | 0.3075 | 4.700e-04 +- 1.5e-05 (940) | -27.4% (z = -16.2) | 98.140 | +0.577 +- 0.006 | 2.96e-04 (591) |
| D2cK16 | 0.0671 / 0.5338 | 0.3004 | 4.625e-04 +- 1.5e-05 (925) | -28.6% (z = -16.9) | 98.158 | +0.595 +- 0.006 | 2.92e-04 (584) |
| D2cK32 | 0.0680 / 0.5275 | 0.2977 | 4.595e-04 +- 1.5e-05 (919) | -29.0% (z = -17.2) | 98.169 | +0.607 +- 0.006 | 2.91e-04 (581) |
| D2 | 0.0674 / 0.5252 | 0.2963 | 4.555e-04 +- 1.5e-05 (911) | -29.7% (z = -17.5) | 98.172 | +0.610 +- 0.006 | 2.89e-04 (579) |

### d = 5, p = 1e-3, T1 = 50 us, 2,000,000 shots `[trace T1=50, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.3018 / 0.6969 | 0.4993 | 6.540e-04 +- 1.8e-05 (1308) | +0.0% (z = +0.0) | 97.606 | +0.000 +- 0.000 | 3.86e-04 (772) |
| D1 | 0.2747 / 0.6811 | 0.4779 | 6.315e-04 +- 1.8e-05 (1263) | -3.4% (z = -2.8) | 97.672 | +0.066 +- 0.004 | 3.74e-04 (748) |
| D3K4 | 0.3820 / 0.6125 | 0.4972 | 6.315e-04 +- 1.8e-05 (1263) | -3.4% (z = -2.6) | 97.627 | +0.021 +- 0.005 | 3.92e-04 (785) |
| D3K8 | 0.3738 / 0.5938 | 0.4838 | 6.240e-04 +- 1.8e-05 (1248) | -4.6% (z = -3.2) | 97.659 | +0.053 +- 0.005 | 3.79e-04 (758) |
| D2cK8 | 0.3155 / 0.6151 | 0.4653 | 6.050e-04 +- 1.7e-05 (1210) | -7.5% (z = -6.0) | 97.711 | +0.105 +- 0.004 | 3.65e-04 (731) |
| D2cK16 | 0.3119 / 0.6050 | 0.4584 | 5.960e-04 +- 1.7e-05 (1192) | -8.9% (z = -6.8) | 97.731 | +0.125 +- 0.005 | 3.60e-04 (720) |
| D2cK32 | 0.3110 / 0.6013 | 0.4561 | 6.005e-04 +- 1.7e-05 (1201) | -8.2% (z = -6.1) | 97.735 | +0.130 +- 0.005 | 3.63e-04 (727) |
| D2 | 0.3085 / 0.5986 | 0.4536 | 5.990e-04 +- 1.7e-05 (1198) | -8.4% (z = -6.2) | 97.743 | +0.137 +- 0.005 | 3.63e-04 (727) |

### d = 5, p = 1e-3, T1 = 100 us, 2,000,000 shots `[trace T1=100, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.4015 / 0.5987 | 0.5001 | 6.320e-04 +- 1.8e-05 (1264) | +0.0% (z = +0.0) | 97.597 | +0.000 +- 0.000 | 3.69e-04 (739) |
| D1 | 0.3632 / 0.5638 | 0.4635 | 5.890e-04 +- 1.7e-05 (1178) | -6.8% (z = -4.8) | 97.704 | +0.106 +- 0.005 | 3.43e-04 (686) |
| D3K4 | 0.4757 / 0.5450 | 0.5103 | 6.415e-04 +- 1.8e-05 (1283) | +1.5% (z = +1.1) | 97.567 | -0.031 +- 0.005 | 3.74e-04 (747) |
| D3K8 | 0.4594 / 0.5287 | 0.4940 | 6.285e-04 +- 1.8e-05 (1257) | -0.6% (z = -0.4) | 97.615 | +0.018 +- 0.005 | 3.66e-04 (732) |
| D2cK8 | 0.3893 / 0.5506 | 0.4699 | 5.975e-04 +- 1.7e-05 (1195) | -5.5% (z = -4.1) | 97.683 | +0.086 +- 0.004 | 3.54e-04 (709) |
| D2cK16 | 0.3820 / 0.5384 | 0.4602 | 5.840e-04 +- 1.7e-05 (1168) | -7.6% (z = -5.6) | 97.712 | +0.114 +- 0.005 | 3.48e-04 (696) |
| D2cK32 | 0.3825 / 0.5389 | 0.4607 | 5.875e-04 +- 1.7e-05 (1175) | -7.0% (z = -5.0) | 97.715 | +0.117 +- 0.005 | 3.44e-04 (688) |
| D2 | 0.3807 / 0.5360 | 0.4583 | 5.825e-04 +- 1.7e-05 (1165) | -7.8% (z = -5.5) | 97.720 | +0.123 +- 0.005 | 3.39e-04 (678) |

### d = 7, p = 1e-3, T1 = 20 us, 4,000,000 shots `[trace T1=20, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.0062 / 0.9945 | 0.5004 | 1.232e-04 +- 5.6e-06 (493) | +0.0% (z = +0.0) | 92.215 | +0.000 +- 0.000 | 1.95e-05 (78) |
| D1 | 0.0047 / 1.0255 | 0.5151 | 1.273e-04 +- 5.6e-06 (509) | +3.2% (z = +3.3) | 92.079 | -0.136 +- 0.002 | 2.05e-05 (82) |
| D3K4 | 0.1271 / 0.5477 | 0.3374 | 8.675e-05 +- 4.7e-06 (347) | -29.6% (z = -9.8) | 93.708 | +1.493 +- 0.008 | 1.50e-05 (60) |
| D3K8 | 0.1008 / 0.5374 | 0.3191 | 8.400e-05 +- 4.6e-06 (336) | -31.8% (z = -10.7) | 93.848 | +1.633 +- 0.008 | 1.38e-05 (55) |
| D2cK8 | 0.0693 / 0.5462 | 0.3078 | 8.225e-05 +- 4.5e-06 (329) | -33.3% (z = -11.7) | 93.927 | +1.712 +- 0.008 | 1.38e-05 (55) |
| D2cK16 | 0.0672 / 0.5340 | 0.3006 | 8.200e-05 +- 4.5e-06 (328) | -33.5% (z = -11.6) | 93.986 | +1.771 +- 0.008 | 1.40e-05 (56) |
| D2cK32 | 0.0677 / 0.5281 | 0.2979 | 8.050e-05 +- 4.5e-06 (322) | -34.7% (z = -12.0) | 94.007 | +1.792 +- 0.008 | 1.33e-05 (53) |
| D2 | 0.0672 / 0.5257 | 0.2964 | 8.075e-05 +- 4.5e-06 (323) | -34.5% (z = -11.7) | 94.016 | +1.801 +- 0.008 | 1.35e-05 (54) |

### d = 7, p = 1e-3, T1 = 50 us, 4,000,000 shots `[trace T1=50, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.3032 / 0.6971 | 0.5002 | 1.112e-04 +- 5.3e-06 (445) | +0.0% (z = +0.0) | 92.379 | +0.000 +- 0.000 | 2.07e-05 (83) |
| D1 | 0.2753 / 0.6809 | 0.4781 | 1.080e-04 +- 5.2e-06 (432) | -2.9% (z = -1.3) | 92.567 | +0.188 +- 0.005 | 1.93e-05 (77) |
| D3K4 | 0.3831 / 0.6125 | 0.4978 | 1.110e-04 +- 5.3e-06 (444) | -0.2% (z = -0.1) | 92.433 | +0.054 +- 0.006 | 1.87e-05 (75) |
| D3K8 | 0.3747 / 0.5938 | 0.4843 | 1.075e-04 +- 5.2e-06 (430) | -3.4% (z = -1.2) | 92.546 | +0.167 +- 0.006 | 1.93e-05 (77) |
| D2cK8 | 0.3170 / 0.6151 | 0.4660 | 1.047e-04 +- 5.1e-06 (419) | -5.8% (z = -2.5) | 92.684 | +0.305 +- 0.005 | 1.87e-05 (75) |
| D2cK16 | 0.3134 / 0.6051 | 0.4593 | 1.028e-04 +- 5.1e-06 (411) | -7.6% (z = -3.0) | 92.750 | +0.371 +- 0.006 | 1.80e-05 (72) |
| D2cK32 | 0.3124 / 0.6010 | 0.4567 | 1.040e-04 +- 5.1e-06 (416) | -6.5% (z = -2.5) | 92.768 | +0.389 +- 0.006 | 1.75e-05 (70) |
| D2 | 0.3095 / 0.5983 | 0.4539 | 1.020e-04 +- 5.0e-06 (408) | -8.3% (z = -3.2) | 92.790 | +0.411 +- 0.006 | 1.78e-05 (71) |

### d = 7, p = 1e-3, T1 = 100 us, 4,000,000 shots `[trace T1=100, Dk, no rescue]`

| disc | X-ancilla misread % (state 0 / state 1) | misread % (avg) | MWPM-only LER (errors) | LER vs D0 | upstream coverage % | coverage vs D0 (pp) | wrong-window rate (count) |
|---|---|---|---|---|---|---|---|
| D0 | 0.4017 / 0.5991 | 0.5004 | 1.178e-04 +- 5.4e-06 (471) | +0.0% (z = +0.0) | 92.407 | +0.000 +- 0.000 | 1.85e-05 (74) |
| D1 | 0.3643 / 0.5639 | 0.4641 | 1.080e-04 +- 5.2e-06 (432) | -8.3% (z = -3.4) | 92.710 | +0.302 +- 0.006 | 1.72e-05 (69) |
| D3K4 | 0.4765 / 0.5457 | 0.5111 | 1.228e-04 +- 5.5e-06 (491) | +4.2% (z = +1.7) | 92.325 | -0.082 +- 0.006 | 1.97e-05 (79) |
| D3K8 | 0.4596 / 0.5294 | 0.4945 | 1.175e-04 +- 5.4e-06 (470) | -0.2% (z = -0.1) | 92.465 | +0.058 +- 0.006 | 1.78e-05 (71) |
| D2cK8 | 0.3895 / 0.5512 | 0.4703 | 1.115e-04 +- 5.3e-06 (446) | -5.3% (z = -2.3) | 92.663 | +0.256 +- 0.005 | 1.75e-05 (70) |
| D2cK16 | 0.3824 / 0.5394 | 0.4609 | 1.068e-04 +- 5.2e-06 (427) | -9.3% (z = -3.8) | 92.739 | +0.332 +- 0.006 | 1.68e-05 (67) |
| D2cK32 | 0.3835 / 0.5390 | 0.4612 | 1.060e-04 +- 5.1e-06 (424) | -10.0% (z = -3.9) | 92.736 | +0.329 +- 0.006 | 1.68e-05 (67) |
| D2 | 0.3820 / 0.5362 | 0.4591 | 1.062e-04 +- 5.2e-06 (425) | -9.8% (z = -3.8) | 92.756 | +0.348 +- 0.006 | 1.72e-05 (69) |

### Upstream Pinball coverage % at d = 11 and 15 (from the B4 samples; in brackets: paired difference to D0 in pp) `[trace T1=x, Dk, no rescue]`

| d | T1 (us) | shots | D0 | D1 | D3K4 | D3K8 | D2cK8 | D2cK16 | D2cK32 | D2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 20 | 600,000 | 69.94 (+0.00) | 69.51 (-0.43) | 74.79 (+4.85) | 75.29 (+5.35) | 75.56 (+5.62) | 75.74 (+5.80) | 75.81 (+5.87) | 75.84 (+5.90) |
| 11 | 50 | 600,000 | 70.55 (+0.00) | 71.12 (+0.57) | 70.71 (+0.16) | 71.06 (+0.51) | 71.51 (+0.96) | 71.68 (+1.13) | 71.73 (+1.18) | 71.80 (+1.25) |
| 11 | 100 | 600,000 | 70.68 (+0.00) | 71.65 (+0.97) | 70.44 (-0.24) | 70.87 (+0.19) | 71.50 (+0.82) | 71.76 (+1.08) | 71.75 (+1.07) | 71.80 (+1.13) |
| 15 | 20 | 300,000 | 38.39 (+0.00) | 37.77 (-0.62) | 45.55 (+7.16) | 46.29 (+7.90) | 46.73 (+8.34) | 47.03 (+8.64) | 47.18 (+8.79) | 47.21 (+8.82) |
| 15 | 50 | 300,000 | 39.30 (+0.00) | 40.09 (+0.79) | 39.54 (+0.24) | 40.06 (+0.76) | 40.69 (+1.40) | 40.95 (+1.66) | 41.01 (+1.71) | 41.12 (+1.82) |
| 15 | 100 | 300,000 | 39.50 (+0.00) | 40.82 (+1.31) | 39.11 (-0.39) | 39.78 (+0.27) | 40.64 (+1.14) | 41.02 (+1.51) | 40.98 (+1.47) | 41.05 (+1.55) |

## B4. Stage R at matched false-alarm rate

Rule R at FPR = 1e-4, 1e-3, 1e-2 on each discriminator's correct readouts; rule HR (with herald) at 1e-2 where reachable; "P4" = the phase-4 operating point (phase-4 confidence > 0.001) re-measured on the same samples. "True rescues" = share of rescues with at least one really misread hypothesized readout. "Above oracle" = windows the configuration resolved for which the misread oracle (given that discriminator's true misreads, up to 3) has no correct explanation, in pp of all windows (unrestricted / restricted oracle). "Traffic reduction" = forwarded windows of the same discriminator's upstream / forwarded windows with stage R.

### d = 7, p = 1e-3, T1 = 50 us, 2,000,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.96e-05 / 0.018 | 92.38 | 92.39 | +0.01 | +0.01 | 7.61 | 1.002x | 27 / 27 (+0) | 0.0001 | 98.1 | 0.00 / 0.00 | -1.35 |
| D0 | R | 0.001 | 1.00e-03 / 0.153 | 92.38 | 92.48 | +0.11 | +0.11 | 7.52 | 1.014x | 27 / 27 (+0) | 0.0011 | 98.6 | 0.00 / 0.00 | -1.26 |
| D0 | R | 0.01 | 1.00e-02 / 0.563 | 92.38 | 92.82 | +0.44 | +0.44 | 7.18 | 1.061x | 27 / 27 (+0) | 0.0047 | 96.8 | 0.01 / 0.01 | -0.92 |
| D1 | R | 0.0001 | 9.93e-05 / 0.020 | 92.56 | 92.58 | +0.01 | +0.20 | 7.42 | 1.002x | 28 / 28 (+0) | 0.0001 | 98.7 | 0.00 / 0.00 | -1.28 |
| D1 | R | 0.001 | 9.99e-04 / 0.161 | 92.56 | 92.67 | +0.11 | +0.29 | 7.33 | 1.014x | 28 / 28 (+0) | 0.0011 | 98.5 | 0.00 / 0.00 | -1.19 |
| D1 | R | 0.01 | 1.00e-02 / 0.552 | 92.56 | 92.97 | +0.41 | +0.59 | 7.03 | 1.058x | 28 / 28 (+0) | 0.0043 | 96.5 | 0.01 / 0.01 | -0.89 |
| D3K4 | R | 0.0001 | 9.98e-05 / 0.042 | 92.42 | 92.45 | +0.03 | +0.07 | 7.55 | 1.004x | 32 / 32 (+0) | 0.0003 | 99.8 | 0.00 / 0.00 | -1.30 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.193 | 92.42 | 92.55 | +0.13 | +0.18 | 7.45 | 1.018x | 32 / 32 (+0) | 0.0014 | 99.0 | 0.00 / 0.00 | -1.20 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.593 | 92.42 | 92.88 | +0.46 | +0.50 | 7.12 | 1.064x | 32 / 32 (+0) | 0.0049 | 96.9 | 0.01 / 0.01 | -0.87 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.584 | 92.42 | 92.87 | +0.45 | +0.50 | 7.13 | 1.063x | 32 / 32 (+0) | 0.0048 | 96.9 | 0.01 / 0.01 | -0.88 |
| D3K8 | R | 0.0001 | 9.93e-05 / 0.038 | 92.54 | 92.56 | +0.02 | +0.19 | 7.44 | 1.003x | 31 / 31 (+0) | 0.0003 | 99.4 | 0.00 / 0.00 | -1.26 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.195 | 92.54 | 92.67 | +0.13 | +0.29 | 7.33 | 1.017x | 31 / 31 (+0) | 0.0014 | 98.9 | 0.00 / 0.00 | -1.16 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.594 | 92.54 | 92.98 | +0.44 | +0.61 | 7.02 | 1.063x | 31 / 31 (+0) | 0.0047 | 96.9 | 0.01 / 0.01 | -0.84 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.586 | 92.54 | 92.98 | +0.44 | +0.60 | 7.02 | 1.062x | 31 / 31 (+0) | 0.0047 | 96.9 | 0.01 / 0.01 | -0.85 |
| D2cK8 | R | 0.0001 | 9.93e-05 / 0.020 | 92.68 | 92.69 | +0.01 | +0.32 | 7.31 | 1.002x | 29 / 29 (+0) | 0.0001 | 99.3 | 0.00 / 0.00 | -1.23 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.166 | 92.68 | 92.79 | +0.11 | +0.41 | 7.21 | 1.015x | 29 / 29 (+0) | 0.0011 | 98.7 | 0.00 / 0.00 | -1.13 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.602 | 92.68 | 93.12 | +0.44 | +0.74 | 6.88 | 1.064x | 29 / 29 (+0) | 0.0047 | 96.8 | 0.01 / 0.01 | -0.80 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.588 | 92.68 | 93.11 | +0.43 | +0.73 | 6.89 | 1.062x | 29 / 29 (+0) | 0.0045 | 96.9 | 0.01 / 0.01 | -0.81 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.022 | 92.74 | 92.75 | +0.01 | +0.37 | 7.25 | 1.002x | 28 / 28 (+0) | 0.0001 | 98.6 | 0.00 / 0.00 | -1.20 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 92.74 | 92.85 | +0.11 | +0.47 | 7.15 | 1.015x | 28 / 28 (+0) | 0.0012 | 98.8 | 0.00 / 0.00 | -1.11 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.607 | 92.74 | 93.17 | +0.43 | +0.79 | 6.83 | 1.063x | 28 / 28 (+0) | 0.0046 | 96.8 | 0.01 / 0.01 | -0.79 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.593 | 92.74 | 93.16 | +0.42 | +0.78 | 6.84 | 1.061x | 28 / 28 (+0) | 0.0045 | 96.8 | 0.01 / 0.01 | -0.80 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 92.76 | 92.77 | +0.01 | +0.40 | 7.23 | 1.002x | 26 / 26 (+0) | 0.0002 | 98.7 | 0.00 / 0.00 | -1.19 |
| D2cK32 | R | 0.001 | 9.98e-04 / 0.173 | 92.76 | 92.87 | +0.11 | +0.49 | 7.13 | 1.015x | 26 / 26 (+0) | 0.0012 | 98.6 | 0.00 / 0.00 | -1.10 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.607 | 92.76 | 93.19 | +0.43 | +0.81 | 6.81 | 1.063x | 26 / 26 (+0) | 0.0046 | 96.8 | 0.01 / 0.01 | -0.78 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.594 | 92.76 | 93.18 | +0.42 | +0.80 | 6.82 | 1.061x | 26 / 26 (+0) | 0.0044 | 96.7 | 0.01 / 0.01 | -0.79 |
| D2 | R | 0.0001 | 1.00e-04 / 0.020 | 92.77 | 92.79 | +0.01 | +0.41 | 7.21 | 1.002x | 28 / 28 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.19 |
| D2 | R | 0.001 | 9.99e-04 / 0.168 | 92.77 | 92.88 | +0.11 | +0.51 | 7.12 | 1.015x | 28 / 28 (+0) | 0.0011 | 98.7 | 0.00 / 0.00 | -1.09 |
| D2 | R | 0.01 | 1.00e-02 / 0.607 | 92.77 | 93.20 | +0.43 | +0.83 | 6.80 | 1.063x | 28 / 28 (+0) | 0.0045 | 96.8 | 0.01 / 0.01 | -0.77 |
| D2 | HR | 0.01 | 1.00e-02 / 0.595 | 92.77 | 93.19 | +0.42 | +0.82 | 6.81 | 1.061x | 28 / 28 (+0) | 0.0044 | 96.8 | 0.01 / 0.01 | -0.78 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.775 | 92.38 | 93.10 | +0.72 | +0.72 | 6.90 | 1.104x | 27 / 30 (+3) | 0.0076 | 87.8 | 0.08 / 0.08 | -0.64 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 92.54 | 93.98 | +1.45 | +1.61 | 6.02 | 1.240x | 31 / 42 (+11) | 0.0153 | 63.0 | 0.52 / 0.52 | +0.16 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 92.77 | 93.90 | +1.13 | +1.52 | 6.10 | 1.185x | 28 / 37 (+9) | 0.0119 | 69.9 | 0.33 / 0.33 | -0.08 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.38 | 93.73 | 93.74 |
| D1 | 92.56 | 93.85 | 93.86 |
| D3K4 | 92.42 | 93.74 | 93.75 |
| D3K8 | 92.54 | 93.81 | 93.82 |
| D2cK8 | 92.68 | 93.91 | 93.92 |
| D2cK16 | 92.74 | 93.95 | 93.95 |
| D2cK32 | 92.76 | 93.96 | 93.97 |
| D2 | 92.77 | 93.97 | 93.98 |

### d = 11, p = 1e-3, T1 = 50 us, 600,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.018 | 70.55 | 70.60 | +0.05 | +0.05 | 29.40 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.3 | 0.00 / 0.00 | -5.25 |
| D0 | R | 0.001 | 1.00e-03 / 0.154 | 70.55 | 71.00 | +0.45 | +0.45 | 29.00 | 1.016x | 0 / 0 (+0) | 0.0062 | 98.7 | 0.00 / 0.00 | -4.85 |
| D0 | R | 0.01 | 1.00e-02 / 0.564 | 70.55 | 72.41 | +1.86 | +1.86 | 27.59 | 1.067x | 0 / 0 (+0) | 0.0256 | 97.0 | 0.05 / 0.05 | -3.44 |
| D1 | R | 0.0001 | 9.99e-05 / 0.020 | 71.12 | 71.17 | +0.05 | +0.62 | 28.83 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.9 | 0.00 / 0.00 | -5.02 |
| D1 | R | 0.001 | 1.00e-03 / 0.161 | 71.12 | 71.58 | +0.46 | +1.03 | 28.42 | 1.016x | 0 / 0 (+0) | 0.0064 | 98.9 | 0.01 / 0.01 | -4.61 |
| D1 | R | 0.01 | 1.00e-02 / 0.553 | 71.12 | 72.90 | +1.78 | +2.35 | 27.10 | 1.066x | 0 / 0 (+0) | 0.0244 | 96.7 | 0.05 / 0.05 | -3.30 |
| D3K4 | R | 0.0001 | 9.99e-05 / 0.042 | 70.71 | 70.84 | +0.13 | +0.29 | 29.16 | 1.004x | 0 / 0 (+0) | 0.0017 | 99.6 | 0.00 / 0.00 | -5.09 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.194 | 70.71 | 71.29 | +0.58 | +0.75 | 28.71 | 1.020x | 0 / 0 (+0) | 0.0079 | 98.8 | 0.01 / 0.01 | -4.64 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.594 | 70.71 | 72.70 | +1.99 | +2.15 | 27.30 | 1.073x | 0 / 0 (+0) | 0.0271 | 97.0 | 0.05 / 0.05 | -3.23 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.586 | 70.71 | 72.67 | +1.96 | +2.12 | 27.33 | 1.072x | 0 / 0 (+0) | 0.0267 | 96.9 | 0.06 / 0.06 | -3.26 |
| D3K8 | R | 0.0001 | 9.92e-05 / 0.038 | 71.06 | 71.16 | +0.10 | +0.61 | 28.84 | 1.003x | 0 / 0 (+0) | 0.0014 | 99.4 | 0.00 / 0.00 | -4.97 |
| D3K8 | R | 0.001 | 9.99e-04 / 0.196 | 71.06 | 71.63 | +0.57 | +1.08 | 28.37 | 1.020x | 0 / 0 (+0) | 0.0079 | 98.9 | 0.00 / 0.00 | -4.50 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.595 | 71.06 | 73.01 | +1.95 | +2.46 | 26.99 | 1.072x | 0 / 0 (+0) | 0.0266 | 97.0 | 0.05 / 0.05 | -3.12 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.587 | 71.06 | 72.98 | +1.93 | +2.44 | 27.02 | 1.071x | 0 / 0 (+0) | 0.0262 | 96.8 | 0.06 / 0.06 | -3.15 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.020 | 71.51 | 71.56 | +0.06 | +1.02 | 28.44 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.9 | 0.00 / 0.00 | -4.85 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.166 | 71.51 | 71.97 | +0.46 | +1.43 | 28.03 | 1.017x | 0 / 0 (+0) | 0.0064 | 98.7 | 0.00 / 0.00 | -4.44 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.603 | 71.51 | 73.41 | +1.90 | +2.86 | 26.59 | 1.071x | 0 / 0 (+0) | 0.0258 | 96.8 | 0.06 / 0.06 | -3.00 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.590 | 71.51 | 73.36 | +1.85 | +2.82 | 26.64 | 1.070x | 0 / 0 (+0) | 0.0252 | 96.7 | 0.06 / 0.06 | -3.05 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.022 | 71.68 | 71.74 | +0.06 | +1.19 | 28.26 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.5 | 0.00 / 0.00 | -4.77 |
| D2cK16 | R | 0.001 | 9.99e-04 / 0.172 | 71.68 | 72.15 | +0.47 | +1.60 | 27.85 | 1.017x | 0 / 0 (+0) | 0.0064 | 99.0 | 0.00 / 0.00 | -4.36 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.608 | 71.68 | 73.58 | +1.90 | +3.03 | 26.42 | 1.072x | 0 / 0 (+0) | 0.0256 | 96.8 | 0.06 / 0.06 | -2.93 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.594 | 71.68 | 73.53 | +1.86 | +2.99 | 26.47 | 1.070x | 0 / 0 (+0) | 0.0251 | 96.7 | 0.06 / 0.06 | -2.98 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 71.73 | 71.78 | +0.06 | +1.24 | 28.22 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.4 | 0.00 / 0.00 | -4.75 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.173 | 71.73 | 72.20 | +0.48 | +1.65 | 27.80 | 1.017x | 0 / 0 (+0) | 0.0065 | 99.0 | 0.00 / 0.00 | -4.33 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.608 | 71.73 | 73.61 | +1.89 | +3.06 | 26.39 | 1.071x | 0 / 0 (+0) | 0.0255 | 96.8 | 0.06 / 0.06 | -2.92 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.595 | 71.73 | 73.57 | +1.84 | +3.02 | 26.43 | 1.070x | 0 / 0 (+0) | 0.0249 | 96.7 | 0.06 / 0.06 | -2.97 |
| D2 | R | 0.0001 | 9.98e-05 / 0.020 | 71.80 | 71.84 | +0.05 | +1.30 | 28.16 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.8 | 0.00 / 0.00 | -4.73 |
| D2 | R | 0.001 | 9.99e-04 / 0.168 | 71.80 | 72.26 | +0.46 | +1.71 | 27.74 | 1.017x | 0 / 0 (+0) | 0.0063 | 98.7 | 0.01 / 0.01 | -4.31 |
| D2 | R | 0.01 | 1.00e-02 / 0.608 | 71.80 | 73.68 | +1.88 | +3.13 | 26.32 | 1.071x | 0 / 0 (+0) | 0.0254 | 96.7 | 0.06 / 0.06 | -2.89 |
| D2 | HR | 0.01 | 1.00e-02 / 0.596 | 71.80 | 73.64 | +1.84 | +3.09 | 26.36 | 1.070x | 0 / 0 (+0) | 0.0249 | 96.6 | 0.06 / 0.06 | -2.93 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.776 | 70.55 | 73.62 | +3.07 | +3.07 | 26.38 | 1.116x | 0 / 0 (+0) | 0.0420 | 87.6 | 0.37 / 0.37 | -2.23 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 71.06 | 77.30 | +6.24 | +6.75 | 22.70 | 1.275x | 0 / 0 (+0) | 0.0828 | 63.0 | 2.30 / 2.30 | +1.17 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 71.80 | 76.72 | +4.93 | +6.18 | 23.28 | 1.212x | 0 / 0 (+0) | 0.0653 | 69.8 | 1.48 / 1.48 | +0.15 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 70.55 | 75.83 | 75.85 |
| D1 | 71.12 | 76.18 | 76.19 |
| D3K4 | 70.71 | 75.91 | 75.93 |
| D3K8 | 71.06 | 76.11 | 76.13 |
| D2cK8 | 71.51 | 76.39 | 76.41 |
| D2cK16 | 71.68 | 76.49 | 76.51 |
| D2cK32 | 71.73 | 76.52 | 76.53 |
| D2 | 71.80 | 76.55 | 76.57 |

### d = 15, p = 1e-3, T1 = 50 us, 300,000 shots `[trace T1=50, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.96e-05 / 0.018 | 39.30 | 39.37 | +0.08 | +0.08 | 60.63 | 1.001x | 0 / 0 (+0) | 0.0020 | 99.7 | 0.00 / 0.00 | -8.64 |
| D0 | R | 0.001 | 1.00e-03 / 0.153 | 39.30 | 40.01 | +0.71 | +0.71 | 59.99 | 1.012x | 0 / 0 (+0) | 0.0178 | 99.1 | 0.01 / 0.01 | -8.00 |
| D0 | R | 0.01 | 1.00e-02 / 0.563 | 39.30 | 42.33 | +3.03 | +3.03 | 57.67 | 1.053x | 0 / 0 (+0) | 0.0740 | 97.0 | 0.09 / 0.09 | -5.68 |
| D1 | R | 0.0001 | 9.95e-05 / 0.020 | 40.09 | 40.17 | +0.08 | +0.87 | 59.83 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.5 | 0.00 / 0.00 | -8.35 |
| D1 | R | 0.001 | 9.98e-04 / 0.160 | 40.09 | 40.82 | +0.74 | +1.53 | 59.18 | 1.012x | 0 / 0 (+0) | 0.0178 | 98.9 | 0.01 / 0.01 | -7.69 |
| D1 | R | 0.01 | 9.99e-03 / 0.552 | 40.09 | 42.99 | +2.90 | +3.69 | 57.01 | 1.051x | 0 / 0 (+0) | 0.0692 | 96.8 | 0.09 / 0.09 | -5.53 |
| D3K4 | R | 0.0001 | 9.97e-05 / 0.042 | 39.54 | 39.73 | +0.19 | +0.43 | 60.27 | 1.003x | 0 / 0 (+0) | 0.0046 | 99.3 | 0.00 / 0.00 | -8.40 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.193 | 39.54 | 40.47 | +0.94 | +1.17 | 59.53 | 1.016x | 0 / 0 (+0) | 0.0226 | 98.9 | 0.01 / 0.01 | -7.66 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.593 | 39.54 | 42.81 | +3.28 | +3.52 | 57.19 | 1.057x | 0 / 0 (+0) | 0.0779 | 97.3 | 0.09 / 0.09 | -5.31 |
| D3K4 | HR | 0.01 | 9.99e-03 / 0.584 | 39.54 | 42.76 | +3.23 | +3.46 | 57.24 | 1.056x | 0 / 0 (+0) | 0.0766 | 97.3 | 0.09 / 0.09 | -5.37 |
| D3K8 | R | 0.0001 | 9.98e-05 / 0.038 | 40.06 | 40.23 | +0.17 | +0.93 | 59.77 | 1.003x | 0 / 0 (+0) | 0.0042 | 99.4 | 0.00 / 0.00 | -8.19 |
| D3K8 | R | 0.001 | 9.99e-04 / 0.194 | 40.06 | 40.96 | +0.90 | +1.66 | 59.04 | 1.015x | 0 / 0 (+0) | 0.0221 | 99.0 | 0.01 / 0.01 | -7.46 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.593 | 40.06 | 43.25 | +3.19 | +3.95 | 56.75 | 1.056x | 0 / 0 (+0) | 0.0756 | 97.1 | 0.09 / 0.09 | -5.17 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.585 | 40.06 | 43.19 | +3.13 | +3.89 | 56.81 | 1.055x | 0 / 0 (+0) | 0.0744 | 97.1 | 0.09 / 0.09 | -5.23 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.020 | 40.69 | 40.79 | +0.09 | +1.49 | 59.21 | 1.002x | 0 / 0 (+0) | 0.0022 | 98.0 | 0.00 / 0.00 | -8.07 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.165 | 40.69 | 41.46 | +0.76 | +2.16 | 58.54 | 1.013x | 0 / 0 (+0) | 0.0183 | 98.6 | 0.01 / 0.01 | -7.40 |
| D2cK8 | R | 0.01 | 9.99e-03 / 0.602 | 40.69 | 43.85 | +3.16 | +4.55 | 56.15 | 1.056x | 0 / 0 (+0) | 0.0738 | 97.0 | 0.09 / 0.09 | -5.01 |
| D2cK8 | HR | 0.01 | 9.99e-03 / 0.588 | 40.69 | 43.77 | +3.07 | +4.47 | 56.23 | 1.055x | 0 / 0 (+0) | 0.0719 | 97.1 | 0.09 / 0.09 | -5.09 |
| D2cK16 | R | 0.0001 | 9.93e-05 / 0.022 | 40.95 | 41.05 | +0.09 | +1.75 | 58.95 | 1.002x | 0 / 0 (+0) | 0.0023 | 99.3 | 0.00 / 0.00 | -7.96 |
| D2cK16 | R | 0.001 | 9.97e-04 / 0.171 | 40.95 | 41.72 | +0.77 | +2.42 | 58.28 | 1.013x | 0 / 0 (+0) | 0.0184 | 98.7 | 0.01 / 0.01 | -7.28 |
| D2cK16 | R | 0.01 | 9.99e-03 / 0.607 | 40.95 | 44.10 | +3.15 | +4.81 | 55.90 | 1.056x | 0 / 0 (+0) | 0.0733 | 97.1 | 0.10 / 0.10 | -4.90 |
| D2cK16 | HR | 0.01 | 9.99e-03 / 0.593 | 40.95 | 44.02 | +3.07 | +4.72 | 55.98 | 1.055x | 0 / 0 (+0) | 0.0714 | 97.1 | 0.09 / 0.09 | -4.98 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.023 | 41.01 | 41.10 | +0.09 | +1.81 | 58.90 | 1.002x | 0 / 0 (+0) | 0.0022 | 98.2 | 0.00 / 0.00 | -7.94 |
| D2cK32 | R | 0.001 | 9.97e-04 / 0.173 | 41.01 | 41.80 | +0.79 | +2.50 | 58.20 | 1.014x | 0 / 0 (+0) | 0.0185 | 98.7 | 0.01 / 0.01 | -7.24 |
| D2cK32 | R | 0.01 | 9.99e-03 / 0.608 | 41.01 | 44.15 | +3.14 | +4.85 | 55.85 | 1.056x | 0 / 0 (+0) | 0.0729 | 97.0 | 0.10 / 0.10 | -4.89 |
| D2cK32 | HR | 0.01 | 9.99e-03 / 0.595 | 41.01 | 44.08 | +3.07 | +4.78 | 55.92 | 1.055x | 0 / 0 (+0) | 0.0711 | 97.1 | 0.09 / 0.09 | -4.96 |
| D2 | R | 0.0001 | 1.00e-04 / 0.020 | 41.12 | 41.20 | +0.08 | +1.90 | 58.80 | 1.001x | 0 / 0 (+0) | 0.0020 | 99.3 | 0.00 / 0.00 | -7.90 |
| D2 | R | 0.001 | 9.97e-04 / 0.168 | 41.12 | 41.88 | +0.76 | +2.58 | 58.12 | 1.013x | 0 / 0 (+0) | 0.0178 | 98.8 | 0.01 / 0.01 | -7.22 |
| D2 | R | 0.01 | 9.99e-03 / 0.608 | 41.12 | 44.23 | +3.11 | +4.93 | 55.77 | 1.056x | 0 / 0 (+0) | 0.0723 | 97.0 | 0.10 / 0.10 | -4.86 |
| D2 | HR | 0.01 | 9.99e-03 / 0.595 | 41.12 | 44.17 | +3.05 | +4.87 | 55.83 | 1.055x | 0 / 0 (+0) | 0.0706 | 97.1 | 0.09 / 0.09 | -4.93 |
| D0 | P4 | t=0.001 | 6.66e-02 / 0.775 | 39.30 | 44.34 | +5.05 | +5.05 | 55.66 | 1.091x | 0 / 0 (+0) | 0.1201 | 88.0 | 0.61 / 0.61 | -3.67 |
| D3K8 | P4 | t=0.001 | 4.86e-01 / 0.986 | 40.06 | 50.89 | +10.83 | +11.59 | 49.11 | 1.221x | 0 / 0 (+0) | 0.2353 | 63.0 | 4.24 / 4.24 | +2.47 |
| D2 | P4 | t=0.001 | 2.86e-01 / 0.964 | 41.12 | 49.68 | +8.57 | +10.39 | 50.32 | 1.170x | 0 / 0 (+0) | 0.1859 | 69.7 | 2.73 / 2.73 | +0.59 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 39.30 | 47.99 | 48.01 |
| D1 | 40.09 | 48.49 | 48.51 |
| D3K4 | 39.54 | 48.10 | 48.13 |
| D3K8 | 40.06 | 48.40 | 48.42 |
| D2cK8 | 40.69 | 48.83 | 48.85 |
| D2cK16 | 40.95 | 48.98 | 49.00 |
| D2cK32 | 41.01 | 49.02 | 49.04 |
| D2 | 41.12 | 49.07 | 49.09 |

### d = 7, p = 1e-3, T1 = 20 us, 2,000,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.020 | 92.21 | 92.22 | +0.01 | +0.01 | 7.78 | 1.002x | 32 / 32 (+0) | 0.0001 | 100.0 | 0.00 / 0.00 | -1.49 |
| D0 | R | 0.001 | 1.00e-03 / 0.142 | 92.21 | 92.31 | +0.10 | +0.10 | 7.69 | 1.013x | 32 / 32 (+0) | 0.0011 | 99.2 | 0.00 / 0.00 | -1.40 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 92.21 | 92.52 | +0.31 | +0.31 | 7.48 | 1.042x | 32 / 33 (+1) | 0.0034 | 96.0 | 0.01 / 0.01 | -1.19 |
| D1 | R | 0.0001 | 9.85e-05 / 0.018 | 92.07 | 92.08 | +0.01 | -0.13 | 7.92 | 1.002x | 36 / 36 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.55 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 92.07 | 92.17 | +0.10 | -0.04 | 7.83 | 1.013x | 36 / 36 (+0) | 0.0011 | 99.0 | 0.00 / 0.00 | -1.46 |
| D1 | R | 0.01 | 1.00e-02 / 0.367 | 92.07 | 92.38 | +0.31 | +0.17 | 7.62 | 1.041x | 36 / 37 (+1) | 0.0033 | 95.7 | 0.01 / 0.01 | -1.25 |
| D3K4 | R | 0.0001 | 9.95e-05 / 0.042 | 93.69 | 93.71 | +0.02 | +1.51 | 6.29 | 1.003x | 22 / 22 (+0) | 0.0002 | 99.5 | 0.00 / 0.00 | -0.86 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.182 | 93.69 | 93.78 | +0.08 | +1.57 | 6.22 | 1.014x | 22 / 22 (+0) | 0.0009 | 98.8 | 0.00 / 0.00 | -0.79 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.297 | 93.69 | 93.84 | +0.15 | +1.64 | 6.16 | 1.025x | 22 / 23 (+1) | 0.0016 | 92.1 | 0.01 / 0.01 | -0.73 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 93.69 | 93.83 | +0.14 | +1.62 | 6.17 | 1.022x | 22 / 23 (+1) | 0.0014 | 90.5 | 0.01 / 0.01 | -0.74 |
| D3K8 | R | 0.0001 | 1.01e-04 / 0.040 | 93.83 | 93.85 | +0.02 | +1.64 | 6.15 | 1.003x | 27 / 27 (+0) | 0.0002 | 99.1 | 0.00 / 0.00 | -0.81 |
| D3K8 | R | 0.001 | 9.98e-04 / 0.148 | 93.83 | 93.90 | +0.06 | +1.69 | 6.10 | 1.011x | 27 / 27 (+0) | 0.0007 | 98.5 | 0.00 / 0.00 | -0.77 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.239 | 93.83 | 93.95 | +0.12 | +1.74 | 6.05 | 1.019x | 27 / 28 (+1) | 0.0013 | 89.1 | 0.01 / 0.01 | -0.71 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.208 | 93.83 | 93.94 | +0.10 | +1.73 | 6.06 | 1.017x | 27 / 28 (+1) | 0.0011 | 87.7 | 0.01 / 0.01 | -0.73 |
| D2cK8 | R | 0.0001 | 9.89e-05 / 0.032 | 93.91 | 93.92 | +0.01 | +1.72 | 6.08 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.8 | 0.00 / 0.00 | -0.80 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.185 | 93.91 | 93.99 | +0.08 | +1.78 | 6.01 | 1.013x | 26 / 26 (+0) | 0.0008 | 97.9 | 0.00 / 0.00 | -0.73 |
| D2cK8 | R | 0.01 | 9.99e-03 / 0.488 | 93.91 | 94.14 | +0.23 | +1.93 | 5.86 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.2 | 0.01 / 0.01 | -0.58 |
| D2cK8 | HR | 0.01 | 9.99e-03 / 0.410 | 93.91 | 94.10 | +0.19 | +1.90 | 5.90 | 1.033x | 26 / 28 (+2) | 0.0020 | 93.5 | 0.01 / 0.01 | -0.61 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.031 | 93.97 | 93.98 | +0.01 | +1.78 | 6.02 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.0 | 0.00 / 0.00 | -0.77 |
| D2cK16 | R | 0.001 | 9.96e-04 / 0.195 | 93.97 | 94.05 | +0.08 | +1.84 | 5.95 | 1.013x | 26 / 26 (+0) | 0.0008 | 98.3 | 0.00 / 0.00 | -0.70 |
| D2cK16 | R | 0.01 | 9.99e-03 / 0.494 | 93.97 | 94.19 | +0.23 | +1.99 | 5.81 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.7 | 0.01 / 0.01 | -0.56 |
| D2cK16 | HR | 0.01 | 9.99e-03 / 0.411 | 93.97 | 94.16 | +0.19 | +1.95 | 5.84 | 1.032x | 26 / 28 (+2) | 0.0020 | 93.5 | 0.01 / 0.01 | -0.59 |
| D2cK32 | R | 0.0001 | 9.97e-05 / 0.029 | 94.00 | 94.01 | +0.01 | +1.80 | 5.99 | 1.002x | 25 / 25 (+0) | 0.0001 | 98.4 | 0.00 / 0.00 | -0.76 |
| D2cK32 | R | 0.001 | 9.98e-04 / 0.192 | 94.00 | 94.07 | +0.08 | +1.87 | 5.93 | 1.013x | 25 / 25 (+0) | 0.0008 | 98.2 | 0.00 / 0.00 | -0.70 |
| D2cK32 | R | 0.01 | 9.99e-03 / 0.495 | 94.00 | 94.22 | +0.22 | +2.02 | 5.78 | 1.039x | 25 / 26 (+1) | 0.0024 | 94.6 | 0.01 / 0.01 | -0.55 |
| D2cK32 | HR | 0.01 | 9.99e-03 / 0.418 | 94.00 | 94.19 | +0.19 | +1.98 | 5.81 | 1.033x | 25 / 27 (+2) | 0.0020 | 93.3 | 0.01 / 0.01 | -0.58 |
| D2 | R | 0.0001 | 1.01e-04 / 0.031 | 94.01 | 94.02 | +0.01 | +1.81 | 5.98 | 1.002x | 26 / 26 (+0) | 0.0001 | 99.2 | 0.00 / 0.00 | -0.76 |
| D2 | R | 0.001 | 9.98e-04 / 0.192 | 94.01 | 94.08 | +0.08 | +1.88 | 5.92 | 1.013x | 26 / 26 (+0) | 0.0008 | 98.4 | 0.00 / 0.00 | -0.69 |
| D2 | R | 0.01 | 9.99e-03 / 0.495 | 94.01 | 94.23 | +0.22 | +2.02 | 5.77 | 1.039x | 26 / 27 (+1) | 0.0024 | 94.6 | 0.01 / 0.01 | -0.55 |
| D2 | HR | 0.01 | 9.99e-03 / 0.420 | 94.01 | 94.20 | +0.19 | +1.99 | 5.80 | 1.033x | 26 / 28 (+2) | 0.0020 | 93.4 | 0.01 / 0.01 | -0.58 |
| D0 | P4 | t=0.001 | 2.74e-03 / 0.244 | 92.21 | 92.39 | +0.18 | +0.18 | 7.61 | 1.024x | 32 / 32 (+0) | 0.0020 | 98.1 | 0.00 / 0.00 | -1.32 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 93.83 | 95.01 | +1.18 | +2.81 | 4.99 | 1.236x | 27 / 34 (+7) | 0.0124 | 54.6 | 0.53 / 0.53 | +0.35 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 94.01 | 94.95 | +0.95 | +2.75 | 5.05 | 1.187x | 26 / 31 (+5) | 0.0099 | 58.3 | 0.39 / 0.39 | +0.18 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.21 | 93.70 | 93.71 |
| D1 | 92.07 | 93.62 | 93.63 |
| D3K4 | 93.69 | 94.57 | 94.57 |
| D3K8 | 93.83 | 94.66 | 94.66 |
| D2cK8 | 93.91 | 94.71 | 94.72 |
| D2cK16 | 93.97 | 94.75 | 94.75 |
| D2cK32 | 94.00 | 94.77 | 94.77 |
| D2 | 94.01 | 94.77 | 94.78 |

### d = 11, p = 1e-3, T1 = 20 us, 600,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.00e-04 / 0.020 | 69.94 | 70.00 | +0.06 | +0.06 | 30.00 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.7 | 0.00 / 0.00 | -5.78 |
| D0 | R | 0.001 | 1.00e-03 / 0.141 | 69.94 | 70.37 | +0.42 | +0.42 | 29.63 | 1.014x | 0 / 0 (+0) | 0.0059 | 98.9 | 0.00 / 0.00 | -5.41 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 69.94 | 71.26 | +1.32 | +1.32 | 28.74 | 1.046x | 0 / 0 (+0) | 0.0183 | 95.8 | 0.05 / 0.05 | -4.52 |
| D1 | R | 0.0001 | 1.00e-04 / 0.018 | 69.51 | 69.56 | +0.05 | -0.38 | 30.44 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.1 | 0.00 / 0.00 | -6.00 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 69.51 | 69.94 | +0.44 | +0.00 | 30.06 | 1.014x | 0 / 0 (+0) | 0.0062 | 99.1 | 0.00 / 0.00 | -5.61 |
| D1 | R | 0.01 | 9.99e-03 / 0.367 | 69.51 | 70.82 | +1.31 | +0.87 | 29.18 | 1.045x | 0 / 0 (+0) | 0.0183 | 95.8 | 0.05 / 0.05 | -4.74 |
| D3K4 | R | 0.0001 | 9.89e-05 / 0.042 | 74.79 | 74.88 | +0.09 | +4.93 | 25.12 | 1.003x | 0 / 0 (+0) | 0.0011 | 98.8 | 0.00 / 0.00 | -3.46 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.182 | 74.79 | 75.17 | +0.38 | +5.22 | 24.83 | 1.015x | 0 / 0 (+0) | 0.0049 | 98.3 | 0.01 / 0.01 | -3.17 |
| D3K4 | R | 0.01 | 9.99e-03 / 0.297 | 74.79 | 75.48 | +0.69 | +5.54 | 24.52 | 1.028x | 0 / 0 (+0) | 0.0089 | 91.6 | 0.06 / 0.06 | -2.86 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 74.79 | 75.41 | +0.62 | +5.46 | 24.59 | 1.025x | 0 / 0 (+0) | 0.0080 | 90.3 | 0.06 / 0.06 | -2.93 |
| D3K8 | R | 0.0001 | 9.91e-05 / 0.040 | 75.29 | 75.36 | +0.07 | +5.42 | 24.64 | 1.003x | 0 / 0 (+0) | 0.0009 | 98.9 | 0.00 / 0.00 | -3.27 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.148 | 75.29 | 75.57 | +0.28 | +5.63 | 24.43 | 1.012x | 0 / 0 (+0) | 0.0037 | 97.8 | 0.01 / 0.01 | -3.06 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.239 | 75.29 | 75.82 | +0.53 | +5.88 | 24.18 | 1.022x | 0 / 0 (+0) | 0.0069 | 88.7 | 0.06 / 0.06 | -2.81 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.208 | 75.29 | 75.76 | +0.47 | +5.82 | 24.24 | 1.019x | 0 / 0 (+0) | 0.0061 | 87.4 | 0.06 / 0.06 | -2.87 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.033 | 75.56 | 75.61 | +0.06 | +5.67 | 24.39 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.7 | 0.00 / 0.00 | -3.20 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.185 | 75.56 | 75.91 | +0.35 | +5.96 | 24.09 | 1.014x | 0 / 0 (+0) | 0.0046 | 98.6 | 0.00 / 0.00 | -2.91 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.488 | 75.56 | 76.60 | +1.04 | +6.65 | 23.40 | 1.044x | 0 / 0 (+0) | 0.0134 | 94.1 | 0.06 / 0.06 | -2.22 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.410 | 75.56 | 76.41 | +0.85 | +6.47 | 23.59 | 1.036x | 0 / 0 (+0) | 0.0111 | 93.5 | 0.05 / 0.05 | -2.40 |
| D2cK16 | R | 0.0001 | 1.01e-04 / 0.031 | 75.74 | 75.80 | +0.06 | +5.86 | 24.20 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.6 | 0.00 / 0.00 | -3.12 |
| D2cK16 | R | 0.001 | 9.99e-04 / 0.195 | 75.74 | 76.10 | +0.36 | +6.16 | 23.90 | 1.015x | 0 / 0 (+0) | 0.0047 | 98.7 | 0.00 / 0.00 | -2.82 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.493 | 75.74 | 76.77 | +1.03 | +6.83 | 23.23 | 1.044x | 0 / 0 (+0) | 0.0134 | 94.3 | 0.06 / 0.06 | -2.15 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.411 | 75.74 | 76.59 | +0.84 | +6.64 | 23.41 | 1.036x | 0 / 0 (+0) | 0.0110 | 93.4 | 0.06 / 0.06 | -2.33 |
| D2cK32 | R | 0.0001 | 1.01e-04 / 0.029 | 75.81 | 75.86 | +0.05 | +5.92 | 24.14 | 1.002x | 0 / 0 (+0) | 0.0006 | 98.5 | 0.00 / 0.00 | -3.09 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.192 | 75.81 | 76.15 | +0.34 | +6.21 | 23.85 | 1.014x | 0 / 0 (+0) | 0.0045 | 98.8 | 0.00 / 0.00 | -2.80 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.495 | 75.81 | 76.82 | +1.01 | +6.88 | 23.18 | 1.044x | 0 / 0 (+0) | 0.0131 | 94.2 | 0.06 / 0.06 | -2.13 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.419 | 75.81 | 76.65 | +0.84 | +6.71 | 23.35 | 1.036x | 0 / 0 (+0) | 0.0109 | 93.1 | 0.06 / 0.06 | -2.30 |
| D2 | R | 0.0001 | 1.00e-04 / 0.031 | 75.84 | 75.89 | +0.05 | +5.95 | 24.11 | 1.002x | 0 / 0 (+0) | 0.0007 | 99.1 | 0.00 / 0.00 | -3.08 |
| D2 | R | 0.001 | 1.00e-03 / 0.192 | 75.84 | 76.19 | +0.35 | +6.24 | 23.81 | 1.015x | 0 / 0 (+0) | 0.0045 | 98.8 | 0.00 / 0.00 | -2.78 |
| D2 | R | 0.01 | 1.00e-02 / 0.495 | 75.84 | 76.85 | +1.01 | +6.91 | 23.15 | 1.044x | 0 / 0 (+0) | 0.0131 | 94.4 | 0.06 / 0.06 | -2.12 |
| D2 | HR | 0.01 | 1.00e-02 / 0.420 | 75.84 | 76.69 | +0.85 | +6.75 | 23.31 | 1.036x | 0 / 0 (+0) | 0.0110 | 93.3 | 0.06 / 0.06 | -2.28 |
| D0 | P4 | t=0.001 | 2.73e-03 / 0.243 | 69.94 | 70.71 | +0.77 | +0.77 | 29.29 | 1.026x | 0 / 0 (+0) | 0.0107 | 98.1 | 0.01 / 0.01 | -5.07 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 75.29 | 80.56 | +5.27 | +10.62 | 19.44 | 1.271x | 0 / 0 (+0) | 0.0670 | 53.6 | 2.45 / 2.45 | +1.93 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 75.84 | 80.11 | +4.27 | +10.16 | 19.89 | 1.215x | 0 / 0 (+0) | 0.0542 | 57.3 | 1.83 / 1.83 | +1.14 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 69.94 | 75.76 | 75.78 |
| D1 | 69.51 | 75.53 | 75.56 |
| D3K4 | 74.79 | 78.33 | 78.34 |
| D3K8 | 75.29 | 78.62 | 78.63 |
| D2cK8 | 75.56 | 78.81 | 78.81 |
| D2cK16 | 75.74 | 78.92 | 78.92 |
| D2cK32 | 75.81 | 78.94 | 78.95 |
| D2 | 75.84 | 78.96 | 78.97 |

### d = 15, p = 1e-3, T1 = 20 us, 300,000 shots `[trace T1=20, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.99e-05 / 0.020 | 38.39 | 38.48 | +0.08 | +0.08 | 61.52 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.1 | 0.00 / 0.00 | -9.58 |
| D0 | R | 0.001 | 1.00e-03 / 0.142 | 38.39 | 39.08 | +0.68 | +0.68 | 60.92 | 1.011x | 0 / 0 (+0) | 0.0171 | 98.8 | 0.01 / 0.01 | -8.98 |
| D0 | R | 0.01 | 1.00e-02 / 0.381 | 38.39 | 40.50 | +2.11 | +2.11 | 59.50 | 1.035x | 0 / 0 (+0) | 0.0524 | 95.8 | 0.10 / 0.10 | -7.55 |
| D1 | R | 0.0001 | 9.96e-05 / 0.018 | 37.77 | 37.86 | +0.09 | -0.54 | 62.14 | 1.001x | 0 / 0 (+0) | 0.0022 | 97.6 | 0.00 / 0.00 | -9.81 |
| D1 | R | 0.001 | 1.00e-03 / 0.141 | 37.77 | 38.44 | +0.67 | +0.04 | 61.56 | 1.011x | 0 / 0 (+0) | 0.0175 | 98.6 | 0.01 / 0.01 | -9.23 |
| D1 | R | 0.01 | 1.00e-02 / 0.367 | 37.77 | 39.82 | +2.05 | +1.43 | 60.18 | 1.034x | 0 / 0 (+0) | 0.0521 | 95.7 | 0.09 / 0.09 | -7.84 |
| D3K4 | R | 0.0001 | 1.00e-04 / 0.042 | 45.55 | 45.70 | +0.14 | +7.30 | 54.30 | 1.003x | 0 / 0 (+0) | 0.0032 | 99.3 | 0.00 / 0.00 | -6.26 |
| D3K4 | R | 0.001 | 1.00e-03 / 0.182 | 45.55 | 46.22 | +0.67 | +7.83 | 53.78 | 1.012x | 0 / 0 (+0) | 0.0145 | 98.3 | 0.01 / 0.01 | -5.73 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.298 | 45.55 | 46.79 | +1.24 | +8.40 | 53.21 | 1.023x | 0 / 0 (+0) | 0.0262 | 91.5 | 0.11 / 0.11 | -5.17 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.263 | 45.55 | 46.66 | +1.11 | +8.27 | 53.34 | 1.021x | 0 / 0 (+0) | 0.0234 | 90.7 | 0.10 / 0.10 | -5.29 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.040 | 46.29 | 46.42 | +0.13 | +8.03 | 53.58 | 1.002x | 0 / 0 (+0) | 0.0028 | 99.2 | 0.00 / 0.00 | -5.99 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.149 | 46.29 | 46.81 | +0.52 | +8.42 | 53.19 | 1.010x | 0 / 0 (+0) | 0.0112 | 97.7 | 0.01 / 0.01 | -5.60 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.240 | 46.29 | 47.25 | +0.96 | +8.86 | 52.75 | 1.018x | 0 / 0 (+0) | 0.0204 | 89.1 | 0.10 / 0.10 | -5.16 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.209 | 46.29 | 47.15 | +0.85 | +8.75 | 52.85 | 1.016x | 0 / 0 (+0) | 0.0181 | 87.7 | 0.10 / 0.10 | -5.27 |
| D2cK8 | R | 0.0001 | 1.00e-04 / 0.032 | 46.73 | 46.83 | +0.10 | +8.44 | 53.17 | 1.002x | 0 / 0 (+0) | 0.0021 | 99.5 | 0.00 / 0.00 | -5.89 |
| D2cK8 | R | 0.001 | 9.99e-04 / 0.185 | 46.73 | 47.36 | +0.63 | +8.97 | 52.64 | 1.012x | 0 / 0 (+0) | 0.0132 | 98.3 | 0.01 / 0.01 | -5.36 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.488 | 46.73 | 48.61 | +1.89 | +10.22 | 51.39 | 1.037x | 0 / 0 (+0) | 0.0390 | 94.2 | 0.11 / 0.11 | -4.10 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.410 | 46.73 | 48.32 | +1.59 | +9.93 | 51.68 | 1.031x | 0 / 0 (+0) | 0.0327 | 93.3 | 0.11 / 0.11 | -4.40 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.032 | 47.03 | 47.13 | +0.09 | +8.73 | 52.87 | 1.002x | 0 / 0 (+0) | 0.0021 | 98.8 | 0.00 / 0.00 | -5.76 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.195 | 47.03 | 47.69 | +0.66 | +9.30 | 52.31 | 1.013x | 0 / 0 (+0) | 0.0139 | 98.2 | 0.01 / 0.01 | -5.19 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.494 | 47.03 | 48.92 | +1.88 | +10.52 | 51.08 | 1.037x | 0 / 0 (+0) | 0.0389 | 94.3 | 0.11 / 0.11 | -3.97 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.411 | 47.03 | 48.59 | +1.56 | +10.20 | 51.41 | 1.030x | 0 / 0 (+0) | 0.0324 | 93.2 | 0.12 / 0.12 | -4.29 |
| D2cK32 | R | 0.0001 | 1.01e-04 / 0.029 | 47.18 | 47.27 | +0.09 | +8.88 | 52.73 | 1.002x | 0 / 0 (+0) | 0.0020 | 99.1 | 0.00 / 0.00 | -5.71 |
| D2cK32 | R | 0.001 | 1.00e-03 / 0.192 | 47.18 | 47.81 | +0.63 | +9.42 | 52.19 | 1.012x | 0 / 0 (+0) | 0.0133 | 98.1 | 0.01 / 0.01 | -5.17 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.495 | 47.18 | 49.05 | +1.88 | +10.66 | 50.95 | 1.037x | 0 / 0 (+0) | 0.0385 | 94.3 | 0.12 / 0.12 | -3.92 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.419 | 47.18 | 48.75 | +1.57 | +10.36 | 51.25 | 1.031x | 0 / 0 (+0) | 0.0326 | 93.3 | 0.12 / 0.12 | -4.23 |
| D2 | R | 0.0001 | 9.94e-05 / 0.031 | 47.21 | 47.31 | +0.10 | +8.92 | 52.69 | 1.002x | 0 / 0 (+0) | 0.0020 | 99.2 | 0.00 / 0.00 | -5.68 |
| D2 | R | 0.001 | 1.00e-03 / 0.192 | 47.21 | 47.85 | +0.64 | +9.46 | 52.15 | 1.012x | 0 / 0 (+0) | 0.0134 | 98.2 | 0.01 / 0.01 | -5.14 |
| D2 | R | 0.01 | 1.00e-02 / 0.496 | 47.21 | 49.08 | +1.87 | +10.69 | 50.92 | 1.037x | 0 / 0 (+0) | 0.0383 | 94.2 | 0.12 / 0.12 | -3.91 |
| D2 | HR | 0.01 | 1.00e-02 / 0.420 | 47.21 | 48.79 | +1.58 | +10.40 | 51.21 | 1.031x | 0 / 0 (+0) | 0.0326 | 93.3 | 0.12 / 0.12 | -4.20 |
| D0 | P4 | t=0.001 | 2.74e-03 / 0.244 | 38.39 | 39.62 | +1.23 | +1.23 | 60.38 | 1.020x | 0 / 0 (+0) | 0.0309 | 98.0 | 0.02 / 0.02 | -8.43 |
| D3K8 | P4 | t=0.001 | 5.06e-01 / 1.000 | 46.29 | 56.45 | +10.15 | +18.05 | 43.55 | 1.233x | 0 / 0 (+0) | 0.1938 | 53.8 | 4.87 / 4.87 | +4.03 |
| D2 | P4 | t=0.001 | 3.52e-01 / 0.965 | 47.21 | 55.41 | +8.21 | +17.02 | 44.59 | 1.184x | 0 / 0 (+0) | 0.1572 | 57.3 | 3.61 / 3.61 | +2.42 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 38.39 | 48.02 | 48.05 |
| D1 | 37.77 | 47.63 | 47.67 |
| D3K4 | 45.55 | 51.95 | 51.96 |
| D3K8 | 46.29 | 52.41 | 52.42 |
| D2cK8 | 46.73 | 52.71 | 52.72 |
| D2cK16 | 47.03 | 52.88 | 52.89 |
| D2cK32 | 47.18 | 52.97 | 52.98 |
| D2 | 47.21 | 52.98 | 52.99 |

### d = 7, p = 1e-3, T1 = 100 us, 2,000,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.97e-05 / 0.020 | 92.42 | 92.43 | +0.01 | +0.01 | 7.57 | 1.002x | 33 / 33 (+0) | 0.0001 | 99.6 | 0.00 / 0.00 | -1.31 |
| D0 | R | 0.001 | 1.00e-03 / 0.168 | 92.42 | 92.54 | +0.11 | +0.11 | 7.46 | 1.015x | 33 / 33 (+0) | 0.0012 | 98.8 | 0.00 / 0.00 | -1.21 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 92.42 | 92.92 | +0.50 | +0.50 | 7.08 | 1.071x | 33 / 33 (+0) | 0.0054 | 97.4 | 0.01 / 0.01 | -0.82 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 92.73 | 92.74 | +0.01 | +0.32 | 7.26 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.8 | 0.00 / 0.00 | -1.20 |
| D1 | R | 0.001 | 1.00e-03 / 0.174 | 92.73 | 92.83 | +0.11 | +0.41 | 7.17 | 1.015x | 26 / 27 (+1) | 0.0012 | 98.7 | 0.00 / 0.00 | -1.10 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 92.73 | 93.19 | +0.46 | +0.77 | 6.81 | 1.068x | 26 / 28 (+2) | 0.0049 | 97.3 | 0.01 / 0.01 | -0.75 |
| D3K4 | R | 0.0001 | 9.93e-05 / 0.057 | 92.34 | 92.38 | +0.04 | -0.05 | 7.62 | 1.005x | 28 / 28 (+0) | 0.0004 | 100.0 | 0.00 / 0.00 | -1.31 |
| D3K4 | R | 0.001 | 9.97e-04 / 0.207 | 92.34 | 92.48 | +0.14 | +0.06 | 7.52 | 1.019x | 28 / 28 (+0) | 0.0015 | 99.3 | 0.00 / 0.00 | -1.20 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.669 | 92.34 | 92.87 | +0.53 | +0.45 | 7.13 | 1.075x | 28 / 28 (+0) | 0.0057 | 97.6 | 0.01 / 0.01 | -0.81 |
| D3K4 | HR | 0.01 | 9.99e-03 / 0.662 | 92.34 | 92.87 | +0.53 | +0.44 | 7.13 | 1.074x | 28 / 28 (+0) | 0.0056 | 97.6 | 0.01 / 0.01 | -0.82 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.052 | 92.47 | 92.50 | +0.04 | +0.08 | 7.50 | 1.005x | 31 / 31 (+0) | 0.0004 | 99.7 | 0.00 / 0.00 | -1.27 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.208 | 92.47 | 92.61 | +0.14 | +0.19 | 7.39 | 1.019x | 31 / 31 (+0) | 0.0015 | 98.8 | 0.00 / 0.00 | -1.16 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.673 | 92.47 | 92.99 | +0.52 | +0.57 | 7.01 | 1.074x | 31 / 32 (+1) | 0.0056 | 97.5 | 0.01 / 0.01 | -0.78 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.666 | 92.47 | 92.99 | +0.52 | +0.56 | 7.01 | 1.074x | 31 / 32 (+1) | 0.0055 | 97.5 | 0.01 / 0.01 | -0.79 |
| D2cK8 | R | 0.0001 | 9.96e-05 / 0.022 | 92.67 | 92.69 | +0.01 | +0.26 | 7.31 | 1.002x | 30 / 30 (+0) | 0.0001 | 98.1 | 0.00 / 0.00 | -1.22 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.172 | 92.67 | 92.78 | +0.11 | +0.36 | 7.22 | 1.015x | 30 / 30 (+0) | 0.0012 | 98.7 | 0.00 / 0.00 | -1.12 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.659 | 92.67 | 93.15 | +0.48 | +0.73 | 6.85 | 1.070x | 30 / 30 (+0) | 0.0051 | 97.4 | 0.01 / 0.01 | -0.75 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.650 | 92.67 | 93.15 | +0.47 | +0.72 | 6.85 | 1.069x | 30 / 30 (+0) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.76 |
| D2cK16 | R | 0.0001 | 9.97e-05 / 0.017 | 92.75 | 92.76 | +0.01 | +0.34 | 7.24 | 1.002x | 28 / 28 (+0) | 0.0001 | 99.2 | 0.00 / 0.00 | -1.19 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 92.75 | 92.86 | +0.11 | +0.44 | 7.14 | 1.015x | 28 / 28 (+0) | 0.0011 | 98.8 | 0.00 / 0.00 | -1.10 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.659 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.069x | 28 / 28 (+0) | 0.0050 | 97.4 | 0.01 / 0.01 | -0.74 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.650 | 92.75 | 93.21 | +0.46 | +0.79 | 6.79 | 1.068x | 28 / 28 (+0) | 0.0049 | 97.3 | 0.01 / 0.01 | -0.74 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.021 | 92.75 | 92.76 | +0.01 | +0.34 | 7.24 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.5 | 0.00 / 0.00 | -1.19 |
| D2cK32 | R | 0.001 | 1.00e-03 / 0.184 | 92.75 | 92.87 | +0.11 | +0.44 | 7.13 | 1.016x | 26 / 27 (+1) | 0.0012 | 98.9 | 0.00 / 0.00 | -1.09 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.664 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.070x | 26 / 28 (+2) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.73 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.656 | 92.75 | 93.22 | +0.47 | +0.80 | 6.78 | 1.069x | 26 / 28 (+2) | 0.0050 | 97.2 | 0.01 / 0.01 | -0.74 |
| D2 | R | 0.0001 | 1.00e-04 / 0.023 | 92.77 | 92.78 | +0.01 | +0.36 | 7.22 | 1.002x | 26 / 26 (+0) | 0.0001 | 98.3 | 0.00 / 0.00 | -1.18 |
| D2 | R | 0.001 | 1.00e-03 / 0.180 | 92.77 | 92.88 | +0.11 | +0.46 | 7.12 | 1.016x | 26 / 27 (+1) | 0.0012 | 98.9 | 0.00 / 0.00 | -1.08 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 92.77 | 93.24 | +0.47 | +0.82 | 6.76 | 1.070x | 26 / 28 (+2) | 0.0050 | 97.3 | 0.01 / 0.01 | -0.72 |
| D2 | HR | 0.01 | 1.00e-02 / 0.655 | 92.77 | 93.23 | +0.46 | +0.81 | 6.77 | 1.068x | 26 / 28 (+2) | 0.0049 | 97.2 | 0.01 / 0.01 | -0.73 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 92.42 | 93.26 | +0.84 | +0.84 | 6.74 | 1.124x | 33 / 36 (+3) | 0.0089 | 87.0 | 0.11 / 0.11 | -0.49 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 92.47 | 93.71 | +1.24 | +1.29 | 6.29 | 1.197x | 31 / 40 (+9) | 0.0132 | 68.7 | 0.38 / 0.38 | -0.06 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 92.77 | 93.77 | +1.00 | +1.34 | 6.23 | 1.160x | 26 / 33 (+7) | 0.0105 | 75.8 | 0.24 / 0.24 | -0.20 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 92.42 | 93.74 | 93.74 |
| D1 | 92.73 | 93.93 | 93.94 |
| D3K4 | 92.34 | 93.68 | 93.68 |
| D3K8 | 92.47 | 93.76 | 93.77 |
| D2cK8 | 92.67 | 93.90 | 93.91 |
| D2cK16 | 92.75 | 93.95 | 93.96 |
| D2cK32 | 92.75 | 93.95 | 93.96 |
| D2 | 92.77 | 93.96 | 93.97 |

### d = 11, p = 1e-3, T1 = 100 us, 600,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 1.01e-04 / 0.020 | 70.68 | 70.74 | +0.06 | +0.06 | 29.26 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.2 | 0.00 / 0.00 | -5.12 |
| D0 | R | 0.001 | 1.00e-03 / 0.167 | 70.68 | 71.17 | +0.49 | +0.49 | 28.83 | 1.017x | 0 / 0 (+0) | 0.0068 | 98.9 | 0.01 / 0.01 | -4.70 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 70.68 | 72.85 | +2.17 | +2.17 | 27.15 | 1.080x | 0 / 0 (+0) | 0.0297 | 97.2 | 0.06 / 0.06 | -3.01 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 71.65 | 71.70 | +0.06 | +1.03 | 28.30 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.9 | 0.00 / 0.00 | -4.73 |
| D1 | R | 0.001 | 9.97e-04 / 0.174 | 71.65 | 72.13 | +0.48 | +1.45 | 27.87 | 1.017x | 0 / 0 (+0) | 0.0065 | 98.9 | 0.01 / 0.01 | -4.30 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 71.65 | 73.65 | +2.00 | +2.98 | 26.35 | 1.076x | 0 / 0 (+0) | 0.0271 | 97.2 | 0.06 / 0.06 | -2.78 |
| D3K4 | R | 0.0001 | 9.90e-05 / 0.057 | 70.44 | 70.60 | +0.17 | -0.07 | 29.40 | 1.006x | 0 / 0 (+0) | 0.0024 | 99.4 | 0.00 / 0.00 | -5.11 |
| D3K4 | R | 0.001 | 9.98e-04 / 0.206 | 70.44 | 71.07 | +0.64 | +0.39 | 28.93 | 1.022x | 0 / 0 (+0) | 0.0088 | 99.2 | 0.01 / 0.01 | -4.64 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.668 | 70.44 | 72.75 | +2.32 | +2.08 | 27.25 | 1.085x | 0 / 0 (+0) | 0.0315 | 97.5 | 0.06 / 0.06 | -2.96 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.661 | 70.44 | 72.73 | +2.30 | +2.05 | 27.27 | 1.084x | 0 / 0 (+0) | 0.0312 | 97.4 | 0.06 / 0.06 | -2.98 |
| D3K8 | R | 0.0001 | 9.92e-05 / 0.052 | 70.87 | 71.00 | +0.13 | +0.33 | 29.00 | 1.005x | 0 / 0 (+0) | 0.0019 | 99.6 | 0.00 / 0.00 | -4.94 |
| D3K8 | R | 0.001 | 9.97e-04 / 0.208 | 70.87 | 71.48 | +0.61 | +0.80 | 28.52 | 1.021x | 0 / 0 (+0) | 0.0085 | 99.1 | 0.01 / 0.01 | -4.47 |
| D3K8 | R | 0.01 | 9.99e-03 / 0.672 | 70.87 | 73.09 | +2.22 | +2.41 | 26.91 | 1.083x | 0 / 0 (+0) | 0.0304 | 97.4 | 0.06 / 0.06 | -2.86 |
| D3K8 | HR | 0.01 | 9.99e-03 / 0.665 | 70.87 | 73.06 | +2.19 | +2.38 | 26.94 | 1.081x | 0 / 0 (+0) | 0.0300 | 97.3 | 0.06 / 0.06 | -2.89 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.022 | 71.50 | 71.56 | +0.06 | +0.88 | 28.44 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.1 | 0.00 / 0.00 | -4.79 |
| D2cK8 | R | 0.001 | 9.98e-04 / 0.172 | 71.50 | 71.99 | +0.49 | +1.31 | 28.01 | 1.017x | 0 / 0 (+0) | 0.0067 | 98.8 | 0.01 / 0.01 | -4.35 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.658 | 71.50 | 73.58 | +2.08 | +2.90 | 26.42 | 1.079x | 0 / 0 (+0) | 0.0282 | 97.2 | 0.06 / 0.06 | -2.76 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.649 | 71.50 | 73.55 | +2.05 | +2.87 | 26.45 | 1.077x | 0 / 0 (+0) | 0.0278 | 97.1 | 0.06 / 0.06 | -2.79 |
| D2cK16 | R | 0.0001 | 1.01e-04 / 0.017 | 71.76 | 71.81 | +0.05 | +1.13 | 28.19 | 1.002x | 0 / 0 (+0) | 0.0007 | 98.8 | 0.00 / 0.00 | -4.69 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 71.76 | 72.25 | +0.48 | +1.57 | 27.76 | 1.017x | 0 / 0 (+0) | 0.0066 | 98.9 | 0.00 / 0.00 | -4.25 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.658 | 71.76 | 73.80 | +2.04 | +3.13 | 26.20 | 1.078x | 0 / 0 (+0) | 0.0276 | 97.2 | 0.06 / 0.06 | -2.70 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.649 | 71.76 | 73.77 | +2.01 | +3.10 | 26.23 | 1.077x | 0 / 0 (+0) | 0.0272 | 97.1 | 0.06 / 0.06 | -2.73 |
| D2cK32 | R | 0.0001 | 9.99e-05 / 0.021 | 71.75 | 71.81 | +0.06 | +1.13 | 28.19 | 1.002x | 0 / 0 (+0) | 0.0008 | 98.4 | 0.00 / 0.00 | -4.68 |
| D2cK32 | R | 0.001 | 9.97e-04 / 0.184 | 71.75 | 72.26 | +0.51 | +1.58 | 27.74 | 1.018x | 0 / 0 (+0) | 0.0070 | 98.9 | 0.01 / 0.01 | -4.23 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.663 | 71.75 | 73.81 | +2.06 | +3.13 | 26.19 | 1.079x | 0 / 0 (+0) | 0.0278 | 97.1 | 0.06 / 0.06 | -2.68 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.655 | 71.75 | 73.78 | +2.03 | +3.10 | 26.22 | 1.077x | 0 / 0 (+0) | 0.0274 | 97.2 | 0.06 / 0.06 | -2.71 |
| D2 | R | 0.0001 | 1.01e-04 / 0.023 | 71.80 | 71.86 | +0.06 | +1.19 | 28.14 | 1.002x | 0 / 0 (+0) | 0.0008 | 99.1 | 0.00 / 0.00 | -4.66 |
| D2 | R | 0.001 | 9.98e-04 / 0.180 | 71.80 | 72.30 | +0.49 | +1.62 | 27.70 | 1.018x | 0 / 0 (+0) | 0.0067 | 98.9 | 0.01 / 0.01 | -4.22 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 71.80 | 73.85 | +2.05 | +3.17 | 26.15 | 1.078x | 0 / 0 (+0) | 0.0275 | 97.2 | 0.06 / 0.06 | -2.67 |
| D2 | HR | 0.01 | 1.00e-02 / 0.654 | 71.80 | 73.82 | +2.02 | +3.14 | 26.18 | 1.077x | 0 / 0 (+0) | 0.0271 | 97.2 | 0.06 / 0.06 | -2.70 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 70.68 | 74.26 | +3.58 | +3.58 | 25.74 | 1.139x | 0 / 0 (+0) | 0.0486 | 87.0 | 0.46 / 0.46 | -1.60 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 70.87 | 76.17 | +5.30 | +5.49 | 23.83 | 1.222x | 0 / 0 (+0) | 0.0710 | 68.4 | 1.66 / 1.66 | +0.22 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 71.80 | 76.11 | +4.30 | +5.43 | 23.89 | 1.180x | 0 / 0 (+0) | 0.0573 | 75.4 | 1.04 / 1.04 | -0.41 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 70.68 | 75.84 | 75.86 |
| D1 | 71.65 | 76.41 | 76.43 |
| D3K4 | 70.44 | 75.69 | 75.71 |
| D3K8 | 70.87 | 75.93 | 75.95 |
| D2cK8 | 71.50 | 76.33 | 76.34 |
| D2cK16 | 71.76 | 76.48 | 76.50 |
| D2cK32 | 71.75 | 76.47 | 76.49 |
| D2 | 71.80 | 76.50 | 76.52 |

### d = 15, p = 1e-3, T1 = 100 us, 300,000 shots `[trace T1=100, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain vs own upstream (pp) | gain vs D0 upstream (pp) | forwarded % | traffic reduction | wrong windows up / with R (new) | rescues per window | true rescues % | above oracle (pp) unrestr. / restr. | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 0.0001 | 9.94e-05 / 0.020 | 39.50 | 39.59 | +0.09 | +0.09 | 60.41 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.8 | 0.00 / 0.00 | -8.53 |
| D0 | R | 0.001 | 9.99e-04 / 0.168 | 39.50 | 40.32 | +0.82 | +0.82 | 59.68 | 1.014x | 0 / 0 (+0) | 0.0197 | 99.0 | 0.01 / 0.01 | -7.80 |
| D0 | R | 0.01 | 1.00e-02 / 0.646 | 39.50 | 43.05 | +3.55 | +3.55 | 56.95 | 1.062x | 0 / 0 (+0) | 0.0851 | 97.2 | 0.10 / 0.10 | -5.06 |
| D1 | R | 0.0001 | 1.00e-04 / 0.020 | 40.82 | 40.90 | +0.08 | +1.40 | 59.10 | 1.001x | 0 / 0 (+0) | 0.0020 | 98.8 | 0.00 / 0.00 | -8.06 |
| D1 | R | 0.001 | 1.00e-03 / 0.174 | 40.82 | 41.57 | +0.76 | +2.07 | 58.43 | 1.013x | 0 / 0 (+0) | 0.0186 | 99.0 | 0.01 / 0.01 | -7.38 |
| D1 | R | 0.01 | 1.00e-02 / 0.645 | 40.82 | 44.22 | +3.40 | +4.71 | 55.78 | 1.061x | 0 / 0 (+0) | 0.0791 | 96.9 | 0.11 / 0.11 | -4.74 |
| D3K4 | R | 0.0001 | 9.97e-05 / 0.057 | 39.11 | 39.37 | +0.26 | -0.13 | 60.63 | 1.004x | 0 / 0 (+0) | 0.0064 | 99.7 | 0.00 / 0.00 | -8.49 |
| D3K4 | R | 0.001 | 9.99e-04 / 0.207 | 39.11 | 40.10 | +0.99 | +0.60 | 59.90 | 1.016x | 0 / 0 (+0) | 0.0248 | 99.2 | 0.01 / 0.01 | -7.76 |
| D3K4 | R | 0.01 | 1.00e-02 / 0.668 | 39.11 | 42.91 | +3.80 | +3.41 | 57.09 | 1.067x | 0 / 0 (+0) | 0.0908 | 97.3 | 0.10 / 0.10 | -4.95 |
| D3K4 | HR | 0.01 | 1.00e-02 / 0.662 | 39.11 | 42.87 | +3.76 | +3.37 | 57.13 | 1.066x | 0 / 0 (+0) | 0.0898 | 97.2 | 0.11 / 0.11 | -4.99 |
| D3K8 | R | 0.0001 | 9.99e-05 / 0.052 | 39.78 | 40.01 | +0.23 | +0.51 | 59.99 | 1.004x | 0 / 0 (+0) | 0.0056 | 99.7 | 0.00 / 0.00 | -8.28 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.208 | 39.78 | 40.77 | +0.99 | +1.27 | 59.23 | 1.017x | 0 / 0 (+0) | 0.0242 | 99.1 | 0.01 / 0.01 | -7.52 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.673 | 39.78 | 43.50 | +3.72 | +4.00 | 56.50 | 1.066x | 0 / 0 (+0) | 0.0885 | 97.3 | 0.10 / 0.10 | -4.79 |
| D3K8 | HR | 0.01 | 1.00e-02 / 0.666 | 39.78 | 43.45 | +3.67 | +3.94 | 56.55 | 1.065x | 0 / 0 (+0) | 0.0874 | 97.2 | 0.10 / 0.10 | -4.85 |
| D2cK8 | R | 0.0001 | 9.99e-05 / 0.022 | 40.64 | 40.73 | +0.09 | +1.23 | 59.27 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.5 | 0.00 / 0.00 | -8.13 |
| D2cK8 | R | 0.001 | 1.00e-03 / 0.172 | 40.64 | 41.43 | +0.78 | +1.93 | 58.57 | 1.013x | 0 / 0 (+0) | 0.0189 | 98.8 | 0.01 / 0.01 | -7.43 |
| D2cK8 | R | 0.01 | 1.00e-02 / 0.659 | 40.64 | 44.17 | +3.52 | +4.66 | 55.83 | 1.063x | 0 / 0 (+0) | 0.0819 | 97.1 | 0.10 / 0.10 | -4.69 |
| D2cK8 | HR | 0.01 | 1.00e-02 / 0.650 | 40.64 | 44.10 | +3.46 | +4.60 | 55.90 | 1.062x | 0 / 0 (+0) | 0.0807 | 97.1 | 0.10 / 0.10 | -4.75 |
| D2cK16 | R | 0.0001 | 1.00e-04 / 0.017 | 41.02 | 41.09 | +0.07 | +1.59 | 58.91 | 1.001x | 0 / 0 (+0) | 0.0016 | 98.4 | 0.00 / 0.00 | -7.99 |
| D2cK16 | R | 0.001 | 1.00e-03 / 0.171 | 41.02 | 41.78 | +0.76 | +2.28 | 58.22 | 1.013x | 0 / 0 (+0) | 0.0181 | 98.8 | 0.01 / 0.01 | -7.31 |
| D2cK16 | R | 0.01 | 1.00e-02 / 0.658 | 41.02 | 44.48 | +3.47 | +4.98 | 55.52 | 1.062x | 0 / 0 (+0) | 0.0801 | 97.0 | 0.11 / 0.11 | -4.60 |
| D2cK16 | HR | 0.01 | 1.00e-02 / 0.650 | 41.02 | 44.43 | +3.42 | +4.93 | 55.57 | 1.061x | 0 / 0 (+0) | 0.0788 | 97.0 | 0.11 / 0.11 | -4.65 |
| D2cK32 | R | 0.0001 | 1.00e-04 / 0.022 | 40.98 | 41.06 | +0.08 | +1.55 | 58.94 | 1.001x | 0 / 0 (+0) | 0.0022 | 98.9 | 0.00 / 0.00 | -7.98 |
| D2cK32 | R | 0.001 | 9.99e-04 / 0.184 | 40.98 | 41.77 | +0.80 | +2.27 | 58.23 | 1.014x | 0 / 0 (+0) | 0.0196 | 99.0 | 0.01 / 0.01 | -7.26 |
| D2cK32 | R | 0.01 | 1.00e-02 / 0.663 | 40.98 | 44.46 | +3.49 | +4.96 | 55.54 | 1.063x | 0 / 0 (+0) | 0.0808 | 97.0 | 0.11 / 0.11 | -4.57 |
| D2cK32 | HR | 0.01 | 1.00e-02 / 0.655 | 40.98 | 44.41 | +3.44 | +4.91 | 55.59 | 1.062x | 0 / 0 (+0) | 0.0797 | 96.9 | 0.11 / 0.11 | -4.62 |
| D2 | R | 0.0001 | 1.00e-04 / 0.023 | 41.05 | 41.14 | +0.09 | +1.64 | 58.86 | 1.001x | 0 / 0 (+0) | 0.0021 | 99.2 | 0.00 / 0.00 | -7.94 |
| D2 | R | 0.001 | 1.00e-03 / 0.180 | 41.05 | 41.83 | +0.78 | +2.33 | 58.17 | 1.013x | 0 / 0 (+0) | 0.0189 | 99.0 | 0.01 / 0.01 | -7.25 |
| D2 | R | 0.01 | 1.00e-02 / 0.664 | 41.05 | 44.53 | +3.48 | +5.03 | 55.47 | 1.063x | 0 / 0 (+0) | 0.0803 | 97.0 | 0.11 / 0.11 | -4.55 |
| D2 | HR | 0.01 | 1.00e-02 / 0.655 | 41.05 | 44.47 | +3.42 | +4.97 | 55.53 | 1.062x | 0 / 0 (+0) | 0.0791 | 97.0 | 0.11 / 0.11 | -4.60 |
| D0 | P4 | t=0.001 | 8.54e-02 / 0.887 | 39.50 | 45.60 | +6.09 | +6.09 | 54.40 | 1.112x | 0 / 0 (+0) | 0.1413 | 86.5 | 0.85 / 0.85 | -2.52 |
| D3K8 | P4 | t=0.001 | 3.33e-01 / 0.966 | 39.78 | 48.97 | +9.20 | +9.47 | 51.03 | 1.180x | 0 / 0 (+0) | 0.2052 | 68.6 | 3.04 / 3.04 | +0.68 |
| D2 | P4 | t=0.001 | 1.97e-01 / 0.963 | 41.05 | 48.60 | +7.55 | +9.10 | 51.40 | 1.147x | 0 / 0 (+0) | 0.1665 | 75.5 | 1.94 / 1.94 | -0.47 |

Misread-oracle ceilings on the same samples:

| disc | upstream cov % | restricted ceiling % | unrestricted ceiling % |
|---|---|---|---|
| D0 | 39.50 | 48.09 | 48.12 |
| D1 | 40.82 | 48.93 | 48.95 |
| D3K4 | 39.11 | 47.83 | 47.86 |
| D3K8 | 39.78 | 48.26 | 48.29 |
| D2cK8 | 40.64 | 48.83 | 48.86 |
| D2cK16 | 41.02 | 49.06 | 49.08 |
| D2cK32 | 40.98 | 49.01 | 49.03 |
| D2 | 41.05 | 49.05 | 49.07 |

### Table for the brief: best matched FPR, T1 = 50 us `[trace T1=50, Dk, FPR=best]`

Best matched FPR = the FPR in {1e-4, 1e-3, 1e-2} (rule R) with the highest d = 11 coverage among those with true-rescue fraction >= 90% (pre-registered).

| disc | best FPR | d=7 coverage % (gain) | d=7 traffic | d=11 coverage % (gain) | d=11 traffic | d=15 coverage % (gain) | d=15 traffic |
|---|---|---|---|---|---|---|---|
| D0 | 0.01 | 92.38 -> 92.82 (+0.44 pp, true 97%) | 1.061x | 70.55 -> 72.41 (+1.86 pp, true 97%) | 1.067x | 39.30 -> 42.33 (+3.03 pp, true 97%) | 1.053x |
| D3K8 | 0.01 | 92.54 -> 92.98 (+0.44 pp, true 97%) | 1.063x | 71.06 -> 73.01 (+1.95 pp, true 97%) | 1.072x | 40.06 -> 43.25 (+3.19 pp, true 97%) | 1.056x |
| D2 | 0.01 | 92.77 -> 93.20 (+0.43 pp, true 97%) | 1.063x | 71.80 -> 73.68 (+1.88 pp, true 97%) | 1.071x | 41.12 -> 44.23 (+3.11 pp, true 97%) | 1.056x |

## B4x. Supplementary (not in the brief's grid, not pre-registered): larger matched FPRs, T1 = 50 us

Same samples as B4 (same seeds). Rule R at matched FPR above the brief's grid, to connect FPR = 1e-2 with the phase-4 operating points (FPR 7% to 49%). `[trace T1=50, Dk, FPR=y]`

| d | disc | FPR | TPR in context | upstream cov % | coverage % | gain (pp) | traffic reduction | true rescues | new wrong windows | above oracle (pp, unrestr.) | coverage - unrestricted ceiling (pp) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | D0 | 0.03 | 0.704 | 92.38 | 92.97 | +0.59 | 1.084x | 93.1% | 0 (0.0/M) | 0.04 | -0.77 |
| 7 | D0 | 0.1 | 0.807 | 92.38 | 93.18 | +0.80 | 1.117x | 83.8% | 4 (2.0/M) | 0.13 | -0.56 |
| 7 | D0 | 0.3 | 0.898 | 92.38 | 93.55 | +1.17 | 1.181x | 69.6% | 9 (4.5/M) | 0.35 | -0.19 |
| 7 | D3K8 | 0.03 | 0.712 | 92.54 | 93.11 | +0.57 | 1.083x | 93.1% | 0 (0.0/M) | 0.04 | -0.71 |
| 7 | D3K8 | 0.1 | 0.817 | 92.54 | 93.31 | +0.77 | 1.115x | 83.4% | 3 (1.5/M) | 0.13 | -0.51 |
| 7 | D3K8 | 0.3 | 0.932 | 92.54 | 93.70 | +1.17 | 1.185x | 69.3% | 9 (4.5/M) | 0.35 | -0.12 |
| 7 | D2cK8 | 0.03 | 0.766 | 92.68 | 93.28 | +0.60 | 1.089x | 93.4% | 0 (0.0/M) | 0.04 | -0.64 |
| 7 | D2cK8 | 0.1 | 0.886 | 92.68 | 93.49 | +0.81 | 1.125x | 84.4% | 2 (1.0/M) | 0.12 | -0.43 |
| 7 | D2cK8 | 0.3 | 0.968 | 92.68 | 93.85 | +1.17 | 1.191x | 70.0% | 5 (2.5/M) | 0.34 | -0.07 |
| 7 | D2 | 0.03 | 0.771 | 92.77 | 93.36 | +0.59 | 1.088x | 93.2% | 0 (0.0/M) | 0.04 | -0.62 |
| 7 | D2 | 0.1 | 0.889 | 92.77 | 93.57 | +0.79 | 1.123x | 84.0% | 2 (1.0/M) | 0.12 | -0.41 |
| 7 | D2 | 0.3 | 0.968 | 92.77 | 93.92 | +1.15 | 1.189x | 69.3% | 9 (4.5/M) | 0.34 | -0.05 |
| 11 | D0 | 0.03 | 0.705 | 70.55 | 73.08 | +2.54 | 1.094x | 93.2% | 0 (0.0/M) | 0.16 | -2.77 |
| 11 | D0 | 0.1 | 0.808 | 70.55 | 73.98 | +3.43 | 1.132x | 83.6% | 0 (0.0/M) | 0.55 | -1.87 |
| 11 | D0 | 0.3 | 0.899 | 70.55 | 75.52 | +4.98 | 1.203x | 69.6% | 0 (0.0/M) | 1.50 | -0.32 |
| 11 | D3K8 | 0.03 | 0.712 | 71.06 | 73.56 | +2.50 | 1.095x | 93.0% | 0 (0.0/M) | 0.17 | -2.57 |
| 11 | D3K8 | 0.1 | 0.818 | 71.06 | 74.43 | +3.37 | 1.132x | 83.4% | 0 (0.0/M) | 0.55 | -1.70 |
| 11 | D3K8 | 0.3 | 0.932 | 71.06 | 76.10 | +5.04 | 1.211x | 69.3% | 0 (0.0/M) | 1.54 | -0.03 |
| 11 | D2cK8 | 0.03 | 0.766 | 71.51 | 74.12 | +2.61 | 1.101x | 93.2% | 0 (0.0/M) | 0.17 | -2.29 |
| 11 | D2cK8 | 0.1 | 0.886 | 71.51 | 75.06 | +3.55 | 1.142x | 83.9% | 0 (0.0/M) | 0.57 | -1.35 |
| 11 | D2cK8 | 0.3 | 0.968 | 71.51 | 76.60 | +5.09 | 1.217x | 69.8% | 0 (0.0/M) | 1.53 | +0.19 |
| 11 | D2 | 0.03 | 0.771 | 71.80 | 74.37 | +2.57 | 1.100x | 93.2% | 0 (0.0/M) | 0.17 | -2.20 |
| 11 | D2 | 0.1 | 0.889 | 71.80 | 75.28 | +3.48 | 1.141x | 83.7% | 0 (0.0/M) | 0.56 | -1.29 |
| 11 | D2 | 0.3 | 0.968 | 71.80 | 76.82 | +5.03 | 1.217x | 69.1% | 0 (0.0/M) | 1.55 | +0.25 |
| 15 | D0 | 0.03 | 0.704 | 39.30 | 43.45 | +4.16 | 1.073x | 93.4% | 0 (0.0/M) | 0.28 | -4.56 |
| 15 | D0 | 0.1 | 0.807 | 39.30 | 44.97 | +5.67 | 1.103x | 84.1% | 0 (0.0/M) | 0.93 | -3.04 |
| 15 | D0 | 0.3 | 0.898 | 39.30 | 47.79 | +8.49 | 1.163x | 69.6% | 0 (0.0/M) | 2.70 | -0.22 |
| 15 | D3K8 | 0.03 | 0.712 | 40.06 | 44.18 | +4.12 | 1.074x | 93.2% | 0 (0.0/M) | 0.29 | -4.24 |
| 15 | D3K8 | 0.1 | 0.818 | 40.06 | 45.69 | +5.63 | 1.104x | 83.6% | 0 (0.0/M) | 0.95 | -2.73 |
| 15 | D3K8 | 0.3 | 0.931 | 40.06 | 48.73 | +8.67 | 1.169x | 69.3% | 0 (0.0/M) | 2.80 | +0.31 |
| 15 | D2cK8 | 0.03 | 0.766 | 40.69 | 45.09 | +4.39 | 1.080x | 93.5% | 0 (0.0/M) | 0.30 | -3.77 |
| 15 | D2cK8 | 0.1 | 0.886 | 40.69 | 46.71 | +6.02 | 1.113x | 84.2% | 0 (0.0/M) | 0.99 | -2.14 |
| 15 | D2cK8 | 0.3 | 0.968 | 40.69 | 49.53 | +8.83 | 1.175x | 69.6% | 0 (0.0/M) | 2.82 | +0.67 |
| 15 | D2 | 0.03 | 0.771 | 41.12 | 45.45 | +4.33 | 1.079x | 93.4% | 0 (0.0/M) | 0.30 | -3.65 |
| 15 | D2 | 0.1 | 0.888 | 41.12 | 47.04 | +5.93 | 1.112x | 84.0% | 0 (0.0/M) | 0.99 | -2.05 |
| 15 | D2 | 0.3 | 0.968 | 41.12 | 49.85 | +8.73 | 1.174x | 69.0% | 0 (0.0/M) | 2.86 | +0.76 |

## B5. Safety at matched false-alarm rate (d = 11, p = 1e-3, T1 = 50 us)

20,000,000 shots, 72 min. Paired samples. Stage R only acts on windows upstream forwards, so "lost" wrong windows against the same discriminator's upstream are zero by construction; the discordant pair against D0 upstream is given as well. "Upper 95%" = one-sided Poisson bound on the rate of new wrong windows per shot. "Sign p" = one-sided exact test of new > lost (resolved from zero if < 0.05). The last two columns compare with the slow decoder (MWPM) on the same windows: rescued windows that R got wrong and MWPM would have got right, and rescued windows that MWPM would have got wrong.

`[trace T1=50, Dk, FPR=best]`

| disc | FPR | upstream cov % | coverage % | upstream wrong | wrong with R | new / lost vs own upstream | upper 95% (per shot) | sign p | new / lost vs D0 upstream | windows rescued | true rescues | R wrong, MWPM right | rescued, MWPM wrong |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | 0.01 | 70.562 | 72.424 | 1 | 1 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 0 | 372,446 | 97.0% | 0 | 0 |
| D3K8 | 0.01 | 71.067 | 72.985 | 0 | 0 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 1 | 383,614 | 97.0% | 0 | 0 |
| D2 | 0.01 | 71.836 | 73.683 | 0 | 0 | 0 / 0 | 1.50e-07 | 1.000 | 0 / 1 | 369,346 | 96.9% | 0 | 0 |

Selection (from B4, d = 11): D0: FPR 0.01; D3K8: FPR 0.01; D2: FPR 0.01.

## B6. Device-calibrated point `[device]` (readout 1.2% at T1 = 23 us; circuit noise SI1000, p = 1e-3)

### d = 7, 4,000,000 shots `[device, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain (pp) | upstream wrong | new wrong windows | upper 95% | resolved from zero | true rescues | R wrong, MWPM right |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 1e-05 | 9.94e-06 / 0.001 | 85.474 | 85.475 | +0.002 | 245 | 0 (0.0/M) | 0.7/M | no | 98.7% | 0 |
| D0 | R | 3e-05 | 2.99e-05 / 0.003 | 85.474 | 85.478 | +0.004 | 245 | 0 (0.0/M) | 0.7/M | no | 99.4% | 0 |
| D0 | R | 0.0001 | 9.99e-05 / 0.009 | 85.474 | 85.486 | +0.012 | 245 | 0 (0.0/M) | 0.7/M | no | 99.3% | 0 |
| D0 | R | 0.0003 | 3.01e-04 / 0.024 | 85.474 | 85.510 | +0.036 | 245 | 0 (0.0/M) | 0.7/M | no | 98.9% | 0 |
| D0 | R | 0.001 | 1.00e-03 / 0.075 | 85.474 | 85.592 | +0.119 | 245 | 0 (0.0/M) | 0.7/M | no | 98.6% | 0 |
| D0 | R | 0.003 | 3.00e-03 / 0.194 | 85.474 | 85.798 | +0.325 | 245 | 3 (0.8/M) | 1.9/M | no | 98.6% | 2 |
| D0 | R | 0.01 | 1.00e-02 / 0.419 | 85.474 | 86.272 | +0.798 | 245 | 9 (2.2/M) | 3.9/M | yes | 98.1% | 6 |
| D0 | R | 0.03 | 3.00e-02 / 0.635 | 85.474 | 86.843 | +1.370 | 245 | 17 (4.2/M) | 6.4/M | yes | 96.6% | 11 |
| D3K8 | R | 1e-05 | 9.91e-06 / 0.001 | 86.088 | 86.090 | +0.002 | 240 | 0 (0.0/M) | 0.7/M | no | 100.0% | 0 |
| D3K8 | R | 3e-05 | 3.00e-05 / 0.003 | 86.088 | 86.092 | +0.004 | 240 | 0 (0.0/M) | 0.7/M | no | 99.4% | 0 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.009 | 86.088 | 86.101 | +0.013 | 240 | 0 (0.0/M) | 0.7/M | no | 99.7% | 0 |
| D3K8 | R | 0.0003 | 3.00e-04 / 0.026 | 86.088 | 86.124 | +0.037 | 240 | 0 (0.0/M) | 0.7/M | no | 99.0% | 0 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.079 | 86.088 | 86.206 | +0.118 | 240 | 2 (0.5/M) | 1.6/M | no | 99.0% | 2 |
| D3K8 | R | 0.003 | 3.00e-03 / 0.202 | 86.088 | 86.411 | +0.323 | 240 | 4 (1.0/M) | 2.3/M | no | 98.7% | 4 |
| D3K8 | R | 0.01 | 1.00e-02 / 0.431 | 86.088 | 86.874 | +0.786 | 240 | 10 (2.5/M) | 4.2/M | yes | 98.2% | 8 |
| D3K8 | R | 0.03 | 3.00e-02 / 0.637 | 86.088 | 87.396 | +1.308 | 240 | 18 (4.5/M) | 6.7/M | yes | 96.5% | 15 |
| D2 | R | 1e-05 | 9.72e-06 / 0.001 | 86.488 | 86.489 | +0.001 | 222 | 0 (0.0/M) | 0.7/M | no | 97.6% | 0 |
| D2 | R | 3e-05 | 2.99e-05 / 0.003 | 86.488 | 86.492 | +0.005 | 222 | 0 (0.0/M) | 0.7/M | no | 98.1% | 0 |
| D2 | R | 0.0001 | 1.00e-04 / 0.009 | 86.488 | 86.500 | +0.013 | 222 | 0 (0.0/M) | 0.7/M | no | 97.7% | 0 |
| D2 | R | 0.0003 | 2.99e-04 / 0.025 | 86.488 | 86.525 | +0.038 | 222 | 1 (0.2/M) | 1.2/M | no | 98.3% | 0 |
| D2 | R | 0.001 | 1.00e-03 / 0.078 | 86.488 | 86.604 | +0.116 | 222 | 1 (0.2/M) | 1.2/M | no | 98.5% | 0 |
| D2 | R | 0.003 | 3.00e-03 / 0.204 | 86.488 | 86.807 | +0.319 | 222 | 2 (0.5/M) | 1.6/M | no | 98.5% | 1 |
| D2 | R | 0.01 | 1.00e-02 / 0.444 | 86.488 | 87.279 | +0.792 | 222 | 7 (1.8/M) | 3.3/M | yes | 98.1% | 5 |
| D2 | R | 0.03 | 3.00e-02 / 0.677 | 86.488 | 87.848 | +1.360 | 222 | 12 (3.0/M) | 4.9/M | yes | 96.7% | 10 |
| D0 | P4 | t=0.001 | 1.56e-01 / 0.835 | 85.474 | 87.676 | +2.203 | 245 | 34 (8.5/M) | 11.3/M | yes | 89.4% | 25 |
| D3K8 | P4 | t=0.001 | 5.90e-01 / 0.998 | 86.088 | 89.437 | +3.350 | 240 | 68 (17.0/M) | 20.8/M | yes | 78.0% | 46 |
| D2 | P4 | t=0.001 | 5.26e-01 / 0.994 | 86.488 | 89.624 | +3.137 | 222 | 68 (17.0/M) | 20.8/M | yes | 78.8% | 45 |

### d = 11, 1,000,000 shots `[device, Dk, FPR=y]`

| disc | rule | FPR target | FPR / TPR in context | upstream cov % | coverage % | gain (pp) | upstream wrong | new wrong windows | upper 95% | resolved from zero | true rescues | R wrong, MWPM right |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| D0 | R | 1e-05 | 9.83e-06 / 0.001 | 51.732 | 51.735 | +0.003 | 1 | 0 (0.0/M) | 3.0/M | no | 100.0% | 0 |
| D0 | R | 3e-05 | 3.00e-05 / 0.003 | 51.732 | 51.745 | +0.013 | 1 | 0 (0.0/M) | 3.0/M | no | 99.2% | 0 |
| D0 | R | 0.0001 | 1.00e-04 / 0.009 | 51.732 | 51.777 | +0.045 | 1 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D0 | R | 0.0003 | 3.00e-04 / 0.024 | 51.732 | 51.853 | +0.121 | 1 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D0 | R | 0.001 | 1.00e-03 / 0.075 | 51.732 | 52.115 | +0.383 | 1 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D0 | R | 0.003 | 3.00e-03 / 0.194 | 51.732 | 52.790 | +1.058 | 1 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D0 | R | 0.01 | 1.00e-02 / 0.419 | 51.732 | 54.340 | +2.607 | 1 | 0 (0.0/M) | 3.0/M | no | 98.1% | 0 |
| D0 | R | 0.03 | 3.00e-02 / 0.635 | 51.732 | 56.230 | +4.498 | 1 | 0 (0.0/M) | 3.0/M | no | 96.7% | 0 |
| D3K8 | R | 1e-05 | 9.80e-06 / 0.001 | 53.323 | 53.328 | +0.005 | 0 | 0 (0.0/M) | 3.0/M | no | 99.1% | 0 |
| D3K8 | R | 3e-05 | 3.00e-05 / 0.003 | 53.323 | 53.335 | +0.012 | 0 | 0 (0.0/M) | 3.0/M | no | 97.7% | 0 |
| D3K8 | R | 0.0001 | 1.00e-04 / 0.009 | 53.323 | 53.364 | +0.041 | 0 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D3K8 | R | 0.0003 | 3.00e-04 / 0.026 | 53.323 | 53.444 | +0.121 | 0 | 0 (0.0/M) | 3.0/M | no | 98.8% | 0 |
| D3K8 | R | 0.001 | 1.00e-03 / 0.079 | 53.323 | 53.727 | +0.404 | 0 | 0 (0.0/M) | 3.0/M | no | 98.9% | 0 |
| D3K8 | R | 0.003 | 3.00e-03 / 0.202 | 53.323 | 54.415 | +1.093 | 0 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D3K8 | R | 0.01 | 9.99e-03 / 0.431 | 53.323 | 55.931 | +2.608 | 0 | 0 (0.0/M) | 3.0/M | no | 98.1% | 0 |
| D3K8 | R | 0.03 | 3.00e-02 / 0.638 | 53.323 | 57.662 | +4.339 | 0 | 0 (0.0/M) | 3.0/M | no | 96.7% | 0 |
| D2 | R | 1e-05 | 9.81e-06 / 0.001 | 54.241 | 54.245 | +0.004 | 0 | 0 (0.0/M) | 3.0/M | no | 98.5% | 0 |
| D2 | R | 3e-05 | 2.99e-05 / 0.003 | 54.241 | 54.256 | +0.014 | 0 | 0 (0.0/M) | 3.0/M | no | 98.9% | 0 |
| D2 | R | 0.0001 | 1.00e-04 / 0.009 | 54.241 | 54.284 | +0.043 | 0 | 0 (0.0/M) | 3.0/M | no | 99.4% | 0 |
| D2 | R | 0.0003 | 3.00e-04 / 0.026 | 54.241 | 54.369 | +0.128 | 0 | 0 (0.0/M) | 3.0/M | no | 99.0% | 0 |
| D2 | R | 0.001 | 1.00e-03 / 0.078 | 54.241 | 54.635 | +0.394 | 0 | 0 (0.0/M) | 3.0/M | no | 98.7% | 0 |
| D2 | R | 0.003 | 3.00e-03 / 0.204 | 54.241 | 55.330 | +1.089 | 0 | 0 (0.0/M) | 3.0/M | no | 98.6% | 0 |
| D2 | R | 0.01 | 9.99e-03 / 0.444 | 54.241 | 56.917 | +2.675 | 0 | 0 (0.0/M) | 3.0/M | no | 98.2% | 0 |
| D2 | R | 0.03 | 3.00e-02 / 0.677 | 54.241 | 58.869 | +4.628 | 0 | 0 (0.0/M) | 3.0/M | no | 96.8% | 0 |
| D0 | P4 | t=0.001 | 1.56e-01 / 0.835 | 51.732 | 59.028 | +7.296 | 1 | 0 (0.0/M) | 3.0/M | no | 89.9% | 0 |
| D3K8 | P4 | t=0.001 | 5.90e-01 / 0.998 | 53.323 | 64.712 | +11.389 | 0 | 1 (1.0/M) | 4.7/M | no | 78.8% | 1 |
| D2 | P4 | t=0.001 | 5.26e-01 / 0.994 | 54.241 | 65.066 | +10.825 | 0 | 1 (1.0/M) | 4.7/M | no | 79.4% | 1 |
<!-- PHASE4B END -->

# Phase 6 assessment (hand-written 2026-12-15, after Test A and Test B finished)

Scored against docs/phase6_predictions.md (commit 8e32924, written before any
experiment ran). Kept outside the PHASE6 markers so summarize_phase6.py cannot
overwrite it. The generated tables are in the Phase 6 section below.

## Prediction scorecard

1. **Oracle share at p = 5e-4, eta = 20, d = 15.** Predicted 45% (30-60%).
   Actual **34.8%** `[syn]` — inside the range, below center. The misread
   channel does displace data-only windows as eta grows, but more slowly than
   guessed, and at fixed readout error the share *peaks* in eta: at readout
   error 2% (p = 5e-4, eta = 40, d = 15) it falls back to 28.0%, because the
   DEM itself gets noisy enough that forwarded windows are again multi-cluster.
   Largest share anywhere: **46.7%** at p = 2e-4, eta = 50, d = 15 (readout
   error 1%). The 50% bar was never crossed. Cross-check: at the stock point
   (p = 1e-3, eta = 5, d = 15) phase 6 reproduces phase 3's oracle share
   (21.2% vs 20.7%).
2. **Stage R gain there (FPR 3%, f_hard 0.5).** Predicted +7 pp (4-11).
   Actual **+4.39 pp** — inside the range, at the low edge. The reasoning
   error: B4x at eta = 5 captured about half the *oracle gap*; stage R with
   f_hard = 0.5 captures only ~40% of what it captures at f_hard = 0
   (+10.81 pp), i.e. hiding half the misreads costs more than half the gain,
   because two-misread windows need both flags.
3. **BP convergence, surface d = 7, eta = 5, hard priors, cap 50.** Predicted
   60% (35-85%). Actual **32.0%** — **below the predicted range (miss)**.
   Plain min-sum BP on the decomposed circuit-level DEM is even worse than
   feared. Soft-prior shift predicted +3 pp (0-10) at f_hard 0; actual
   **−13.1 pp** (and −10.4 pp at f_hard 0.5) — **sign reversed (miss)**. At
   eta = 20 the effect is catastrophic: 28.3% → 5.7% (f0) / 6.9% (f0.5).
   Mechanism (post-hoc, not pre-registered): per-shot posteriors make most
   readout-mechanism priors much smaller (confident correct readouts), which
   raises the magnitude of those columns' LLRs; min-sum on the loopy surface
   DEM then oscillates instead of settling into the (degenerate) readout-flip
   explanation. Wrong-convergence does drop slightly (the sharpened prior is
   *more accurate*), but convergence itself collapses. Soft priors are not a
   free upgrade for min-sum BP; they change its dynamics.
4. **BB [[72,12,6]] second-stage rate, hard, cap 50.** Predicted 12% (4-35%).
   Actual **84.8%** (eta 5) / **79.5%** (eta 20) — **off by ~6x (worst miss
   of the phase)**. Circuit-level BP on the raw hyperedge DEM (2664
   mechanisms, 252 detectors) converges rarely at p = 1e-3; the 12% guess was
   anchored on published phenomenological-noise numbers. Soft-over-hard
   second-stage ratio predicted 1.25x (eta 5) / 1.5x (eta 20); actual
   **0.98x / 1.00x** — **both misses**: soft priors do not cut the BB
   second-stage rate at all, and at eta = 20, f_hard = 0.5 they *raise* e2e
   LER 0.0281 → 0.0356 `[syn f=0.5]` (the OSD stage inherits the per-shot
   channel, and half-hidden misread posteriors mislead it). The one positive:
   at eta = 5, f_hard = 0 the soft channel lowers e2e LER 0.021 → 0.0182
   (−13%), i.e. soft priors help OSD *accuracy* a little even where they do
   not help BP *convergence*.

## Verdicts vs predicted verdicts

- **H-A: predicted "moderate", actual "MINOR everywhere"** (one notch lower).
  At f_hard = 0.5 and FPR <= 3% no grid point reaches +6 pp (max +4.39 pp at
  d = 15, p = 5e-4, eta = 20, readout error 1%); the oracle share never
  reaches 50%. The predicted ">6 pp somewhere above eta ~ 10-20" happens only
  at f_hard = 0 (max +10.81 pp, same point), i.e. only if the hardware flags
  every misread perfectly.
- **H-B: predicted "moderate on BB / weak on surface", actual "WEAK"
  everywhere** (partial miss). Second-stage improvement is <= 1.02x at every
  (code, eta, cap) with f_hard = 0.5; on the surface code soft priors are
  actively harmful to convergence.
- Regime statement (pre-registered format): the misread-dominated regime where
  soft information *could* matter most is large d with readout error in the
  0.5-1% band at low gate error (oracle share 35-47%); past ~2% readout error
  the advantage recedes again. Even there, realistic rescue (f_hard = 0.5)
  converts under half the headroom into coverage.

## Reductions from the pre-registered plan

- Test A LER shot counts were set at 2M/3M/1.5M (p = 1e-3 / 5e-4 / 2e-4)
  instead of the 5M cap, to stay inside the compute budget; every point still
  reached >= 82 errors except p = 2e-4 at eta = 5 (1-2 errors, too thin to
  interpret; reported but not quoted). No grid points were dropped; the Test B
  iteration-cap reduction was not needed.
- The native soft-syndrome arm (ldpc SoftInfoBpDecoder on the
  measurement-column-free check matrix) converges on 45-62% of BB shots but
  its BP-only output is near-random over the 12 observables (e2e 0.85-0.92
  without OSD); it is a different decoding formulation, reported for
  completeness, not compared head-to-head (see docs/phase6_bp_setup.md).

## Part C: prior art (web survey, 2026-12-15)

**Predecoders / partial decoders and soft input.** None of the published
predecoders accepts soft or analog readout input; all consume hard syndrome
bits:

- Clique (Ravi et al., ISCA 2023, https://arxiv.org/abs/2208.08547) — SFQ
  cryo predecoder for isolated single-qubit errors; hard bits only.
- Clique_L2 (https://arxiv.org/abs/2507.11481) — two-level Clique extension;
  hard bits.
- Promatch (https://arxiv.org/abs/2404.03136) — adaptive predecoding of
  simple patterns ahead of Astrea/MWPM; hard bits.
- Astrea (Vittal et al., ISCA 2023) — brute-force decoding of small syndrome
  sets; hard bits.
- Pinball (https://arxiv.org/abs/2512.09807) — this repo's subject; hard
  bits.

**Soft-syndrome BP for qLDPC.** Raveendran & Vasic
(https://arxiv.org/abs/2205.02341) modify min-sum check updates with
syndrome-reliability magnitudes and measure FER/thresholds on qLDPC under
phenomenological noise — they do not report second-stage invocation rate,
bandwidth, or cryo hardware cost. Berent et al.
(https://arxiv.org/abs/2311.01328) decode analog information on the Tanner
graph (BP+OSD, ATD) for cat-qubit/bosonic qLDPC, reporting thresholds and
LER. Neither work targets a predecoder or the forwarding-bandwidth metric.

**Readout-duration / readout-error trade-off.** Pattison et al.
(https://arxiv.org/abs/2107.13589): soft-information MWPM/UF, ~25% threshold
gain, optimal measurement time for logical != physical fidelity. O'Brien et
al. (https://arxiv.org/abs/1703.04136): density-matrix simulation of surface
code readout. Spin qubits (https://arxiv.org/abs/2306.17786); transmon
experiment with soft decoding −6.8% LER (https://arxiv.org/abs/2403.00706);
NN decoder with soft input ~15% (https://arxiv.org/abs/2307.03280); further
soft-decoding studies (https://arxiv.org/abs/2411.16228,
https://arxiv.org/abs/2504.03504); Oraqle (https://arxiv.org/abs/2608.01939)
benchmarks readout discriminators incl. duration and FPGA cost across codes —
the closest neighbour to a hardware-cost-aware soft pipeline. Hierarchical
decoding survey: https://arxiv.org/abs/2611.16271.

**Gap statement.** What is *not* published: any study of soft readout
information consumed *by a predecoder* — i.e., whether per-shot readout
posteriors let a cheap local stage resolve more windows and shrink the
decoder-bound bandwidth, measured as coverage/forwarding rather than
threshold/LER, with the cryo-hardware cost of carrying the extra bits
accounted for. Phase 6 is, to our knowledge, the first such measurement —
and its answer is that the lever is minor.

<!-- PHASE6 START -->
# Phase 6 (branch `soft-regime`): readout-ratio sweep and BP with soft priors

Generated by summarize_phase6.py. Pre-registration: docs/phase6_predictions.md (committed first). Labels: `[syn f=x]` synthetic Gaussian soft readout; every Test A number is SI1000 circuit noise at gate error p with the readout flip rescaled to eta*p (eta = 5 is stock SI1000). Matched FPR = share of correct readouts flagged.

## Verdicts (pre-registered rules)

- **H-A: MINOR everywhere.** Largest R gain at d >= 11, readout error <= 2%, FPR <= 3%, f_hard = 0.5: **+4.39 pp**.
- **H-B: WEAK.** Second-stage ratios (hard/soft0.5, cap 50): b1_d=5_eta=20.json: 0.95x (-1.8 pp conv); b1_d=5_eta=5.json: 1.02x (+0.5 pp conv); b1_d=7_eta=20.json: 0.77x (-21.4 pp conv); b1_d=7_eta=5.json: 0.87x (-10.4 pp conv); b1_d=9_eta=20.json: 0.93x (-6.5 pp conv); b1_d=9_eta=5.json: 0.95x (-4.7 pp conv); b2_bb72_eta=20.json: 1.00x (+0.0 pp conv); b2_bb72_eta=5.json: 0.98x (-1.9 pp conv).

## Test A: readout-ratio sweep

Grid results (`[syn f=x]`, matched FPR on correct readouts; 'orc' = misread-oracle-recoverable share of forwarded windows, restricted k <= 3, correct class; ceiling = upstream coverage + orc x forwarded):

| p | eta | ro err | d | up cov | fwd | 1P+mis | orc | ceiling | R gain 1% f0 | 3% f0 | 1% f.5 | 3% f.5 | true(3%,f.5) | new wrong (3%, f0 / f.5) | bw up->R(3%,f.5) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.001 | 1 | 0.10% | 7 | 95.40% | 4.6% | 10.3% | 16.1% | 96.1% | +0.53 | +0.57 | +0.25 | +0.29 | 0.94 | 0 / 0 | 21.72x -> 23.16x |
| 0.001 | 1 | 0.10% | 11 | 80.71% | 19.3% | 12.3% | 17.2% | 84.0% | +2.60 | +2.78 | +1.24 | +1.40 | 0.94 | 0 / 0 | 5.18x -> 5.59x |
| 0.001 | 1 | 0.10% | 15 | 55.79% | 44.2% | 10.7% | 15.2% | 62.5% | +5.40 | +5.82 | +2.51 | +2.86 | 0.94 | 0 / 0 | 2.26x -> 2.42x |
| 0.001 | 5 | 0.50% | 7 | 92.47% | 7.5% | 13.0% | 24.7% | 94.3% | +0.91 | +1.26 | +0.42 | +0.60 | 0.96 | 0 / 0 | 13.27x -> 14.41x |
| 0.001 | 5 | 0.50% | 11 | 70.70% | 29.3% | 14.4% | 25.2% | 78.1% | +3.82 | +5.32 | +1.76 | +2.48 | 0.97 | 0 / 0 | 3.41x -> 3.73x |
| 0.001 | 5 | 0.50% | 15 | 39.69% | 60.3% | 11.2% | 21.2% | 52.5% | +6.55 | +9.30 | +2.85 | +4.04 | 0.97 | 0 / 0 | 1.66x -> 1.78x |
| 0.001 | 10 | 1.00% | 7 | 87.70% | 12.3% | 12.2% | 29.2% | 91.3% | +1.13 | +1.99 | +0.52 | +0.90 | 0.97 | 3 / 1 | 8.13x -> 8.77x |
| 0.001 | 10 | 1.00% | 11 | 57.37% | 42.6% | 12.7% | 28.7% | 69.6% | +4.01 | +7.07 | +1.81 | +3.14 | 0.97 | 0 / 0 | 2.35x -> 2.53x |
| 0.001 | 10 | 1.00% | 15 | 23.32% | 76.7% | 8.0% | 21.6% | 39.9% | +4.96 | +9.04 | +2.21 | +3.83 | 0.98 | 0 / 0 | 1.30x -> 1.37x |
| 0.001 | 20 | 2.00% | 7 | 76.26% | 23.7% | 9.6% | 31.8% | 83.8% | +1.22 | +2.82 | +0.56 | +1.23 | 0.96 | 11 / 6 | 4.21x -> 4.44x |
| 0.001 | 20 | 2.00% | 11 | 33.42% | 66.6% | 7.8% | 28.7% | 52.5% | +2.89 | +6.78 | +1.29 | +2.90 | 0.97 | 0 / 0 | 1.50x -> 1.57x |
| 0.001 | 20 | 2.00% | 15 | 5.91% | 94.1% | 2.8% | 14.5% | 19.5% | +1.55 | +4.08 | +0.65 | +1.57 | 0.97 | 0 / 0 | 1.06x -> 1.08x |
| 0.0005 | 5 | 0.25% | 7 | 97.98% | 2.0% | 13.6% | 24.8% | 98.5% | +0.32 | +0.38 | +0.14 | +0.17 | 0.98 | 0 / 0 | 49.47x -> 54.08x |
| 0.0005 | 5 | 0.25% | 11 | 91.36% | 8.6% | 17.5% | 28.4% | 93.8% | +1.66 | +1.99 | +0.73 | +0.92 | 0.97 | 0 / 0 | 11.58x -> 12.95x |
| 0.0005 | 5 | 0.25% | 15 | 78.20% | 21.8% | 17.5% | 27.6% | 84.2% | +4.23 | +5.06 | +1.93 | +2.37 | 0.97 | 0 / 0 | 4.59x -> 5.15x |
| 0.0005 | 10 | 0.50% | 7 | 96.57% | 3.4% | 14.1% | 29.2% | 97.6% | +0.52 | +0.72 | +0.22 | +0.31 | 0.97 | 0 / 0 | 29.17x -> 32.09x |
| 0.0005 | 10 | 0.50% | 11 | 86.49% | 13.5% | 17.8% | 34.0% | 91.1% | +2.43 | +3.42 | +1.07 | +1.51 | 0.98 | 0 / 0 | 7.40x -> 8.33x |
| 0.0005 | 10 | 0.50% | 15 | 67.95% | 32.0% | 16.9% | 33.0% | 78.5% | +5.64 | +8.00 | +2.48 | +3.53 | 0.98 | 0 / 0 | 3.12x -> 3.51x |
| 0.0005 | 20 | 1.00% | 7 | 92.91% | 7.1% | 12.2% | 33.4% | 95.3% | +0.74 | +1.36 | +0.32 | +0.58 | 0.98 | 0 / 0 | 14.11x -> 15.37x |
| 0.0005 | 20 | 1.00% | 11 | 74.37% | 25.6% | 14.1% | 37.6% | 84.0% | +3.11 | +5.73 | +1.33 | +2.39 | 0.98 | 0 / 0 | 3.90x -> 4.30x |
| 0.0005 | 20 | 1.00% | 15 | 46.95% | 53.0% | 12.3% | 34.8% | 65.4% | +5.70 | +10.81 | +2.45 | +4.39 | 0.98 | 0 / 0 | 1.89x -> 2.06x |
| 0.0005 | 40 | 2.00% | 7 | 82.88% | 17.1% | 9.0% | 35.6% | 89.0% | +0.94 | +2.26 | +0.42 | +0.94 | 0.97 | 3 / 1 | 5.84x -> 6.18x |
| 0.0005 | 40 | 2.00% | 11 | 48.25% | 51.8% | 8.7% | 36.9% | 67.3% | +2.75 | +6.87 | +1.20 | +2.79 | 0.98 | 0 / 0 | 1.93x -> 2.04x |
| 0.0005 | 40 | 2.00% | 15 | 16.49% | 83.5% | 5.0% | 28.0% | 39.9% | +2.73 | +7.25 | +1.12 | +2.70 | 0.98 | 0 / 0 | 1.20x -> 1.24x |
| 0.0002 | 5 | 0.10% | 7 | 99.66% | 0.3% | 13.4% | 23.4% | 99.7% | +0.06 | +0.06 | +0.02 | +0.03 | 0.97 | 0 / 0 | 293.43x -> 317.86x |
| 0.0002 | 5 | 0.10% | 11 | 98.52% | 1.5% | 19.3% | 28.7% | 98.9% | +0.35 | +0.38 | +0.16 | +0.18 | 0.97 | 0 / 0 | 67.61x -> 76.98x |
| 0.0002 | 5 | 0.10% | 15 | 96.04% | 4.0% | 20.2% | 29.8% | 97.2% | +0.97 | +1.05 | +0.46 | +0.49 | 0.97 | 0 / 0 | 25.26x -> 28.87x |
| 0.0002 | 25 | 0.50% | 7 | 98.37% | 1.6% | 13.6% | 35.5% | 99.0% | +0.29 | +0.43 | +0.12 | +0.17 | 0.98 | 0 / 0 | 61.41x -> 68.58x |
| 0.0002 | 25 | 0.50% | 11 | 93.65% | 6.4% | 16.6% | 42.1% | 96.3% | +1.38 | +2.04 | +0.56 | +0.80 | 0.99 | 0 / 0 | 15.74x -> 18.01x |
| 0.0002 | 25 | 0.50% | 15 | 84.80% | 15.2% | 18.1% | 45.2% | 91.7% | +3.63 | +5.31 | +1.38 | +1.99 | 0.99 | 0 / 0 | 6.58x -> 7.57x |
| 0.0002 | 50 | 1.00% | 7 | 95.62% | 4.4% | 10.6% | 37.8% | 97.3% | +0.48 | +0.96 | +0.20 | +0.36 | 0.98 | 0 / 0 | 22.85x -> 24.92x |
| 0.0002 | 50 | 1.00% | 11 | 84.14% | 15.9% | 12.3% | 44.7% | 91.2% | +2.20 | +4.21 | +0.86 | +1.59 | 0.99 | 0 / 0 | 6.30x -> 7.00x |
| 0.0002 | 50 | 1.00% | 15 | 65.47% | 34.5% | 11.9% | 46.7% | 81.6% | +4.64 | +9.54 | +1.75 | +3.39 | 0.99 | 0 / 0 | 2.90x -> 3.21x |

End-to-end logical error rate at d = 7 (paired samples; excess = Pinball+MWPM over MWPM-only):

| p | eta | shots | MWPM-only | Pinball+MWPM | excess |
|---|---|---|---|---|---|
| 0.001 | 1 | 2,000,000 | 5.7e-05 (114) | 6.3e-05 (126) | +11% |
| 0.001 | 5 | 2,000,000 | 0.000114 (228) | 0.000122 (244) | +7% |
| 0.001 | 10 | 2,000,000 | 0.000317 (634) | 0.000333 (666) | +5% |
| 0.001 | 20 | 2,000,000 | 0.00167 (3337) | 0.00172 (3450) | +3% |
| 0.0005 | 5 | 3,000,000 | 7e-06 (21) | 7.33e-06 (22) | +5% |
| 0.0005 | 10 | 3,000,000 | 1.83e-05 (55) | 1.87e-05 (56) | +2% |
| 0.0005 | 20 | 3,000,000 | 0.000108 (323) | 0.000111 (332) | +3% |
| 0.0005 | 40 | 3,000,000 | 0.000994 (2981) | 0.00101 (3025) | +1% |
| 0.0002 | 5 | 1,500,000 | 6.67e-07 (1) | 1.33e-06 (2) | +100% |
| 0.0002 | 25 | 1,500,000 | 6e-06 (9) | 6e-06 (9) | +0% |
| 0.0002 | 50 | 1,500,000 | 5.47e-05 (82) | 5.47e-05 (82) | +0% |

Safety run `[syn f=0.5]`: d = 11, p = 0.001, eta = 10, FPR = 0.03: 10,000,000 shots, 319,217 rescued windows, new wrong = 0 (rate 0, 95% upper 3.8e-07), true-rescue fraction 0.973.

Plot: artifacts/phase6/plots/a_vs_readout_error.png

## Test B: BP with hard vs soft priors


**rotated surface d=5**, p = 0.001, eta = 20, 400,000 shots `[syn]`; MWPM-alone LER 0.00479:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 58.87% | 41.13% | 0.00044 | 1.4 | 0.00481 (1924) |
| hard | 10 | 59.01% | 40.99% | 0.00044 | 1.4 | 0.00481 (1924) |
| hard | 20 | 59.01% | 40.99% | 0.00044 | 1.4 | 0.00481 (1924) |
| hard | 50 | 62.77% | 37.23% | 0.00044 | 4.3 | 0.00481 (1924) |
| soft0.0 | 5 | 60.67% | 39.33% | 0.00043 | 1.4 | 0.00479 (1917) |
| soft0.0 | 10 | 60.73% | 39.27% | 0.00043 | 1.4 | 0.00479 (1916) |
| soft0.0 | 20 | 60.73% | 39.27% | 0.00043 | 1.4 | 0.00479 (1916) |
| soft0.0 | 50 | 64.33% | 35.67% | 0.00043 | 4.1 | 0.00479 (1916) |
| soft0.5 | 5 | 56.88% | 43.12% | 0.00041 | 1.5 | 0.0048 (1919) |
| soft0.5 | 10 | 56.98% | 43.02% | 0.00041 | 1.5 | 0.0048 (1919) |
| soft0.5 | 20 | 56.99% | 43.01% | 0.00041 | 1.5 | 0.0048 (1919) |
| soft0.5 | 50 | 60.93% | 39.07% | 0.00041 | 4.6 | 0.0048 (1919) |

**rotated surface d=5**, p = 0.001, eta = 5, 400,000 shots `[syn]`; MWPM-alone LER 0.000572:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 50.44% | 49.56% | 7.5e-06 | 1.2 | 0.000572 (229) |
| hard | 10 | 50.48% | 49.52% | 7.5e-06 | 1.2 | 0.000572 (229) |
| hard | 20 | 50.48% | 49.52% | 7.5e-06 | 1.2 | 0.000572 (229) |
| hard | 50 | 67.17% | 32.83% | 7.5e-06 | 13.3 | 0.000572 (229) |
| soft0.0 | 5 | 51.66% | 48.34% | 5e-06 | 1.2 | 0.000572 (229) |
| soft0.0 | 10 | 51.67% | 48.33% | 5e-06 | 1.2 | 0.000572 (229) |
| soft0.0 | 20 | 51.67% | 48.33% | 5e-06 | 1.2 | 0.000572 (229) |
| soft0.0 | 50 | 67.96% | 32.04% | 5e-06 | 12.9 | 0.000572 (229) |
| soft0.5 | 5 | 51.27% | 48.73% | 7.5e-06 | 1.2 | 0.000572 (229) |
| soft0.5 | 10 | 51.28% | 48.72% | 7.5e-06 | 1.2 | 0.000572 (229) |
| soft0.5 | 20 | 51.28% | 48.72% | 7.5e-06 | 1.2 | 0.000572 (229) |
| soft0.5 | 50 | 67.70% | 32.30% | 7.5e-06 | 13.1 | 0.000572 (229) |

**rotated surface d=7**, p = 0.001, eta = 20, 1,000,000 shots `[syn]`; MWPM-alone LER 0.00172:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 27.55% | 72.45% | 1.6e-05 | 1.7 | 0.00172 (1724) |
| hard | 10 | 28.15% | 71.85% | 1.6e-05 | 1.8 | 0.00172 (1724) |
| hard | 20 | 28.16% | 71.84% | 1.6e-05 | 1.8 | 0.00172 (1724) |
| hard | 50 | 28.30% | 71.70% | 1.6e-05 | 2.0 | 0.00172 (1724) |
| soft0.0 | 5 | 5.52% | 94.48% | 3e-06 | 1.5 | 0.00172 (1724) |
| soft0.0 | 10 | 5.54% | 94.46% | 3e-06 | 1.6 | 0.00172 (1724) |
| soft0.0 | 20 | 5.54% | 94.46% | 3e-06 | 1.6 | 0.00172 (1724) |
| soft0.0 | 50 | 5.73% | 94.27% | 3e-06 | 3.2 | 0.00172 (1724) |
| soft0.5 | 5 | 6.55% | 93.45% | 2e-06 | 2.0 | 0.00172 (1724) |
| soft0.5 | 10 | 6.70% | 93.30% | 3e-06 | 2.1 | 0.00172 (1724) |
| soft0.5 | 20 | 6.71% | 93.29% | 3e-06 | 2.2 | 0.00172 (1724) |
| soft0.5 | 50 | 6.89% | 93.11% | 3e-06 | 3.5 | 0.00172 (1724) |

**rotated surface d=7**, p = 0.001, eta = 5, 1,000,000 shots `[syn]`; MWPM-alone LER 0.000117:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 28.10% | 71.90% | 0 | 1.3 | 0.000117 (117) |
| hard | 10 | 28.13% | 71.87% | 0 | 1.3 | 0.000117 (117) |
| hard | 20 | 28.13% | 71.87% | 0 | 1.3 | 0.000117 (117) |
| hard | 50 | 31.96% | 68.04% | 0 | 7.1 | 0.000117 (117) |
| soft0.0 | 5 | 14.35% | 85.65% | 0 | 1.3 | 0.000117 (117) |
| soft0.0 | 10 | 14.36% | 85.64% | 0 | 1.3 | 0.000117 (117) |
| soft0.0 | 20 | 14.36% | 85.64% | 0 | 1.3 | 0.000117 (117) |
| soft0.0 | 50 | 18.91% | 81.09% | 0 | 13.0 | 0.000117 (117) |
| soft0.5 | 5 | 17.06% | 82.94% | 0 | 1.6 | 0.000117 (117) |
| soft0.5 | 10 | 17.12% | 82.88% | 0 | 1.6 | 0.000117 (117) |
| soft0.5 | 20 | 17.13% | 82.87% | 0 | 1.6 | 0.000117 (117) |
| soft0.5 | 50 | 21.53% | 78.47% | 0 | 11.5 | 0.000117 (117) |

**rotated surface d=9**, p = 0.001, eta = 20, 200,000 shots `[syn]`; MWPM-alone LER 0.00068:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 6.46% | 93.54% | 0 | 2.0 | 0.00068 (136) |
| hard | 10 | 6.83% | 93.17% | 0 | 2.3 | 0.00068 (136) |
| hard | 20 | 6.83% | 93.17% | 0 | 2.3 | 0.00068 (136) |
| hard | 50 | 6.83% | 93.17% | 0 | 2.3 | 0.00068 (136) |
| soft0.0 | 5 | 0.18% | 99.82% | 0 | 1.7 | 0.00068 (136) |
| soft0.0 | 10 | 0.18% | 99.82% | 0 | 1.8 | 0.00068 (136) |
| soft0.0 | 20 | 0.18% | 99.82% | 0 | 1.8 | 0.00068 (136) |
| soft0.0 | 50 | 0.18% | 99.82% | 0 | 2.0 | 0.00068 (136) |
| soft0.5 | 5 | 0.29% | 99.71% | 0 | 2.7 | 0.00068 (136) |
| soft0.5 | 10 | 0.31% | 99.69% | 0 | 2.9 | 0.00068 (136) |
| soft0.5 | 20 | 0.31% | 99.69% | 0 | 2.9 | 0.00068 (136) |
| soft0.5 | 50 | 0.31% | 99.69% | 0 | 3.0 | 0.00068 (136) |

**rotated surface d=9**, p = 0.001, eta = 5, 200,000 shots `[syn]`; MWPM-alone LER 3e-05:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 8.06% | 91.94% | 0 | 1.4 | 3e-05 (6) |
| hard | 10 | 8.07% | 91.93% | 0 | 1.5 | 3e-05 (6) |
| hard | 20 | 8.07% | 91.93% | 0 | 1.5 | 3e-05 (6) |
| hard | 50 | 8.26% | 91.74% | 0 | 2.6 | 3e-05 (6) |
| soft0.0 | 5 | 2.36% | 97.64% | 0 | 1.4 | 3e-05 (6) |
| soft0.0 | 10 | 2.36% | 97.64% | 0 | 1.4 | 3e-05 (6) |
| soft0.0 | 20 | 2.36% | 97.64% | 0 | 1.4 | 3e-05 (6) |
| soft0.0 | 50 | 2.56% | 97.44% | 0 | 5.2 | 3e-05 (6) |
| soft0.5 | 5 | 3.28% | 96.71% | 0 | 1.9 | 3e-05 (6) |
| soft0.5 | 10 | 3.31% | 96.69% | 0 | 2.0 | 3e-05 (6) |
| soft0.5 | 20 | 3.32% | 96.68% | 0 | 2.0 | 3e-05 (6) |
| soft0.5 | 50 | 3.51% | 96.49% | 0 | 4.7 | 3e-05 (6) |

**BBCode [[72,12,6]] circuit-level**, p = 0.001, eta = 20, 200,000 shots `[syn]`; BP+OSD-alone LER 0.0281:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 17.71% | 82.29% | 0.00012 | 3.0 | 0.0281 (5620) |
| hard | 10 | 19.43% | 80.57% | 0.00034 | 3.4 | 0.0281 (5620) |
| hard | 20 | 20.33% | 79.67% | 0.00069 | 3.9 | 0.0281 (5620) |
| hard | 50 | 20.53% | 79.47% | 0.00096 | 4.1 | 0.0281 (5620) |
| soft0.0 | 5 | 18.29% | 81.71% | 0.00014 | 2.8 | 0.0281 (5614) |
| soft0.0 | 10 | 20.20% | 79.80% | 0.00039 | 3.3 | 0.0281 (5614) |
| soft0.0 | 20 | 21.25% | 78.75% | 0.00074 | 3.8 | 0.0281 (5614) |
| soft0.0 | 50 | 21.59% | 78.41% | 0.0011 | 4.2 | 0.0281 (5614) |
| soft0.5 | 5 | 16.77% | 83.23% | 0.00013 | 3.0 | 0.0356 (7124) |
| soft0.5 | 10 | 19.04% | 80.96% | 0.00036 | 3.6 | 0.0356 (7124) |
| soft0.5 | 20 | 20.18% | 79.82% | 0.00085 | 4.2 | 0.0356 (7124) |
| soft0.5 | 50 | 20.55% | 79.45% | 0.0012 | 4.6 | 0.0356 (7124) |

Native soft-syndrome BP (ldpc SoftInfoBpDecoder, measurement columns removed, detector LLRs by box-plus): convergence 61.96%, wrong-converged rate 0.56, BP-only e2e LER 0.924.

**BBCode [[72,12,6]] circuit-level**, p = 0.001, eta = 5, 200,000 shots `[syn]`; BP+OSD-alone LER 0.021:

| arm | cap | converged | 2nd-stage | wrong-conv rate | mean iters | e2e LER (errors) |
|---|---|---|---|---|---|---|
| hard | 5 | 11.42% | 88.58% | 1e-05 | 1.5 | 0.021 (4199) |
| hard | 10 | 11.89% | 88.11% | 1e-05 | 1.7 | 0.021 (4199) |
| hard | 20 | 14.67% | 85.33% | 1e-05 | 4.1 | 0.021 (4199) |
| hard | 50 | 15.17% | 84.83% | 1e-05 | 5.5 | 0.021 (4199) |
| soft0.0 | 5 | 11.73% | 88.27% | 5e-06 | 1.5 | 0.0182 (3636) |
| soft0.0 | 10 | 12.30% | 87.70% | 1e-05 | 1.8 | 0.0182 (3636) |
| soft0.0 | 20 | 12.68% | 87.32% | 2e-05 | 2.1 | 0.0182 (3636) |
| soft0.0 | 50 | 13.21% | 86.79% | 3e-05 | 3.9 | 0.0182 (3636) |
| soft0.5 | 5 | 11.66% | 88.34% | 1e-05 | 1.5 | 0.0211 (4230) |
| soft0.5 | 10 | 12.29% | 87.71% | 1e-05 | 1.9 | 0.0211 (4230) |
| soft0.5 | 20 | 12.71% | 87.29% | 1e-05 | 2.3 | 0.0211 (4230) |
| soft0.5 | 50 | 13.24% | 86.76% | 1e-05 | 4.0 | 0.0211 (4230) |

Native soft-syndrome BP (ldpc SoftInfoBpDecoder, measurement columns removed, detector LLRs by box-plus): convergence 44.61%, wrong-converged rate 0.33, BP-only e2e LER 0.854.

Plot: artifacts/phase6/plots/b_second_stage.png

<!-- PHASE6 END -->
