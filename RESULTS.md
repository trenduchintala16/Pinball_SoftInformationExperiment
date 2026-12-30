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

<!-- PHASE5:BEGIN -->

# Phase 5: cluster census, partial forwarding, local exact decoding (branch `cluster-census`)

## Assessment (hand-written 2026-12-09, after all of D1-D7 finished)

**Status.** All seven experiments ran to their full shot targets. Nothing failed, nothing was dropped or reduced, and D5 reached 20 M shots in 0.63 h, well inside its 1.5 h cap. Total compute was about 46 core-hours (59 minutes of wall time on 47 workers; D5 alone was 29 core-hours). **No conclusion below rests on a failed or reduced experiment.** Predictions are in `docs/phase5_predictions.md`, committed before any phase-5 code or data existed. Of 12 numeric predictions, 6 were confirmed (P2, P2b, P3, P4b, P6, P7) and 6 missed (P1, P3b, P4, P5, P5b, P6b).

**Verdict (decision rule): WEAK lever.** No LocalDecode or Hybrid setting that resolves any window at d = 11 keeps new wrong windows below 3e-7; the only settings under the bound (g = 6, 1.10x at d = 15) pass vacuously, because at g = 6 every round of a d = 11 window is a time-edge round and nothing is decoded. The verdict is the same under the paired reading and the gross reading. The predicted verdict was "weak or moderate, not strong".

**Labels.** `[syn f=0.6]` marks numbers that use stage R with the synthetic soft-readout model at f_hard = 0.6. Everything else is the upstream residual and uses no confidence information. Unless stated: p = 1e-3, g_link = 2, time-edge rule on.

**Three definitions to keep in mind when reading the numbers.**
- *b* = windows where the variant's final answer is wrong and upstream Pinball + MWPM, on the same shot, is right. This is harm the mechanism adds.
- *Strict* = a cluster is decoded locally only if its matched path stays within radius r of its own flags (r = g, or r = g/2 rounded down).
- *Joint residual* = Pinball's corrections plus one ideal MWPM decode of everything Pinball left. It is the best any residual-only mechanism can do.

### Q1. How are residual flags grouped?

- **Almost entirely in tiny clusters.** At d = 15, **99.9%** of residual flags are in clusters of at most 4 flags (37% lone flags, 60% pairs, 2.7% in clusters of 3-4). At g_link = 3 it is 99.2%. Prediction P1 was 85% (range 75-93%): **missed, on the low side.** The picture after R is the same: 99.9% `[syn f=0.6]`.
- A forwarded d = 15 window holds 2.75 residual flags in 1.87 clusters on average. Mean cluster: 1.47 flags, 0.49 rounds long, under one lattice step wide.
- **Separation is the weak point, not size.** At d = 15 only 62.5% of clusters are more than 3 hops from the next cluster and 54% more than 4. 31% of forwarded windows contain two clusters within 3 hops of each other. The median distance to the nearest other cluster is 4 hops.
- **The time edges cost a lot.** 28% of clusters at d = 15 lie within 2 rounds of the window's first or last round (40% of forwarded windows contain one); at g = 4 it is 53%. At d = 7 it is 55% even at g = 2.
- 22% of clusters at d = 15 are within 2 hops of the spatial boundary (61% at d = 7).
- **Structural ceiling** (share of forwarded windows where every cluster is g-isolated with at most k flags), d = 15: 59.7% at (k = 4, g = 2), **33.9% at (k = 4, g = 3)**, 24.0% at g = 4, 9.4% at g = 6. With the time-edge rule off: 99.96%, 68.7%, 63.3%, 58.0%. P2 predicted 28% (18-40%) and P2b 68% (55-82%): **both confirmed.** k barely matters: k = 2 already gives 58.6% of the 59.7%.

### Q2. Partial forwarding

- **Data.** Sending each cluster with a 1-hop margin and one address per cluster costs **3.0%** of upstream's traffic at d = 15 (33x less); with no margin 1.4%, with a 2-hop margin 7.4%. A plain list of flag addresses costs 1.8%. P3 predicted 4% (2-7%): **confirmed.** The saving shrinks at small d: 14% at d = 7 (m = 1).
- **The margin carries no information.** What is sent is the residual, and the margin bits are zeros by construction, so the decoded outcome is identical for m = 0, 1, 2. The margin only determines whether the decoder's matched paths fit inside the region sent: 0% of clusters at m = 0, 58% at m = 1, 69% at m = 2 (d = 15). No m reached the pre-registered 99%, so D4 used m = 2 by rule.
- **The outcome is not unchanged. It is badly worse.** Partial forwarding changes the logical outcome in **5.6%** of forwarded windows at d = 15 (P3b predicted 0.1-1%: **missed by an order of magnitude**; its second half, "resolved worse at d = 7", held). End-to-end logical error rate per window, same shots:

  | d | full MWPM | upstream + MWPM | joint residual | partial fwd, g_link = 3 | partial fwd, g_link = 2 |
  |---|---|---|---|---|---|
  | 7 (500k) | 1.0e-4 | 1.1e-4 | 2.0e-3 | 2.2e-3 | 7.3e-3 |
  | 9 (300k) | 2.0e-5 | 2.0e-5 | 1.5e-3 | 3.0e-3 | 1.7e-2 |
  | 11 (20M, D5) | 3.4e-6 | 3.4e-6 | 6.1e-4 | 3.8e-3 | 1.8e-2 |
  | 15 (100k) | 0 seen | 0 seen | 1.7e-4 | 6.8e-3 | 3.4e-2 |

- **Two separate causes, both measured.**
  1. *Pinball's kept corrections.* Even the joint residual decode adds 12,125 errors in 20 M windows at d = 11, against 67 for MWPM (b / c = 12,125 / 34). Upstream never pays this, because any leftover flag makes it discard its corrections and forward the raw window. Keeping the corrections of a window that did not fully resolve is unsafe in itself. In the individual shots inspected (d = 5), the pattern was Pinball's greedy pairing of two flags that belonged to different errors, leaving a lone flag behind; this was seen in examples, not counted in bulk.
  2. *Decoding clusters independently.* This adds another 344,000 errors on top (356,569 in total at d = 11) and grows with d. A lone flag decoded alone can only go to the boundary. The strict locality test removes nearly all of this (Q3).
- Results after R are the same within a few percent `[syn f=0.6]`.

### Q3. Local exact decoding

- **Coverage gain is large on paper.** Non-strict LocalDecode equals the structural ceiling exactly (16 of 16 point/track pairs match D1 count for count). At d = 15: +36.1 pp at g = 2 (39.5% -> 75.6%, traffic 2.48x lower), +20.5 pp at g = 3 (1.51x), +14.5 pp at g = 4 (1.32x), +5.7 pp at g = 6 (1.10x). P4b predicted +17 pp at (k = 4, g = 3), range 10-24: **confirmed** (+20.5). P4 predicted +27 pp (18-36) for the best eligible setting: **missed**; the setting the rule selected gains +14.2 pp, and the settings that reach +27 pp or more are the unsafe non-strict ones.
- **It is not exact, at any distance tested.** Non-strict LocalDecode(k = 4, g = 2) makes b = **1,317** new errors in 500k windows at d = 7 (2.6e-3 per window). P5 predicted 3e-5: **right direction, wrong by 90x.** At g = 3 it is 182, against a predicted 0-2 (P5b): **missed.** The mechanism named in the pre-registration (two lone flags that the full decoder pairs with each other, each sent to its own boundary) is real but far more common than estimated, and the pre-registration did not anticipate cause 1 above at all.
- **Fixed-g isolation does not make the local answer equal the full decoder's.** At d = 15, g = 2, the local answer agrees with full MWPM on only 95.4% of resolved windows; 98.97% at g = 3; 99.77% at g = 4; 100% at g = 6 (5,711 windows, 0 errors).
- **The strict test is what buys safety.** At d = 15 (100k shots): strict r = g at g = 2 keeps +26.1 pp (1.76x) with b = 0; strict r = g/2 at g = 3 keeps +16.8 pp (1.38x) with b = 0. But zero in 100k only bounds the rate below 3e-5.
- **At d = 11 with 20 M shots (D5), every setting that decodes anything fails the 3e-7 bound:**

  | LocalDecode setting (k = 8) | coverage gain | b in 20 M | rate | differs from joint residual |
  |---|---|---|---|---|
  | g = 2, non-strict | +16.5 pp | 174,661 | 8.7e-3 | 174,767 |
  | g = 2, strict r = g | +13.4 pp | 1,648 | 8.2e-5 | 1,862 |
  | g = 2, strict r = g/2 | +10.8 pp | 364 | 1.8e-5 | 129 |
  | g = 3, strict r = g/2 | +7.4 pp | 60 | 3.0e-6 | 1 |
  | g = 4, strict r = g/2 (selected, k = 6) | +5.4 pp | 176 | 8.8e-6 | 375 |
  | g = 6, any | 0 | 0 | vacuous | 0 |

  For scale, MWPM itself makes 67 errors in these 20 M windows (3.4e-6) and upstream Pinball makes 0 wrong windows.
- **The best setting hits the floor set by Pinball's corrections.** At (g = 3, strict r = g/2), 59 of the 60 new errors are windows where the local answer equals the joint residual answer. Better local decoding cannot remove them; they come from cause 1.
- **The pre-registered selection rule was too lenient.** It picked LocalDecode(k = 6, g = 4, strict r = g/2) because b / c = 4 / 0 at d = 9 does not reach p < 0.05 on a sign test, and at d = 7 that setting resolves nothing (g = 4 makes every round a time-edge round). D5 then showed the same setting is clearly unsafe at d = 11 (176 / 0). A count threshold would have been the right rule.
- With the time-edge rule off (valid for isolated windows only) coverage is much higher (d = 15: 81% at g = 3, 75% at g = 6) and b is correspondingly larger (527 and 5 in 100k). These settings were never eligible.
- `[syn f=0.6]`: the same pattern on top of R. Selected setting at d = 11: 207 new errors in 20 M against the Pinball + R baseline.

### Q4. Cost per window

- Brute-force matching of a k-flag cluster takes 2, 5, 12, 31, 84, 245, 756, 2,479 additions-plus-comparisons for k = 1..8.
- Because clusters are tiny, k hardly matters. At d = 15: mean **2.8 operations per window** at k = 4 (2.6 at k = 2, 2.85 at k = 8), 99th percentile 15, with 0.81 clusters decoded per window on average (99th percentile 4). At d = 11: mean 0.86, 99th percentile 7. P7 predicted under 100: **confirmed, by a wide margin.**
- Raising k from 4 to 8 changes only the worst case (maximum 50 -> 247 at d = 15). 99% of decoded clusters have 1 or 2 flags.
- Not counted: finding the clusters, the isolation test and the strict locality test, which need the matched path.

### Q5. Seam control

| arm (d = 7, W = 5, 2 M runs, same samples) | per-window LER | vs continuous MWPM |
|---|---|---|
| continuous MWPM | 8.72e-5 | 1.0x |
| upstream Pinball, raw-history fallback | 8.92e-5 | 1.02x |
| upstream Pinball, spliced frame | 3.09e-4 | 3.5x |
| **MWPM window by window, no predecoder, closed cuts** | **1.42e-2** | **163x** |
| MWPM window by window, open cuts (extra) | 3.38e-2 | 388x |

- The three phase-3 arms reproduce on new samples (phase 3: 8.85e-5, 9.19e-5, 3.19e-4).
- **Yes: window-by-window MWPM with no predecoder is far worse than continuous MWPM**, by a factor of 163. P6 predicted at least 10x: **confirmed** (the point guess of 3e-3 was 5x too low).
- **The phase-3 penalty is caused by cutting the history into windows that cannot see each other, not by the predecoder.** With no predecoder at all the damage is 46x larger than Pinball's. Pinball's spliced frame is milder only because phase 3 decodes all forwarded windows jointly in one MWPM call across the cuts; 3,025 of its 3,089 errors are in runs that mix resolved and forwarded windows.
- P6b (open cuts 1.5-3x worse) **missed badly**: open cuts are the worst arm. A lone flag next to a cut is more likely a pattern crossing the cut than a boundary data error, so the decoder closes it at the cut and misses every boundary error in those rounds.
- Limitation: neither control uses overlapping or buffered windows, which is how windowed decoders are normally built. That was not tested.

### Bottom line

- The hypothesis is half right. Leftover flags do sit in tiny clusters (99.9% in clusters of at most 4 flags) and decoding them costs almost nothing (about 3 operations per window).
- The other half fails. Small and g-isolated does not mean "decoding it alone gives the full decoder's answer", for two reasons: lone flags get sent to a boundary instead of to their partner, and Pinball's own corrections in a window that did not fully resolve are not trustworthy.
- The strict locality test removes the first problem. The second sets a floor near 3e-6 per window at d = 11, the same size as MWPM's entire error rate there and ten times the 3e-7 bound.
- Partial forwarding of the residual saves 30x in data at d = 15 and raises the logical error rate by orders of magnitude. It is not usable as specified.

---

*Everything below this line is generated by `summarize_phase5.py` from `artifacts/phase5/`.* All points present.

## Decision rule (computed)

Data reduction at d = 15, p = 1e-3 (D3 / D4) against the D5 safety bound at d = 11 (20,000,000 shots; a count of 0 gives 1.50e-07). Upstream residual, time-edge rule on.

| setting | data reduction at d=15 | windows newly resolved at d=11 | new wrong at d=11 (gross) | 95% UB | paired b | 95% UB on b | b bound < 3e-7 | gross bound < 3e-7 |
|---|---|---|---|---|---|---|---|---|
| LocalDecode(k=6, g=2, strict=none) | 2.48x | 3,299,706 | 174666 | 8.77e-03 | 174660 | 8.77e-03 | no | no |
| LocalDecode(k=8, g=2, strict=none) | 2.48x | 3,299,708 | 174667 | 8.77e-03 | 174661 | 8.77e-03 | no | no |
| LocalDecode(k=4, g=2, strict=none) | 2.48x | 3,299,246 | 174585 | 8.76e-03 | 174579 | 8.76e-03 | no | no |
| LocalDecode(k=2, g=2, strict=none) | 2.42x | 3,264,439 | 169795 | 8.52e-03 | 169789 | 8.52e-03 | no | no |
| LocalDecode(k=6, g=3, strict=none) | 1.51x | 1,865,968 | 20933 | 1.06e-03 | 20930 | 1.06e-03 | no | no |
| LocalDecode(k=8, g=3, strict=none) | 1.51x | 1,865,969 | 20933 | 1.06e-03 | 20930 | 1.06e-03 | no | no |
| LocalDecode(k=4, g=3, strict=none) | 1.51x | 1,865,820 | 20927 | 1.06e-03 | 20924 | 1.06e-03 | no | no |
| LocalDecode(k=2, g=3, strict=none) | 1.50x | 1,851,569 | 20586 | 1.04e-03 | 20583 | 1.04e-03 | no | no |
| LocalDecode(k=6, g=4, strict=none) | 1.32x | 1,096,818 | 2591 | 1.34e-04 | 2590 | 1.34e-04 | no | no |
| LocalDecode(k=8, g=4, strict=none) | 1.32x | 1,096,818 | 2591 | 1.34e-04 | 2590 | 1.34e-04 | no | no |
| LocalDecode(k=4, g=4, strict=none) | 1.32x | 1,096,779 | 2590 | 1.34e-04 | 2589 | 1.34e-04 | no | no |
| LocalDecode(k=2, g=4, strict=none) | 1.31x | 1,091,164 | 2535 | 1.31e-04 | 2534 | 1.31e-04 | no | no |
| LocalDecode(k=6, g=4, strict=g/2) **selected** | 1.31x | 1,071,979 | 176 | 9.97e-06 | 176 | 9.97e-06 | no | no |
| LocalDecode(k=4, g=6, strict=none) | 1.10x | 0 | 0 | 1.50e-07 | 0 | 1.50e-07 | yes | yes |
| LocalDecode(k=6, g=6, strict=none) | 1.10x | 0 | 0 | 1.50e-07 | 0 | 1.50e-07 | yes | yes |
| LocalDecode(k=8, g=6, strict=none) | 1.10x | 0 | 0 | 1.50e-07 | 0 | 1.50e-07 | yes | yes |
| LocalDecode(k=2, g=6, strict=none) | 1.10x | 0 | 0 | 1.50e-07 | 0 | 1.50e-07 | yes | yes |
| Hybrid(k=6, g=2, strict=none, m=0) (largest reduction) | 251.1x | -- | -- | -- | 356569 | 1.79e-02 | no | -- |
| Hybrid(k=6, g=4, strict=g/2, m=2) **selected** | 18.6x | -- | -- | -- | 356569 | 1.79e-02 | no | -- |

- **Primary reading (paired b): WEAK lever.** Best safe setting: LocalDecode(k=4, g=6, strict=none), 1.10x (not the pre-selected setting). It resolves no new window at d = 11 (every round is a time-edge round at g = 6), so its safety pass is vacuous.
- Gross reading (LocalDecode only): WEAK lever. Best safe setting: LocalDecode(k=4, g=6, strict=none), 1.10x (not the pre-selected setting). It resolves no new window at d = 11 (every round is a time-edge round at g = 6), so its safety pass is vacuous.

## D1. Cluster census (`experiments/phase5_run.py D1`)

Residual flags of forwarded windows, clustered at hop <= g_link. Definitions: `docs/cluster_definitions.md`.

**Upstream residual: flags per size class.**

| d | p | g_link | shots | forwarded | flags / fwd window | clusters / fwd window | flags in size 1 | 2 | 3-4 | 5-8 | >8 | in <= 4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 2 | 500,000 | 2.04% | 1.53 | 1.14 | 48.2% | 51.5% | 0.3% | 0.0% | 0.0% | 100.0% |
| 7 | 0.0005 | 3 | 500,000 | 2.04% | 1.53 | 1.01 | 32.3% | 67.1% | 0.6% | 0.0% | 0.0% | 100.0% |
| 7 | 0.001 | 2 | 500,000 | 7.61% | 1.57 | 1.17 | 49.4% | 49.3% | 1.2% | 0.0% | 0.0% | 100.0% |
| 7 | 0.001 | 3 | 500,000 | 7.61% | 1.57 | 1.03 | 32.7% | 64.6% | 2.7% | 0.0% | 0.0% | 100.0% |
| 9 | 0.0005 | 2 | 300,000 | 4.67% | 1.70 | 1.20 | 41.8% | 57.7% | 0.5% | 0.0% | 0.0% | 100.0% |
| 9 | 0.0005 | 3 | 300,000 | 4.67% | 1.70 | 1.03 | 21.7% | 77.0% | 1.2% | 0.0% | 0.0% | 100.0% |
| 9 | 0.001 | 2 | 300,000 | 16.63% | 1.79 | 1.28 | 43.4% | 55.0% | 1.7% | 0.0% | 0.0% | 100.0% |
| 9 | 0.001 | 3 | 300,000 | 16.63% | 1.79 | 1.08 | 23.1% | 72.3% | 4.5% | 0.2% | 0.0% | 99.8% |
| 11 | 0.0005 | 2 | 200,000 | 8.71% | 1.81 | 1.25 | 38.7% | 60.6% | 0.7% | 0.0% | 0.0% | 100.0% |
| 11 | 0.0005 | 3 | 200,000 | 8.71% | 1.81 | 1.05 | 17.4% | 80.8% | 1.8% | 0.0% | 0.0% | 100.0% |
| 11 | 0.001 | 2 | 200,000 | 29.11% | 2.03 | 1.41 | 40.5% | 57.3% | 2.2% | 0.0% | 0.0% | 100.0% |
| 11 | 0.001 | 3 | 200,000 | 29.11% | 2.03 | 1.17 | 18.6% | 74.8% | 6.2% | 0.4% | 0.0% | 99.6% |
| 15 | 0.0005 | 2 | 100,000 | 21.60% | 2.03 | 1.37 | 34.9% | 64.2% | 0.9% | 0.0% | 0.0% | 100.0% |
| 15 | 0.0005 | 3 | 100,000 | 21.60% | 2.03 | 1.13 | 12.2% | 85.4% | 2.3% | 0.1% | 0.0% | 99.9% |
| 15 | 0.001 | 2 | 100,000 | 60.46% | 2.75 | 1.87 | 37.3% | 59.9% | 2.7% | 0.1% | 0.0% | 99.9% |
| 15 | 0.001 | 3 | 100,000 | 60.46% | 2.75 | 1.51 | 13.8% | 77.7% | 7.7% | 0.8% | 0.0% | 99.2% |

**Residual after Pinball + R `[syn f=0.6]`: flags per size class.**

| d | p | g_link | shots | forwarded | flags / fwd window | clusters / fwd window | flags in size 1 | 2 | 3-4 | 5-8 | >8 | in <= 4 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 2 | 500,000 | 1.88% | 1.49 | 1.15 | 53.8% | 46.0% | 0.2% | 0.0% | 0.0% | 100.0% |
| 7 | 0.0005 | 3 | 500,000 | 1.88% | 1.49 | 1.01 | 36.1% | 63.3% | 0.6% | 0.0% | 0.0% | 100.0% |
| 7 | 0.001 | 2 | 500,000 | 6.95% | 1.51 | 1.18 | 56.2% | 42.9% | 0.9% | 0.0% | 0.0% | 100.0% |
| 7 | 0.001 | 3 | 500,000 | 6.95% | 1.51 | 1.03 | 37.2% | 60.5% | 2.3% | 0.0% | 0.0% | 100.0% |
| 9 | 0.0005 | 2 | 300,000 | 4.25% | 1.66 | 1.22 | 47.0% | 52.6% | 0.5% | 0.0% | 0.0% | 100.0% |
| 9 | 0.0005 | 3 | 300,000 | 4.25% | 1.66 | 1.03 | 24.4% | 74.4% | 1.2% | 0.0% | 0.0% | 100.0% |
| 9 | 0.001 | 2 | 300,000 | 15.04% | 1.73 | 1.29 | 49.7% | 49.1% | 1.2% | 0.0% | 0.0% | 100.0% |
| 9 | 0.001 | 3 | 300,000 | 15.04% | 1.73 | 1.08 | 26.5% | 69.5% | 3.9% | 0.1% | 0.0% | 99.9% |
| 11 | 0.0005 | 2 | 200,000 | 7.87% | 1.77 | 1.27 | 43.8% | 55.7% | 0.5% | 0.0% | 0.0% | 100.0% |
| 11 | 0.0005 | 3 | 200,000 | 7.87% | 1.77 | 1.05 | 19.6% | 78.8% | 1.5% | 0.0% | 0.0% | 100.0% |
| 11 | 0.001 | 2 | 200,000 | 26.36% | 1.95 | 1.42 | 46.6% | 51.7% | 1.7% | 0.0% | 0.0% | 100.0% |
| 11 | 0.001 | 3 | 200,000 | 26.36% | 1.95 | 1.16 | 21.5% | 72.9% | 5.3% | 0.3% | 0.0% | 99.7% |
| 15 | 0.0005 | 2 | 100,000 | 19.50% | 1.99 | 1.38 | 39.6% | 59.6% | 0.8% | 0.0% | 0.0% | 100.0% |
| 15 | 0.0005 | 3 | 100,000 | 19.50% | 1.99 | 1.12 | 13.9% | 84.0% | 2.1% | 0.0% | 0.0% | 100.0% |
| 15 | 0.001 | 2 | 100,000 | 55.80% | 2.59 | 1.84 | 43.2% | 54.7% | 2.1% | 0.1% | 0.0% | 99.9% |
| 15 | 0.001 | 3 | 100,000 | 55.80% | 2.59 | 1.46 | 16.1% | 76.7% | 6.6% | 0.6% | 0.0% | 99.4% |

**Per cluster (upstream residual, g_link = 2).** Extents in rounds / lattice steps / hops.

| d | p | mean flags | mean time extent | mean spatial extent | mean diameter | only cluster in window | median hop to nearest other cluster | mean hop to boundary | within 2 of boundary | touches first/last round | within 1 round of it |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 1.35 | 0.37 | 0.50 | 0.70 | 76.3% | 3 | 2.38 | 62.2% | 30.7% | 54.8% |
| 7 | 0.001 | 1.34 | 0.36 | 0.49 | 0.68 | 71.8% | 3 | 2.39 | 60.9% | 31.1% | 55.4% |
| 9 | 0.0005 | 1.41 | 0.43 | 0.61 | 0.82 | 67.1% | 3 | 2.78 | 42.4% | 25.0% | 44.8% |
| 9 | 0.001 | 1.40 | 0.41 | 0.60 | 0.80 | 58.9% | 3 | 2.79 | 42.4% | 25.3% | 44.8% |
| 11 | 0.0005 | 1.44 | 0.47 | 0.66 | 0.89 | 61.1% | 3 | 3.22 | 33.0% | 21.6% | 38.0% |
| 11 | 0.001 | 1.43 | 0.45 | 0.65 | 0.86 | 46.9% | 3 | 3.23 | 32.7% | 21.2% | 36.9% |
| 15 | 0.0005 | 1.49 | 0.51 | 0.73 | 0.97 | 50.4% | 3 | 4.15 | 22.8% | 16.3% | 28.4% |
| 15 | 0.001 | 1.47 | 0.49 | 0.71 | 0.93 | 24.8% | 4 | 4.18 | 22.2% | 16.2% | 28.2% |

**Share of clusters that are g-isolated (upstream residual, g_link = 2).** "Far from other flags" is d_other > g alone; "isolated" also requires not being a time-edge cluster.

| d | p | far from other flags, g=2 | far from other flags, g=3 | far from other flags, g=4 | far from other flags, g=6 | time-edge, g=2 | time-edge, g=3 | time-edge, g=4 | time-edge, g=6 | isolated, g=2 | isolated, g=3 | isolated, g=4 | isolated, g=6 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 100.0% | 78.4% | 76.9% | 76.4% | 54.8% | 80.5% | 100.0% | 100.0% | 45.2% | 14.5% | 0.0% | 0.0% |
| 7 | 0.001 | 100.0% | 76.8% | 74.0% | 72.4% | 55.4% | 80.1% | 100.0% | 100.0% | 44.6% | 14.2% | 0.0% | 0.0% |
| 9 | 0.0005 | 100.0% | 71.2% | 68.9% | 67.8% | 44.8% | 64.6% | 84.9% | 100.0% | 55.2% | 24.5% | 9.2% | 0.0% |
| 9 | 0.001 | 100.0% | 70.2% | 65.0% | 61.5% | 44.8% | 64.6% | 84.6% | 100.0% | 55.2% | 23.8% | 8.5% | 0.0% |
| 11 | 0.0005 | 100.0% | 68.5% | 65.4% | 63.1% | 38.0% | 54.4% | 70.9% | 100.0% | 62.0% | 30.8% | 18.1% | 0.0% |
| 11 | 0.001 | 100.0% | 66.4% | 59.7% | 53.4% | 36.9% | 53.5% | 70.3% | 100.0% | 63.1% | 30.0% | 16.3% | 0.0% |
| 15 | 0.0005 | 100.0% | 65.4% | 61.9% | 58.5% | 28.4% | 40.8% | 52.9% | 78.2% | 71.6% | 38.2% | 28.2% | 11.4% |
| 15 | 0.001 | 100.0% | 62.5% | 54.1% | 44.7% | 28.2% | 40.3% | 52.9% | 78.1% | 71.8% | 36.5% | 24.1% | 8.2% |

**Structural ceiling for LocalDecode (upstream residual):** share of forwarded windows in which every cluster is g-isolated with at most k flags. `te=off` ignores the time-edge rule (isolated windows only).

| d | p | k=4,g=2 | k=8,g=2 | k=4,g=3 | k=8,g=3 | k=8,g=4 | k=8,g=6 | te=off k=8,g=2 | te=off k=4,g=3 | te=off k=8,g=3 | te=off k=8,g=4 | te=off k=8,g=6 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 43.3% | 43.3% | 15.9% | 15.9% | 0.0% | 0.0% | 100.0% | 87.8% | 87.8% | 86.9% | 86.7% |
| 7 | 0.001 | 41.5% | 41.5% | 15.4% | 15.4% | 0.0% | 0.0% | 100.0% | 86.6% | 86.6% | 85.0% | 84.2% |
| 9 | 0.0005 | 52.8% | 52.8% | 27.7% | 27.7% | 10.7% | 0.0% | 100.0% | 82.8% | 82.8% | 81.5% | 80.9% |
| 9 | 0.001 | 50.8% | 50.8% | 25.9% | 25.9% | 10.0% | 0.0% | 100.0% | 81.4% | 81.4% | 78.4% | 76.6% |
| 11 | 0.0005 | 59.1% | 59.1% | 35.2% | 35.2% | 21.6% | 0.0% | 100.0% | 80.5% | 80.5% | 78.7% | 77.4% |
| 11 | 0.001 | 56.7% | 56.7% | 31.9% | 31.9% | 18.8% | 0.0% | 100.0% | 77.3% | 77.3% | 73.3% | 69.9% |
| 15 | 0.0005 | 67.7% | 67.7% | 42.9% | 42.9% | 32.6% | 13.6% | 100.0% | 77.0% | 77.0% | 75.0% | 73.2% |
| 15 | 0.001 | 59.7% | 59.7% | 33.9% | 33.9% | 24.0% | 9.4% | 100.0% | 68.7% | 68.7% | 63.3% | 58.0% |

**Structural ceiling for LocalDecode (`[syn f=0.6]`):** share of forwarded windows in which every cluster is g-isolated with at most k flags. `te=off` ignores the time-edge rule (isolated windows only).

| d | p | k=4,g=2 | k=8,g=2 | k=4,g=3 | k=8,g=3 | k=8,g=4 | k=8,g=6 | te=off k=8,g=2 | te=off k=4,g=3 | te=off k=8,g=3 | te=off k=8,g=4 | te=off k=8,g=6 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 43.9% | 43.9% | 16.5% | 16.5% | 0.0% | 0.0% | 100.0% | 86.7% | 86.7% | 85.8% | 85.6% |
| 7 | 0.001 | 41.9% | 41.9% | 15.9% | 15.9% | 0.0% | 0.0% | 100.0% | 85.4% | 85.4% | 83.8% | 83.0% |
| 9 | 0.0005 | 52.7% | 52.7% | 27.5% | 27.5% | 11.0% | 0.0% | 100.0% | 81.2% | 81.2% | 79.8% | 79.2% |
| 9 | 0.001 | 51.2% | 51.2% | 25.8% | 25.8% | 10.4% | 0.0% | 100.0% | 79.7% | 79.7% | 76.6% | 74.9% |
| 11 | 0.0005 | 59.2% | 59.2% | 34.6% | 34.6% | 21.4% | 0.0% | 100.0% | 78.6% | 78.6% | 76.6% | 75.5% |
| 11 | 0.001 | 57.2% | 57.2% | 31.7% | 31.7% | 18.8% | 0.0% | 100.0% | 75.4% | 75.4% | 71.4% | 68.3% |
| 15 | 0.0005 | 67.8% | 67.8% | 41.9% | 41.9% | 31.7% | 13.5% | 100.0% | 74.7% | 74.7% | 72.5% | 70.9% |
| 15 | 0.001 | 60.9% | 60.9% | 33.8% | 33.8% | 24.0% | 9.8% | 100.0% | 66.8% | 66.8% | 61.5% | 57.0% |

**Ceiling grid at d = 15, p = 1e-3 (upstream residual), time-edge rule on / off.**

|  | g = 2 | g = 3 | g = 4 | g = 6 |
|---|---|---|---|---|
| k = 2 | 58.6% / 97.8% | 33.4% / 67.6% | 23.7% / 62.3% | 9.4% / 57.2% |
| k = 4 | 59.7% / 100.0% | 33.9% / 68.7% | 24.0% / 63.3% | 9.4% / 58.0% |
| k = 6 | 59.7% / 100.0% | 33.9% / 68.7% | 24.0% / 63.3% | 9.4% / 58.0% |
| k = 8 | 59.7% / 100.0% | 33.9% / 68.7% | 24.0% / 63.3% | 9.4% / 58.0% |

Why windows miss the ceiling at d = 15, p = 1e-3 (share of forwarded windows with at least one such cluster): time-edge cluster at g=2: 40.3%; time-edge cluster at g=3: 53.9%; time-edge cluster at g=4: 66.2%; time-edge cluster at g=6: 87.1%. cluster within g=2 of another: 0.0%; cluster within g=3 of another: 31.3%; cluster within g=4 of another: 36.7%; cluster within g=6 of another: 42.0%. cluster over k=2: 2.2%; cluster over k=4: 0.0%; cluster over k=6: 0.0%; cluster over k=8: 0.0%.

![flags by cluster size](artifacts/phase5/plots/d1_flags_by_size.png)

## D2. Partial forwarding (`experiments/phase5_run.py D2`)

Every cluster is forwarded alone (flags plus margin m) and decoded independently at room temperature; Pinball's own corrections are kept. Data ratio = bits sent / bits upstream sends (whole window for every forwarded window). The margin does not change the outcome (the margin bits are zeros of the residual), only the data and the containment of the matched paths.

**Upstream residual (baseline: upstream + MWPM): data sent.** g_link = 2 unless stated. "+addr" adds one address per region. "Flag list" = one address per residual flag, nothing else.

| d | p | m=0 | m=0 +addr | m=1 | m=1 +addr | m=2 | m=2 +addr | g_link=3, m=1 +addr | flag list | paths contained, m=0 | m=1 | m=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.80% | 6.12% | 8.39% | 13.71% | 25.60% | 30.93% | 13.13% | 7.19% | 0.0% | 72.3% | 100.0% |
| 7 | 0.001 | 0.82% | 6.29% | 8.57% | 14.05% | 26.21% | 31.68% | 13.41% | 7.35% | 0.0% | 70.8% | 100.0% |
| 9 | 0.0005 | 0.42% | 4.02% | 4.61% | 8.22% | 14.99% | 18.59% | 7.70% | 5.09% | 0.0% | 66.4% | 86.6% |
| 9 | 0.001 | 0.45% | 4.27% | 4.84% | 8.67% | 15.75% | 19.57% | 8.09% | 5.36% | 0.0% | 65.0% | 85.5% |
| 11 | 0.0005 | 0.25% | 2.34% | 2.78% | 4.87% | 9.35% | 11.43% | 4.54% | 3.01% | 0.0% | 64.0% | 79.3% |
| 11 | 0.001 | 0.28% | 2.64% | 3.12% | 5.48% | 10.51% | 12.87% | 5.07% | 3.38% | 0.0% | 61.8% | 77.6% |
| 15 | 0.0005 | 0.11% | 1.03% | 1.29% | 2.21% | 4.51% | 5.43% | 2.05% | 1.36% | 0.0% | 61.6% | 71.9% |
| 15 | 0.001 | 0.15% | 1.41% | 1.75% | 3.00% | 6.12% | 7.37% | 2.76% | 1.84% | 0.0% | 58.4% | 69.1% |

**Upstream residual (baseline: upstream + MWPM): end-to-end logical error rate, paired.** "Joint residual" = Pinball's corrections plus ONE MWPM decode of the whole residual (reference). Discordant counts are (variant wrong, baseline right) / (variant right, baseline wrong).

| d | p | full MWPM | baseline + MWPM | partial fwd (g_link=2) | partial fwd (g_link=3) | joint residual | PF vs baseline b / c | sign-test p | g_link=3 b / c | joint vs baseline b / c | fwd windows where PF changes the outcome | ... where PF differs from joint residual |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 6.00e-06 | 1.00e-05 | 1.61e-03 | 3.30e-04 | 2.98e-04 | 806 / 2 | 3.8e-238 | 164 / 2 | 148 / 2 | 7.93% | 6.57% |
| 7 | 0.001 | 1.02e-04 | 1.14e-04 | 7.25e-03 | 2.24e-03 | 1.96e-03 | 3595 / 17 | 0.0e+00 | 1090 / 18 | 950 / 18 | 9.49% | 7.32% |
| 9 | 0.0005 | 0.00e+00 | 0.00e+00 | 4.33e-03 | 3.40e-04 | 1.73e-04 | 1300 / 0 | 0.0e+00 | 102 / 0 | 52 / 0 | 9.28% | 8.95% |
| 9 | 0.001 | 2.00e-05 | 2.00e-05 | 1.74e-02 | 2.98e-03 | 1.53e-03 | 5201 / 2 | 0.0e+00 | 889 / 2 | 454 / 2 | 10.43% | 9.92% |
| 11 | 0.0005 | 0.00e+00 | 0.00e+00 | 4.10e-03 | 5.95e-04 | 3.50e-05 | 820 / 0 | 2.9e-247 | 119 / 0 | 7 / 0 | 4.71% | 4.69% |
| 11 | 0.001 | 0.00e+00 | 0.00e+00 | 1.78e-02 | 3.87e-03 | 6.15e-04 | 3555 / 0 | 0.0e+00 | 775 / 0 | 123 / 0 | 6.11% | 6.13% |
| 15 | 0.0005 | 0.00e+00 | 0.00e+00 | 7.46e-03 | 8.90e-04 | 0.00e+00 | 746 / 0 | 5.4e-225 | 89 / 0 | 0 / 0 | 3.45% | 3.45% |
| 15 | 0.001 | 0.00e+00 | 0.00e+00 | 3.36e-02 | 6.76e-03 | 1.70e-04 | 3362 / 0 | 0.0e+00 | 676 / 0 | 17 / 0 | 5.56% | 5.57% |

**`[syn f=0.6]` residual (baseline: Pinball + R + MWPM): data sent.** g_link = 2 unless stated. "+addr" adds one address per region. "Flag list" = one address per residual flag, nothing else.

| d | p | m=0 | m=0 +addr | m=1 | m=1 +addr | m=2 | m=2 +addr | g_link=3, m=1 +addr | flag list | paths contained, m=0 | m=1 | m=2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.78% | 6.15% | 8.20% | 13.58% | 25.23% | 30.60% | 12.95% | 6.99% | 0.0% | 70.1% | 100.0% |
| 7 | 0.001 | 0.79% | 6.32% | 8.32% | 13.85% | 25.68% | 31.21% | 13.15% | 7.10% | 0.0% | 68.2% | 100.0% |
| 9 | 0.0005 | 0.41% | 4.07% | 4.53% | 8.18% | 14.83% | 18.48% | 7.61% | 4.97% | 0.0% | 63.6% | 85.5% |
| 9 | 0.001 | 0.43% | 4.30% | 4.71% | 8.58% | 15.46% | 19.33% | 7.95% | 5.19% | 0.0% | 61.6% | 84.1% |
| 11 | 0.0005 | 0.25% | 2.36% | 2.73% | 4.85% | 9.25% | 11.37% | 4.49% | 2.95% | 0.0% | 60.8% | 77.4% |
| 11 | 0.001 | 0.27% | 2.64% | 3.02% | 5.39% | 10.26% | 12.63% | 4.95% | 3.25% | 0.0% | 58.0% | 75.3% |
| 15 | 0.0005 | 0.11% | 1.04% | 1.27% | 2.19% | 4.45% | 5.38% | 2.02% | 1.33% | 0.0% | 57.9% | 69.2% |
| 15 | 0.001 | 0.14% | 1.38% | 1.65% | 2.88% | 5.83% | 7.07% | 2.63% | 1.73% | 0.0% | 54.0% | 65.9% |

**`[syn f=0.6]` residual (baseline: Pinball + R + MWPM): end-to-end logical error rate, paired.** "Joint residual" = Pinball's corrections plus ONE MWPM decode of the whole residual (reference). Discordant counts are (variant wrong, baseline right) / (variant right, baseline wrong).

| d | p | full MWPM | baseline + MWPM | partial fwd (g_link=2) | partial fwd (g_link=3) | joint residual | PF vs baseline b / c | sign-test p | g_link=3 b / c | joint vs baseline b / c | fwd windows where PF changes the outcome | ... where PF differs from joint residual |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 6.00e-06 | 1.00e-05 | 1.61e-03 | 3.28e-04 | 2.96e-04 | 805 / 2 | 7.6e-238 | 163 / 2 | 147 / 2 | 8.60% | 7.14% |
| 7 | 0.001 | 1.02e-04 | 1.14e-04 | 7.24e-03 | 2.23e-03 | 1.95e-03 | 3593 / 17 | 0.0e+00 | 1089 / 18 | 946 / 18 | 10.38% | 8.02% |
| 9 | 0.0005 | 0.00e+00 | 0.00e+00 | 4.34e-03 | 3.40e-04 | 1.73e-04 | 1301 / 0 | 0.0e+00 | 102 / 0 | 52 / 0 | 10.21% | 9.84% |
| 9 | 0.001 | 2.00e-05 | 2.00e-05 | 1.74e-02 | 3.01e-03 | 1.54e-03 | 5205 / 2 | 0.0e+00 | 898 / 2 | 458 / 2 | 11.54% | 10.98% |
| 11 | 0.0005 | 0.00e+00 | 0.00e+00 | 4.10e-03 | 5.90e-04 | 3.50e-05 | 820 / 0 | 2.9e-247 | 118 / 0 | 7 / 0 | 5.21% | 5.19% |
| 11 | 0.001 | 0.00e+00 | 0.00e+00 | 1.78e-02 | 3.92e-03 | 6.30e-04 | 3557 / 0 | 0.0e+00 | 783 / 0 | 126 / 0 | 6.75% | 6.77% |
| 15 | 0.0005 | 0.00e+00 | 0.00e+00 | 7.46e-03 | 8.90e-04 | 0.00e+00 | 746 / 0 | 5.4e-225 | 89 / 0 | 0 / 0 | 3.83% | 3.83% |
| 15 | 0.001 | 0.00e+00 | 0.00e+00 | 3.38e-02 | 6.96e-03 | 1.90e-04 | 3377 / 0 | 0.0e+00 | 696 / 0 | 19 / 0 | 6.05% | 6.06% |

![partial forwarding](artifacts/phase5/plots/d2_partial_forward.png)

## D3. Local exact decoding (`experiments/phase5_run.py D3`)

LocalDecode(k, g): a window is resolved if every residual cluster has at most k flags, is g-isolated and is not a time-edge cluster; otherwise the whole window is forwarded. *New wrong (gross)* = newly resolved windows with the wrong outcome. *b* = of those, windows the baseline (+ MWPM) gets right; *c* = newly resolved windows that are right where the baseline is wrong.

**Upstream residual: non-strict, time-edge rule on.**

| d | p | k | g | baseline coverage | coverage | gain | forwarded | traffic reduction | baseline wrong | new wrong (gross) | b / c | sign-test p | agrees with full MWPM | agrees with joint residual |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 4 | 2 | 97.96% | 98.84% | +0.88 pp | 1.16% | 1.76x | 2 | 311 | 311 / 0 | 4.8e-94 | 92.951% | 94.651% |
| 7 | 0.0005 | 8 | 2 | 97.96% | 98.84% | +0.88 pp | 1.16% | 1.76x | 2 | 311 | 311 / 0 | 4.8e-94 | 92.951% | 94.651% |
| 7 | 0.0005 | 4 | 3 | 97.96% | 98.29% | +0.33 pp | 1.71% | 1.19x | 2 | 36 | 36 / 0 | 2.9e-11 | 97.785% | 99.938% |
| 7 | 0.0005 | 8 | 3 | 97.96% | 98.29% | +0.33 pp | 1.71% | 1.19x | 2 | 36 | 36 / 0 | 2.9e-11 | 97.785% | 99.938% |
| 7 | 0.0005 | 8 | 4 | 97.96% | 97.96% | +0.00 pp | 2.04% | 1.00x | 2 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.0005 | 8 | 6 | 97.96% | 97.96% | +0.00 pp | 2.04% | 1.00x | 2 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.001 | 4 | 2 | 92.39% | 95.55% | +3.16 pp | 4.45% | 1.71x | 11 | 1331 | 1317 / 6 | 0.0e+00 | 91.624% | 93.973% |
| 7 | 0.001 | 8 | 2 | 92.39% | 95.55% | +3.16 pp | 4.45% | 1.71x | 11 | 1331 | 1317 / 6 | 0.0e+00 | 91.624% | 93.973% |
| 7 | 0.001 | 4 | 3 | 92.39% | 93.56% | +1.17 pp | 6.44% | 1.18x | 11 | 187 | 182 / 2 | 1.4e-51 | 96.856% | 99.880% |
| 7 | 0.001 | 8 | 3 | 92.39% | 93.56% | +1.17 pp | 6.44% | 1.18x | 11 | 187 | 182 / 2 | 1.4e-51 | 96.856% | 99.880% |
| 7 | 0.001 | 8 | 4 | 92.39% | 92.39% | +0.00 pp | 7.61% | 1.00x | 11 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.001 | 8 | 6 | 92.39% | 92.39% | +0.00 pp | 7.61% | 1.00x | 11 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 9 | 0.0005 | 4 | 2 | 95.33% | 97.79% | +2.46 pp | 2.21% | 2.12x | 0 | 556 | 556 / 0 | 8.5e-168 | 92.475% | 92.841% |
| 9 | 0.0005 | 8 | 2 | 95.33% | 97.79% | +2.46 pp | 2.21% | 2.12x | 0 | 556 | 556 / 0 | 8.5e-168 | 92.475% | 92.841% |
| 9 | 0.0005 | 4 | 3 | 95.33% | 96.62% | +1.29 pp | 3.38% | 1.38x | 0 | 29 | 29 / 0 | 3.7e-09 | 99.253% | 99.665% |
| 9 | 0.0005 | 8 | 3 | 95.33% | 96.62% | +1.29 pp | 3.38% | 1.38x | 0 | 29 | 29 / 0 | 3.7e-09 | 99.253% | 99.665% |
| 9 | 0.0005 | 8 | 4 | 95.33% | 95.83% | +0.50 pp | 4.17% | 1.12x | 0 | 8 | 8 / 0 | 7.8e-03 | 99.466% | 100.000% |
| 9 | 0.0005 | 8 | 6 | 95.33% | 95.33% | +0.00 pp | 4.67% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 9 | 0.001 | 4 | 2 | 83.37% | 91.82% | +8.45 pp | 8.18% | 2.03x | 0 | 2217 | 2217 / 1 | 0.0e+00 | 91.248% | 91.694% |
| 9 | 0.001 | 8 | 2 | 83.37% | 91.82% | +8.45 pp | 8.18% | 2.03x | 0 | 2217 | 2217 / 1 | 0.0e+00 | 91.249% | 91.695% |
| 9 | 0.001 | 4 | 3 | 83.37% | 87.68% | +4.30 pp | 12.32% | 1.35x | 0 | 178 | 178 / 0 | 5.2e-54 | 98.622% | 99.109% |
| 9 | 0.001 | 8 | 3 | 83.37% | 87.68% | +4.30 pp | 12.32% | 1.35x | 0 | 178 | 178 / 0 | 5.2e-54 | 98.622% | 99.109% |
| 9 | 0.001 | 8 | 4 | 83.37% | 85.03% | +1.66 pp | 14.96% | 1.11x | 0 | 39 | 39 / 0 | 3.6e-12 | 99.218% | 99.940% |
| 9 | 0.001 | 8 | 6 | 83.37% | 83.37% | +0.00 pp | 16.63% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 11 | 0.0005 | 4 | 2 | 91.29% | 96.44% | +5.15 pp | 3.56% | 2.45x | 0 | 438 | 438 / 0 | 2.8e-132 | 95.748% | 95.767% |
| 11 | 0.0005 | 8 | 2 | 91.29% | 96.44% | +5.15 pp | 3.56% | 2.45x | 0 | 438 | 438 / 0 | 2.8e-132 | 95.748% | 95.767% |
| 11 | 0.0005 | 4 | 3 | 91.29% | 94.36% | +3.06 pp | 5.64% | 1.54x | 0 | 33 | 33 / 0 | 2.3e-10 | 99.461% | 99.461% |
| 11 | 0.0005 | 8 | 3 | 91.29% | 94.36% | +3.06 pp | 5.64% | 1.54x | 0 | 33 | 33 / 0 | 2.3e-10 | 99.461% | 99.461% |
| 11 | 0.0005 | 8 | 4 | 91.29% | 93.17% | +1.88 pp | 6.83% | 1.28x | 0 | 2 | 2 / 0 | 5.0e-01 | 99.947% | 99.947% |
| 11 | 0.0005 | 8 | 6 | 91.29% | 91.29% | +0.00 pp | 8.71% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 11 | 0.001 | 4 | 2 | 70.89% | 87.41% | +16.52 pp | 12.59% | 2.31x | 0 | 1747 | 1747 / 0 | 0.0e+00 | 94.712% | 94.690% |
| 11 | 0.001 | 8 | 2 | 70.89% | 87.41% | +16.52 pp | 12.59% | 2.31x | 0 | 1747 | 1747 / 0 | 0.0e+00 | 94.712% | 94.690% |
| 11 | 0.001 | 4 | 3 | 70.89% | 80.17% | +9.28 pp | 19.83% | 1.47x | 0 | 215 | 215 / 0 | 3.8e-65 | 98.842% | 98.820% |
| 11 | 0.001 | 8 | 3 | 70.89% | 80.17% | +9.28 pp | 19.83% | 1.47x | 0 | 215 | 215 / 0 | 3.8e-65 | 98.842% | 98.820% |
| 11 | 0.001 | 8 | 4 | 70.89% | 76.36% | +5.47 pp | 23.64% | 1.23x | 0 | 27 | 27 / 0 | 1.5e-08 | 99.753% | 99.781% |
| 11 | 0.001 | 8 | 6 | 70.89% | 70.89% | +0.00 pp | 29.11% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 15 | 0.0005 | 4 | 2 | 78.40% | 93.02% | +14.62 pp | 6.98% | 3.09x | 0 | 461 | 461 / 0 | 3.4e-139 | 96.846% | 96.846% |
| 15 | 0.0005 | 8 | 2 | 78.40% | 93.02% | +14.62 pp | 6.98% | 3.09x | 0 | 461 | 461 / 0 | 3.4e-139 | 96.846% | 96.846% |
| 15 | 0.0005 | 4 | 3 | 78.40% | 87.67% | +9.27 pp | 12.33% | 1.75x | 0 | 48 | 48 / 0 | 7.1e-15 | 99.482% | 99.482% |
| 15 | 0.0005 | 8 | 3 | 78.40% | 87.67% | +9.27 pp | 12.33% | 1.75x | 0 | 48 | 48 / 0 | 7.1e-15 | 99.482% | 99.482% |
| 15 | 0.0005 | 8 | 4 | 78.40% | 85.44% | +7.04 pp | 14.56% | 1.48x | 0 | 8 | 8 / 0 | 7.8e-03 | 99.886% | 99.886% |
| 15 | 0.0005 | 8 | 6 | 78.40% | 81.34% | +2.94 pp | 18.66% | 1.16x | 0 | 0 | 0 / 0 | 1.0e+00 | 100.000% | 100.000% |
| 15 | 0.001 | 4 | 2 | 39.54% | 75.63% | +36.09 pp | 24.37% | 2.48x | 0 | 1661 | 1661 / 0 | 0.0e+00 | 95.397% | 95.394% |
| 15 | 0.001 | 8 | 2 | 39.54% | 75.64% | +36.10 pp | 24.36% | 2.48x | 0 | 1662 | 1662 / 0 | 0.0e+00 | 95.396% | 95.393% |
| 15 | 0.001 | 4 | 3 | 39.54% | 60.01% | +20.47 pp | 39.99% | 1.51x | 0 | 211 | 211 / 0 | 6.1e-64 | 98.969% | 98.959% |
| 15 | 0.001 | 8 | 3 | 39.54% | 60.01% | +20.47 pp | 39.99% | 1.51x | 0 | 211 | 211 / 0 | 6.1e-64 | 98.969% | 98.960% |
| 15 | 0.001 | 8 | 4 | 39.54% | 54.02% | +14.48 pp | 45.98% | 1.32x | 0 | 33 | 33 / 0 | 2.3e-10 | 99.772% | 99.765% |
| 15 | 0.001 | 8 | 6 | 39.54% | 45.25% | +5.71 pp | 54.75% | 1.10x | 0 | 0 | 0 / 0 | 1.0e+00 | 100.000% | 100.000% |

**`[syn f=0.6]`: non-strict, time-edge rule on.**

| d | p | k | g | baseline coverage | coverage | gain | forwarded | traffic reduction | baseline wrong | new wrong (gross) | b / c | sign-test p | agrees with full MWPM | agrees with joint residual |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 4 | 2 | 98.12% | 98.95% | +0.82 pp | 1.05% | 1.78x | 2 | 310 | 310 / 0 | 9.6e-94 | 92.468% | 94.266% |
| 7 | 0.0005 | 8 | 2 | 98.12% | 98.95% | +0.82 pp | 1.05% | 1.78x | 2 | 310 | 310 / 0 | 9.6e-94 | 92.468% | 94.266% |
| 7 | 0.0005 | 4 | 3 | 98.12% | 98.43% | +0.31 pp | 1.57% | 1.20x | 2 | 35 | 35 / 0 | 5.8e-11 | 97.740% | 99.935% |
| 7 | 0.0005 | 8 | 3 | 98.12% | 98.43% | +0.31 pp | 1.57% | 1.20x | 2 | 35 | 35 / 0 | 5.8e-11 | 97.740% | 99.935% |
| 7 | 0.0005 | 8 | 4 | 98.12% | 98.12% | +0.00 pp | 1.88% | 1.00x | 2 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.0005 | 8 | 6 | 98.12% | 98.12% | +0.00 pp | 1.88% | 1.00x | 2 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.001 | 4 | 2 | 93.05% | 95.96% | +2.91 pp | 4.04% | 1.72x | 11 | 1341 | 1327 / 6 | 0.0e+00 | 90.846% | 93.442% |
| 7 | 0.001 | 8 | 2 | 93.05% | 95.96% | +2.91 pp | 4.04% | 1.72x | 11 | 1341 | 1327 / 6 | 0.0e+00 | 90.846% | 93.442% |
| 7 | 0.001 | 4 | 3 | 93.05% | 94.15% | +1.11 pp | 5.85% | 1.19x | 11 | 191 | 186 / 2 | 9.1e-53 | 96.608% | 99.874% |
| 7 | 0.001 | 8 | 3 | 93.05% | 94.15% | +1.11 pp | 5.85% | 1.19x | 11 | 191 | 186 / 2 | 9.1e-53 | 96.608% | 99.874% |
| 7 | 0.001 | 8 | 4 | 93.05% | 93.05% | +0.00 pp | 6.95% | 1.00x | 11 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 7 | 0.001 | 8 | 6 | 93.05% | 93.05% | +0.00 pp | 6.95% | 1.00x | 11 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 9 | 0.0005 | 4 | 2 | 95.75% | 97.99% | +2.24 pp | 2.01% | 2.12x | 0 | 557 | 557 / 0 | 4.2e-168 | 91.714% | 92.115% |
| 9 | 0.0005 | 8 | 2 | 95.75% | 97.99% | +2.24 pp | 2.01% | 2.12x | 0 | 557 | 557 / 0 | 4.2e-168 | 91.714% | 92.115% |
| 9 | 0.0005 | 4 | 3 | 95.75% | 96.92% | +1.17 pp | 3.08% | 1.38x | 0 | 29 | 29 / 0 | 3.7e-09 | 99.172% | 99.629% |
| 9 | 0.0005 | 8 | 3 | 95.75% | 96.92% | +1.17 pp | 3.08% | 1.38x | 0 | 29 | 29 / 0 | 3.7e-09 | 99.172% | 99.629% |
| 9 | 0.0005 | 8 | 4 | 95.75% | 96.22% | +0.47 pp | 3.78% | 1.12x | 0 | 8 | 8 / 0 | 7.8e-03 | 99.427% | 100.000% |
| 9 | 0.0005 | 8 | 6 | 95.75% | 95.75% | +0.00 pp | 4.25% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 9 | 0.001 | 4 | 2 | 84.96% | 92.66% | +7.69 pp | 7.34% | 2.05x | 0 | 2238 | 2238 / 1 | 0.0e+00 | 90.300% | 90.811% |
| 9 | 0.001 | 8 | 2 | 84.96% | 92.66% | +7.69 pp | 7.34% | 2.05x | 0 | 2238 | 2238 / 1 | 0.0e+00 | 90.301% | 90.812% |
| 9 | 0.001 | 4 | 3 | 84.96% | 88.84% | +3.88 pp | 11.16% | 1.35x | 0 | 182 | 182 / 0 | 3.3e-55 | 98.437% | 99.004% |
| 9 | 0.001 | 8 | 3 | 84.96% | 88.84% | +3.88 pp | 11.16% | 1.35x | 0 | 182 | 182 / 0 | 3.3e-55 | 98.437% | 99.004% |
| 9 | 0.001 | 8 | 4 | 84.96% | 86.52% | +1.56 pp | 13.48% | 1.12x | 0 | 41 | 41 / 0 | 9.1e-13 | 99.124% | 99.936% |
| 9 | 0.001 | 8 | 6 | 84.96% | 84.96% | +0.00 pp | 15.04% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 11 | 0.0005 | 4 | 2 | 92.13% | 96.79% | +4.66 pp | 3.21% | 2.45x | 0 | 439 | 439 / 0 | 1.4e-132 | 95.289% | 95.311% |
| 11 | 0.0005 | 8 | 2 | 92.13% | 96.79% | +4.66 pp | 3.21% | 2.45x | 0 | 439 | 439 / 0 | 1.4e-132 | 95.289% | 95.311% |
| 11 | 0.0005 | 4 | 3 | 92.13% | 94.85% | +2.72 pp | 5.15% | 1.53x | 0 | 33 | 33 / 0 | 2.3e-10 | 99.394% | 99.394% |
| 11 | 0.0005 | 8 | 3 | 92.13% | 94.85% | +2.72 pp | 5.15% | 1.53x | 0 | 33 | 33 / 0 | 2.3e-10 | 99.394% | 99.394% |
| 11 | 0.0005 | 8 | 4 | 92.13% | 93.81% | +1.68 pp | 6.19% | 1.27x | 0 | 2 | 2 / 0 | 5.0e-01 | 99.941% | 99.941% |
| 11 | 0.0005 | 8 | 6 | 92.13% | 92.13% | +0.00 pp | 7.87% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 11 | 0.001 | 4 | 2 | 73.64% | 88.71% | +15.07 pp | 11.29% | 2.33x | 0 | 1780 | 1780 / 0 | 0.0e+00 | 94.092% | 94.076% |
| 11 | 0.001 | 8 | 2 | 73.64% | 88.71% | +15.07 pp | 11.29% | 2.33x | 0 | 1780 | 1780 / 0 | 0.0e+00 | 94.092% | 94.076% |
| 11 | 0.001 | 4 | 3 | 73.64% | 81.99% | +8.35 pp | 18.01% | 1.46x | 0 | 226 | 226 / 0 | 1.9e-68 | 98.646% | 98.628% |
| 11 | 0.001 | 8 | 3 | 73.64% | 81.99% | +8.35 pp | 18.01% | 1.46x | 0 | 226 | 226 / 0 | 1.9e-68 | 98.646% | 98.628% |
| 11 | 0.001 | 8 | 4 | 73.64% | 78.60% | +4.96 pp | 21.40% | 1.23x | 0 | 32 | 32 / 0 | 4.7e-10 | 99.677% | 99.728% |
| 11 | 0.001 | 8 | 6 | 73.64% | 73.64% | +0.00 pp | 26.36% | 1.00x | 0 | 0 | 0 / 0 | 1.0e+00 | n/a | n/a |
| 15 | 0.0005 | 4 | 2 | 80.51% | 93.72% | +13.21 pp | 6.28% | 3.10x | 0 | 465 | 465 / 0 | 2.1e-140 | 96.480% | 96.480% |
| 15 | 0.0005 | 8 | 2 | 80.51% | 93.72% | +13.21 pp | 6.28% | 3.10x | 0 | 465 | 465 / 0 | 2.1e-140 | 96.480% | 96.480% |
| 15 | 0.0005 | 4 | 3 | 80.51% | 88.67% | +8.17 pp | 11.33% | 1.72x | 0 | 48 | 48 / 0 | 7.1e-15 | 99.412% | 99.412% |
| 15 | 0.0005 | 8 | 3 | 80.51% | 88.67% | +8.17 pp | 11.33% | 1.72x | 0 | 48 | 48 / 0 | 7.1e-15 | 99.412% | 99.412% |
| 15 | 0.0005 | 8 | 4 | 80.51% | 86.69% | +6.19 pp | 13.31% | 1.46x | 0 | 8 | 8 / 0 | 7.8e-03 | 99.871% | 99.871% |
| 15 | 0.0005 | 8 | 6 | 80.51% | 83.13% | +2.63 pp | 16.87% | 1.16x | 0 | 0 | 0 / 0 | 1.0e+00 | 100.000% | 100.000% |
| 15 | 0.001 | 4 | 2 | 44.20% | 78.19% | +33.99 pp | 21.81% | 2.56x | 0 | 1730 | 1730 / 0 | 0.0e+00 | 94.910% | 94.910% |
| 15 | 0.001 | 8 | 2 | 44.20% | 78.20% | +34.00 pp | 21.80% | 2.56x | 0 | 1730 | 1730 / 0 | 0.0e+00 | 94.911% | 94.911% |
| 15 | 0.001 | 4 | 3 | 44.20% | 63.07% | +18.87 pp | 36.93% | 1.51x | 0 | 229 | 229 / 0 | 2.3e-69 | 98.787% | 98.776% |
| 15 | 0.001 | 8 | 3 | 44.20% | 63.07% | +18.88 pp | 36.93% | 1.51x | 0 | 229 | 229 / 0 | 2.3e-69 | 98.787% | 98.776% |
| 15 | 0.001 | 8 | 4 | 44.20% | 57.60% | +13.40 pp | 42.40% | 1.32x | 0 | 41 | 41 / 0 | 9.1e-13 | 99.694% | 99.687% |
| 15 | 0.001 | 8 | 6 | 44.20% | 49.66% | +5.46 pp | 50.34% | 1.11x | 0 | 0 | 0 / 0 | 1.0e+00 | 100.000% | 100.000% |

**Strict variants (upstream residual, p = 1e-3, time-edge rule on).** A cluster whose matched path leaves radius r of its flags is not decoded locally. Violations are a share of the clusters that qualify without the locality test.

| d | p | k | g | gain, non-strict | b / c | gain, strict r=g | b / c | gain, strict r=g/2 | b / c | violations r=g | violations r=g/2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.001 | 8 | 2 | +3.16 pp | 1317 / 6 | +3.16 pp | 1317 / 6 | +2.19 pp | 610 / 4 | 0.00% | 30.79% |
| 7 | 0.001 | 8 | 3 | +1.17 pp | 182 / 2 | +1.17 pp | 182 / 2 | +0.79 pp | 41 / 1 | 0.00% | 33.71% |
| 7 | 0.001 | 8 | 4 | +0.00 pp | 0 / 0 | +0.00 pp | 0 / 0 | +0.00 pp | 0 / 0 | 0.00% | 0.00% |
| 9 | 0.001 | 8 | 2 | +8.45 pp | 2217 / 1 | +7.27 pp | 197 / 1 | +5.60 pp | 30 / 0 | 15.40% | 36.82% |
| 9 | 0.001 | 8 | 3 | +4.30 pp | 178 / 0 | +4.30 pp | 178 / 0 | +3.30 pp | 6 / 0 | 0.00% | 25.91% |
| 9 | 0.001 | 8 | 4 | +1.66 pp | 39 / 0 | +1.66 pp | 39 / 0 | +1.62 pp | 4 / 0 | 0.00% | 3.15% |
| 11 | 0.001 | 8 | 2 | +16.52 pp | 1747 / 0 | +13.31 pp | 14 / 0 | +10.74 pp | 2 / 0 | 23.22% | 39.63% |
| 11 | 0.001 | 8 | 3 | +9.28 pp | 215 / 0 | +9.08 pp | 93 / 0 | +7.35 pp | 0 / 0 | 3.16% | 23.94% |
| 11 | 0.001 | 8 | 4 | +5.47 pp | 27 / 0 | +5.47 pp | 27 / 0 | +5.33 pp | 1 / 0 | 0.00% | 3.45% |
| 15 | 0.001 | 8 | 2 | +36.10 pp | 1662 / 0 | +26.07 pp | 0 / 0 | +21.97 pp | 0 / 0 | 31.64% | 42.63% |
| 15 | 0.001 | 8 | 3 | +20.47 pp | 211 / 0 | +19.59 pp | 1 / 0 | +16.76 pp | 0 / 0 | 6.44% | 20.43% |
| 15 | 0.001 | 8 | 4 | +14.48 pp | 33 / 0 | +14.41 pp | 1 / 0 | +14.18 pp | 0 / 0 | 1.02% | 3.20% |

**Sensitivity: time-edge rule off (`te=off`; valid only for isolated windows; upstream residual, p = 1e-3).**

| d | p | k | g | coverage | gain | traffic reduction | new wrong (gross) | b / c | sign-test p |
|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.001 | 8 | 2 | 100.00% | +7.61 pp | nothing forwarded | 3624 | 3595 / 17 | 0.0e+00 |
| 7 | 0.001 | 8 | 3 | 98.98% | +6.59 pp | 7.44x | 1019 | 995 / 17 | 1.4e-268 |
| 7 | 0.001 | 8 | 4 | 98.86% | +6.47 pp | 6.67x | 821 | 797 / 17 | 1.3e-210 |
| 7 | 0.001 | 8 | 6 | 98.79% | +6.41 pp | 6.31x | 755 | 731 / 17 | 2.3e-191 |
| 9 | 0.001 | 8 | 2 | 100.00% | +16.63 pp | nothing forwarded | 5205 | 5201 / 2 | 0.0e+00 |
| 9 | 0.001 | 8 | 3 | 96.91% | +13.53 pp | 5.38x | 788 | 785 / 1 | 3.9e-234 |
| 9 | 0.001 | 8 | 4 | 96.41% | +13.04 pp | 4.63x | 344 | 341 / 1 | 7.7e-101 |
| 9 | 0.001 | 8 | 6 | 96.10% | +12.73 pp | 4.27x | 219 | 216 / 0 | 1.9e-65 |
| 11 | 0.001 | 8 | 2 | 100.00% | +29.11 pp | nothing forwarded | 3555 | 3555 / 0 | 0.0e+00 |
| 11 | 0.001 | 8 | 3 | 93.40% | +22.51 pp | 4.41x | 671 | 671 / 0 | 2.0e-202 |
| 11 | 0.001 | 8 | 4 | 92.23% | +21.34 pp | 3.75x | 173 | 173 / 0 | 1.7e-52 |
| 11 | 0.001 | 8 | 6 | 91.22% | +20.33 pp | 3.32x | 23 | 23 / 0 | 2.4e-07 |
| 15 | 0.001 | 8 | 2 | 100.00% | +60.46 pp | nothing forwarded | 3362 | 3362 / 0 | 0.0e+00 |
| 15 | 0.001 | 8 | 3 | 81.10% | +41.56 pp | 3.20x | 527 | 527 / 0 | 4.6e-159 |
| 15 | 0.001 | 8 | 4 | 77.80% | +38.26 pp | 2.72x | 129 | 129 / 0 | 2.9e-39 |
| 15 | 0.001 | 8 | 6 | 74.59% | +35.05 pp | 2.38x | 5 | 5 / 0 | 6.2e-02 |

**D1 ceiling vs D3.** Non-strict LocalDecode resolves a window exactly when the D1 ceiling condition holds, so the two counts must be identical on the same shots: they are in 16 of 16 (point, track) pairs. The only gap to the ceiling is the strict locality test (table above).

![local decode](artifacts/phase5/plots/d3_local_decode.png)

## D4. Hybrid (`experiments/phase5_run.py D4`)

**Selected setting (pre-registered rule):** k = 6, g = 4, strict = g/2, m = 2. 16 of 48 (k, g, strict) settings passed the d = 7 / d = 9 test. Constraint points for the selected setting: d=7 p=0.0005: b/c = 0/0; d=7 p=0.001: b/c = 0/0; d=9 p=0.0005: b/c = 1/0; d=9 p=0.001: b/c = 4/0. Worst-case path containment by m: {'0': 0.0, '1': 0.5840750944862421, '2': 0.691330225000883}. no m reached 99% containment; m = 2 by rule

Hybrid decodes qualifying clusters locally and partially forwards the rest. Its logical outcome is identical to partial forwarding's (local and room-temperature decoding are the same computation on the same cluster); only the data sent differs.

**Upstream residual.**

| d | p | fwd windows fully resolved locally | data ratio | data ratio +addr | reduction (+addr) | flag-list ratio | full MWPM | baseline + MWPM | Hybrid | Hybrid vs baseline b / c | sign-test p | vs full MWPM b / c |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.0% | 25.60% | 30.93% | 3.2x | 7.19% | 6.00e-06 | 1.00e-05 | 1.61e-03 | 806 / 2 | 3.8e-238 | 806 / 2 |
| 7 | 0.001 | 0.0% | 26.21% | 31.68% | 3.2x | 7.35% | 1.02e-04 | 1.14e-04 | 7.25e-03 | 3595 / 17 | 0.0e+00 | 3595 / 17 |
| 9 | 0.0005 | 10.5% | 13.51% | 16.78% | 6.0x | 4.63% | 0.00e+00 | 0.00e+00 | 4.33e-03 | 1300 / 0 | 0.0e+00 | 1300 / 0 |
| 9 | 0.001 | 9.7% | 14.33% | 17.84% | 5.6x | 4.93% | 2.00e-05 | 2.00e-05 | 1.74e-02 | 5201 / 2 | 0.0e+00 | 5201 / 2 |
| 11 | 0.0005 | 21.3% | 7.40% | 9.12% | 11.0x | 2.42% | 0.00e+00 | 0.00e+00 | 4.10e-03 | 820 / 0 | 2.9e-247 | 820 / 0 |
| 11 | 0.001 | 18.3% | 8.59% | 10.57% | 9.5x | 2.79% | 0.00e+00 | 0.00e+00 | 1.78e-02 | 3555 / 0 | 0.0e+00 | 3555 / 0 |
| 15 | 0.0005 | 32.2% | 3.02% | 3.68% | 27.1x | 0.92% | 0.00e+00 | 0.00e+00 | 7.46e-03 | 746 / 0 | 5.4e-225 | 746 / 0 |
| 15 | 0.001 | 23.5% | 4.42% | 5.38% | 18.6x | 1.34% | 0.00e+00 | 0.00e+00 | 3.36e-02 | 3362 / 0 | 0.0e+00 | 3362 / 0 |

**`[syn f=0.6]`.**

| d | p | fwd windows fully resolved locally | data ratio | data ratio +addr | reduction (+addr) | flag-list ratio | full MWPM | baseline + MWPM | Hybrid | Hybrid vs baseline b / c | sign-test p | vs full MWPM b / c |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 0.0005 | 0.0% | 25.23% | 30.60% | 3.3x | 6.99% | 6.00e-06 | 1.00e-05 | 1.61e-03 | 805 / 2 | 7.6e-238 | 805 / 2 |
| 7 | 0.001 | 0.0% | 25.68% | 31.21% | 3.2x | 7.10% | 1.02e-04 | 1.14e-04 | 7.24e-03 | 3593 / 17 | 0.0e+00 | 3593 / 17 |
| 9 | 0.0005 | 10.7% | 13.34% | 16.66% | 6.0x | 4.53% | 0.00e+00 | 0.00e+00 | 4.34e-03 | 1301 / 0 | 0.0e+00 | 1301 / 0 |
| 9 | 0.001 | 10.1% | 14.03% | 17.58% | 5.7x | 4.76% | 2.00e-05 | 2.00e-05 | 1.74e-02 | 5205 / 2 | 0.0e+00 | 5205 / 2 |
| 11 | 0.0005 | 21.1% | 7.38% | 9.13% | 11.0x | 2.38% | 0.00e+00 | 0.00e+00 | 4.10e-03 | 820 / 0 | 2.9e-247 | 820 / 0 |
| 11 | 0.001 | 18.3% | 8.42% | 10.43% | 9.6x | 2.70% | 0.00e+00 | 0.00e+00 | 1.78e-02 | 3557 / 0 | 0.0e+00 | 3557 / 0 |
| 15 | 0.0005 | 31.3% | 3.05% | 3.73% | 26.8x | 0.91% | 0.00e+00 | 0.00e+00 | 7.46e-03 | 746 / 0 | 5.4e-225 | 746 / 0 |
| 15 | 0.001 | 23.4% | 4.28% | 5.24% | 19.1x | 1.27% | 0.00e+00 | 0.00e+00 | 3.38e-02 | 3377 / 0 | 0.0e+00 | 3377 / 0 |

## D5. Safety at scale (`experiments/phase5_run.py D5`)

d = 11, p = 1e-3, **20,000,000 shots** (0.63 h, shot target reached). Upper bounds are one-sided 95% Clopper-Pearson, per window (all windows in the denominator).

**Upstream residual (baseline: upstream + MWPM).** End-to-end errors: full MWPM 67, baseline + MWPM 67, Hybrid 356600.

| variant |  | coverage | traffic reduction | new wrong (gross) | 95% UB gross | b / c | 95% UB on b | sign-test p | agrees with full MWPM |
|---|---|---|---|---|---|---|---|---|---|
| baseline | -- | 70.700% | -- | 0 | -- | -- | -- | -- | -- |
| LocalDecode(k=6, g=4, strict=g/2) | selected | 76.060% | 1.224x | 176 | 9.97e-06 | 176 / 0 | 9.97e-06 | 2.1e-53 | 99.9836% |
| LocalDecode(k=8, g=2, strict=none) |  | 87.198% | 2.289x | 174667 | 8.77e-03 | 174661 / 12 | 8.77e-03 | 0.0e+00 | 94.7064% |
| LocalDecode(k=4, g=2, strict=none) |  | 87.196% | 2.288x | 174585 | 8.76e-03 | 174579 / 12 | 8.76e-03 | 0.0e+00 | 94.7082% |
| LocalDecode(k=2, g=2, strict=none) |  | 87.022% | 2.258x | 169795 | 8.52e-03 | 169789 / 12 | 8.52e-03 | 0.0e+00 | 94.7985% |
| LocalDecode(k=8, g=3, strict=none) |  | 80.030% | 1.467x | 20933 | 1.06e-03 | 20930 / 6 | 1.06e-03 | 0.0e+00 | 98.8780% |
| LocalDecode(k=4, g=3, strict=none) |  | 80.029% | 1.467x | 20927 | 1.06e-03 | 20924 / 6 | 1.06e-03 | 0.0e+00 | 98.8782% |
| LocalDecode(k=8, g=4, strict=none) |  | 76.184% | 1.230x | 2591 | 1.34e-04 | 2590 / 0 | 1.34e-04 | 0.0e+00 | 99.7639% |
| LocalDecode(k=4, g=4, strict=none) |  | 76.184% | 1.230x | 2590 | 1.34e-04 | 2589 / 0 | 1.34e-04 | 0.0e+00 | 99.7639% |
| Hybrid / PartialForward (any k, g, m) |  | -- | -- | -- | -- | 356569 / 36 | 1.79e-02 | 0.0e+00 | -- |
| joint residual (reference) |  | -- | -- | -- | -- | 12125 / 34 | 6.15e-04 | 0.0e+00 | -- |

**`[syn f=0.6]` (baseline: Pinball + R + MWPM).** End-to-end errors: full MWPM 67, baseline + MWPM 67, Hybrid 356989.

| variant |  | coverage | traffic reduction | new wrong (gross) | 95% UB gross | b / c | 95% UB on b | sign-test p | agrees with full MWPM |
|---|---|---|---|---|---|---|---|---|---|
| baseline | -- | 73.493% | -- | 0 | -- | -- | -- | -- | -- |
| LocalDecode(k=6, g=4, strict=g/2) | selected | 78.319% | 1.223x | 207 | 1.16e-05 | 207 / 0 | 1.16e-05 | 9.7e-63 | 99.9786% |
| LocalDecode(k=8, g=2, strict=none) |  | 88.526% | 2.310x | 177486 | 8.91e-03 | 177480 / 12 | 8.91e-03 | 0.0e+00 | 94.0964% |
| LocalDecode(k=4, g=2, strict=none) |  | 88.524% | 2.310x | 177439 | 8.91e-03 | 177433 / 12 | 8.91e-03 | 0.0e+00 | 94.0974% |
| LocalDecode(k=2, g=2, strict=none) |  | 88.402% | 2.285x | 173765 | 8.72e-03 | 173759 / 12 | 8.72e-03 | 0.0e+00 | 94.1723% |
| LocalDecode(k=8, g=3, strict=none) |  | 81.847% | 1.460x | 21895 | 1.11e-03 | 21892 / 6 | 1.11e-03 | 0.0e+00 | 98.6893% |
| LocalDecode(k=4, g=3, strict=none) |  | 81.846% | 1.460x | 21893 | 1.11e-03 | 21890 / 6 | 1.11e-03 | 0.0e+00 | 98.6894% |
| LocalDecode(k=8, g=4, strict=none) |  | 78.449% | 1.230x | 2867 | 1.48e-04 | 2866 / 0 | 1.48e-04 | 0.0e+00 | 99.7109% |
| LocalDecode(k=4, g=4, strict=none) |  | 78.449% | 1.230x | 2867 | 1.48e-04 | 2866 / 0 | 1.48e-04 | 0.0e+00 | 99.7109% |
| Hybrid / PartialForward (any k, g, m) |  | -- | -- | -- | -- | 356958 / 36 | 1.79e-02 | 0.0e+00 | -- |
| joint residual (reference) |  | -- | -- | -- | -- | 12329 / 34 | 6.26e-04 | 0.0e+00 | -- |

## D6. Cost model (`experiments/phase5_run.py D6`)

**Analytic.** Brute force = try every way to pair the k flags with each other or with the boundary. Operations = additions plus comparisons of `src/local_decoder.brute_force` (tested against the closed form). Table entries = precomputed distances read. Not counted: finding the clusters and testing isolation.

| k flags | assignments | operations | distance-table entries |
|---|---|---|---|
| 1 | 1 | 2 | 1 |
| 2 | 2 | 5 | 3 |
| 3 | 4 | 12 | 6 |
| 4 | 10 | 31 | 10 |
| 5 | 26 | 84 | 15 |
| 6 | 76 | 245 | 21 |
| 7 | 232 | 756 | 28 |
| 8 | 764 | 2479 | 36 |

**Measured** (non-strict, time-edge rule on). Operations per window = sum over the clusters LocalDecode(k, g) would decode in that window, whether or not the window ends up resolved; windows with no qualifying cluster count as 0.

| d | p | residual | g | k | mean ops / window | 99th pct | 99.9th pct | max | mean clusters decoded / window | mean ops / window with any | 99th pct clusters | decoded clusters of size 1 | 2 | 3-4 | 5-8 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 11 | 0.0005 | upstream | 2 | 2 | 0.22 | 5 | 7 | 15 | 0.067 | 3.9 | 2 | 57.9% | 42.1% | 0.0% | 0.0% |
| 11 | 0.0005 | upstream | 2 | 4 | 0.22 | 5 | 7 | 36 | 0.068 | 4.0 | 2 | 57.8% | 42.0% | 0.3% | 0.0% |
| 11 | 0.0005 | upstream | 2 | 6 | 0.22 | 5 | 7 | 36 | 0.068 | 4.0 | 2 | 57.8% | 42.0% | 0.3% | 0.0% |
| 11 | 0.0005 | upstream | 2 | 8 | 0.22 | 5 | 7 | 36 | 0.068 | 4.0 | 2 | 57.8% | 42.0% | 0.3% | 0.0% |
| 11 | 0.0005 | upstream | 3 | 2 | 0.13 | 5 | 5 | 10 | 0.033 | 3.9 | 1 | 40.5% | 59.5% | 0.0% | 0.0% |
| 11 | 0.0005 | upstream | 3 | 4 | 0.13 | 5 | 5 | 31 | 0.034 | 3.9 | 1 | 40.4% | 59.4% | 0.2% | 0.0% |
| 11 | 0.0005 | upstream | 3 | 6 | 0.13 | 5 | 5 | 31 | 0.034 | 3.9 | 1 | 40.4% | 59.4% | 0.2% | 0.0% |
| 11 | 0.0005 | upstream | 3 | 8 | 0.13 | 5 | 5 | 31 | 0.034 | 3.9 | 1 | 40.4% | 59.4% | 0.2% | 0.0% |
| 11 | 0.0005 | `[syn f=0.6]` | 2 | 4 | 0.20 | 5 | 6 | 31 | 0.062 | 3.8 | 2 | 62.9% | 36.9% | 0.2% | 0.0% |
| 11 | 0.0005 | `[syn f=0.6]` | 2 | 8 | 0.20 | 5 | 6 | 31 | 0.062 | 3.8 | 2 | 62.9% | 36.9% | 0.2% | 0.0% |
| 11 | 0.001 | upstream | 2 | 2 | 0.82 | 7 | 10 | 19 | 0.258 | 4.1 | 2 | 61.0% | 39.0% | 0.0% | 0.0% |
| 11 | 0.001 | upstream | 2 | 4 | 0.86 | 7 | 14 | 41 | 0.260 | 4.3 | 2 | 60.5% | 38.7% | 0.8% | 0.0% |
| 11 | 0.001 | upstream | 2 | 6 | 0.86 | 7 | 14 | 245 | 0.260 | 4.3 | 2 | 60.5% | 38.7% | 0.8% | 0.0% |
| 11 | 0.001 | upstream | 2 | 8 | 0.86 | 7 | 14 | 245 | 0.260 | 4.3 | 2 | 60.5% | 38.7% | 0.8% | 0.0% |
| 11 | 0.001 | upstream | 3 | 2 | 0.45 | 5 | 10 | 12 | 0.123 | 3.9 | 1 | 45.7% | 54.3% | 0.0% | 0.0% |
| 11 | 0.001 | upstream | 3 | 4 | 0.46 | 5 | 10 | 36 | 0.123 | 4.0 | 1 | 45.4% | 54.0% | 0.6% | 0.0% |
| 11 | 0.001 | upstream | 3 | 6 | 0.46 | 5 | 10 | 84 | 0.123 | 4.0 | 1 | 45.4% | 54.0% | 0.6% | 0.0% |
| 11 | 0.001 | upstream | 3 | 8 | 0.46 | 5 | 10 | 84 | 0.123 | 4.0 | 1 | 45.4% | 54.0% | 0.6% | 0.0% |
| 11 | 0.001 | `[syn f=0.6]` | 2 | 4 | 0.73 | 7 | 14 | 36 | 0.237 | 4.1 | 2 | 66.4% | 33.1% | 0.6% | 0.0% |
| 11 | 0.001 | `[syn f=0.6]` | 2 | 8 | 0.73 | 7 | 14 | 245 | 0.237 | 4.1 | 2 | 66.4% | 33.1% | 0.6% | 0.0% |
| 15 | 0.0005 | upstream | 2 | 2 | 0.72 | 7 | 10 | 16 | 0.211 | 4.4 | 2 | 53.3% | 46.7% | 0.0% | 0.0% |
| 15 | 0.0005 | upstream | 2 | 4 | 0.73 | 7 | 12 | 41 | 0.211 | 4.5 | 2 | 53.1% | 46.6% | 0.3% | 0.0% |
| 15 | 0.0005 | upstream | 2 | 6 | 0.73 | 7 | 12 | 41 | 0.211 | 4.5 | 2 | 53.1% | 46.6% | 0.3% | 0.0% |
| 15 | 0.0005 | upstream | 2 | 8 | 0.73 | 7 | 12 | 41 | 0.211 | 4.5 | 2 | 53.1% | 46.6% | 0.3% | 0.0% |
| 15 | 0.0005 | upstream | 3 | 2 | 0.46 | 5 | 10 | 15 | 0.112 | 4.4 | 1 | 30.1% | 69.9% | 0.0% | 0.0% |
| 15 | 0.0005 | upstream | 3 | 4 | 0.47 | 5 | 10 | 36 | 0.113 | 4.5 | 1 | 30.0% | 69.7% | 0.4% | 0.0% |
| 15 | 0.0005 | upstream | 3 | 6 | 0.47 | 5 | 10 | 36 | 0.113 | 4.5 | 1 | 30.0% | 69.7% | 0.4% | 0.0% |
| 15 | 0.0005 | upstream | 3 | 8 | 0.47 | 5 | 10 | 36 | 0.113 | 4.5 | 1 | 30.0% | 69.7% | 0.4% | 0.0% |
| 15 | 0.0005 | `[syn f=0.6]` | 2 | 4 | 0.64 | 6 | 10 | 36 | 0.193 | 4.4 | 2 | 58.2% | 41.5% | 0.3% | 0.0% |
| 15 | 0.0005 | `[syn f=0.6]` | 2 | 8 | 0.64 | 6 | 10 | 36 | 0.193 | 4.4 | 2 | 58.2% | 41.5% | 0.3% | 0.0% |
| 15 | 0.001 | upstream | 2 | 2 | 2.64 | 13 | 17 | 25 | 0.804 | 5.4 | 4 | 57.0% | 43.0% | 0.0% | 0.0% |
| 15 | 0.001 | upstream | 2 | 4 | 2.83 | 15 | 36 | 50 | 0.813 | 5.8 | 4 | 56.4% | 42.5% | 1.1% | 0.0% |
| 15 | 0.001 | upstream | 2 | 6 | 2.85 | 15 | 36 | 247 | 0.813 | 5.8 | 4 | 56.4% | 42.5% | 1.1% | 0.0% |
| 15 | 0.001 | upstream | 2 | 8 | 2.85 | 15 | 36 | 247 | 0.813 | 5.8 | 4 | 56.4% | 42.5% | 1.1% | 0.0% |
| 15 | 0.001 | upstream | 3 | 2 | 1.61 | 10 | 15 | 25 | 0.409 | 4.8 | 2 | 35.5% | 64.5% | 0.0% | 0.0% |
| 15 | 0.001 | upstream | 3 | 4 | 1.71 | 10 | 31 | 43 | 0.413 | 5.1 | 2 | 35.1% | 63.9% | 1.0% | 0.0% |
| 15 | 0.001 | upstream | 3 | 6 | 1.72 | 10 | 31 | 247 | 0.413 | 5.1 | 2 | 35.1% | 63.8% | 1.0% | 0.0% |
| 15 | 0.001 | upstream | 3 | 8 | 1.72 | 10 | 31 | 247 | 0.413 | 5.1 | 2 | 35.1% | 63.8% | 1.0% | 0.0% |
| 15 | 0.001 | `[syn f=0.6]` | 2 | 4 | 2.40 | 14 | 31 | 43 | 0.740 | 5.3 | 4 | 62.3% | 36.9% | 0.8% | 0.0% |
| 15 | 0.001 | `[syn f=0.6]` | 2 | 8 | 2.41 | 14 | 31 | 245 | 0.740 | 5.4 | 4 | 62.3% | 36.9% | 0.8% | 0.0% |

## D7. Seam control (`experiments/seam_control.py`)

d = 7, p = 0.001, W = 5, **2,000,000 continuous runs**, all arms on the same runs. Per-logical-window LER, error counts in parentheses. Discordant = (arm wrong, continuous right) / (reverse).

| arm | per-window LER | vs continuous MWPM | discordant vs continuous | sign-test p | phase 3 D4 (different samples) |
|---|---|---|---|---|---|
| continuous MWPM (one decode of the whole history) | 8.72e-05 (872) | 1.00x | 0 / 0 | 1.0e+00 | 8.85e-05 (885) |
| upstream Pinball, spliced frame (forwarded windows decoded jointly) | 3.09e-04 (3089) | 3.54x | 2264 / 47 | 0.0e+00 | 3.19e-04 (3184) |
| upstream Pinball, raw-history fallback | 8.92e-05 (892) | 1.02x | 26 / 6 | 5.4e-04 | 9.19e-05 (919) |
| **MWPM window by window, no predecoder, closed cuts (the missing control)** | 1.42e-02 (137848) | 162.60x | 137109 / 133 | 0.0e+00 | not run |
| MWPM window by window, open cuts (extra control) | 3.38e-02 (316028) | 387.70x | 315445 / 289 | 0.0e+00 | not run |

Upstream spliced: 3025 of 3089 errors are in runs that mix resolved and forwarded windows (61.3% of runs are mixed; 37.9% resolve every window).

![seam control](artifacts/phase5/plots/d7_seam_control.png)

<!-- PHASE5:END -->

<!-- PHASE8:BEGIN -->
# Phase 8: real analog readout data (branch `real-soft`)

Written 2026-12-16. Analysis of public data only (Zenodo 10.5281/zenodo.13961129, Caune et al.,
arXiv:2410.05202); no simulation. Code in `real_soft/`, one command `./run_phase8.sh`, JSON in
`artifacts/phase8/<part>/`, plots in `artifacts/phase8/plots/`. Data description: `docs/phase8_data.md`.
Predictions (committed first): `docs/phase8_predictions.md`. Physics hypotheses (committed before D2):
`docs/phase8_physics_hypotheses.md`.

**Limits, which apply to every number below.** One device (Rigetti Ankaa-2). A small experiment: 8 qubits
(4 ancillas, 4 data qubits; one 9-qubit run), 4 to 26 rounds in the main dataset (28 in the 9-qubit run, 2 to 9 in
the fast-feedback runs). It is a 2x2 *stability experiment*, not a distance-3-or-larger surface-code memory, so
Pinball itself cannot run on it. There are no known answers inside the error-correction runs. Known prepared
states exist for **one qubit only** (qubit 50, 10,000 shots per setting, one day).

Vocabulary. *Soft value*: the analog number behind one readout. *Flag*: a detection event (a parity check that
changed). *FPR*: share of correct readouts that get flagged as suspicious. *f_hard*: share of misreads that are
not flagged at that FPR. *Width*: standard deviation of one readout cluster along the discriminating axis; all
positions are given in widths. Data groups: `s8` = stability-8 without resets (2024-06-14, 12 groups of
100,000 shots, 4 to 26 rounds); `s8r` = with unconditional resets (same day, 6 groups); `s9` = 9-qubit run
(2024-05-09, 28 rounds); `ff` = fast-feedback file (2024-07-17; 1,000-shot groups plus the qubit-50
calibration `ff/reference_data`).

## Q1. What a soft measurement is

One complex number per readout (integrated I + iQ), already rotated so that the hard bit is exactly
`Re(z) > c` with one constant c per qubit and group (c = 0 in `s8`, `s8r`, `ff`). The imaginary part is the
orthogonal quadrature and has the same mean for states 0 and 1. Thresholding reproduces the stored hard bits
with zero disagreements, except inside a few blocks of consecutive shots (0.17% to 0.23% of shots in 2 of 12
`s8` groups, up to 0.4% in `s8r`, about 14% in `s9`) where one qubit's soft values are the right readouts in
the wrong order; those shots are excluded. Prediction P1 (complex pair, agreement >= 99.9%): correct outside
the blocks, and the blocks were not anticipated.

The stored threshold is not midway between the clusters: it sits below the midpoint by 0.11 (q36), 0.19 (q38),
0.27 (q50) widths and above by 0.04 (q52) in `s8`, and by -0.35 widths on qubit 50 in `ff/reference_data`.

## Q2. Real f_hard at matched FPR

**Qubit 50, known prepared states** (`ff/reference_data`, `measurement_fidelity` plus the first reading of
`double_measurement`, 20,000 shots per prepared state, 1,692 misreads). Clusters are 4.41 widths apart.
Assignment error: prepared 0 read 1 = 3.28% [2.95, 3.65]; prepared 1 read 0 = 5.34% [4.92, 5.80]
(`measurement_fidelity` alone, 10,000 shots each). The paper prints its confusion matrix (Fig. S4e) only as a
plot; the same shots reproduce its Fig. S4d points to within 0.0004.

Score = distance of the soft value from the stored threshold (the device classifier's own posterior ranks
readouts the same way). Flag band set so that 1% or 3% of correct readouts are flagged.

| qubit 50, `ff/reference_data` | FPR 1% | FPR 3% |
|---|---|---|
| f_hard, prepared 1 read 0 (1,036 misreads) | 0.938 [0.922, 0.951] | 0.809 [0.784, 0.832] |
| f_hard, prepared 0 read 1 (656 misreads) | 0.724 [0.689, 0.757] | 0.442 [0.405, 0.480] |
| **f_hard, both directions pooled** | **0.855 [0.838, 0.871]** | **0.667 [0.644, 0.689]** |
| pooled, with preparation-error correction | 0.829 [0.807, 0.848] | 0.610 [0.589, 0.632] |
| pooled, alternative score: band on the 1 side of the threshold only | 0.760 | 0.663 |
| what pure Gaussian overlap at this separation would give | 0.34 | 0.16 |

Full curve, pooled f_hard vs FPR (same data): 0.1% 0.98; 0.5% 0.92; 1% 0.855; 2% 0.75; 3% 0.667; 5% 0.56;
10% 0.43; 20% 0.29; 50% 0.12. Using `measurement_fidelity` alone (10,000 per state) gives 0.850 and 0.681.

Preparation errors: the fit puts 1.34% of prepared-1 shots inside cluster 0 and 0.07% of prepared-0 shots
inside cluster 1. For prepared 1 this cannot be separated from a decay before or at the very start of
integration, so the corrected row is a lower bound on what a predecoder would face.

**Other qubits (no known states exist).** Model-based estimate: fit two Gaussians plus a between-cluster
shoulder to each qubit's unlabeled readouts, attribute the shoulder to 1-to-0 state changes, and compute f_hard
from the fitted model. Checked on qubit 50's calibration readouts with labels discarded: the model gives 0.777 /
0.552 (FPR 1% / 3%) against the supervised preparation-corrected 0.829 / 0.610, so **the model-based numbers
run 0.05 to 0.06 low**.

| qubit, `s8` (median of 12 groups) | separation (widths) | model misread 0->1 / 1->0 | model f_hard FPR 1% | FPR 3% |
|---|---|---|---|---|
| 36 (ancilla) | 4.04 | 2.8% / 6.7% | 0.835 | 0.645 |
| 38 (ancilla) | 3.60 | 5.4% / 6.3% | 0.857 | 0.666 |
| 50 (ancilla) | 4.37 | 2.7% / 5.8% | 0.825 | 0.634 |
| 52 (ancilla) | 3.35 | 4.3% / 10.4% | 0.888 | 0.724 |
| 37, 43, 45, 51 (data, final readout) | 6.72, 5.82, 4.78, 6.80 | 0.1-2.1% / 6.6-16.9% | 0.819, 0.904, 0.854, 0.809 | 0.630, 0.764, 0.684, 0.631 |
| **median of 8 qubits** | | | **0.845** | **0.656** |

Against predictions: P2 (0.70, range 0.60-0.80 at FPR 1%) is **wrong** for the threshold-centred score (0.855)
and inside the range only for the one-sided score (0.76). P3 (0.45 at FPR 3%) is **wrong** (0.667). P4
(1-to-0 harder by at least 0.10) correct (0.21 and 0.37 harder). P5 (correction lowers f_hard by 0.05-0.20):
0.026 at FPR 1%, 0.057 at FPR 3%, so half right. The device is harder than I predicted.

## Q3. Which error types the analog signal separates

Per-qubit table (qubit 50, `ff/reference_data`, 20,000 shots per prepared state; shares from the fitted
mixture's responsibilities):

| share of misreads | prepared 1 read 0 (5.2% of shots) | prepared 0 read 1 (3.3% of shots) | pooled |
|---|---|---|---|
| noise-like (own cluster's tail crosses the threshold) | 9% | 95% | 42% |
| decay-like (on the segment between the clusters) | 66% | 3% | 42% |
| inside the wrong cluster (early state change or preparation error) | 25% | 2% | 16% |
| leakage-like (more than 4 widths off the axis) | 0% | 0% | 0% (3 points seen, 2.5 expected by chance) |
| unexplained (excess over the fit) | 0.04% | 0% | |

- **Noise and state change are both large, and they are not symmetric.** Noise misreads: 3.1% of prepared-0
  shots but 0.45% of prepared-1 shots, because the stored threshold sits toward cluster 0. State-change
  misreads: 4.7% of prepared-1 shots, 0.2% of prepared-0 shots.
- **T1 check.** `delays` gives T1 = 13.2 +- 1.0 us (free offset; paper 13 +- 1) or 14.2 us with the offset fixed.
  With a 964 ns readout pulse this predicts that 6.6% of prepared-1 shots decay during readout and about 3.3%
  are misread; the fitted between-cluster shoulder holds 8.1% of prepared-1 shots (an effective window of
  1.2 us) and state-change misreads are 4.7%. P6 (T1 explains the excess within a factor 2): correct. The raw
  asymmetry (5.3% vs 3.3%, ratio 1.6) understates decay because the threshold placement trades it against noise.
- **Geometry.** Between-cluster points of prepared 1 have the same orthogonal-quadrature distribution as
  cluster 1 (KS p = 0.05; mean shift 0.03 +- 0.03 widths): decays lie on the segment.
- **Position along the segment tells whether the qubit has already decayed** (`double_measurement`,
  prepared 1): P(second reading = 1) is 0.91 when the first reading is deep in cluster 1, 0.64 when it is 0 to
  0.5 widths above the threshold, 0.31 when 0 to 0.5 widths below, and 0.04 when more than 1 width below
  (the same as for prepared 0).
- **State changes between two readings**: P(second = 0 | first = 1) = 11.8% [11.2, 12.5] (prepared 1);
  P(second = 1 | first = 0) = 3.7% [3.4, 4.1] (prepared 0, equal to the plain 0-to-1 noise misread rate).
  Both readings confident and opposite: 1 then 0 in 4.9% of confident-1 first readings; 0 then 1 in 0.12%. P13
  (5 to 10 points more change after a 1): correct (8.1 points).
- **Leakage** is not visible in the qubit-50 calibration (single readout). It is visible in the
  error-correction runs: see Q5. P7: correct (off-axis cluster on 3 of 4 ancillas; qubit 50 exceeds the
  predicted 0.5-3%).
- **What a single soft value cannot do.** The shoulder never reaches a responsibility of 0.5 anywhere on the axis
  (maximum 0.14 to 0.37 on the four ancillas): in the middle, noise and decay overlap, and decays early in the
  readout sit inside the wrong cluster. So one value does not identify the type of an individual misread; it
  only shifts the odds. P11 (noise is the majority of misreads): **wrong**, noise-like is 42%.

## Q4. Does low confidence predict a flag?

C1 checks first. Detection fractions per round and ancilla reproduce `defect_rates_per_round.txt` to within
0.0002 (`s8`, 26 rounds). The FPGA decoder column reproduces `lep_fpga.txt` exactly in groups with no excluded
shots. Hard-flag matching with the paper's noise model (p = 0.03) is within 0.0015 of `lep_mwpm.txt` in all 11
published groups. Detectors without reset are readout t XOR readout t-2 of one ancilla, so the two flags that
share a readout are two rounds apart, not consecutive (documented in `docs/phase8_data.md`).

**Yes, at the predicted strength.** P(flag) by the lowest confidence among a detector's two readouts (`s8`,
16 rounds, pooled over the 4 ancillas, 5.6M detectors): 0.483 within 0.1 widths of the threshold, 0.440
(0.1-0.25), 0.383 (0.25-0.5), 0.332 (0.5-0.75), 0.302 (0.75-1), 0.283 (1-1.5), 0.275 (1.5-2), 0.268 (2-3),
0.244 (beyond 3).

| enrichment = P(flag given a flagged readout) / P(flag given none) | FPR 1% | FPR 3% |
|---|---|---|
| `s8`, pooled over ancillas, range over the 12 groups | 1.52 to 1.66 | 1.45 to 1.58 |
| `s8`, 16 rounds: q36 / q38 / q50 / q52 | 1.69 / 1.62 / 1.55 / 1.52 | 1.59 / 1.58 / 1.46 / 1.49 |
| `s8`, 16 rounds, pooled: P(flag) flagged vs not | 0.476 vs 0.300 | 0.457 vs 0.300 |
| `s8r` (with resets), range over 6 groups | 1.47 to 1.56 | 1.43 to 1.50 |
| `ff` (1,000 shots per group; +-0.05 to 0.08) | 1.33 to 1.52 | 1.27 to 1.43 |
| `s9` (9-qubit run; flags near 45%, close to random) | 1.11 | 1.10 |

Standard errors on the `s8` and `s8r` pooled values are 0.003 to 0.011. Only 3.7% to 4.0% of detectors have a
readout flagged at FPR 1% (9.4% to 10.3% at FPR 3%). P8 (1.5 at FPR 1%, 1.35 at FPR 3%): correct at 1%, inside
the stated range at 3% but above the point value.

**C3, f_hard without known answers** (`s8`, flag pairs two rounds apart on one ancilla sharing readout t;
0.04M to 1.12M pairs per group). Only 15% to 16% of such pairs are in excess of chance coincidence, because
flags are frequent (29% to 32%).

| `s8`, pooled ancillas, range over 12 groups | FPR 1% | FPR 3% |
|---|---|---|
| share of all pairs whose shared readout is NOT flagged (raw) | 0.943 to 0.955 | 0.876 to 0.895 |
| isolated pairs only (no other flag nearby on that ancilla) | 0.897 to 0.931 | 0.773 to 0.853 |
| corrected for coincidental pairs: estimate of f_hard | 0.72 to 0.80 | 0.42 to 0.56 |
| calibration (B2, qubit 50): noise-type misreads only (prepared 0 read 1) | 0.72 | 0.44 |
| calibration (B2, qubit 50): all misreads | 0.855 | 0.667 |

The corrected estimate matches the calibration value for **noise-type** misreads and is below the all-misread
value. That is expected: a pair two rounds apart is the signature of a pure classification error; a decay
during readout also changes the ancilla state and produces flags in consecutive rounds instead, so it is not in
this sample. Other sources of such pairs: chance coincidence (the correction assumes independence, which
flag clustering violates), data-qubit and gate errors that happen to repeat, and leakage. Read it as an estimate.
In `s8r` the same estimate is 0.79 to 0.89 and 0.54 to 0.76: with resets an ancilla flip before measurement
gives the same pair as a classification error and carries no soft warning.

**C4, inferred type of each flag** (`s8`, share of flags, pooled over ancillas, range over groups; the share of
non-flags in the same category is the control):

| category | share of flags | share of non-flags | P(flag) in category |
|---|---|---|---|
| a readout in the FPR-3% borderline band | 13.9% to 14.3% | 7.4% to 8.2% | 0.43 to 0.45 |
| decay-like: a readout on the shoulder but outside the band | 0% to 5.7% (qubit 50 only: 11.6% at 26 rounds) | 0% to 3.5% | 0.40 to 0.45 |
| leakage-like: a readout (or the previous one) in the off-axis cluster | 1.3% to 2.6% (q50: 8.0% at 26 rounds; q36, q52: 0.5%, 0.7%; q38: none) | 0.9% to 2.7% | 0.31 to 0.38 |
| confident on all readouts (most likely gate or data errors) | 78% to 85% (q50 at 26 rounds: 67%) | 86% to 92% | 0.27 to 0.30 |

About four flags in five come with no analog warning at all. Within the borderline band the expected shoulder
(decay) share is 14% to 32% depending on the qubit.

**C5, time structure** (`s8`, 26 rounds unless stated).
- Drift of cluster centres across the 100,000 shots of a group (20 blocks): 0.01 to 0.04 widths on the
  ancillas (block noise 0.004), 0.05 to 0.2 on the data qubits' single readout. Centres change by at most
  0.04 widths between round 1 and round 26. P12 (below 0.2 widths within a run; larger between days): correct;
  between days the threshold offset moves by 0.2 to 0.4 widths (q36: +0.31 in May, -0.11 in June, -0.32 in July).
- Runs of low-confidence readouts on one qubit: P(two consecutive rounds both in the FPR-3% band) exceeds the
  shuffled value by 2% to 4% on q36, q38, q52 (1.6 to 3.3 sigma) and by 16% on q50 (13 sigma).
- Off-axis readouts on q50 persist: P(off-axis at t+1 given off-axis at t) = 0.22 against a base rate of 0.03;
  population rises from 0.8% in round 1 to 4.0% by round 26 (`s8`); with resets it levels at 2.4% (`s8r`).
- Several qubits degrading together: not seen. Rounds with all four ancillas in the low-confidence band:
  1.0e-5 observed, 0.7e-5 if independent; 21 shots above the shuffled 99.99th percentile against 10 expected.

**C6, soft decoding check** (minimum-weight matching; per-shot re-weighting of measurement-error edges from the
confidence score; **all shots, no subsampling**; logical error probability, standard error 0.0013):

| `s8`, detector rounds (rounds - 1) | hard, this work | hard, published | soft, this work | soft, published |
|---|---|---|---|---|
| 5 | 0.2863 | 0.2876 | 0.2659 | 0.2682 |
| 9 | 0.2497 | 0.2485 | 0.2273 | 0.2275 |
| 15 | 0.2306 | 0.2295 | 0.2071 | 0.2075 |
| 21 | 0.2076 | 0.2070 | 0.1837 | 0.1824 |
| 25 | 0.2012 | 0.2001 | 0.1796 | 0.1762 |

Soft decoding lowers the logical error probability in all 12 `s8` groups, by 3.8% (3 detector rounds) to 11.5%
relative (7% to 11.5% from 5 detector rounds on); my soft numbers are within 0.0035 of the published ones.
P10 (improves everywhere, 5-12%, hard within 0.01 of published): correct except for the shortest group.
Two caveats. (1) "Hard" is matching on the paper's circuit-noise graph; "soft" follows the paper and uses a
graph with weights estimated from flag correlations, which by itself (hard flags) does *worse* in my
implementation (0.259 at 9 detector rounds), so the matched comparison on one graph is circuit graph hard
0.2497 vs circuit graph soft 0.2304 (7.7%). (2) With resets (`s8r`), the paper's literal rule (replace the
edge weight) is worse than hard decoding from 11 detector rounds on (0.220 vs 0.214 at 11), because there the
time-like edge also carries ancilla flips; combining the per-shot probability with the rest of the edge gives
0.206 (published 0.201).

## Q5. Other physical structure, and information beyond the hard bit

**Information measure (D3).** Conditional mutual information between one readout's binned soft value and flags,
given its hard bit, plug-in estimate minus a shuffled baseline (soft values permuted within each hard-bit
class), mean over the 4 ancillas, `s8`:

| bits per readout | 10 rounds | 16 rounds | 26 rounds | shuffled baseline (already subtracted) |
|---|---|---|---|---|
| (i) the two flags built from that readout, along-axis value only | 0.0118 | 0.0106 | 0.0097 | 0.00002 to 0.00009 |
| (i) same, adding the orthogonal quadrature | 0.0122 | 0.0111 | 0.0103 | 0.0002 to 0.0007 |
| (ii) flags in rounds t+1 and t+3 (do not contain the readout) | 0.0008 | 0.0011 | 0.0012 | 0.0002 to 0.0007 |
| flags of the other three ancillas in the same round | 0.0002 | 0.0003 | 0.0004 | 0.0004 to 0.0016 |

The headline is **0.010 to 0.012 bits per readout** about its own flags, out of 1.75 bits of flag entropy
(0.6%); every entry in rows (i) and (ii) is more than 25 baseline standard deviations above zero. Per ancilla at
26 rounds: 0.0089 (q36), 0.0131 (q38), 0.0105 (q50), 0.0085 (q52). With resets (`s8r`): 0.0074 to 0.0095 for own
flags, 0.0008 to 0.0010 for later flags. In the 9-qubit run: 0.0018. P9 (0.005, range 0.002-0.02, baseline below
0.0005): correct for own flags. P9's second half (later flags not clearly above baseline) is **wrong**: 0.001
bits is small but resolved; on qubit 50 it is 0.0027, mostly from the orthogonal quadrature.

**Unsupervised look (D3).** Random-start mixtures with 2, 3, 4 components (`s8`, 26 rounds, 200,000 readouts
per qubit): on q36, q38, q52 the third component lands between the two clusters (weight 0.2 to 0.27, i.e. it
absorbs the overlap and shoulder) and does not improve BIC; on q50 it is the off-axis cluster (BIC better by
2,100). Data qubits 37 and 51 (final readout) show a distinct third cluster 1.9 to 2.9 widths off the axis
holding 8% to 12% of readouts (BIC better by 6,300 to 14,900), at every number of rounds. Points farther than
4.5 widths from every component: 79 to 137 per 2.6M readouts against 104 expected by chance; no shot has two.

**Ranked table of effects (D4).** "Qubits" counts the four ancillas unless stated.

| # | Effect | Size | Qubits | What hardware could do with it | What it needs | Verdict |
|---|---|---|---|---|---|---|
| 1 | Borderline value: readout near the threshold is likely wrong | P(flag) 0.48 within 0.1 widths vs 0.24 beyond 3; enrichment 1.5-1.7; 0.010-0.012 bits per readout; soft decoding -8% to -11% logical error | 4/4 | flag the reading; weight it in a decoder | a second threshold | **strong** |
| 2 | The warning is one-sided: a borderline 1 is wrong far more often than a borderline 0 | P(flag) 0.56-0.62 just above the threshold vs 0.35-0.42 just below; a band on the 1 side only raises the enrichment for the two-flag signature from 2.3-2.8 to 3.0-3.7 at the same flag budget; qubit-50 f_hard at FPR 1% 0.855 -> 0.76 (no gain at FPR 3%) | 4/4 | flag better for the same budget | one comparator instead of two | **strong** |
| 3 | State change during readout (decay shoulder on the segment) | 8% of prepared-1 shots, 58% of qubit-50 misreads; shoulder 10% to 18% of state-1 readouts on the ancillas | 4/4 | shift the odds of "decay" vs "noise"; not flag it: most of it sits where it looks confident | second threshold | strong physics, **weak** lever |
| 4 | Soft value predicts the next round's flag (which does not contain that readout) | P(flag at t+1) 0.39 for a borderline 1 vs 0.29-0.32 for confident readouts (q50); 0.001 bits per readout | 4/4 (q50 largest) | predict an upcoming flag; tell decay (flags in consecutive rounds) from misclassification (flags two rounds apart) | one carried bit per ancilla | **weak** |
| 5 | Off-axis third cluster (leakage-like), always read as 1 | q50: 1.7% to 4.6% of readouts, grows 0.8% -> 4.0% over 26 rounds, persists (0.22 vs 0.03); q36, q52: 0.2% to 0.8%; q38: none. It *lowers* its own flag rate two rounds later (0.25 vs 0.31) and raises neighbours' by 3 to 5 points for 3+ rounds. Data qubits 37, 51: 8% to 12% | 1/4 clear, 2/4 faint | identify the error type; herald a leaked ancilla | the second quadrature: one more comparator, plus a 1-bit state machine | **strong on q50, weak elsewhere** |
| 6 | Stored threshold is below the equal-posterior point | moving it up 0.1 to 0.2 widths: detection fraction -0.5 points, logical error -1% to -2% relative; history-dependent threshold: the same | 4/4 | correct the reading | per-qubit offset register, or a 1-bit state machine | **weak** |
| 7 | Drift between days | threshold offset moves 0.2 to 0.4 widths between May, June, July; within a run 0.01 to 0.04 | 4/4 | keep the threshold centred | per-qubit running average | **weak** (absent within a run) |
| 8 | Memory between consecutive readouts | centre shift with previous bit 0.005 to 0.02 widths (floor 0.05); noise correlation 0.010 to 0.024 | 4/4 | nothing useful | - | **absent** (below floor) |
| 9 | Crosstalk between simultaneously read ancillas | centre shift <= 0.005 widths along, <= 0.013 across; noise correlation <= 0.0012 (null 0.0007) | 0/12 pairs | nothing | - | **absent** |
| 10 | Unequal widths, anisotropy, tails | state 0: across/along width 1.005 to 1.010, no correlation; widths of 0 and 1 equal within 2.5%; state 1 is 5% to 21% wider across (the off-axis cluster) | - | nothing beyond #5 | - | **absent** |
| 11 | Rare multi-qubit events | none above chance | 0 | nothing | - | **absent** |

All hypotheses could be tested because the soft value is two-dimensional. Tests that rest on known states
(decay geometry, decay time) are for qubit 50 only. The single most exploitable effect is #1 with #2: one extra
comparator per readout, placed above the threshold.

## Q6. What the measured values imply for phases 2 to 6

Device values (qubit 50 with known states; other qubits model-based, see Q2):

| quantity | measured | what the simulations assumed |
|---|---|---|
| cluster separation | 3.35 to 4.37 widths (ancillas) | synthetic Gaussian model |
| readout error | 3.3% (0 read 1) and 5.3% (1 read 0) on q50; 3% to 10% across ancillas (model) | 0.1% to 2% (phase 6 grid); 1.2% (`[cal]`, `[device]`) |
| f_hard at FPR 1% | 0.855 (q50), 0.845 (median, model) | 0, 0.5, 0.6 |
| f_hard at FPR 3% | 0.667 (q50), 0.656 (median, model) | 0, 0.5, 0.6 |
| share of misreads that are state changes | 58% (q50) | 0 in `[syn]`; T1 = 20 to 100 us with trace readout in phase 4b |
| leakage-like population | 0 in calibration; up to 4.6% on one ancilla after 26 rounds | not modelled |
| state change between two readouts | 11.8% (1 to 0), 3.7% (0 to 1, noise) | not modelled |
| information beyond the hard bit | 0.010 to 0.012 bits per readout | not measured in simulation |

**Lookup, not a result.** The following takes rows from the phase 2, 4b and 6 tables and reads them at the
measured f_hard. It is a different device (Ankaa-2, T1 = 13 us) and a different code (a 2x2 stability
experiment, not a surface-code memory) from the simulations, and the device's readout error is 3 to 50 times
the simulated range, so no row is a close match.

- Phase 2, stage R coverage gain at d = 15, p = 1e-3: +10.67 pp `[syn f=0]`, +4.62 pp `[syn f=0.6]`, +5.75 pp
  `[cal]` (f_hard = 0.5). Those ran at a false-alarm rate near 10%, where the measured f_hard on qubit 50 is
  0.43. Phases 1 to 3 found gains roughly linear in (1 - f_hard), so the nearest rows are `[syn f=0.6]` and
  `[cal]`: about **+5 to +6 pp at an FPR of 10%**, which phase 4b showed is not a safe operating point.
- Phase 4b, stage R at matched FPR `[trace T1=50]`, d = 15: +3.11 pp at FPR 1%, +4.1 to +4.4 pp at FPR 3%.
  That model's f_hard was not 0.85 / 0.67; scaling the phase-6 f_hard = 0.5 result by (1 - f_hard) gives
  about 0.3x at FPR 1% and 0.66x at FPR 3%.
- Phase 6, nearest regime "extreme (2% readout error)": R gain +0.9 to +2.9 pp at f_hard = 0.5, FPR 3%; the
  10M-shot point at d = 11 was +3.19 pp. At the measured f_hard = 0.667 the same rows scale to about
  **+0.6 to +1.9 pp** (and about +2.1 pp for the d = 11 point). At FPR 1% (f_hard = 0.855): about +0.3 to +0.9 pp.

**Plainly: this device's readout is worse for soft-information methods than any simulation in phases 1 to 6
assumed.** The share of misreads with no warning is 0.85 at FPR 1% and 0.67 at FPR 3%, above the most
pessimistic value simulated (0.6); more than half of the misreads are state changes rather than noise; and the
readout error itself is several times the simulated range. Phase 6's verdict (soft information is a minor
lever for a predecoder) gets stronger, not weaker. What does survive on real data is the software result: soft
re-weighting in a full matching decoder lowers the logical error probability by 8% to 11%.

## Prediction scorecard

| # | prediction | outcome |
|---|---|---|
| P1 | complex value, threshold reproduces hard bits >= 99.9% | correct (exact), except reordered-buffer blocks, not anticipated |
| P2 | f_hard 0.70 at FPR 1% | wrong: 0.855 (0.76 with the one-sided score) |
| P3 | f_hard 0.45 at FPR 3% | wrong: 0.667 |
| P4 | 1-to-0 harder than 0-to-1 by >= 0.10 | correct |
| P5 | preparation correction lowers f_hard by 0.05 to 0.20 | half: 0.026 and 0.057 |
| P6 | T1 explains the 1-to-0 excess within a factor 2 | correct |
| P7 | leakage invisible in calibration, visible on >= 2 ancillas in runs | correct |
| P8 | flag enrichment 1.5 (FPR 1%), 1.35 (FPR 3%) | correct at 1% (1.52-1.66); in range at 3% (1.45-1.58) |
| P9 | 0.005 bits per readout; later flags at baseline | first half correct (0.010-0.012); second half wrong (0.001, resolved) |
| P10 | soft decoding improves every group by 5% to 12% | correct for 11 of 12 groups (3.8% in the shortest) |
| P11 | noise misreads are the majority | wrong: 42% |
| P12 | drift below 0.2 widths within a run, larger between days | correct |
| P13 | 5 to 10 points more state change after reading 1 | correct (8.1) |

## What failed or was changed along the way

- A first pass of parts C and D used an approximate stored threshold that was thrown off by the
  reordered-buffer blocks (off by up to 0.33 widths for q36 in one group). The threshold search was made exact,
  those shots were excluded, and everything was rerun; no number above comes from the first pass.
- My first pairwise-correlation edge estimate had a floor near zero and made hard decoding erratic (0.34 in one
  group). It now floors each edge at one fifth of its circuit-model probability. Hard decoding on that graph is
  still worse than on the circuit graph, which the paper does not report either way.
- The unsupervised 2/3/4-component fits (random starts) did not always converge to a better likelihood with
  more components on q36, q38, q52; I report where the extra component lands, not a model selection.
- The "decay-like" flag category (C4) depends on an arbitrary responsibility cut (0.2) and is only populated on
  qubit 50; treat it as indicative.
- `ff` groups have 1,000 shots; their per-group numbers carry errors of 5% to 8% and the C3 estimate is unusable there.
- Fig. S4e could not be compared number by number: the paper gives it only as a plot.

![qubit 50 calibration](artifacts/phase8/plots/B_q50_calibration.png)

![flags vs analog position](artifacts/phase8/plots/D_flags_vs_position.png)

![off-axis cluster and soft decoding](artifacts/phase8/plots/CD_leak_and_decoding.png)

<!-- PHASE8:END -->

---

# Phase 7: a Pinball-style predecoder on real Willow data, and the source of the Rigetti leakage

Branch `real-data` (off `real-soft`). Code: `real_data/` (Willow: `pinball_g.py`, `willow_run.py`,
`summarize_phase7.py`; Rigetti: `rigetti_leak.py`, `rigetti_summary.py`; tables and plots: `make_tables.py`,
`make_plots.py`). Per-configuration results: `artifacts/phase7/willow/<source>/` (one JSON per configuration,
1,848 files), `artifacts/phase7/D/` (one per Rigetti run, 19 files). Summaries:
`artifacts/phase7/summary_willow.json`, `summary_rigetti.json`, `tables.md`. Predictions written before the runs:
`docs/phase7_predictions.md` (commit 298bd89). Rule derivation: `docs/pinball_g.md`. Readout settings from the
Rigetti paper: `docs/phase7_readout_settings.md`.

Words used below. *Block*: d consecutive rounds of a run. *Resolved*: Pinball-G cleared every flag in the block.
*Forwarded*: not resolved, so the run goes to the full decoder. *Coverage*: share of blocks resolved. *MWPM*:
minimum-weight perfect matching, the reference decoder. *Prior*: the error probabilities the decoder assumes.
*Rung*: one of the benchmark's four synthetic noise models for the same circuits. *Convention (i)*: only the
detectors connected to the logical observable; *(ii)*: all detectors. *LER per cycle*: logical error rate per
round, the leaderboard's definition.

## Setup and validation

- **Data.** Willow data came from the Hugging Face dataset `ShayManor/willow-surface-code-detection-events`
  (revision 79ea4cbb): 2.33 GB in 2,102 files, checked before download. It contains what was needed for all
  420 configurations: the ideal circuits, the SI1000-noisy circuits, detection events with observable flips,
  and both shipped priors (SI1000 and Google's RL-tuned one). The Zenodo release (5.72 GB for the 105-qubit
  file) was therefore not downloaded. Raw data are in `real_data/data/` (git-ignored). The benchmark repository
  was cloned to `/data/tara/sim2real-decoder-benchmark` (symlinked from `~`) and not modified.
- **One dependency outside the brief.** The repository's `fit` rung imports a `NoiseModel` class from
  NVIDIA/Ising-Decoding. Only that repository's code (no weights, no decoder) was cloned at the commit the
  benchmark pins, into `real_data/data/third_party/`.
- **MWPM gate.** d = 3, Z basis, patch q4_5, 10 rounds, 50,000 shots, SI1000 prior: **3,635** logical errors,
  equal to the README, and identical shot by shot to the stored outcomes. Over all 84 leaderboard
  configurations (rounds 10, 13, 30) the error count equals the stored one in 84 of 84 for the SI1000 prior and
  84 of 84 for the RL-tuned prior. The resulting leaderboard numbers are reproduced exactly: 9.947 / 6.219 /
  3.661 (SI1000) and 9.517 / 6.013 / 3.547 (RL-tuned) at d = 3 / 5 / 7, in units of 1e-3 per cycle.
- **Generator gate.** Pinball-G applied to the standard Stim circuit (SI1000, p = 1e-3, d rounds, 20,000 shots,
  same shots as upstream Pinball): 97.80% against upstream 97.63% at d = 5, and 92.78% against 92.28% at d = 7
  (phase 2: 97.6% and 92.4%). Inside the 1-point tolerance. The two rule sets contain the same templates and
  the same number of stages; the remaining 0.2 to 0.5 points come from the order in which conflicting rules
  fire (attributed by elimination, not isolated). Details in `docs/pinball_g.md`.
- **Rules for Google's circuit.** Same five classes and the same number of rule templates as the standard
  circuit (d = 7, convention (i): 24 time, 35 space, 35 spacetime, 18 hook, 8 boundary), on a lattice rotated by
  45 degrees. 6 stages at d = 3, 9 at d = 5, 9 or 10 at d = 7 (10 or 11 with the RL-tuned prior). No edge spans
  more than two rounds.
- **Why the NVIDIA predecoder does badly on the leaderboard** (from arXiv:2609.04557, sections V-F and VI-C, as
  read through a fetch of the arXiv HTML): the authors attribute it to a mismatch that is not about hardware
  noise, namely that the released models were trained on synthetic noise for a different lattice layout and
  for receptive fields (9 and 13) wider than the d <= 7 codes, and are fed Willow data through a mapping onto
  that layout. They reach this by elimination, since the same gap appears on all four synthetic rungs and under
  all four orientations; they do not test the layout explanation directly.
- **Deviations from the brief.** (1) The `syndrome` rung was run for rounds 1 to 70 only (168 of 420
  configurations). The repository's estimator for that rung is quadratic in the number of error mechanisms:
  96 s at d = 7 and 30 rounds, 385 s at 70 rounds, hours at 250. Real data restricted to the same rounds are
  shown beside it. (2) Synthetic rungs use 50,000 shots per configuration (as the brief asks), sampled with the
  repository's seed rule, so they are not the repository's stored 20,000-shot samples. (3) The burst
  indicator is reported with two definitions of z, because the literal one fires in most runs (see C4).
- **Compute.** Willow: 19.4 core-hours, 49 minutes on 24 workers, 0 failures. Rigetti: about 5 core-hours, 19
  processes. No GPU. Total wall time about 70 minutes of the 3.5-hour budget.

## Q1. Coverage and accuracy on real Willow data

#### T1. Per-block coverage on real Willow data (C1)

All patches, both bases, all 15 round counts (1 to 250) pooled; blocks of d rounds. Range = lowest and highest (patch, basis).

| d | patches x bases | prior | convention | per-block coverage | range over patches and bases | forwarded blocks | first / middle / last block | stages |
|---|---|---|---|---|---|---|---|---|
| 3 | 18 | SI1000 | (i) observable-connected | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | SI1000 | (ii) all detectors | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | RL-tuned | (i) observable-connected | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 3 | 18 | RL-tuned | (ii) all detectors | 100.00% | 100.0% to 100.0% | 0.00% | 100.0% / 100.0% / 100.0% | 6 |
| 5 | 8 | SI1000 | (i) observable-connected | 80.02% | 78.1% to 82.4% | 19.98% | 83.8% / 79.9% / 77.1% | 9 |
| 5 | 8 | SI1000 | (ii) all detectors | 66.12% | 64.1% to 68.8% | 33.88% | 73.4% / 65.7% / 66.3% | 9 |
| 5 | 8 | RL-tuned | (i) observable-connected | 80.09% | 77.9% to 82.8% | 19.91% | 83.9% / 80.0% / 77.2% | 9, 10 |
| 5 | 8 | RL-tuned | (ii) all detectors | 66.16% | 64.1% to 69.0% | 33.84% | 73.5% / 65.7% / 66.4% | 9, 10 |
| 7 | 2 | SI1000 | (i) observable-connected | 45.96% | 45.2% to 46.7% | 54.04% | 51.0% / 44.7% / 57.9% | 9, 10 |
| 7 | 2 | SI1000 | (ii) all detectors | 24.70% | 24.6% to 24.8% | 75.30% | 30.5% / 22.7% / 45.5% | 9, 10 |
| 7 | 2 | RL-tuned | (i) observable-connected | 46.03% | 45.2% to 46.8% | 53.97% | 51.1% / 44.7% / 58.0% | 10, 11 |
| 7 | 2 | RL-tuned | (ii) all detectors | 24.86% | 24.9% to 24.9% | 75.14% | 30.7% / 22.9% / 45.7% | 10, 11 |

- **d = 3: 100% by construction.** Every check has a boundary rule, so every pattern is cleared and nothing is
  ever forwarded. The predecoder decides every run alone. Its cost is accuracy only (table T4).
- **d = 5: 80.0%** of blocks resolved (convention (i)); **d = 7: 46.0%**. With all detectors: 66.1% and 24.7%.
- The prior used to order the rules makes no difference to coverage (RL-tuned: 80.1%, 46.0%).
- "Last block" is often a partial block (for example 30 rounds at d = 7 leaves 2 rounds), which is why it
  resolves more often than a middle block.

#### T4. Accuracy: Pinball-G + MWPM against MWPM alone, same shots (C1, C2)

Rounds 10, 13, 30; all patches; both bases; 50,000 shots per configuration. LER per cycle = mean over configurations of (1 - (1 - 2 LER)^(1/rounds)) / 2 (the leaderboard's definition), in units of 1e-3. Discordant = shots where exactly one of the two is wrong. MWPM uses the prior named in the column; the Pinball-G rules use the SI1000 prior except in the RL row.

| d | source | prior (MWPM) | convention | runs fully resolved | wrong-resolved rate | MWPM error rate on those same runs | LER/cycle MWPM | LER/cycle Pinball-G + MWPM | ratio | discordant: P-G wrong / MWPM wrong | z |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 3 | real Willow | SI1000 | (i) | 100.00% | 15.37% (415,116) | 14.50% | 9.947 | 10.729 | 1.079 +- 0.001 | 99,549 / 75,818 | +56.7 |
| 3 | real Willow | RL-tuned | (i) | 100.00% | 15.41% (416,147) | 14.02% | 9.517 | 10.762 | 1.131 +- 0.001 | 126,107 / 88,365 | +81.5 |
| 3 | real Willow | SI1000 | (ii) | 100.00% | 15.37% (415,116) | 14.50% | 9.947 | 10.729 | 1.079 +- 0.001 | 99,549 / 75,818 | +56.7 |
| 3 | `uniform` | SI1000 | (i) | 100.00% | 14.29% (385,741) | 13.57% | 9.102 | 9.691 | 1.065 +- 0.001 | 95,641 / 76,385 | +46.4 |
| 3 | `si1000` | SI1000 | (i) | 100.00% | 2.97% (80,178) | 2.38% | 1.381 | 1.730 | 1.253 +- 0.003 | 27,531 / 11,652 | +80.2 |
| 3 | `fit` | SI1000 | (i) | 100.00% | 13.08% (353,229) | 11.89% | 7.885 | 8.849 | 1.122 +- 0.001 | 97,573 / 65,382 | +79.7 |
| 3 | `syndrome` | SI1000 | (i) | 100.00% | 12.46% (336,300) | 11.51% | 7.434 | 8.192 | 1.102 +- 0.001 | 92,097 / 66,643 | +63.9 |
| 3 | `fit` | rung's own DEM | (i) | 100.00% | 13.08% (353,229) | 11.70% | 7.742 | 8.849 | 1.143 +- 0.001 | 101,551 / 64,270 | +91.6 |
| 3 | `fit` | SI1000 | (ii) | 100.00% | 13.08% (353,229) | 11.89% | 7.885 | 8.849 | 1.122 +- 0.001 | 97,573 / 65,382 | +79.7 |
| 5 | real Willow | SI1000 | (i) | 50.24% | 4.49% (27,060) | 3.74% | 6.219 | 6.539 | 1.051 +- 0.001 | 8,932 / 4,416 | +39.1 |
| 5 | real Willow | RL-tuned | (i) | 50.45% | 4.82% (29,181) | 3.71% | 6.013 | 6.486 | 1.079 +- 0.001 | 11,664 / 4,929 | +52.3 |
| 5 | real Willow | SI1000 | (ii) | 33.50% | 3.31% (13,293) | 2.67% | 6.219 | 6.415 | 1.031 +- 0.001 | 4,642 / 2,066 | +31.5 |
| 5 | `uniform` | SI1000 | (i) | 40.67% | 8.12% (39,627) | 6.63% | 10.686 | 11.286 | 1.056 +- 0.001 | 13,812 / 6,536 | +51.0 |
| 5 | `si1000` | SI1000 | (i) | 88.86% | 0.39% (4,165) | 0.20% | 0.284 | 0.382 | 1.346 +- 0.009 | 2,458 / 468 | +36.8 |
| 5 | `fit` | SI1000 | (i) | 56.72% | 3.96% (26,977) | 3.07% | 4.602 | 4.987 | 1.084 +- 0.001 | 10,694 / 4,612 | +49.2 |
| 5 | `syndrome` | SI1000 | (i) | 54.40% | 4.16% (27,179) | 3.09% | 4.773 | 5.234 | 1.097 +- 0.001 | 11,459 / 4,476 | +55.3 |
| 5 | `fit` | rung's own DEM | (i) | 56.72% | 3.96% (26,977) | 3.09% | 4.619 | 4.998 | 1.082 +- 0.001 | 9,331 / 3,370 | +52.9 |
| 5 | `fit` | SI1000 | (ii) | 39.45% | 3.09% (14,643) | 2.30% | 4.602 | 4.858 | 1.056 +- 0.001 | 6,126 / 2,383 | +40.6 |
| 7 | real Willow | SI1000 | (i) | 22.00% | 0.64% (421) | 0.56% | 3.661 | 3.676 | 1.004 +- 0.001 | 89 / 38 | +4.5 |
| 7 | real Willow | RL-tuned | (i) | 22.05% | 0.62% (411) | 0.54% | 3.547 | 3.563 | 1.005 +- 0.001 | 101 / 45 | +4.6 |
| 7 | real Willow | SI1000 | (ii) | 9.99% | 0.33% (100) | 0.28% | 3.661 | 3.666 | 1.001 +- 0.000 | 23 / 8 | +2.7 |
| 7 | `uniform` | SI1000 | (i) | 10.86% | 2.14% (697) | 2.06% | 11.030 | 11.040 | 1.001 +- 0.000 | 134 / 109 | +1.6 |
| 7 | `si1000` | SI1000 | (i) | 75.73% | 0.02% (43) | 0.01% | 0.056 | 0.061 | 1.078 +- 0.016 | 22 / 2 | +4.1 |
| 7 | `fit` | SI1000 | (i) | 26.92% | 0.53% (424) | 0.45% | 2.673 | 2.691 | 1.007 +- 0.001 | 128 / 66 | +4.5 |
| 7 | `syndrome` | SI1000 | (i) | 25.01% | 0.60% (447) | 0.51% | 2.852 | 2.872 | 1.007 +- 0.001 | 118 / 55 | +4.8 |
| 7 | `fit` | rung's own DEM | (i) | 26.92% | 0.53% (424) | 0.44% | 2.623 | 2.642 | 1.007 +- 0.001 | 103 / 33 | +6.0 |
| 7 | `fit` | SI1000 | (ii) | 12.78% | 0.32% (124) | 0.28% | 2.673 | 2.678 | 1.002 +- 0.001 | 35 / 19 | +2.2 |

#### T4b. The same by round count, real Willow and `fit`, SI1000 prior, convention (i)

| d | source | rounds | runs fully resolved | wrong-resolved rate | MWPM error rate on those runs | LER/cycle MWPM (1e-3) | LER/cycle P-G + MWPM (1e-3) | ratio |
|---|---|---|---|---|---|---|---|---|
| 3 | real Willow | 10 | 100.00% | 9.18% (82,594 of 900,000) | 8.50% | 9.284 | 10.098 | 1.088 |
| 3 | real Willow | 13 | 100.00% | 11.84% (106,543 of 900,000) | 10.99% | 9.512 | 10.353 | 1.088 |
| 3 | real Willow | 30 | 100.00% | 25.11% (225,979 of 900,000) | 24.00% | 11.044 | 11.737 | 1.063 |
| 3 | `fit` | 10 | 100.00% | 7.96% (71,617 of 900,000) | 7.17% | 7.700 | 8.623 | 1.120 |
| 3 | `fit` | 13 | 100.00% | 10.28% (92,562 of 900,000) | 9.24% | 7.832 | 8.821 | 1.126 |
| 3 | `fit` | 30 | 100.00% | 21.01% (189,050 of 900,000) | 19.26% | 8.123 | 9.103 | 1.121 |
| 5 | real Willow | 10 | 66.19% | 2.96% (7,835 of 264,762) | 2.40% | 5.670 | 6.085 | 1.073 |
| 5 | real Willow | 13 | 58.60% | 3.82% (8,946 of 234,411) | 3.11% | 5.769 | 6.138 | 1.064 |
| 5 | real Willow | 30 | 25.94% | 9.91% (10,279 of 103,745) | 8.59% | 7.219 | 7.393 | 1.024 |
| 5 | `fit` | 10 | 71.31% | 2.59% (7,395 of 285,230) | 1.99% | 4.440 | 4.905 | 1.105 |
| 5 | `fit` | 13 | 63.93% | 3.35% (8,565 of 255,713) | 2.58% | 4.576 | 5.000 | 1.093 |
| 5 | `fit` | 30 | 34.94% | 7.88% (11,017 of 139,748) | 6.16% | 4.790 | 5.057 | 1.056 |
| 7 | real Willow | 10 | 36.27% | 0.52% (190 of 36,272) | 0.45% | 3.157 | 3.184 | 1.008 |
| 7 | real Willow | 13 | 26.17% | 0.63% (166 of 26,173) | 0.57% | 3.443 | 3.458 | 1.004 |
| 7 | real Willow | 30 | 3.56% | 1.83% (65 of 3,556) | 1.60% | 4.381 | 4.385 | 1.001 |
| 7 | `fit` | 10 | 42.14% | 0.42% (178 of 42,139) | 0.37% | 2.521 | 2.547 | 1.010 |
| 7 | `fit` | 13 | 31.73% | 0.48% (152 of 31,729) | 0.39% | 2.625 | 2.649 | 1.009 |
| 7 | `fit` | 30 | 6.88% | 1.37% (94 of 6,878) | 1.24% | 2.873 | 2.877 | 1.001 |

- Real Willow, SI1000 prior, convention (i): LER per cycle rises from 9.95 to 10.73 at d = 3 (x1.079), from
  6.22 to 6.54 at d = 5 (x1.051), and from 3.661 to 3.676 at d = 7 (x1.004).
- At d = 7 the penalty is small because only 22% of runs are decided by the predecoder at all (36% at 10
  rounds, 3.6% at 30 rounds). On the runs it does decide, it is wrong in 0.64% against MWPM's 0.56% on the same
  runs (89 against 38 discordant shots).
- With the RL-tuned prior MWPM gets better and Pinball-G does not, so the ratio grows (x1.131, x1.079, x1.005).
  The predecoder cannot use better weights; it only uses the order of the rules.

![accuracy](artifacts/phase7/plots/willow_ler.png)

## Q2. Sim-to-real gap

#### T2. Sim-to-real table: per-block coverage (C2)

Pinball-G rules from the SI1000 prior in every column. Real and the rungs use the same circuits and 50,000 shots per configuration. `syndrome` was run for rounds 1 to 70 only (6 of 15 round counts); the matching real number is in the last column.

| d | convention | real Willow | `uniform` | `si1000` | `fit` | real minus `fit` (points) | `syndrome` (rounds <= 70) | real (rounds <= 70) |
|---|---|---|---|---|---|---|---|---|
| 3 | (i) | 100.00% | 100.00% | 100.00% | 100.00% | +0.00 (per patch and basis +0.00 +- 0.00, n = 18; range +0.0 to +0.0) | 100.00% | 100.00% |
| 3 | (ii) | 100.00% | 100.00% | 100.00% | 100.00% | +0.00 (per patch and basis +0.00 +- 0.00, n = 18; range +0.0 to +0.0) | 100.00% | 100.00% |
| 5 | (i) | 80.02% | 72.63% | 96.44% | 83.28% | -3.26 (per patch and basis -3.26 +- 0.28, n = 8; range -4.6 to -2.4) | 82.59% | 80.70% |
| 5 | (ii) | 66.12% | 56.03% | 93.28% | 71.03% | -4.91 (per patch and basis -4.91 +- 0.27, n = 8; range -6.1 to -4.1) | 70.56% | 68.01% |
| 7 | (i) | 45.96% | 27.95% | 88.58% | 52.27% | -6.31 (per patch and basis -6.31 +- 0.85, n = 2; range -7.2 to -5.5) | 52.88% | 50.36% |
| 7 | (ii) | 24.70% | 11.30% | 79.28% | 30.38% | -5.68 (per patch and basis -5.68 +- 0.13, n = 2; range -5.8 to -5.6) | 33.29% | 31.49% |

#### T3. Coverage by run length, convention (i), SI1000 prior

| d | source | 10 | 13 | 30 | 50 | 90 | 130 | 170 | 210 | 250 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | real Willow | 81.1% | 83.3% | 79.3% | 80.8% | 78.0% | 79.8% | 79.7% | 80.3% | 80.7% |
| 5 | `fit` | 84.2% | 85.8% | 83.4% | 83.3% | 83.3% | 83.2% | 83.2% | 83.2% | 83.2% |
| 5 | `si1000` | 96.7% | 97.0% | 96.5% | 96.5% | 96.4% | 96.4% | 96.4% | 96.4% | 96.4% |
| 7 | real Willow | 59.3% | 50.2% | 50.4% | 50.9% | 42.3% | 45.9% | 45.6% | 45.4% | 46.6% |
| 7 | `fit` | 63.9% | 55.2% | 57.5% | 56.0% | 51.7% | 52.0% | 52.2% | 51.1% | 51.4% |
| 7 | `si1000` | 91.8% | 89.7% | 90.0% | 89.5% | 88.4% | 88.5% | 88.5% | 88.2% | 88.3% |

![coverage, real against rungs](artifacts/phase7/plots/willow_coverage_sim2real.png)
![coverage by run length](artifacts/phase7/plots/willow_coverage_by_rounds.png)

- **Coverage on real data is lower than on the best synthetic model.** Against the `fit` rung (25 parameters
  per patch, fitted to the same detection statistics): 0 points at d = 3, **-3.3 +- 0.3 points at d = 5**
  (8 patch-and-basis units, every one between -4.6 and -2.4), **-6.3 points at d = 7** (one patch; X basis
  -5.5, Z basis -7.2; over its 28 configurations with 10 or more rounds the gap is -6.3 with standard deviation
  1.6, range -11.9 to -4.3).
- The `syndrome` rung (error probabilities estimated edge by edge from the real pairwise correlations) is
  closer: -1.9 points at d = 5 and -2.5 at d = 7, on rounds up to 70. It still overestimates coverage.
- The generic SI1000 model at p = 1e-3 is far too optimistic (96.4% and 88.6% against 80.0% and 46.0%); the
  `uniform` rung at 2e-3 is too pessimistic (72.6% and 28.0%).
- The gap is not a firing-rate effect: the `fit` rung fires slightly *more* often than the hardware (detection
  fraction 7.81% against 7.74% at d = 7, table T8) and still resolves more blocks.
- **Accuracy penalty: no gap.** Real x1.079 / x1.051 / x1.004 against `fit` x1.122 / x1.084 / x1.007. The
  penalty on real data is, if anything, slightly smaller. MWPM itself is worse on real data than on `fit`
  (3.66 against 2.67 at d = 7), which is the benchmark's own sim-to-real finding and not about the predecoder.

#### T5. Coverage law (C3), convention (i), SI1000 prior

Effective p = the scale of the shipped SI1000 prior (p = 1e-3) at which its mean detection fraction equals the patch's measured one (30-round run). Law = exp(-80.9 d^3.32 p^1.95), fitted in phases 1 to 5 on the standard circuit with isolated d-round windows; indicative only.

| d | patch | basis | detection fraction, real | effective p | law | measured, real | measured, `fit` | measured, `si1000` (law at p = 1e-3: see below) |
|---|---|---|---|---|---|---|---|---|
| 5 | q4_7 | X | 7.03% | 2.13e-03 | 90.1% | 82.4% | 84.9% | 96.4% |
| 5 | q4_7 | Z | 6.95% | 2.11e-03 | 90.3% | 80.9% | 84.9% | 96.5% |
| 5 | q6_5 | X | 7.59% | 2.32e-03 | 88.4% | 80.8% | 83.3% | 96.4% |
| 5 | q6_5 | Z | 7.65% | 2.33e-03 | 88.3% | 80.0% | 83.4% | 96.5% |
| 5 | q6_9 | X | 7.96% | 2.42e-03 | 87.5% | 79.6% | 82.0% | 96.4% |
| 5 | q6_9 | Z | 8.52% | 2.61e-03 | 85.6% | 79.0% | 82.2% | 96.5% |
| 5 | q8_7 | X | 8.06% | 2.45e-03 | 87.2% | 78.1% | 82.7% | 96.4% |
| 5 | q8_7 | Z | 7.87% | 2.39e-03 | 87.7% | 79.4% | 82.8% | 96.5% |
| 7 | q6_7 | X | 7.98% | 2.34e-03 | 68.2% | 46.7% | 52.1% | 88.5% |
| 7 | q6_7 | Z | 7.95% | 2.33e-03 | 68.4% | 45.2% | 52.4% | 88.7% |

Law at p = 1e-3: d = 5: 97.6%, d = 7: 93.0%.

![coverage law](artifacts/phase7/plots/willow_coverage_law.png)

- **Coverage law (C3), indicative only.** The law was fitted on the standard circuit with isolated d-round
  windows. Transferred to Google's circuit it is already off on *simulated* data: at p = 1e-3 it gives 97.6%
  and 93.0%, and the `si1000` rung measures 96.4% and 88.6%. At the effective p of each Willow patch (2.1e-3 to
  2.6e-3) it gives 86 to 90% at d = 5 and 68% at d = 7; real data measure 78 to 82% and 45 to 47%, and the
  `fit` rung 82 to 85% and 52%. So the law overestimates by about 8 points at d = 5 and 22 points at d = 7, of
  which about 5 and 16 points are already present in simulation (different circuit, blocks cut from a
  continuous stream instead of isolated windows, one effective p standing in for 25 parameters), and 3 and 6
  points are the hardware gap above. The main comparison is real against `fit`.

## Q3. What real forwarded blocks contain that `fit` ones do not (C4, C5)

#### T6. Forwarded blocks, real Willow against the `fit` rung (C4, C5), convention (i) observable-connected detectors, SI1000 prior

Mean over configurations (patch, basis, rounds >= 10; autocorrelation rounds >= 13) +- standard error. Difference = real minus `fit`, paired by configuration, averaged within each (patch, basis) first; z = difference / its standard error across (patch, basis) units (d = 7 has one patch, so its z is across the two bases x round counts and is weaker evidence).

| quantity | d | real Willow | `fit` rung | real minus `fit` | z |
|---|---|---|---|---|---|
| forwarded share of blocks | 5 | 19.86% +- 0.17 | 16.51% +- 0.12 | +3.35% +- 0.28 | +11.9 |
| forwarded share of blocks | 7 | 52.74% +- 0.81 | 46.43% +- 0.66 | +6.31% +- 0.32 | +20.0 |
| residual flags per forwarded block (mean) | 5 | 1.226 +- 0.0023 | 1.2 +- 0.00075 | +0.0256 +- 0.0087 | +2.9 |
| residual flags per forwarded block (mean) | 7 | 1.817 +- 0.0085 | 1.712 +- 0.0053 | +0.105 +- 0.0047 | +22.2 |
| forwarded blocks with 3 or more residual flags | 5 | 1.652% +- 0.026 | 1.219% +- 0.012 | +0.432% +- 0.079 | +5.5 |
| forwarded blocks with 3 or more residual flags | 7 | 18.27% +- 0.37 | 14.65% +- 0.24 | +3.61% +- 0.18 | +19.6 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 5 | 62.65% +- 0.071 | 62.53% +- 0.056 | +0.127% +- 0.24 | +0.5 |
| share of residual flags next to one data qubit (blocks with 3+ flags) | 7 | 48.48% +- 0.062 | 47.79% +- 0.042 | +0.691% +- 0.05 | +13.8 |
| forwarded blocks with a burst (z > 5, empirical z) | 5 | 4.516% +- 0.084 | 3.662% +- 0.053 | +0.854% +- 0.27 | +3.2 |
| forwarded blocks with a burst (z > 5, empirical z) | 7 | 7.27% +- 0.24 | 5.179% +- 0.15 | +2.09% +- 0.1 | +20.3 |
| resolved blocks with a burst (empirical z) | 5 | 2.646% +- 0.052 | 2.113% +- 0.039 | +0.533% +- 0.17 | +3.2 |
| resolved blocks with a burst (empirical z) | 7 | 4.803% +- 0.19 | 3.379% +- 0.13 | +1.42% +- 0.072 | +19.8 |
| forwarded blocks with a burst (z > 5, binomial z) | 5 | 25.63% +- 0.32 | 22.9% +- 0.28 | +2.73% +- 0.15 | +18.0 |
| forwarded blocks with a burst (z > 5, binomial z) | 7 | 41.65% +- 1.1 | 32.63% +- 0.87 | +9.02% +- 0.24 | +37.4 |
| resolved blocks with a burst (binomial z) | 5 | 16.77% +- 0.25 | 14.64% +- 0.22 | +2.13% +- 0.18 | +11.6 |
| resolved blocks with a burst (binomial z) | 7 | 31.38% +- 1 | 24.22% +- 0.81 | +7.16% +- 0.23 | +30.9 |
| burst length, consecutive flagged rounds (mean, empirical z) | 5 | 1.937 +- 0.0097 | 1.737 +- 0.0062 | +0.2 +- 0.016 | +12.3 |
| burst length, consecutive flagged rounds (mean, empirical z) | 7 | 1.914 +- 0.022 | 1.686 +- 0.012 | +0.228 +- 0.011 | +19.8 |
| bursts lasting 5 or more flagged rounds (empirical z) | 5 | 4.428% +- 0.11 | 2.034% +- 0.047 | +2.39% +- 0.17 | +14.0 |
| bursts lasting 5 or more flagged rounds (empirical z) | 7 | 4.355% +- 0.22 | 1.753% +- 0.071 | +2.6% +- 0.16 | +16.4 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 5 | 22.48 +- 1.6 | 0.4875 +- 0.046 | +22 +- 1.2 | +17.7 |
| bursts of 8 or more flagged rounds per 10,000 runs (empirical z) | 7 | 47.16 +- 7.4 | 0.6214 +- 0.12 | +46.5 +- 7.3 | +6.4 |
| spread of residual rate across checks (sd / mean) | 5 | 1.07 +- 0.0023 | 1.039 +- 0.00071 | +0.0311 +- 0.0065 | +4.8 |
| spread of residual rate across checks (sd / mean) | 7 | 0.7984 +- 0.0021 | 0.7592 +- 0.001 | +0.0391 +- 0.0021 | +18.4 |
| spread of raw detection rate across checks (sd / mean) | 5 | 0.2974 +- 0.0038 | 0.2381 +- 0.0018 | +0.0594 +- 0.0097 | +6.1 |
| spread of raw detection rate across checks (sd / mean) | 7 | 0.2721 +- 0.0035 | 0.2262 +- 0.00073 | +0.0459 +- 0.0039 | +11.7 |
| same-detector autocorrelation, lag 1 | 5 | 0.1458 +- 0.00038 | 0.1452 +- 0.00058 | +0.000637 +- 0.0014 | +0.5 |
| same-detector autocorrelation, lag 1 | 7 | 0.1476 +- 0.00032 | 0.1262 +- 1.7e-05 | +0.0214 +- 0.00032 | +66.0 |
| lag 2 | 5 | 0.003134 +- 7e-05 | -5.254e-06 +- 1.5e-05 | +0.00314 +- 0.00013 | +23.6 |
| lag 2 | 7 | 0.003815 +- 0.00015 | 9.283e-06 +- 1.4e-05 | +0.00381 +- 0.00015 | +25.3 |
| lags 3 to 10 (mean) | 5 | 0.001461 +- 5.9e-05 | 1.539e-06 +- 7.6e-06 | +0.00146 +- 0.00012 | +12.5 |
| lags 3 to 10 (mean) | 7 | 0.001765 +- 0.00011 | 6.521e-07 +- 8e-06 | +0.00176 +- 0.00011 | +15.9 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 5 | 1.128% +- 0.024 | 0.9238% +- 0.012 | +0.204% +- 0.07 | +2.9 |
| C5: forwarded blocks resolved after masking the burst (empirical z) | 7 | 0.601% +- 0.015 | 0.437% +- 0.0064 | +0.164% +- 0.012 | +14.2 |
| C5: same, as a share of forwarded blocks that have a burst | 5 | 24.95% +- 0.19 | 25.34% +- 0.16 | -0.391% +- 0.41 | -1.0 |
| C5: same, as a share of forwarded blocks that have a burst | 7 | 8.417% +- 0.21 | 8.593% +- 0.21 | -0.177% +- 0.12 | -1.5 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 5 | 9.87% +- 0.099 | 10.5% +- 0.11 | -0.625% +- 0.25 | -2.6 |
| C5 control: same masks applied to other shots, share of masked forwarded blocks resolved | 7 | 2.799% +- 0.099 | 3.326% +- 0.097 | -0.527% +- 0.067 | -7.9 |
| C5: forwarded blocks resolved after masking (binomial z) | 5 | 7.766% +- 0.1 | 7.077% +- 0.1 | +0.689% +- 0.15 | +4.6 |
| C5: forwarded blocks resolved after masking (binomial z) | 7 | 4.16% +- 0.071 | 3.192% +- 0.049 | +0.968% +- 0.044 | +22.0 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 5 | 30.3% +- 0.15 | 30.9% +- 0.22 | -0.593% +- 0.67 | -0.9 |
| C5: same, share of forwarded blocks with a burst (binomial z) | 7 | 10.11% +- 0.21 | 9.912% +- 0.2 | +0.198% +- 0.084 | +2.3 |
| C5 control (binomial z) | 5 | 13.78% +- 0.068 | 14.03% +- 0.11 | -0.255% +- 0.46 | -0.6 |
| C5 control (binomial z) | 7 | 4.051% +- 0.084 | 4.092% +- 0.094 | -0.0414% +- 0.045 | -0.9 |

#### T7. Patch-to-patch spread of the forwarded share, convention (i), SI1000 prior, all rounds pooled

| d | source | lowest (patch, basis) | highest | sd across (patch, basis) | n |
|---|---|---|---|---|---|
| 5 | real Willow | 17.6% | 21.9% | 1.24 points | 8 |
| 5 | `fit` | 15.1% | 18.0% | 1.05 points | 8 |
| 7 | real Willow | 53.3% | 54.8% | 0.73 points | 2 |
| 7 | `fit` | 47.6% | 47.9% | 0.13 points | 2 |

#### T8. Detection fraction by round within 250-round runs (all detectors)

| d | source | rounds 2 to 10 | rounds 120 to 130 | rounds 240 to 249 |
|---|---|---|---|---|
| 3 | real Willow | 6.31% | 6.31% | 6.35% |
| 3 | `fit` | 6.47% | 6.48% | 6.48% |
| 5 | real Willow | 7.37% | 7.36% | 7.39% |
| 5 | `fit` | 7.51% | 7.50% | 7.50% |
| 7 | real Willow | 7.74% | 7.76% | 7.78% |
| 7 | `fit` | 7.81% | 7.83% | 7.81% |

![forwarded content](artifacts/phase7/plots/willow_forwarded_content.png)

The same table for convention (ii) is in `artifacts/phase7/tables.md` (T6b); it gives the same picture.

**Note on the burst indicator.** The Google stability paper (arXiv:2611.21578, SM S6.3) defines it as: for
each data qubit, the detection count on its up to four neighbouring checks over a trailing 7-round window
exceeds its baseline by a "binomial z-score" of 5; the formula is not written out. Read literally (binomial
variance from per-detector rates) it fires in 73% of d = 5 runs and 84% of d = 7 runs on real data, and 70%
and 80% on the `fit` rung, because detections arrive in pairs and the count's variance is 1.7 to 1.8 times the
binomial one. I therefore also report an "empirical" z, using the measured mean and standard deviation of the
window count over the shots. Both are in the table. The `fit` rung is the control for how often the indicator
fires by chance.

What differs beyond statistical error (|z| > 3 at both distances):

- **Long bursts exist on hardware and not in the model.** Bursts lasting 8 or more consecutive flagged rounds
  (empirical z): 22 per 10,000 runs at d = 5 and 47 per 10,000 at d = 7 on real data, against 0.5 and 0.6 on
  `fit` (a factor of about 45 to 75). The longest on real data fills the 40-round histogram cap; the longest
  on `fit` is 11. This is the multi-round burst around one data qubit that the Google paper reports.
- **They are rare.** Share of forwarded blocks containing any burst: 7.3% real against 5.2% `fit` at d = 7 and
  4.5% against 3.7% at d = 5 (empirical z). Most flagged bursts are short and occur just as often in the
  model. Resolved blocks contain bursts too (4.8% at d = 7).
- **Time correlation beyond one round.** Same-detector autocorrelation at lag 2: 0.0031 to 0.0038 real,
  0.0000 `fit`. Lags 3 to 10: 0.0015 to 0.0018 real, 0.0000 `fit`, decaying slowly. At lag 1 real and `fit`
  agree at d = 5 (0.146 and 0.145) and differ at d = 7 (0.148 against 0.126; one patch).
- **More flags left over.** Residual flags per forwarded block 1.82 against 1.71 at d = 7; blocks with three or
  more residual flags 18.3% against 14.7% at d = 7 and 1.65% against 1.22% at d = 5.
- **More uneven checks.** Spread of the raw detection rate across checks 0.27 to 0.30 real against 0.23 to
  0.24 `fit`; patch-to-patch spread of the forwarded share 1.2 against 1.1 points at d = 5.

What does not differ, or not usefully:

- **Spatial concentration.** Share of residual flags sitting next to a single data qubit (blocks with 3+
  flags): 62.7% against 62.5% at d = 5 (not resolved), 48.5% against 47.8% at d = 7 (resolved, but 0.7 points).
  Forwarded blocks are not visibly more "one bad qubit" on hardware.
- **Drift within a run.** The detection fraction is flat over 250 rounds on real data (7.74% to 7.78% at
  d = 7). No build-up like the Rigetti leakage.

**Burst-rule ceiling (C5).** Masking the checks around every burst-flagged data qubit over the flagged
window, then re-running Pinball-G:

- empirical z: 1.1% of forwarded blocks become resolved at d = 5 and **0.6% at d = 7**;
- binomial z (fires in most runs): 7.8% at d = 5 and 4.2% at d = 7.
- This is not specific to hardware. Among forwarded blocks that have a burst, masking resolves 25.0% on real
  data and 25.3% on `fit` at d = 5 (8.4% and 8.6% at d = 7). The same masks applied to *other* shots resolve
  9.9% (d = 5) and 2.8% (d = 7) of the blocks they touch, so part of the rescue is simply from deleting flags.
- Masking is also unsafe as it stands: in the one configuration inspected by hand (d = 7, Z, 30 rounds), runs
  that became fully resolved after masking were wrong in 4 of 27 (empirical z) and 45 of 179 (binomial z),
  where MWPM was wrong in 3 of each.

So a burst-aware rule could recover at most about 1 point of coverage at d = 5 and about 0.3 points at d = 7
(0.6% of the 54% forwarded), against a hardware gap of 3.3 and 6.3 points. **The bursts are real but they are
not where the coverage gap is.** The gap sits in ordinary forwarded blocks, which on hardware hold slightly
more leftover flags; its cause was not isolated here. The lag-2-and-beyond correlation and the uneven checks
are the two measured differences that could feed it.

## Q4. Does predecoder + MWPM lose accuracy on real data?

Yes, by a small and resolved amount, and by no more than in simulation. Real Willow, SI1000 prior, convention
(i), rounds 10 / 13 / 30 pooled: x1.079 at d = 3 (99,549 shots where only Pinball-G + MWPM is wrong against
75,818 where only MWPM is wrong), x1.051 at d = 5 (8,932 against 4,416), x1.004 at d = 7 (89 against 38,
z = 4.5). `fit` rung: x1.122, x1.084, x1.007. Convention (ii) at d = 7: x1.001 (23 against 8). The penalty
shrinks with distance because the predecoder decides fewer and fewer whole runs, not because it gets more
accurate: its wrong-resolved rate stays 1.1 to 1.2 times MWPM's on the same runs at every distance.

For comparison, the NVIDIA predecoder + MWPM on the leaderboard is x1.47, x3.22 and x7.35.

## Willow verdict

By the pre-registered rule: **"Hardware gap"**. Coverage at d = 7 is 6.3 points below the `fit` rung (more
than 5), while the accuracy penalty is the same as in simulation (x1.004 against x1.007). The d = 7 result
rests on one patch, and it clears the 5-point line by 1.3 points.

## Q5. Where does the Rigetti leakage come from? (part D)

Data: Rigetti Ankaa-2, stability-8 (4 check qubits 36, 38, 50, 52; 4 data qubits 37, 43, 45, 51), 100,000
shots per run. `s8`: no reset, 4 to 26 rounds (12 runs). `s8r`: unconditional reset after each check
readout, 4 to 24 rounds (6 runs). `s9`: 9 qubits, 28 rounds, no reset (1 run).

**D1. Readout settings.** `docs/phase7_readout_settings.md`. Stated: readout pulse 964 ns (948 ns in a figure
caption) plus 336 ns ring-down; resonator linewidth about 3 MHz (typical); median T1 13.2 us; no reset in
the main runs, unconditional double-drive reset in the supplementary runs; checks 36, 38, 50, 52 read every
round, data qubits only at the end. Not stated: resonator photon number, readout power or amplitude, and the
dispersive shift of any qubit in the experiment (only 2 chi / 2 pi = -5 MHz for an unrelated qubit 76). The
paper does say that readout pulses tuned for end-of-circuit fidelity "cause a large accumulation of leakage
to the second-excited state of the repeatedly measured transmons", and that the published runs use
amplitudes lowered below a measured per-qubit threshold to avoid this.

**D2. Who is read how often.** From the stim circuits and the HDF5 shapes, identical in every run of R
rounds: each check qubit is measured R times; each data qubit once, at the end (stability-9: the fifth
check, 44, also R times). Soft values exist for every one of these readouts, including the data qubits'
final one (complex64, shape shots x 1). Every qubit, check or data, takes part in exactly 2 CZ gates per
round. So per round a check qubit sees 2 gates and 1 readout, and a data qubit sees 2 gates and no readout.

**D3. Leakage against rounds.**

#### R1. Leaked share at the final readout against run length (D3)

Rigetti Ankaa-2, stability-8, 100,000 shots per run length. Check qubits: phase 8 classifier (off-axis cluster posterior > 0.5). All qubits: classifier-free off-axis tail (readouts more than 3 cluster widths off the axis on the side of the off-axis cluster; a pure two-cluster readout gives 0.135%).


**no reset** (`s8`)

| qubit | role | measure | 4 rounds | 6 rounds | 8 rounds | 10 rounds | 12 rounds | 14 rounds | 16 rounds | 18 rounds | 20 rounds | 22 rounds | 24 rounds | 26 rounds | slope per round |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| q36 | check | classifier | 0.12% | 0.13% | 0.24% | 0.20% | 0.18% | 0.24% | 0.25% | 0.29% | 0.35% | 0.34% | 0.31% | 0.24% | +0.008 +- 0.002 points |
| q36 | check | off-axis tail | 0.24% | 0.23% | 0.26% | 0.25% | 0.24% | 0.25% | 0.24% | 0.26% | 0.26% | 0.25% | 0.28% | 0.27% | +0.0015 +- 0.0005 points |
| q38 | check | classifier | 0.01% | 0.01% | 0.00% | 0.00% | 0.02% | 0.00% | 0.00% | 0.03% | 0.00% | 0.00% | 0.00% | 0.00% | -0.000 +- 0.000 points |
| q38 | check | off-axis tail | 0.15% | 0.15% | 0.16% | 0.15% | 0.17% | 0.15% | 0.15% | 0.16% | 0.17% | 0.13% | 0.19% | 0.16% | +0.0004 +- 0.0006 points |
| q50 | check | classifier | 1.63% | 2.12% | 2.35% | 2.79% | 3.28% | 3.84% | 3.91% | 4.35% | 4.06% | 4.60% | 4.15% | 4.02% | +0.122 +- 0.018 points |
| q50 | check | off-axis tail | 0.63% | 0.77% | 0.78% | 0.74% | 0.81% | 0.78% | 0.82% | 0.81% | 0.84% | 0.80% | 0.75% | 0.71% | +0.0024 +- 0.0024 points |
| q52 | check | classifier | 0.26% | 0.23% | 0.19% | 0.22% | 0.30% | 0.19% | 0.19% | 0.19% | 0.13% | 0.21% | 0.33% | 0.25% | +0.000 +- 0.002 points |
| q52 | check | off-axis tail | 0.26% | 0.25% | 0.23% | 0.24% | 0.21% | 0.24% | 0.26% | 0.25% | 0.23% | 0.22% | 0.23% | 0.25% | -0.0003 +- 0.0007 points |
| q37 | data | off-axis tail | 2.28% | 2.23% | 2.70% | 0.54% | 3.51% | 2.51% | 2.55% | 2.96% | 3.06% | 2.29% | 2.48% | 2.15% | +0.0155 +- 0.0311 points |
| q43 | data | off-axis tail | 0.24% | 0.27% | 0.30% | 0.27% | 0.27% | 0.33% | 0.27% | 0.30% | 0.32% | 0.32% | 0.27% | 0.23% | +0.0004 +- 0.0013 points |
| q45 | data | off-axis tail | 0.42% | 0.40% | 0.39% | 0.42% | 0.36% | 0.39% | 0.37% | 0.37% | 0.40% | 0.40% | 0.34% | 0.41% | -0.0010 +- 0.0010 points |
| q51 | data | off-axis tail | 3.66% | 2.93% | 3.37% | 3.36% | 3.98% | 3.64% | 3.74% | 4.09% | 4.12% | 4.12% | 4.13% | 3.98% | +0.0415 +- 0.0106 points |

**with unconditional reset** (`s8r`)

| qubit | role | measure | 4 rounds | 8 rounds | 12 rounds | 16 rounds | 20 rounds | 24 rounds | slope per round |
|---|---|---|---|---|---|---|---|---|---|
| q36 | check | classifier | 0.26% | 0.19% | 0.12% | 0.13% | 0.23% | 0.16% | -0.003 +- 0.003 points |
| q36 | check | off-axis tail | 0.28% | 0.23% | 0.20% | 0.22% | 0.22% | 0.21% | -0.0028 +- 0.0013 points |
| q38 | check | classifier | 0.00% | 0.00% | 0.00% | 0.01% | no cluster | 0.00% | +0.000 +- 0.000 points |
| q38 | check | off-axis tail | 0.20% | 0.17% | 0.17% | 0.20% | 0.18% | 0.14% | -0.0019 +- 0.0011 points |
| q50 | check | classifier | 1.64% | 2.15% | 2.51% | 2.55% | 2.41% | 2.33% | +0.030 +- 0.017 points |
| q50 | check | off-axis tail | 0.69% | 0.68% | 0.69% | 0.53% | 0.60% | 0.54% | -0.0080 +- 0.0028 points |
| q52 | check | classifier | 0.21% | 0.14% | 0.08% | 0.12% | 0.08% | 0.16% | -0.003 +- 0.003 points |
| q52 | check | off-axis tail | 0.21% | 0.21% | 0.19% | 0.19% | 0.16% | 0.17% | -0.0024 +- 0.0007 points |
| q37 | data | off-axis tail | 2.35% | 2.20% | 2.13% | 2.07% | 1.92% | 1.97% | -0.0200 +- 0.0033 points |
| q43 | data | off-axis tail | 0.21% | 0.23% | 0.22% | 0.24% | 0.22% | 0.24% | +0.0010 +- 0.0007 points |
| q45 | data | off-axis tail | 0.37% | 0.32% | 0.35% | 0.34% | 0.36% | 0.37% | +0.0006 +- 0.0014 points |
| q51 | data | off-axis tail | 3.40% | 3.81% | 3.47% | 3.40% | 3.42% | 3.52% | -0.0042 +- 0.0102 points |

![leak vs rounds](artifacts/phase7/plots/rigetti_leak_vs_rounds.png)

- **Only one check qubit shows clear, growing leakage: q50.** Without reset its leaked share at the final
  readout grows from 1.63% (4-round run) to about 4.0 to 4.6% (18 to 26 rounds) and levels off after about 15
  rounds. Within a run it is 0.85% at round 1, 2.5% at round 5, 4.1% at round 15. With reset it levels off
  near 2.4%.
- q36 and q52 hold 0.1 to 0.35%, reached within about 5 rounds and then flat. q38 has no usable cluster
  (under 0.03% after thresholding).
- **Data qubits: the classifier cannot be calibrated, so no check-to-data ratio is given.** A third mixture
  component exists on every data qubit but it is not the same object as on the checks: it holds 2 to 20% of
  readouts, sits less than 2 widths off the axis on q37 and q51, on the axis on q43, and passes the phase 8
  criteria only on q45 (9 of 12 runs) where it sits between the two main clusters and reads as 1 only 94% of
  the time. It may be decay during a longer end-of-circuit readout and not leakage.
- What can be compared with one rule for all qubits is the classifier-free off-axis tail. On data qubits it
  is **already at its full size in the 4-round run and does not grow with rounds** on three of four qubits
  (q37 2.3% to 2.2%, q43 0.24% to 0.23%, q45 0.42% to 0.41%; slopes consistent with zero). The exception is
  q51 without reset: 3.4% to 4.0%, +0.042 +- 0.011 points per round; with reset its slope is zero. q51 is a
  gate partner of q50. (The q37 value in the 10-round run, 0.54%, is a fit artefact of that one run.)

#### R2. Check qubits: leaked share by round, rates, onset, lifetime (D3, D4)

Mean over run lengths (+- standard error over run lengths; s8 12 runs, s8r 6 runs). HMM = three-state hidden Markov fit (0, 1, leaked) with the fitted clusters as emissions. Raw = thresholded classifier: clearly not leaked at round r (posterior < 0.1), leaked at r+1 (posterior > 0.5); sustained = leaked at r+1 and r+2.

| qubit | reset | leaked share, round 1 / 5 / 15 / last (classifier) | onset after 0 (HMM) | onset after 1 (HMM) | ratio HMM | ratio raw [95% CI] | ratio raw, sustained [95% CI] | stays leaked per round (HMM) | returns to 0 / to 1 | steady-state leaked share (HMM) | raw lifetimes: 1 / 2 / 3+ rounds |
|---|---|---|---|---|---|---|---|---|---|---|---|
| q36 | no | 0.08% / 0.19% / 0.24% / 0.24% | 0.085% | 1.108% | 13.5 +- 0.8 | 4.08 [3.98, 4.18] | 5.75 [4.84, 6.84] | 0.41 +- 0.016 | 0.02 / 0.57 | 0.79% | 30,172 / 781 / 33 |
| q38 | no | 0.01% / 0.01% / 0.01% / 0.00% | 0.011% | 0.797% | 409.0 +- 2.7e+02 | 2.77 [2.40, 3.19] | 1.35 [0.08, 21.55] | 0.21 +- 0.013 | 0.00 / 0.79 | 0.40% | 824 / 2 / 0 |
| q50 | no | 0.85% / 2.54% / 4.11% / 4.02% | 1.105% | 3.060% | 2.8 +- 0.046 | 2.42 [2.40, 2.43] | 2.90 [2.85, 2.95] | 0.66 +- 0.0041 | 0.07 / 0.27 | 5.32% | 304,502 / 56,821 / 18,995 |
| q52 | no | 0.15% / 0.23% / 0.19% / 0.25% | 0.164% | 1.106% | 7.1 +- 0.61 | 2.73 [2.67, 2.80] | 3.30 [2.81, 3.88] | 0.35 +- 0.01 | 0.04 / 0.60 | 0.83% | 31,690 / 693 / 25 |
| q36 | yes | 0.08% / 0.22% / 0.14% / 0.16% | 0.129% | 1.028% | 9.0 +- 1.1 | 4.83 [4.65, 5.02] | 9.64 [7.09, 13.10] | 0.31 +- 0.0074 | 0.22 / 0.47 | 0.55% | 11,843 / 278 / 10 |
| q38 | yes | 0.00% / 0.00% / 0.00% / 0.00% | 0.037% | 0.437% | 64.8 +- 29 | 3.52 [2.35, 5.27] | n/a | 0.17 +- 0.018 | 0.14 / 0.69 | 0.18% | 93 / 0 / 0 |
| q50 | yes | 0.74% / 2.08% / 2.44% / 2.33% | 1.320% | 2.723% | 2.1 +- 0.057 | 2.36 [2.33, 2.38] | 2.53 [2.45, 2.61] | 0.45 +- 0.0099 | 0.24 / 0.31 | 3.18% | 114,008 / 14,780 / 3,020 |
| q52 | yes | 0.15% / 0.14% / 0.13% / 0.16% | 0.206% | 0.752% | 4.0 +- 0.43 | 2.69 [2.58, 2.80] | 2.38 [1.67, 3.40] | 0.21 +- 0.016 | 0.26 / 0.53 | 0.48% | 9,734 / 136 / 1 |

- **Per-round rates on q50** (three-state hidden Markov fit, which separates real state changes from
  classifier noise): it enters the leaked state with probability 1.9% per round on average and stays there
  with probability 0.66 per round without reset (mean stay about 3 rounds, about 5 us) and 0.45 with reset.
  It returns mostly to 1 (0.27 to 1 against 0.07 to 0), as a decay from the second excited state would.
  These rates give a steady-state share of 5.3% without reset and 3.2% with reset.
- On q36, q52, q38 the "leaked" readouts last a single round in 97% of cases. That is shorter than a real
  second-excited state should live, so these three clusters may be mostly tails of the 1 cluster. I treat
  q50 as the only qubit with established leakage.

**D4. Tests.**

![onset](artifacts/phase7/plots/rigetti_onset.png)

- **Conditional onset.** On q50 without reset, the chance of entering the leaked state at round r+1 is
  3.06% after a 1 at round r and 1.11% after a 0: **ratio 2.8 +- 0.05** (hidden Markov fit; raw thresholded
  2.42 [2.40, 2.43]; requiring two consecutive leaked rounds 2.90 [2.85, 2.95]). With reset: 2.1 +- 0.06
  (raw 2.36). In the 9-qubit run: 1.66 (raw 1.45). On q36 and q52 the ratios are larger (raw 2.7 to 4.8,
  fit 4 to 14) but on clusters I do not trust as leakage.
- How to read it. A gate cannot know the previous outcome: the check qubit passes through a pi/2 pulse
  before the gates of round r+1, so gate-caused onset should give a ratio of 1. But the outcome at r also
  predicts the state at r+1 (1 follows 1 more often than 1 follows 0, by a factor 1.39 on q50 without
  reset, 2.52 with reset, 0.99 in the 9-qubit run), so anything that depends on being in 1 at round r+1
  inherits part of the ratio. Without reset the onset ratio (2.8) exceeds that factor (1.39). In the 9-qubit
  run, where the factor is 1.0, the ratio is still 1.5 to 1.7. With reset the ratio (2.1) does not exceed
  the factor (2.5). So in the two no-reset datasets there is a part of the onset that depends on the qubit
  having been in 1 during or just after the previous readout, which is what readout-induced transitions out
  of 1 would do.
- It is not all of it. Onset after a 0 on q50 is 1.1% per round, which is not small. If all of that were
  state-independent, it would account for up to 58% of q50's onsets without reset (73% with reset, 76% in
  the 9-qubit run).
- **Reset against no reset.** Reset roughly halves q50's leaked population (2.4% against 4.2% late in the
  run) by shortening its stay (0.45 against 0.66 per round), not by lowering onset (1.8% against 1.9% per
  round). The reset pulse was not designed to empty the second excited state, and the data agree: it helps
  only indirectly.
- **Readouts against gates.** Check and data qubits have the same gate count per round and differ only in
  the readout. The data-qubit off-axis population does not track the number of rounds (three of four
  qubits), while q50's leaked population does. That is what readout exposure predicts and what gate exposure
  does not. Two things weaken it: the data-qubit signal is not established to be leakage, and three of the
  four check qubits, with the same number of readouts as q50, show almost no leakage either. Leakage here
  is mostly a property of one qubit.
- **Lifetime.** q50, runs not touching the first or last round: 304,502 single-round, 56,821 two-round,
  18,995 of three or more (no reset). After removing classifier noise the stay probability is 0.66 per round.
- **Neighbour effect.**

#### R3. Neighbour effect: flag rate on each check while a check qubit is leaked, minus while it is clearly not, same round index (D4)

Points (percentage points of flag rate) +- standard error, pooled over run lengths. Lag 0 = the detector closing in the same round; lag 1 = the next round.

| leaked qubit | reset | on q36, lag 0 / 1 | on q38, lag 0 / 1 | on q50, lag 0 / 1 | on q52, lag 0 / 1 | leaked readouts |
|---|---|---|---|---|---|---|
| q36 | no | +6.8 +- 0.2 / +0.8 +- 0.3 | +8.1 +- 0.3 / +6.8 +- 0.3 | +5.5 +- 0.3 / +5.5 +- 0.3 | +4.8 +- 0.3 / +4.5 +- 0.3 | 34,796 |
| q50 | no | +4.0 +- 0.1 / +5.1 +- 0.1 | +3.3 +- 0.1 / +4.3 +- 0.1 | +0.3 +- 0.1 / -4.0 +- 0.1 | +2.7 +- 0.1 / +3.2 +- 0.1 | 538,490 |
| q52 | no | +4.5 +- 0.2 / +5.1 +- 0.3 | +7.4 +- 0.3 / +8.8 +- 0.3 | +7.2 +- 0.3 / +5.2 +- 0.3 | +12.4 +- 0.3 / +6.1 +- 0.3 | 35,918 |
| q36 | yes | -0.4 +- 0.4 / +5.3 +- 0.4 | +9.9 +- 0.4 / +7.0 +- 0.4 | +8.7 +- 0.4 / +6.2 +- 0.4 | +4.5 +- 0.4 / +4.9 +- 0.4 | 13,546 |
| q50 | yes | +7.5 +- 0.1 / +10.5 +- 0.1 | +5.1 +- 0.1 / +7.6 +- 0.1 | -1.6 +- 0.1 / -3.2 +- 0.1 | +4.8 +- 0.1 / +6.7 +- 0.1 | 169,917 |
| q52 | yes | +6.9 +- 0.5 / +7.4 +- 0.5 | +7.9 +- 0.5 / +10.7 +- 0.5 | +8.1 +- 0.5 / +7.5 +- 0.5 | +6.7 +- 0.5 / +6.3 +- 0.5 | 10,813 |

  While q50 is leaked, every other check flags 2.7 to 5.1 points more often without reset and 4.8 to 10.5
  points more often with reset (standard errors 0.1), in the same round and the next. Its own detector flags
  less in the next round (-4.0 points), because a stuck readout repeats. On q45, the one data qubit with a
  usable cluster, the checks flag 1 to 3 points more in the last round when it is in the cluster (standard
  error 0.5), adjacent checks no more than non-adjacent ones.

**What this dataset cannot separate.** (a) Readout power is fixed and not reported, so the defining
signature of measurement-induced transitions, dependence on photon number, cannot be tested. (b) A leak that
happens during the gates of round r+1 and one that happens early in the readout of round r+1 look the same.
(c) A leaked readout always reads as 1; if the classifier misses some leaked readouts they inflate "onset
after 1". The hidden Markov fit corrects this only as far as its Gaussian clusters are right. (d) Gate and
readout exposure cannot be varied independently: every round has both. (e) One device, one day, and in
effect one qubit.

**D5. Verdict for Q5: "mixed".**

- Consistent with readout-induced: on q50, onset is 2.8 times more likely after a 1 than after a 0 without
  reset, more than the 1.4 that state persistence alone explains, and 1.5 to 1.7 in the 9-qubit run where
  state persistence explains nothing. Data qubits, with the same gates and no mid-circuit readout, show no
  growth with rounds on three of four. The paper itself reports readout-induced leakage on this device at
  higher readout power.
- Consistent with gate-induced or other state-independent causes: onset after a 0 is 1.1% per round on q50,
  up to 58 to 76% of its onsets. Three check qubits with identical readout counts barely leak. With reset
  the onset ratio is no larger than state persistence predicts. q51, the one data qubit that does grow, is a
  gate partner of q50.
- The data do not determine the split. Stated at its strongest: at least a quarter to a half of q50's
  leakage onset depends on its state at the previous readout, which gates cannot produce; the rest is
  undetermined.

## Assessment against the predictions

| Quantity | Predicted | Measured | Verdict |
|---|---|---|---|
| Real per-block coverage, d = 3 (convention (i), SI1000 prior) | 96% (93 to 99) | 100.0% | wrong: I did not anticipate that every d = 3 check has a boundary rule |
| Real per-block coverage, d = 5 | 86% (80 to 91) | 80.0% | inside the range, at its lower edge |
| Real per-block coverage, d = 7 | 58% (48 to 68) | 46.0% | below the range |
| Gap `fit` minus real, d = 3 / 5 / 7 | +1 / +2.5 / +5 points | 0 / +3.3 / +6.3 | direction and growth right; d = 5 and 7 somewhat larger |
| LER ratio Pinball-G + MWPM over MWPM, real, d = 7 | 1.2 (1.0 to 1.6) | 1.004 | inside the range but far from the point value; I overestimated how many runs the predecoder decides |
| Same on `fit`, d = 7 | 1.15 | 1.007 | too high |
| Forwarded blocks with a burst, real, d = 7 | 5% | 7.3% (empirical z), 41.6% (binomial z) | close for the empirical z; the literal definition behaves very differently from what I assumed |
| Same on `fit`, d = 7 | 2% (real 2.5 times `fit`) | 5.2% (real 1.4 times `fit`) | wrong: chance bursts are far more common than I assumed |
| Real differs from `fit` in: excess bursts, autocorrelation beyond lag 2, patch spread | yes to all | long bursts and lag >= 2 correlation yes; patch spread barely | mostly right |
| Leaked share, check qubits, 26 rounds, no reset | 3% | q50 4.0%; q36, q52 0.24 to 0.25%; q38 none | right for q50 only |
| Leaked share, data qubits, 26 rounds; ratio check / data | 1%, ratio 3, or not calibratable (50%) | not calibratable | the "not calibratable" branch |
| Onset ratio after 1 / after 0, no reset | about 3 | q50: 2.8 (raw 2.4) | right |
| Same with reset | about 1.5 | q50: 2.1 (raw 2.4) | too low |
| Q5 verdict | "mixed" or "consistent with readout-induced" | "mixed" | as predicted |

## Limits

- Willow: distance 7 at most, and d = 7 is a single patch. No analog readout, so nothing from phases 5, 6
  or 8 on soft information can be tested there. Pinball-G is a software model of the rules, not the hardware.
- The cause of the 3 to 6 point coverage gap was not identified, only that bursts are not it.
- The `syndrome` rung covers rounds up to 70 only.
- Rigetti: one device, 8 qubits, one of which carries almost all of the leakage signal; an observational
  comparison with no control over readout power.

# Phase 9: how many bits of readout confidence the full decoder needs (branch `soft-bits`)

Written 2026-12-17. Part A is analysis of the phase 8 public data (Rigetti Ankaa-2, Zenodo
10.5281/zenodo.13961129); part B is simulation. Code in `soft_bits/`, one command `./run_phase9.sh`, JSON in
`artifacts/phase9/<part>/`, figure in `artifacts/phase9/plots/`. Predictions (committed first):
`docs/phase9_predictions.md`. How earlier code was brought in and which decoding rule is used for which data
group: `docs/phase9_method.md`.

**Labels.** Every number below is either **[real]** (Ankaa-2; `s8` = stability-8 without resets, 12 run
lengths of 4 to 26 rounds; `s8r` = with resets, 6 run lengths of 4 to 24 rounds; second half of the shots unless
stated) or **[sim]** (rotated surface code memory, SI1000 at p = 1e-3, distance d, one d-round window per
shot, with the readout model named).

**Limits.** One real device with 8 qubits (4 check qubits), running a 2x2 stability experiment, not a
surface-code memory. The surface code is simulated, with a readout error of 0.5% where the real device has 3%
to 5%. **No experiment combines real analog readout with a surface-code predecoder.**

Vocabulary. *Hard bit*: the 0/1 result of a readout. *Confidence*: how far the analog value was from the
decision threshold. *Extra bits (k)*: bits of confidence sent with each hard bit. *LEP*: logical error
probability of a run. *Soft gain*: LEP with hard decoding minus LEP with full-precision confidence. *Gain
retained*: the share of the soft gain a cheaper scheme keeps. *Width*: standard deviation of one readout
cluster. *Forwarded window*: a window the predecoder (Pinball) cannot resolve and hands to the full decoder
(MWPM). *f_hard*: share of misreads that are not flagged when 1% (or 3%) of correct readouts are flagged.

## Answers to Q1-Q5, against the predictions

| | Question | Answer | Predicted | Outcome |
|---|---|---|---|---|
| Q1 | Gain retained with k extra bits [real `s8`] | **93% [90, 96] with 1 bit, 97% to 100% with 2, 99% to 100% with 3 or 4** (best quantizer per k). `s8r`: 90% [85, 96], 97% [93, 101], 99%, 98% to 100% | 65%, 88%, 96%, 99% | too pessimistic at 1 and 2 bits |
| Q2 | Best quantizer; one-sided against symmetric [real] | Thresholds chosen by mutual information are best at 1 bit (93% against 83% uniform-in-distance and 74% uniform-in-posterior). A one-sided comparator 0.75 widths above the threshold keeps 79% [75, 82], which is **85% [82, 88] of the symmetric one-bit scheme: not within 10%** | MI best; one-sided at 0.65 of symmetric, not within 10% | right (one-sided did better than predicted, still outside 10%) |
| Q3 | Average bits per readout [real `s8`] | 1 symmetric bit: 2 fixed, **1.56 entropy-coded**, 1.88 sparse (24-check frame). One-sided bit: 2 / **1.24** / 1.50. 2 bits: 3 / 2.27 / 3.26 (sparse is worse than fixed from 2 bits on) | 1.3 entropy-coded for the 1-bit scheme | wrong for the symmetric scheme, right for the one-sided one |
| Q4 | Confidence for forwarded windows only [sim, d = 7] | Keeps **92% [85, 98]** (Gaussian, f_hard 0) and **89% [77, 97]** (f_hard 0.5) of the soft-everywhere gain, 91% pooled; 85% [74, 94] with the trace model. Adds **+27% to +36%** to the forwarded traffic with 1 bit, sparse encoding (+100% fixed width). At d = 5 it keeps only 62% to 69% | 95% kept; +12% traffic | kept share right; traffic 2 to 3 times the prediction |
| Q5 | Best gain per bit | **One extra bit per readout, sent only for forwarded windows.** On real data one bit buys 93% of the gain for 0.56 bits (entropy) and the one-sided bit buys 79% for 0.24 bits; the second bit buys 4 to 7 more points for 0.7 more bits | 1 extra bit, sparse, forwarded only | right |

**Decision-rule verdict: "not worth including"**, because the rule's second exclusion clause is met: the
simulated gain of soft over hard decoding at f_hard = 0.85 is not resolved from zero (0.6% [-0.0, 1.2] at
d = 5, 2.7% [-0.0, 5.5] at d = 7; 2.1% [-4.4, 8.7] at d = 9; combining the three distances after the fact gives about 2.4 standard errors, which I do not count because it was not the registered test). The first clause of the rule would have been satisfied:
1 bit retains 93% on real data (at least 80% required), forwarded-only retains 91% of the soft-everywhere gain
at d = 7 pooled over f_hard 0 and 0.5 (at least 90% required; the interval reaches below 90%), and the sparse
encoding adds 27% to 36% (at most 50% allowed). I predicted "worth including" and named this clause as the
weak point. Two things should be read next to the verdict. First, the simulated gain at f_hard 0.85 is small
rather than merely noisy: its upper bound is 1.2% at d = 5. Second, the real device has the same f_hard
(0.855) and still shows an 8.8% soft gain, because its readout error is ten times the simulated one; the
simulated row that matches the device's f_hard does not match its error budget (see the lookup below).

Predictions: 6 of 16 right (P3, P5, P6, P11 in size, P12, P15), 3 half right (P4, P9, P13), 7 wrong (P1, P2,
P7, P8, P10, P14, P16). Detail under each part.

## A. Real data (Ankaa-2)

**Method reused from phase 8** (`docs/phase9_method.md`): minimum-weight matching (PyMatching), measurement-error
edges re-weighted per shot on the graph whose weights come from flag correlations. `s8` uses the paper's rule
(replace the edge probability by the per-shot value), `s8r` the modified rule (combine it with the rest of the
edge), exactly as phase 8 validated them. "Hard" is phase 8's hard decoder (circuit-noise graph).

**A1, baseline check: passed.** Rerunning the phase 8 decoder on all shots of all 24 groups (12 `s8`, 6
`s8r`, 6 fast-feedback) reproduces every phase 8 number for hard, pairwise-hard, and the three soft variants
with a largest difference of 0.0000 (the code is deterministic). [real, all shots] Examples: `s8` 10 rounds
hard 0.2497, soft 0.2273; `s8r` 12 rounds hard 0.2139, soft (combine) 0.2058.

**A2, train and test.** Shots were split in half by file order (about 50,000 + 50,000 per group after dropping
the reordered-buffer shots of phase 8). Thresholds, cluster fits, graph weights, quantizer thresholds and level
weights come from the first half; everything reported is from the second half. On the second half the soft
gain is 0.2435 to 0.2221 pooled over `s8` (8.8% relative; 4.6% at 4 rounds, 7.5% to 11.1% from 6 rounds on,
against 7.1% to 11.5% in phase 8 on all shots) and 0.2184 to 0.2068 pooled over `s8r` (5.3%). [real]
*Train-test difference* (same second-half shots, fitted on the first half minus fitted on themselves), pooled
LEP: at most 0.0007 +- 0.0002 in `s8` and 0.0013 +- 0.0003 in `s8r` over 16 schemes; the largest single group
is 0.006 (pairwise-graph hard decoder, `s8`) and 0.001 to 0.005 for the soft schemes. Predicted below 0.002
for every scheme: true pooled, not for single groups. The `s8r` difference is 2 to 4 standard errors and
consistently positive, so a little under one tenth of the `s8r` soft gain is lost to fitting on other shots.

**A3-A4, gain retained** [real, second half, pooled over run lengths, plain Gaussian model; 95% paired
bootstrap intervals over shots]. First number: against phase 8's hard decoder. In brackets after the slash:
against the matched zero-bit control (same graph and rule, each qubit's average misassignment probability, no
per-shot information; LEP 0.2439 in `s8`, 0.2141 in `s8r`).

| extra bits | uniform in distance | uniform in posterior | mutual information | one-sided (MI, 1-side only) |
|---|---|---|---|---|
| `s8` 1 | 83% [80, 86] | 74% [71, 78] | **93% [90, 96]** / 93% | 78% [74, 81] |
| `s8` 2 | 95% [93, 97] | **100% [97, 103]** | 97% [95, 99] / 97% | 88% [85, 92] |
| `s8` 3 | 100% [99, 102] | 103% [101, 105] | 99% [98, 101] | 92% [89, 95] |
| `s8` 4 | 101% [99, 102] | 104% [102, 105] | 100% [99, 101] | 92% [89, 96] |
| `s8r` 1 | 88% [82, 94] | 81% [75, 88] | **90% [85, 96]** / 84% [76, 93] | 79% [73, 86] / 67% |
| `s8r` 2 | 93% [88, 97] | 92% [88, 97] | **97% [93, 101]** / 95% [89, 101] | 89% [83, 96] / 82% |
| `s8r` 3 | 98% [95, 101] | 94% [90, 98] | 99% [96, 102] | 89% [82, 96] |
| `s8r` 4 | 100% [97, 102] | 95% [92, 98] | 98% [96, 100] | 88% [82, 95] |

- Logical error probability per run length for every scheme: `artifacts/phase9/A/<group>.json` and
  `artifacts/phase9/A/summary.md`. Pooled LEP [real `s8`]: hard 0.2435, 1 bit (MI) 0.2236, 2 bits (MI) 0.2227,
  full precision 0.2221. Leaving out the 4-round group, 1 bit (MI) retains 91% [89, 94] in `s8`.
- The MI quantizer puts its single comparator pair about 0.7 widths either side of the threshold (0.68 to 0.77
  by qubit); a readout inside the band is wrong with probability about 0.2, outside about 0.003 to 0.01.
  Uniform-in-posterior puts it at 0.25 to 0.33 widths (too narrow: 5% of readouts), uniform-in-distance at
  0.8 to 1.1 (too wide: 19%).
- Values above 100% (uniform-in-posterior, `s8`, 2 to 4 bits) mean a coarse quantizer beats the plain model at
  full precision. The plain model gives very confident readouts very large weights; a coarse level caps them.
  This is the first sign that the plain model is not the best model (A6).
- In `s8r` the zero-bit control already recovers 37% [29, 44] of the "gain", because its graph differs from the
  hard decoder's. Against the control, 1 bit keeps 84% and 2 bits 95%.

**Single comparator, position swept** [real; one cell for all hard-0 readouts, two for hard-1]:

| position above threshold (widths) | 0.15 | 0.3 | 0.5 | 0.75 | 1.0 | 1.5 |
|---|---|---|---|---|---|---|
| `s8` gain retained | 31% | 56% | 73% | **79% [75, 82]** | 75% | 54% |
| `s8r` gain retained | 59% | 71% | **78% [71, 85]** | 77% | 75% | 63% |
| share of readouts in the band (`s8`) | 1.2% | 2.3% | 3.8% | 5.8% | 8.2% | 14.3% |

The position chosen on the training half is 0.75 (`s8`) and 0.5 (`s8r`), the same as the best on the test half.
Against the best symmetric one-bit scheme the one-sided comparator keeps 85% [82, 88] (`s8`) and 87% [79, 94]
(`s8r`). So phase 8's suggestion holds in part: one comparator captures about four fifths of the soft gain, but
a symmetric pair is measurably better, and the best position is 0.5 to 0.75 widths above the threshold, not
"just above". Predicted ratio 0.65 (range 0.5 to 0.85), position 0.5 to 1.0: right.

**Per qubit** [real `s8`]. Confidence from one check qubit alone (others at the zero-bit control) lowers the
LEP by 0.0089 (qubit 52), 0.0081 (38), 0.0053 (36), 0.0037 (50), each +- 0.0003; all four together 0.0218. The
two qubits whose clusters are closest (3.3 and 3.6 widths apart, against 4.1 and 4.4) give twice the gain. One
bit keeps 79% to 86% of each qubit's own gain. The band holds 9% (qubit 50) to 18% (qubit 52) of readouts.

**A5, cost in bits per readout** [real `s8`, mean over the 4 check qubits and 12 run lengths; `s8r` within
0.05]. Sparse record format: the hard bit is always sent; per round, a count field of ceil(log2(N + 1)) bits,
then for every readout outside the most-confident level an address of ceil(log2 N) bits plus
ceil(log2(L - 1)) level bits (L levels per side; no level bits for 1 extra bit). N = number of check qubits in
the frame: 4 on this device (count 3, address 2), 24 for one basis of a distance-7 surface code (count 5,
address 5).

| scheme | fixed (1 + k) | entropy (1 + H(level given hard bit)) | sparse, N = 4 | sparse, N = 24 | readouts needing a record |
|---|---|---|---|---|---|
| one-sided comparator at 0.75 | 2 | 1.24 | 1.87 | 1.50 | 5.8% |
| 1 bit, MI | 2 | 1.56 | 2.02 | 1.88 | 13.5% |
| 2 bits, uniform in posterior | 3 | 1.57 | 2.11 | 1.84 | 9.1% |
| 2 bits, MI | 3 | 2.27 | 2.92 | 3.26 | 29.3% |
| 3 bits, MI | 4 | 3.11 | 4.09 | 4.95 | 46.8% |
| 4 bits, MI | 5 | 4.03 | 5.53 | 6.88 | 63.1% |

On this device the sparse scheme saves little, because readout is poor (13% of readouts are in the 1-bit
band) and a 4-check frame spends 0.75 bits per readout on the count field. It beats fixed width only for
1 bit, and only in a large frame. An ideal compressor would get the symmetric bit down to 0.56 extra bits and
the one-sided bit to 0.24. Predicted 1.3 entropy-coded bits for the 1-bit scheme: wrong for the symmetric
scheme (1.56).

**A6, better signal models** [real, pooled LEP, second half; difference from the plain model is paired,
standard error 0.0003 to 0.0004]:

| | plain Gaussian | (i) fitted two-Gaussian | (ii) with decay tail | (iii) plain + leakage level |
|---|---|---|---|---|
| `s8` zero bits (weight from hard bit only) | 0.2439 | 0.2406 | 0.2417 | 0.2447 (hard bit + leak flag) |
| `s8` one-sided comparator at 0.75 | 0.2266 | 0.2238 | 0.2243 | 0.2270 |
| `s8` 1 bit, MI | 0.2236 | 0.2202 | 0.2192 | 0.2238 |
| `s8` 2 bits, MI | 0.2227 | 0.2185 | 0.2162 | 0.2231 |
| `s8` full precision | 0.2221 | 0.2178 | **0.2150** | 0.2223 |
| `s8r` zero bits | 0.2141 | **0.2017** | 0.2096 | 0.2096 |
| `s8r` one-sided comparator at 0.75 | 0.2094 | 0.1991 | 0.2051 | 0.2053 |
| `s8r` 1 bit, MI | 0.2079 | 0.1985 | 0.2041 | 0.2039 |
| `s8r` 2 bits, MI | 0.2072 | 0.1976 | 0.2027 | 0.2032 |
| `s8r` full precision | 0.2068 | **0.1974** | 0.2027 | 0.2031 |

**Yes, better models beat the plain Gaussian model, by more than the choice between 1 and 4 bits.** I predicted
none would by more than a tenth of the gain: wrong.
- `s8`: the decay-tail model at full precision gives 0.2150 against 0.2221, a third more gain over hard
  decoding (11.7% against 8.8%). The fitted two-Gaussian model gives a fifth more. The leakage level changes
  nothing (+0.0002 +- 0.0002) even though qubit 50 has 2.8% of readouts in the leakage cluster.
- `s8r`: the fitted two-Gaussian model gives 0.1974 against 0.2068 (9.6% below hard, against 5.3%). **Most of
  that needs no analog information**: with zero extra bits, giving hard-1 and hard-0 readouts different weights
  already reaches 0.2017, better than the plain model at full precision. With resets a check qubit reads 0 most
  of the time, so a 1 is wrong far more often than a 0, and the plain model (equal priors) ignores this. On top
  of that hard-bit-aware baseline the analog value adds 0.0043 (2.1%), of which 1 bit keeps 74% [59, 88] and
  2 bits 94% [84, 104].
- Within each better model the quantization result is a little weaker than under the plain model but the same in
  kind [real `s8`, share of that model's own analog gain over its own zero-bit control]: two-Gaussian 1 bit 90%
  [87, 92], 2 bits 97%; decay tail 1 bit 84% [82, 86], 2 bits 95% [94, 97].
- With hard-bit-aware weights the one-sided comparator closes most of its gap to the symmetric bit: under the
  two-Gaussian model it reaches 0.2238 against 0.2202 (`s8`) and 0.1991 against 0.1985 (`s8r`).

Compute: part A about 19 core-hours (baseline 1.6, quantizer runs 15, model runs 2.7).

## B. Simulation with a predecoder in front

**Setup** [sim]. Measurement-level pipeline of phase 4b, unchanged, so every readout has an analog value.
Readout models: synthetic Gaussian with the f_hard parameter at 0, 0.5 and 0.85 (the parameter is the share of
misreads drawn as confident; the *measured* f_hard at a 1% / 3% false-alarm rate is 0.29 / 0.08, 0.64 / 0.52 and
0.88 / 0.83, because even pure Gaussian misreads are not all flagged), and the trace model at T1 = 50 us with
the boxcar discriminator (0.44 / 0.30). All have a 0.5% misread rate. Soft decoding re-weights the X-check
time-like edges per shot with the calibrated misread probability, combined with the rest of the edge; final
data-qubit readouts are decoded hard by every decoder. Quantizer: mutual-information thresholds (best in part
A), plus the one-sided 1-bit variant. Stage R flags readouts at a 1% false-alarm rate. A matched control
(constant confidence must reproduce hard decoding shot for shot) passed on every checked chunk.

**B1, validation: passed.** Hard MWPM logical error rate per window, this pipeline against an independent
detector-error-model run made the way phases 1 to 3 did (4M / 8M / 16M shots) and the stored earlier numbers:

| d | this pipeline (Gaussian; trace) | DEM-level reference | earlier phases | difference in standard errors |
|---|---|---|---|---|
| 5 | 6.37e-4; 6.32e-4 (12M shots, 7,649; 7,589 errors) | 6.31e-4 +- 0.13e-4 | 6.48e-4 (phase 1), 6.54e-4 (phase 4b) | +0.4; +0.1 |
| 7 | 1.16e-4 to 1.17e-4; 1.11e-4 (3.5M to 6M shots, 414 to 695 errors) | 1.17e-4 +- 0.04e-4 | 1.09e-4 (phase 1), 1.11e-4 (phase 4b) | -0.2 to +0.1; -0.9 |
| 9 | 2.07e-5 to 2.12e-5; 1.83e-5 (4.1M to 4.8M shots, 95 to 100; 75 errors) | 1.77e-5 +- 0.11e-5 | none stored | +1.3 to +1.5 (the three Gaussian runs share their shots); +0.3 |

**Shot counts.** d = 5: 12M per model, all soft-decoded. d = 7: 6.0M (f_hard 0), 4.6M (0.5), 3.5M (0.85), 4.0M
(trace), all soft-decoded; the last three stopped at an 11-minute deadline when other users' jobs slowed the
machine, and all have more than 400 hard-decoding errors. d = 9: 4.5M, 4.8M, 4.5M, 4.1M, stopped at a 13-minute deadline each, with **75 to 100 hard-decoding errors, below the 200 aimed for**; every forwarded window and every window hard MWPM gets wrong was soft-decoded, and one in ten of the remaining windows (25% of all windows in total), weighted by 10. Treat d = 9 as a consistency check, not a measurement.

**B2-B3, logical error rate per window, every decoder on the same shots** [sim; units 1e-4; paired relative
change of soft against hard in brackets with its z-score]:

| d, readout model | hard everywhere | soft everywhere: full / 1 bit / 2 bits | Pinball + hard | Pinball + soft on forwarded: full / 1 bit / 2 bits | Pinball + R + hard | Pinball + R + 1 bit on forwarded |
|---|---|---|---|---|---|---|
| 5, Gaussian f 0 | 6.37 | 5.35 (-16.1%, z 23) / 5.49 / 5.37 | 7.74 | 7.04 (-9.0%, z 18) / 7.17 / 7.07 | 7.75 | 7.18 |
| 5, Gaussian f 0.5 | 6.37 | 5.95 (-6.7%, z 13) / 6.04 / 5.97 | 7.74 | 7.46 (-3.7%, z 11) / 7.53 / 7.47 | 7.74 | 7.54 |
| 5, Gaussian f 0.85 | 6.37 | 6.34 (-0.6%, z 1.8) / 6.37 / 6.36 | 7.74 | 7.72 (-0.2%, z 1.1) / 7.74 / 7.73 | 7.74 | 7.74 |
| 5, trace T1 50 | 6.32 | 5.67 (-10.4%, z 19) / 5.74 / 5.67 | 7.68 | 7.23 (-5.9%, z 15) / 7.28 / 7.23 | 7.69 | 7.29 |
| 7, Gaussian f 0 | 1.158 | 0.918 (-20.7%, z 8.3) / 0.932 / 0.932 | 1.197 | 0.977 (-18.4%, z 7.8) / 0.987 / 0.992 | 1.193 | 0.988 |
| 7, Gaussian f 0.5 | 1.174 | 1.055 (-10.1%, z 4.6) / 1.066 / 1.060 | 1.216 | 1.109 (-8.7%, z 4.1) / 1.120 / 1.114 | 1.211 | 1.118 |
| 7, Gaussian f 0.85 | 1.167 | 1.136 (-2.7%, z 1.8) / 1.139 / 1.133 | 1.209 | 1.178 (-2.6%, z 1.9) / 1.181 / 1.175 | 1.209 | 1.181 |
| 7, trace T1 50 | 1.111 | 0.958 (-13.8%, z 5.3) / 0.978 / 0.970 | 1.168 | 1.037 (-11.2%, z 4.7) / 1.057 / 1.047 | 1.163 | 1.057 |
| 9, Gaussian f 0 | 0.212 | 0.157 (-26%, z 3.4) / 0.161 / 0.159 | 0.212 | 0.159 (-25%, z 3.3) / 0.164 / 0.161 | 0.212 | 0.164 |
| 9, Gaussian f 0.5 | 0.207 | 0.186 (-10%, z 1.8) / 0.186 / 0.191 | 0.207 | 0.189 (-9%, z 1.7) / 0.186 / 0.191 | 0.207 | 0.186 |
| 9, Gaussian f 0.85 | 0.211 | 0.207 (-2.1%, z 0.6) / 0.202 / 0.202 | 0.211 | 0.207 (-2.1%, z 0.6) / 0.202 / 0.202 | 0.211 | 0.202 |
| 9, trace T1 50 | 0.183 | 0.139 (-24%, z 3.8) / 0.147 / 0.139 | 0.181 | 0.137 (-24%, z 3.8) / 0.144 / 0.137 | 0.181 | 0.144 |

d = 9 (under-powered, see shot counts): Pinball forwards 16.6% of windows and those hold 95% [90, 99] of the
hard-MWPM errors; soft on forwarded windows only keeps 96% [85, 100] of the soft-everywhere gain at f 0 (the
other models have too few events for an interval; no soft-decoding error was seen in the sampled covered
windows). The trend with distance is the expected one: 63%, 91%, 95% of errors in forwarded windows at d = 5, 7, 9.

- **Soft gain against f_hard** [sim]: 16% to 21% with pure Gaussian misreads, 7% to 10% at parameter 0.5, 10% to
  14% with the trace model, and 0.6% to 2.7% (not resolved at either distance, z = 1.8 both times) at
  parameter 0.85. Predicted 20%, 10%, 15%, 3% at d = 7: right in size; I expected the last to be resolved at 2 to
  3 standard errors and it is not.
- **Bits** [sim]: 1 bit keeps 86% [82, 90], 79% [72, 86], 89% [85, 93] of the full-precision gain at d = 5 (f 0,
  f 0.5, trace) and 94% [82, 107], 91% [66, 118], 87% [67, 105] at d = 7; 2 bits keep 96% to 100% at d = 5. The
  one-sided bit keeps only 45% to 49%: the simulated readouts are symmetric, so it sees half of the misreads.
  Predicted 70% and 90% for f 0 at d = 7: 1 bit does better than predicted.
- **Where the errors are** [sim]: upstream Pinball forwards 2.4% of windows at d = 5 and 7.6% at d = 7. Of the
  windows hard MWPM gets wrong, **63% are forwarded at d = 5 and 91% to 92% [89, 94] at d = 7** (90% with the
  trace model). Predicted 97% at d = 7: too high. The rest are windows Pinball resolves by itself; there Pinball
  is also usually wrong (its own errors are 48% of all end-to-end errors at d = 5 and 11% to 15% at d = 7).
- **Soft on forwarded windows only** keeps, of the soft-everywhere gain [sim]: d = 5: 68% [64, 72], 67%
  [59, 73], 69% [64, 74] (f 0, f 0.5, trace); d = 7: **92% [85, 98], 89% [77, 97], 85% [74, 94]**. With 1 bit
  instead of full precision the kept share is the same within error (93% [86, 100] at d = 7, f 0). Predicted
  95%: right within the stated range (at least 88%) for the Gaussian models. It tracks the share of errors in
  forwarded windows, as it must.
- **End to end at d = 7** [sim, f 0]: Pinball + 1 bit on forwarded windows has 14.8% fewer logical errors than
  hard MWPM on every window (z = 5.5), while sending a tenth of the bits. For f 0.5 and the trace model the same
  comparison is +4.6% and +4.9% better (z = 1.9, 1.7: not resolved); for f 0.85 it is not resolved either way.
  At d = 5 Pinball's own errors dominate and every Pinball variant is 12% to 21% worse than hard MWPM everywhere.
- **Stage R** barely moves the logical error rate (paired against upstream Pinball: 0.1% more errors at d = 5,
  z up to 2.2; not resolved at d = 7) and forwards 1% to 7% fewer windows (most at f 0).

**Traffic** [sim; bits sent to room temperature per logical qubit per round, one check basis (the other basis
doubles every number); the hard bit of each of the (d^2 - 1)/2 checks per round for forwarded windows, plus
confidence]:

| d, model | hard everywhere | Pinball, hard | + 1 bit on forwarded: fixed / sparse / entropy bound | + 2 bits: fixed / sparse / entropy | + one-sided bit, sparse | + full precision (8 bits assumed) | forwarded readouts needing a record (1 bit) |
|---|---|---|---|---|---|---|---|
| 5, f 0 | 12 | 0.29 | +100% / +47% / +21% | +200% / +88% / +55% | +40% | +800% | 3.3% |
| 5, f 0.5 | 12 | 0.29 | +100% / +42% / +14% | +200% / +60% / +33% | +37% | +800% | 2.1% |
| 5, f 0.85 | 12 | 0.29 | +100% / +38% / +10% | +200% / +51% / +23% | +36% | +800% | 1.3% |
| 5, trace | 12 | 0.29 | +100% / +42% / +16% | +200% / +72% / +42% | +38% | +800% | 2.3% |
| 7, f 0 | 24 | 1.82 | +100% / **+36%** / +20% | +200% / +82% / +53% | +28% | +800% | 3.0% |
| 7, f 0.5 | 24 | 1.82 | +100% / **+30%** / +14% | +200% / +51% / +32% | +26% | +800% | 1.9% |
| 7, f 0.85 | 24 | 1.82 | +100% / **+27%** / +10% | +200% / +41% / +22% | +24% | +800% | 1.2% |
| 7, trace | 24 | 1.83 | +100% / **+31%** / +14% | +200% / +64% / +41% | +26% | +800% | 2.0% |
| 9, f 0 | 40 | 6.64 | +100% / +32% / +19% | +200% / +84% / +53% | +24% | +800% | 2.9% |
| 9, f 0.5 | 40 | 6.64 | +100% / +26% / +13% | +200% / +49% / +31% | +21% | +800% | 1.9% |
| 9, f 0.85 | 40 | 6.64 | +100% / +22% / +9% | +200% / +38% / +22% | +19% | +800% | 1.2% |
| 9, trace | 40 | 6.65 | +100% / +27% / +14% | +200% / +64% / +40% | +21% | +800% | 2.0% |

Percentages are added traffic relative to hard Pinball at the same d. Most of the sparse cost is the per-round
count field (5 bits per 24 checks at d = 7 is +21% before any record is sent); a per-window count or a
per-round "anything to report" bit would cut it. Forwarded windows hold slightly more borderline readouts than
average (3.0% against 2.8% at f 0). Predicted +12% for the sparse 1-bit scheme: wrong, it is +27% to +36%.

**B4, figure:** `artifacts/phase9/plots/B4_ler_vs_bits_d7.png` (numbers in `B4_points.json`): logical error rate
against bits sent per round at d = 7, one panel per readout model, with the hard-everything point, the
Pinball-hard point and the best soft-on-forwarded point marked.

Compute: part B 83 core-hours on 22 to 44 processes (d = 5: 13, d = 7: 32, d = 9: 38), 2 hours of wall time; phase 9 in total about 102 core-hours in 2 h 25 min, at nice priority and at most 48 of the machine's 96 cores.

## C. Synthesis

| scheme | bits per readout [real `s8`]: fixed / entropy / sparse (24-check frame) | soft gain retained [real `s8` / `s8r`] | share of full-precision gain kept, confidence everywhere [sim d = 7: f 0 / f 0.5 / trace] | the same scheme on forwarded windows only, share of the full-precision-everywhere gain [sim d = 7: f 0 / f 0.5 / trace] | traffic added to hard Pinball [sim d = 7], sparse / fixed |
|---|---|---|---|---|---|
| hard bit only | 1 / 1 / 1 | 0% (control: -2% / 37%) | 0% | 0% | 0 |
| 1 bit, one-sided comparator | 2 / 1.24 / 1.50 | 79% [75, 82] / 78% [71, 85] | 49% / 44% / 44% | 47% / 42% / 35% | +24% to +28% / +100% |
| **1 bit, symmetric (MI)** | 2 / 1.56 / 1.88 | **93% [90, 96] / 90% [85, 96]** | 94% / 91% / 87% | **88% [75, 100] / 80% [54, 106] / 73% [49, 92]** | **+27% to +36%** / +100% |
| 2 bits (MI) | 3 / 2.27 / 3.26 | 97% [95, 99] / 97% [93, 101] | 94% / 96% / 92% | 85% / 85% / 79% | +41% to +82% / +200% |
| 3 bits (MI) | 4 / 3.11 / 4.95 | 99% / 99% | not run | not run | not run |
| 4 bits (MI) | 5 / 4.03 / 6.88 | 100% / 98% | not run | not run | not run |
| full precision | 8 assumed | 100% | 100% | 92% [85, 98] / 89% / 85% | +800% |

**Recommended operating point.** One extra bit of confidence per readout, produced by a symmetric pair of
comparators about 0.7 cluster widths either side of the decision threshold, sent only for windows the predecoder
forwards, as a sparse list of the borderline readouts. Hardware per readout channel: **two comparators beyond
the one that makes the hard bit, no stored bits** (the scheme has no memory between readouts), and at room
temperature a table of four weights per qubit (borderline and confident, for hard 0 and hard 1). Where only one
extra comparator is affordable, place it 0.5 to 0.75 widths above the threshold on the 1 side: on Ankaa-2 this
keeps 79% of the gain for a quarter of a bit per readout, and almost all of the symmetric scheme's gain once the
weights are made hard-bit-aware; in a symmetric readout it keeps half. Before spending any bits, give the
decoder hard-bit-dependent weights from a fitted two-cluster model: on the with-reset data that alone was worth
more than full-precision confidence under the plain model.

**Lookup: which simulated row represents today's hardware.**

| | f_hard at 1% false alarms | at 3% | readout error | soft gain over hard decoding |
|---|---|---|---|---|
| Ankaa-2, qubit 50, known states [real, phase 8] | 0.855 | 0.667 | 3% to 5% | 8.8% (`s8`), 5.3% (`s8r`), stability experiment |
| Gaussian, parameter 0 [sim] | 0.29 | 0.08 | 0.5% | 16.1% (d = 5), 20.7% (d = 7) |
| trace, T1 = 50 us, boxcar [sim] | 0.44 | 0.30 | 0.5% | 10.4%, 13.8% |
| Gaussian, parameter 0.5 [sim] | 0.64 | 0.52 | 0.5% | 6.7%, 10.1% |
| **Gaussian, parameter 0.85 [sim]** | **0.88** | 0.83 | 0.5% | 0.6%, 2.7% (neither resolved) |

By f_hard at a 1% false-alarm rate the device matches the parameter-0.85 row (0.855 against 0.88); at 3% it lies
between the 0.5 and 0.85 rows (0.667 against 0.52 and 0.83). So by lookup a surface code with today's share of
unwarned misreads, at the simulated 0.5% readout error, would gain between about 1% and 7% from soft decoding,
nearer the low end. The lookup has an obvious weakness: at the same f_hard the real device gains 8.8%, because
readout faults are a far larger part of its error budget. A simulated row with the device's readout error was
not run.

**What remains untested.** No experiment combines real analog readout with a surface-code predecoder: the real
data have no surface code and no predecoder, and the simulation has no real readout. Also untested: confidence
on final data-qubit readouts; a simulated readout with the one-sided asymmetry and the 3% to 5% error of the
real device; windows stitched in continuous operation; quantizer thresholds under day-to-day drift (phase 8
measured 0.2 to 0.4 widths, against a band half-width of 0.7); and whether the better signal models of A6 help
in a surface code.

**Prediction scorecard.** P1 (1 bit keeps 65%): wrong, 93%. P2 (2 bits 88%): wrong, 97% to 100%. P3 (3 and 4
bits at least 90% and 95%): right. P4 (MI best): half right (best at 1 bit; uniform-in-posterior is ahead at
2 bits in `s8`). P5 (one-sided not within 10%, ratio 0.5 to 0.85): right, 0.85. P6 (position 0.5 to 1.0
widths): right. P7 (1.3 entropy-coded bits): wrong, 1.56. P8 (no model beats plain by a tenth of the gain):
wrong. P9 (train-test below 0.002): half right. P10 (97% of errors in forwarded windows at d = 7): wrong, 91%.
P11 (gain sizes): right in size, wrong that f_hard 0.85 would be resolved. P12 (forwarded-only keeps 95%, at
least 88%): right for the Gaussian models (92%, 89%), 85% for the trace model. P13 (1 and 2 bits keep 70% and
90% in simulation): half right (1 bit keeps 94%). P14 (+12% traffic): wrong, +27% to +36%. P15: by construction.
P16 (verdict "worth including"): wrong under the rule as written.

# Phase 9b: does the simulated soft gain match the device once readout error matches? (branch `soft-bits`)

Written 2026-12-17. A small follow-up to phase 9. Code in `soft_bits_9b/` (imports phase 9 unchanged), one
command `./run_phase9b.sh`, every number in `artifacts/phase9b/results.json`, generated tables in
`artifacts/phase9b/summary.md`, figure `artifacts/phase9b/plots/gain_vs_readout_error.png`. Predictions were
committed first (`artifacts/phase9b/predictions.json`, commit 105a38f); one addendum was committed after the
first results and before the extra point it covers (`predictions_addendum.json`, commit 7814dae).

**Question.** Phase 9 simulated a readout error of 0.5%; Ankaa-2 has about 5%. When the simulated readout error
is raised to the device's level, does the simulated soft gain at f_hard 0.85 rise to roughly the device's 8.8%?

**Answer.** No. In the phase 9 simulation with only the readout error changed, the gain at f_hard 0.85 does not
rise with readout error; it stays at or below about 1% and is not resolved from zero at 5% readout error
(0.3% [-0.1, 0.8] at d = 5, 0.8% [0.0, 1.7] at d = 7). The phase 9 verdict stands under its own rule. Two
properties of the simulation other than the readout error explain most of the remaining distance to the
device, and they are reported below because they change how the verdict should be read.

**What was held fixed** [sim]. Rotated surface code memory, SI1000 at p = 1e-3, d rounds, phase 9 measurement
pipeline and Gaussian readout model. Every readout (X checks, Z checks and the final data readouts) is misread
with probability q in place of 0.5%, and the hard decoder's graph is built from the same circuit with its
readout flip probabilities set to q. *f_hard* is the phase 9 model parameter: the share of misreads drawn as a
confident value (a mirror image of a correct readout); the rest land just across the threshold. The phase 9
"f_hard 0.85" row is parameter 0.85. The false-alarm rate is 1%, as in phase 9: flagging the 1% least confident
correct readouts leaves 88% of misreads unflagged at parameter 0.85 and 0.5% error (the "measured" f_hard).
Soft weights go on X-check readouts only; final data readouts are decoded hard by every decoder, as in phase 9.

**Device numbers used** [real, phases 8 and 9]. Readout error per qubit (mean of the two directions, `s8`
fit): 3.5% to 8.5%, median 5.0% over the 8 qubits (5.3% over the 4 check qubits; qubit 50 with known states
4.3%). Closest sweep value: **5%**. Measured f_hard at 1% false alarms: 0.855. Borderline readouts under the
1-bit scheme: 13.5%. Soft gain without resets: 8.8% [8.35, 9.26] (pooled paired difference 0.0214 +- 0.0006
over a hard error probability of 0.2435; 4.6% to 11.1% across run lengths); with resets 5.3%.

## Gates

| gate | check | result |
|---|---|---|
| G1a | New worker against the phase 9 worker on phase 9 seeds, q = 0.5%, d = 5, 100,000 shots, all three f: counts of every outcome pattern (hard, soft, 1-bit) in each of 20 chunks | identical. Also identical at d = 7 (20,000 shots, including which windows Pinball forwards) |
| G1b | New seeds, q = 0.5%, f 0.85, d = 5, 4.8M shots, 3,072 hard errors, against phase 9 (12M shots) | hard rate 6.40e-4 against 6.37e-4 (+0.2 standard errors); soft 6.31e-4 against 6.34e-4 (-0.2); gain 1.5% against 0.6% (+1.6). **Pass** |
| G2 | q = 3%, d = 5, hard decoding, against a reference built from the Stim circuit text with its readout flips replaced, Stim's detector sampler and PyMatching (4M shots) | 1.098e-2 +- 0.015e-2 against 1.109e-2 +- 0.005e-2 (-0.7 standard errors). **Pass** |

The matched control of phase 9 (constant confidence must reproduce hard decoding shot for shot) was asserted
on every 20th chunk for every f and passed.

## A. Readout error sweep [sim]

Soft gain = logical errors removed by full-precision soft decoding, relative to hard decoding on the same shots
[95% interval, paired bootstrap over shots]. "n.r." = not resolved from zero.

| readout error | d = 5, f 0 | d = 5, f 0.5 | d = 5, f 0.85 | d = 7, f 0 | d = 7, f 0.5 | d = 7, f 0.85 |
|---|---|---|---|---|---|---|
| 0.5% | 14.9% [12.9, 16.9] | 5.6% [4.1, 7.0] | 1.5% [0.6, 2.4] | 21.8% [14.1, 29.3] | 9.1% [3.0, 14.9] | 4.1% [0.4, 7.9] |
| 1% | 15.9% [13.9, 17.9] | 6.4% [5.0, 7.9] | 1.2% [0.3, 2.0] | 22.6% [18.2, 27.0] | 8.7% [5.4, 12.1] | 0.7% [-1.6, 3.0] n.r. |
| 2% | 13.6% [11.9, 15.3] | 3.9% [2.5, 5.2] | 0.5% [-0.2, 1.3] n.r. | 18.6% [16.6, 20.4] | 7.1% [5.5, 8.6] | 1.4% [0.5, 2.3] |
| 3% | 10.4% [9.1, 11.7] | 3.1% [2.2, 4.0] | 0.2% [-0.3, 0.8] n.r. | 14.6% [12.8, 16.5] | 3.3% [1.9, 4.7] | 0.0% [-0.9, 0.9] n.r. |
| 4% | 9.8% [8.6, 11.0] | 2.5% [1.5, 3.4] | 0.2% [-0.4, 0.8] n.r. | 13.0% [11.2, 14.7] | 3.8% [2.5, 5.1] | 0.5% [-0.4, 1.3] n.r. |
| **5%** | 8.6% [7.7, 9.5] | 2.2% [1.4, 2.9] | **0.3% [-0.1, 0.8] n.r.** | 12.1% [10.4, 13.8] | 3.3% [2.1, 4.6] | **0.8% [0.0, 1.7] n.r.** |

Per point (the three f values share their shots; hard decoding is identical for the three):

| d | readout error | shots | hard errors | stopped by | hard logical error rate | measured f_hard at 1% false alarms (f 0 / 0.5 / 0.85) | borderline readouts, 1-bit scheme (f 0 / 0.5 / 0.85) | hard wrong and soft right / the reverse (f 0.85) | Pinball coverage | hard errors in forwarded windows | forwarded-only keeps (f 0) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0.5% | 4,800,000 | 3,072 | target | 6.40e-4 | 0.29 / 0.64 / 0.88 | 2.8% / 1.8% / 1.2% | 127 / 82 | | | |
| 5 | 1% | 2,400,000 | 3,288 | target | 1.37e-3 | 0.47 / 0.73 / 0.91 | 5.1% / 3.2% / 2.2% | 123 / 84 | | | |
| 5 | 2% | 720,000 | 3,342 | target | 4.64e-3 | 0.65 / 0.82 / 0.94 | 8.9% / 5.6% / 3.8% | 94 / 76 | | | |
| 5 | 3% | 480,000 | 5,270 | target | 1.10e-2 | 0.75 / 0.87 / 0.95 | 12.2% / 8.0% / 5.2% | 124 / 113 | | | |
| 5 | 4% | 240,000 | 5,034 | target | 2.10e-2 | 0.80 / 0.89 / 0.96 | 15.4% / 9.8% / 6.6% | 127 / 118 | | | |
| 5 | 5% | 240,000 | 8,315 | target | 3.46e-2 | 0.84 / 0.91 / 0.97 | 18.2% / 11.8% / 8.1% | 200 / 173 | | | |
| 7 | 0.5% | 2,040,000 | **243** | deadline | 1.19e-4 | 0.29 / 0.64 / 0.88 | 2.8% / 1.8% / 1.2% | 16 / 6 | 92.4% | 91% | 92% [80, 105] |
| 7 | 1% | 2,040,000 | **689** | deadline | 3.38e-4 | 0.47 / 0.73 / 0.91 | 5.1% / 3.2% / 2.2% | 34 / 29 | 87.7% | 90% | 94% [89, 100] |
| 7 | 2% | 1,920,000 | 3,199 | target | 1.67e-3 | 0.65 / 0.82 / 0.94 | 8.9% / 5.6% / 3.8% | 133 / 88 | 76.1% | 90% | 93% [90, 95] |
| 7 | 3% | 600,000 | 3,188 | target | 5.31e-3 | 0.75 / 0.87 / 0.95 | 12.2% / 8.0% / 5.2% | 109 / 108 | 63.4% | 91% | 92% [89, 95] |
| 7 | 4% | 240,000 | 3,165 | target | 1.32e-2 | 0.80 / 0.89 / 0.96 | 15.4% / 9.8% / 6.6% | 105 / 90 | 51.0% | 92% | 96% [93, 99] |
| 7 | 5% | 120,000 | 3,088 | target | 2.57e-2 | 0.84 / 0.91 / 0.97 | 18.2% / 11.8% / 8.1% | 99 / 74 | 39.5% | 93% | 97% [94, 99] |

- **The gain falls as readout error rises, at every f_hard.** At f 0 it goes from 15% to 9% (d = 5) and from
  22% to 12% (d = 7); at f 0.85 it is 1.2% to 1.5% at d = 5 for 0.5% and 1% error and not resolved from 2% on.
- **At 0.5% the new shots resolve a small gain at f 0.85** that phase 9 did not: 1.5% [0.6, 2.4] at d = 5
  (phase 9: 0.6% [-0.0, 1.2]; the two differ by 1.6 standard errors; pooled, 0.8% at 3.2 standard errors) and
  4.1% [0.4, 7.9] at d = 7 on only 243 errors (exact test on the 16 against 6 discordant shots: p = 0.052).
- **One confidence bit** keeps 85% [78, 93] of the full-precision gain at 0.5% error and 72% [65, 79] at 5%
  (d = 5, f 0); 92% and 73% at d = 7. The mutual-information thresholds sit 0.44 to 0.48 widths from the cut
  in this model; fixing them at 0.7 widths gives the same gains within error (`summary.md`).
- **Borderline readouts.** 8.1% of readouts are borderline at 5% error and f 0.85 (18.2% at f 0); the device
  has 13.5%.
- **Pinball coverage at d = 7** falls from 92% to 40% between 0.5% and 5% readout error. The forwarded windows
  still hold 90% to 93% of the hard decoder's errors and confidence for forwarded windows only still keeps 92%
  to 97% of the gain (f 0), but at 5% error 60% of windows are forwarded, so sending confidence "for forwarded
  windows only" saves less than half of the confidence traffic, against 92% at 0.5%.

## Unexpected: two things other than readout error decide the answer

**1. Final data readouts swamp the simulated error budget.** [sim] The unchanged simulation gives the final
data readouts the same error as every other readout, and no decoder gets confidence for them. From 0.5% to 5%
the hard logical error rate rises 54 times at d = 5 and 216 times at d = 7. A diagnostic run that raises only
the mid-circuit (check-qubit) readout error and leaves the final data readouts at 0.5% ("variant A", optional in
the pre-registration, not used in the verdict):

| d, readout error of check qubits | hard logical error rate (variant A) | share of the unchanged run's errors due to final data readouts | gain, f 0 | gain, f 0.5 | gain, f 0.85 |
|---|---|---|---|---|---|
| 5, 3% | 1.06e-3 (3,038 errors) | 90% | 32.6% [30.4, 34.8] | 10.7% [8.8, 12.6] | 0.8% [-0.4, 1.9] n.r. |
| 5, 5% | 1.34e-3 (3,212 errors) | 96% | 36.0% [33.8, 38.1] | 12.2% [10.2, 14.1] | 2.3% [1.0, 3.6] |
| 7, 3% | 2.61e-4 (469 errors, deadline) | 95% | 44.6% [38.9, 50.1] | 17.1% [11.8, 22.1] | -0.6% [-4.0, 2.5] n.r. |
| 7, 5% | 3.97e-4 (715 errors, deadline) | 98% | 50.1% [45.4, 54.6] | 13.8% [9.0, 18.6] | 1.4% [-2.0, 4.6] n.r. |

So for mid-circuit readouts the expected effect is there: with pure Gaussian misreads the gain more than
doubles (15% to 36% at d = 5, 22% to 50% at d = 7). In the unchanged run it is hidden under errors that soft
decoding was never given a handle on. At parameter 0.85 the gain stays at about 2% or less either way.

**2. "f_hard 0.85" is not the same readout at 5% error as at 0.5%.** [sim] With the parameter fixed, the share
of misreads that escape a 1% false-alarm flag rises with readout error, because correct readouts crowd the
threshold: 0.88 at 0.5% error, 0.97 at 5%. Even pure Gaussian noise (parameter 0) measures 0.84 at 5%. The
device's 0.855 is a *measured* value, so at 5% error it corresponds to parameter 0.13, not 0.85. One extra
point (addendum, same shots as the registered 5% points):

| f chosen so that the measured f_hard at 5% error is | parameter | borderline readouts | gain d = 5 | gain d = 7 |
|---|---|---|---|---|
| 0.855, as on the device | 0.129 | 16.3% | 5.9% [5.0, 6.8] | 8.1% [6.5, 9.6] |
| 0.88, as the phase 9 row measured | 0.29 | 14.1% | 4.1% [3.3, 4.8] | 5.8% [4.4, 7.3] |

Both are resolved from zero at both distances. The device-like point overlaps the device's interval
[8.35, 9.26] at d = 7 and falls short of it at d = 5. This reading was not registered and does not replace the
verdict below; it shows that the verdict depends on which meaning of "f_hard 0.85" is carried to 5% error.

## B. One device-matched point [sim against real]

The device's own stability-8 circuits (the 12 run lengths of `s8`, no resets, 100,000 shots each), the paper's
noise model used by the phase 8 hard decoder (p = 0.03), each qubit's own readout error, Gaussian readout with
parameter 0.136 (measured f_hard 0.855 at the median readout error; 0.80 to 0.91 per qubit).

| | simulated | Ankaa-2 |
|---|---|---|
| hard logical error probability, pooled | 0.075 (0.245 at 4 rounds falling to 0.013 at 26) | 0.2435 (0.32 falling to 0.20) |
| share of checks that fire | 0.18 to 0.19 | 0.28 to 0.33 |
| borderline readouts, 1-bit scheme, check qubits | 17.4% | 13.5% |
| soft gain, full precision | **39.3% [38.8, 39.7]** | **8.8% [8.35, 9.26]** |
| soft gain, 1 bit | 32.7% [32.3, 33.2] | 93% of 8.8% |

**The simulated gain is four times the device's, and the intervals do not overlap.** The simulated experiment
is much quieter than the real one, so this is not a like-for-like point. Captured: the code, size, run lengths
and missing resets; each qubit's average readout error; the share of unwarned misreads at a 1% false-alarm
rate. Not captured: decay during readout (58% of qubit-50 misreads, almost all 1 read as 0, mostly looking
confident); the one-sided warning (a borderline 1 is wrong far more often than a borderline 0); decay and
dephasing while idle (lifetime 13 us against a 1.7 us round), which the p = 0.03 model understates, as the
check firing rates show; leakage (up to 4% of qubit-50 readouts); misplaced and drifting thresholds; any
correlation between readouts. The hard decoder using the paper's uniform 3% readout flip instead of each
qubit's own gives nearly the same baseline (0.0762 against 0.0753), so the decoder's graph is not the cause.
Four readouts per shot (eight at 4 rounds) have no single matching edge in the graph and get no soft weight.

## C. Verdict

**1. The phase 9 rule, re-applied with no changes.** The rule (`docs/phase9_predictions.md`), verbatim:

> - **"Worth including"** if at most 2 extra bits retain at least 80% of the full soft gain on real data, and in
>   simulation soft-on-forwarded-only retains at least 90% of the soft-everywhere gain while adding at most 50%
>   to the forwarded traffic under the sparse encoding.
> - **"Not worth including"** if 2 bits retain under 50% on real data, or the simulated gain over hard decoding
>   is not resolved from zero at f_hard = 0.85.
> - Otherwise **"marginal"**.
>
> Resolution: a contrast is "resolved" if the paired 95% interval (bootstrap over shots, or the exact test on
> discordant shots) excludes zero.

Simulated row at f_hard 0.85 and 5% readout error (closest to the device median of 5.0%): d = 5: 0.3%
[-0.1, 0.8], 200 shots where hard is wrong and soft right against 173 the reverse, 8,315 hard errors: **not
resolved**. d = 7: 0.8% [0.0, 1.7], 99 against 74, 3,088 hard errors, exact test p = 0.07: **not resolved**
(the interval's lower end is 0.0; the 1-bit decoder on the same shots gives 0.8% [0.03, 1.6]). The exclusion
clause is still met: **"not worth including"**.

**2. "Verdict stands."** The simulated gain at the device's readout error is still not resolved from zero at
either distance, and its upper bound (0.8% at d = 5, 1.7% at d = 7) is far below the device's 8.8%.

What should be read next to it: the registered row is harsher than the device in two ways that have nothing to
do with confidence bits (96% to 98% of its logical errors come from final data readouts that get no confidence;
its measured f_hard is 0.97 against the device's 0.855). With the measured f_hard matched instead, the same
simulation gives 5.9% (d = 5) and 8.1% (d = 7), and by the wording of this phase's part C that would be
"Mismatch remains" at d = 5 and "Verdict flips" at d = 7. A device-matched stability experiment overshoots the
device four times over. The simulation can be made to give anything from 0.3% to 39% at the device's readout
error; it does not yet pin the device's number down.

## Prediction score

| | prediction | outcome |
|---|---|---|
| P1 | gates pass | right (3 of 3) |
| P2 | 36 gains, sweep | 30 right. Wrong: f 0 at 4% to 5% (predicted 6% to 8%, measured 9% to 13%: less dilution than I assumed) and three f 0.85 cells at d = 7 |
| P3 | 12 hard logical error rates | 3 right. I had the mechanism (final data readouts dominate) but under-estimated it 2 to 3 times at 2% and above |
| P4 | 1 bit keeps 85% to 95%, 80% to 90% from 3% | half right: 85% to 92% at low error, 72% to 80% from 3% |
| P5 | borderline share at f 0.85 | 6 of 6 |
| P6 | measured f_hard drifts up to 0.96 to 0.97 | 3 of 4 (parameter 0 at 5%: predicted 0.80, measured 0.84) |
| P7 | Pinball coverage at d = 7 | 6 of 6 |
| P8 | f 0.85 not resolved at 3% and 5% | 4 of 4 |
| P9 | "Verdict stands" (60%) | right |
| P10 | variant A at 5% | 2 of 4 (f 0 at d = 7: predicted 35%, measured 50%) |
| P11 | part B: gain 12%, hard error probability 0.20 | wrong on both: 39% and 0.075 |
| addendum | matched-f_hard gains (written after the first results) | 4 of 4 |

## Deviations from the prompt, and compute

1. The three f_hard values at one distance and readout error share their shots and run together on 48
   processes, with one 12-minute deadline for the three. d = 7 at 0.5% and 1% stopped at the deadline with 243
   and 689 hard errors instead of 3,000.
2. Points are run in batches of 48 chunks, so points that pass the target inside a batch have more than
   3,000 errors (up to 8,315).
3. The 1-bit scheme uses mutual-information thresholds fitted per readout model, as the phase 9 simulation
   did (0.44 to 0.48 widths here, not 0.7); a fixed 0.7-width version was run alongside.
4. Runs the prompt did not ask for: variant A (registered as optional) and the matched-f_hard point
   (addendum written after the first results, before the point was run).
5. Pinball was run at d = 7 only, without stage R.
6. "The device's readout error" is taken as the median of the phase 8 per-qubit fits, 5.0%, not the 3% to 5%
   quoted in the phase 9 brief (which is qubit 50 with known states). The device interval [8.35, 9.26] was
   computed here from the phase 9 summary; phase 9 did not state one.
7. G1 was run as two checks (exact agreement on phase 9 seeds; statistical agreement on new seeds).
8. Part B took about 30 minutes of new code and was run.

Compute: sweep 42 core-hours, variant A 27, gates, part B and the extra point about 3; 72 core-hours in
about 2 hours of wall time, at nice priority on at most 48 processes.

# Phase 10: what limits a Promatch-style predecoder (speed, state, accuracy), soft information, chaining (branch `promatch-study`)

Code: `promatch_study/` (nothing from phases 1 to 9 and nothing upstream was modified). Results:
`artifacts/phase10/` (`results.json` has every number below; `tables.md` has the full tables; `score.md` the
predictions against results). Rerun: `./run_phase10.sh`. Predictions were committed before any phase 10 code
or run (`artifacts/phase10/predictions.json`, commit f9d1651).

**Bottom line.** For a superconducting (SFQ) implementation, accuracy is the limit that bites first, not
speed and not state. At p = 1e-3 Promatch needs tens of cycles per block (at most 1,128 seen), so any clock
from about 1 GHz removes practically every timeout; its state is 1.07 Mbit at d = 11, almost all of it one look-up table
that can be dropped for 3% more errors. But Promatch followed by an exact matcher makes 12.9 times MWPM's
logical errors at d = 11, p = 1e-3 with the paper's cap of 10 (3.4 times at d = 9, 1.2 times at d = 7), and
6.0 times at cap 14, the largest whose exact matcher fits in the time budget under our timing model. On the
paper's 250 MHz FPGA speed does bite first at d = 11 and 13. Readout confidence removes up to 30% of the
excess errors (about 4% when nine misreads in ten give no warning, close to the real device); a team of 8 copies removes 26%; putting
Pinball in front removes 2%.

| limit | measured (d = 11, p = 1e-3 unless stated) | where it bites |
|---|---|---|
| speed | mean 19 cycles per block, 99.99th percentile 262, max 716 (d = 13: 41 / 451 / 1,128). At 240 cycles 0.016% of blocks are over budget (d = 13: 0.39%), 5 times more errors; at 1,000 cycles none | first on the 250 MHz FPGA at d = 11 and 13; not at 1 GHz and above |
| state | 1.07 Mbit (d = 13: 2.82 Mbit), 97% to 98% in the Step 3 path table; 2.6 mm^2 with a dense cell, 669 mm^2 with standard cells; 0.08 or 21 mm^2 without the table, at 2.7% more errors | only with standard SFQ cells and the path table kept |
| accuracy | 12.9x MWPM at cap 10, 6.0x at cap 14, at any cycle budget from 1,000 up | first at every SFQ clock rate, at every point where most blocks have more than 10 flags |

**Terms.** *Flag* = detection event. *Block* = one memory experiment of d rounds. *Promatch* (Alavisamani et
al., ASPLOS 2024) = a predecoder that pairs up neighbouring flags, most reliable pairs first, and stops as
soon as at most *cap* flags are left (10 in the paper); the leftover flags go to an *exact matcher* (here
PyMatching on the leftover flags, standing in for Astrea). *Subgraph* = the flags of a block, with an edge
wherever two flags are neighbours in the decoding graph. *Stranded flag* = a flag with no flagged
neighbour. *Step 1* pairs two flags that have only each other as neighbours; *Step 2* pairs two neighbours
if that strands no third flag; *Step 3* pairs a stranded flag with the nearest other flag using a table of
path lengths; *Step 4* pairs neighbours even if that strands a flag. *Cycle* = one subgraph edge examined;
one scan over the subgraph costs one cycle per edge (in a Step 3 scan: the larger of the number of edges
and the number of stranded-flag-to-flag paths). *MWPM* = PyMatching on the whole untouched block.
*Excess errors* = logical errors of a decoder minus MWPM's on the same blocks. *Ratio* = errors divided by
MWPM's errors on the same blocks.

**Setup.** Only the check type that can flip the logical observable is decoded: X-check detectors of the
memory-X experiment in our regime (SI1000 noise, `utils.generate_stim_circuit`), Z-check detectors of stim's
`rotated_memory_z` in the paper regime (the same uniform noise p on every gate, reset, readout and idle
step, as the upstream code uses). Blocks are sampled from the detector error model, as in earlier phases.
Every decoder sees the same blocks. Intervals are 95% from a paired bootstrap over blocks. Error-rate
comparisons are stated only where MWPM has at least 200 logical errors; other points are marked
"operational". The per-block Promatch loop is C++ (`promatch_study/core/promatch_core.cpp`), about 10,000
blocks per second per core at d = 11, p = 1e-3 with all sixteen decoder variants.

Figures (`artifacts/phase10/plots/`): `fig1_error_vs_budget.png` (error rate against cycle budget, one
line per cap), `fig2_cycles_per_block.png` (cycles per block against error rate and distance),
`fig3_partB_variants.png` (Part B), `fig4_team_size.png` (error rate against team size).

## Part A: gates

| gate | result |
|---|---|
| A2 boundary | Upstream adds the boundary as one extra vertex of the subgraph whenever the number of flags is odd, so one flag per block can be pre-matched to the boundary. Followed. A variant that leaves all boundary matches to the exact matcher differs little (d = 11, p = 1e-3: 12,524 errors against 13,125). |
| A3 upstream builds and runs | yes (cmake and make, exit 0), unmodified, driven by a small added program that calls its own functions |
| A3 shot by shot, our copy of upstream's control flow | 385,658 blocks above 10 flags at d = 11 and 366,108 at d = 13 (upstream's own sampler, 6 to 30 injected faults): pre-matched pairs, cycle counts on both of upstream's clocks, number of scans, deepest step and final cap identical in 100% of blocks; logical outcome identical in all but 1 block |
| A3 shot by shot, Algorithm 1 as specified in the prompt | same pre-matched pairs as upstream in 85.3% (d = 11) and 92.4% (d = 13) of those blocks, same logical outcome in 99.83% and 99.995%, "Step 1 only" classification identical in 100%. On these (very noisy) blocks: 1,479 errors against upstream's 1,434 and MWPM's 207 at d = 11 |
| graph | stim's standard `rotated_memory_z` circuit gives the same decoding graph as upstream's circuit (same 3,487 / 5,889 edges, probabilities equal to 1e-15) |
| A4 Step 1 only, p = 1e-4 | **pass.** Direct sampling: 0.99479 at d = 11 (14,973 blocks above 10 flags out of 476 M; paper 0.9956) and 0.99849 at d = 13 (74,961 out of 149 M; paper 0.9983). With upstream's own estimator over fault-count buckets: 0.99503 and 0.99855. The share needing more than Step 1 is 1.18 and 0.89 times the paper's (tolerance fixed in advance: a factor 2.5) |
| A4 flags after predecoding | **pass.** At most 10 in every block, every point |
| A4 mean latency at 4 ns per cycle | **not reproduced, explained in part.** 29.5 ns (d = 11) and 28.1 ns (d = 13) with the prompt's cycle count; 41.5 and 40.1 ns with upstream's serial clock (3 extra cycles per scan); 24.9 and 24.6 ns with upstream's four-pipeline clock. Paper: 68.2 and 70.0 ns. Upstream's own code gives the same 41.5 / 24.9 ns when its buckets are weighted by their probability |
| A4 Table 2 | not reproduced and not attempted: it needs about 1e8 blocks per bucket |
| A5 | **pass.** With the cap set so high that Promatch never acts, outcomes and total weights equal MWPM's on every block (1.1 million blocks over six points) |

**Why the latency differs.** A block just above 10 flags has about 7 edges, so one scan is about 7 cycles,
28 ns. That is what a block with more than 10 flags typically looks like at p = 1e-4, and no way of counting
cycles gets the average to 68 ns. Upstream simulates buckets with a fixed number k of injected faults; the
mean latency grows with k and passes 68 ns only at k = 11 (serial clock) or k = 15 (four-pipeline clock) at
d = 11, buckets with probability 5e-11 and 2e-16 (`gates/a4_latency_by_bucket.json`). So the paper's
average seems to weight rare, heavy buckets far above their probability. This is a plausible reading, not a
verified one; the gate was judged not to block the study because the algorithm itself matches upstream block
by block.

Upstream differs from Algorithm 1 in four ways (found by reading the code): it skips a candidate pair whose
edge is unlikely compared with the other edges at its two flags; Step 3 pairs several stranded flags per
scan and orders them by hop count; Steps 2.2 and 4.2 prefer low-degree flags; and the cap drops from 10 to 8
and 6 as the cycle count passes 126 and 220. All numbers below use Algorithm 1 as specified; a column
"upstream control flow" is our verified copy of upstream's logic, on the same blocks.

## Part C: speed

### C1. Flags and cycles per block (cap 10)

| point | blocks | flags per block: mean / 99th / 99.99th / max | above 10 flags | cycles, blocks above 10 flags: mean / 99th / 99.99th / max |
|---|---|---|---|---|
| ours d = 7, p = 3e-4 | 1,126 M | 1.6 / 7 / 12 / 20 | 0.020% | 9.8 / 19 / 58 / 95 |
| ours d = 7, p = 5e-4 | 154 M | 2.7 / 9 / 14 / 22 | 0.27% | 10.1 / 28 / 72 / 130 |
| ours d = 7, p = 1e-3 | 18 M | 5.3 / 14 / 20 / 27 | 5.7% | 11.1 / 38 / 107 / 208 |
| ours d = 9, p = 3e-4 | 1,894 M | 3.5 / 10 / 16 / 30 | 0.97% | 8.4 / 16 / 51 / 129 |
| ours d = 9, p = 5e-4 | 1,713 M | 5.8 / 15 / 22 / 35 | 7.9% | 9.0 / 25 / 73 / 262 |
| ours d = 9, p = 1e-3 | 62 M | 11.4 / 23 / 32 / 43 | 54% | 11.8 / 53 / 155 / 432 |
| ours d = 11, p = 3e-4 | 235 M | 6.4 / 16 / 23 / 36 | 11% | 8.1 / 16 / 53 / 187 |
| ours d = 11, p = 5e-4 | 402 M | 10.6 / 22 / 31 / 45 | 46% | 9.4 / 29 / 89 / 300 |
| ours d = 11, p = 1e-3 | 323 M | 20.8 / 36 / 47 / 67 | 96% | 19.3 / 98 / 262 / 716 |
| ours d = 13, p = 1e-3 | 268 M | 34.4 / 54 / 68 / 89 | 99.97% | 40.9 / 192 / 451 / 1,128 |
| paper d = 11, p = 1e-4 | 476 M | 1.1 / 6 / 10 / 18 | 0.0031% | 7.4 / 13 / 23 / 25 |
| paper d = 11, p = 3e-4 | 135 M | 3.4 / 10 / 16 / 26 | 0.88% | 7.6 / 14 / 33 / 62 |
| paper d = 11, p = 5e-4 | 319 M | 5.6 / 14 / 22 / 33 | 7.4% | 8.0 / 15 / 47 / 128 |
| paper d = 13, p = 1e-4 | 149 M | 1.9 / 8 / 12 / 20 | 0.050% | 7.0 / 12 / 17 / 24 |
| paper d = 13, p = 3e-4 | 65 M | 5.7 / 14 / 22 / 32 | 7.5% | 7.5 / 14 / 33 / 91 |
| paper d = 13, p = 5e-4 | 158 M | 9.4 / 20 / 29 / 43 | 36% | 8.4 / 17 / 54 / 166 |

The prompt expected thousands of cycles per block at p = 1e-3. The count is tens on average and about one
thousand at most (the largest block seen in 268 M at d = 13 needs 1,128 cycles), because Step 1 clears every
isolated pair in one scan and a scan costs about one cycle per flag. At p = 1e-3 Step 1 alone is enough in
70% of the blocks above 10 flags at d = 11 and 41% at d = 13; at p = 1e-4 in 99.5% and 99.8%.

### C2. Error rate against cap and cycle budget

A block that needs more cycles than the budget counts as a logical error. Cells: logical errors, and in
brackets the ratio to MWPM with its 95% interval. "Over budget" is the share of all blocks.

**d = 11, p = 1e-3** (323 M blocks, MWPM 1,015 errors, 3.15e-6 per block):

| cap | 240 cycles | over budget at 240 | 1,000 cycles and more (10,000, 100,000, no limit are identical) |
|---|---|---|---|
| 6 | 110,138 (109x) | 2.4e-4 | 34,671 (34.2x [32.3, 36.3]) |
| 10 | 65,769 (64.8x [61, 69]) | 1.6e-4 | 13,125 (12.9x [12.2, 13.7]) |
| 12 | 50,275 (49.5x) | 1.3e-4 | 9,015 (8.9x [8.4, 9.4]) |
| 14 | 36,641 (36.1x) | 9.5e-5 | 6,073 (6.0x [5.7, 6.4]) |
| 16 | 25,826 (25.4x) | 6.7e-5 | 4,186 (4.1x [3.9, 4.4]) |

**d = 9, p = 1e-3** (62 M blocks, MWPM 1,192 errors): no limit 9.3x / 3.44x [3.27, 3.63] / 2.25x / 1.61x /
1.25x for caps 6 / 10 / 12 / 14 / 16; at 240 cycles cap 10 has 4,248 errors against 4,104 (2.4e-6 of
blocks over budget). **d = 9, p = 5e-4** (1,713 M blocks, MWPM 909): 10.3x / 2.17x [2.07, 2.28] / 1.38x /
1.10x / 1.02x; one block in 1.7e9 over 240 cycles. **d = 7** (MWPM about 1,000 to 2,100 errors per point):
cap 10 gives 1.21x [1.18, 1.23] at 1e-3, 1.04x at 5e-4, 1.02x at 3e-4; no block over 240 cycles.

**d = 13, p = 1e-3, operational** (268 M blocks; MWPM made 158 errors, fewer than 200, so no ratio is
claimed): cap 10 makes 5,889 errors with no limit and 1,046,011 at 240 cycles (0.39% of blocks over budget);
10 blocks exceed 1,000 cycles, none exceeds 10,000. Caps 6 / 12 / 14 / 16 with no limit: 18,463 / 4,234 /
3,153 / 2,287 errors. **d = 11, p = 5e-4, operational** (402 M blocks, MWPM 16 errors): cap 10 makes 174
errors (cap 16: 28), 14 blocks over 240 cycles. **Paper regime, p = 5e-4, operational:** d = 11: 8 errors
against MWPM's 2 in 319 M blocks; d = 13: 0 against 0 in 158 M; no block over 240 cycles.

Discordant counts for every point and cap are in `tables.md` (for example d = 11, p = 1e-3, cap 10:
Promatch wrong where MWPM is right in 12,431 blocks, right where MWPM is wrong in 321).

Two things stand out. The cycle budget matters only between 240 and 1,000 cycles: from 1,000 cycles up
nothing changes at any point, apart from 10 blocks in 268 M at d = 13 that need up to 1,128. And the error rate at any budget is far above MWPM's once most blocks have
more than 10 flags; the gap grows with distance (1.2x, 3.4x, 12.9x at d = 7, 9, 11 for cap 10 at p = 1e-3)
and shrinks as the cap rises.

### C3. Technology table (d = 11, p = 1e-3)

Modelling assumptions, not measurements: the predecoder examines one edge per clock cycle at every clock
rate; the exact matcher needs 456 ns for 10 flags on the FPGA (the paper's Astrea figure), time proportional
to the number of ways to pair up `cap` flags (15, 945, 10,395, 135,135, 2,027,025 for cap 6 to 16) and
inversely proportional to the clock rate; predecoder plus matcher must finish in 960 ns.

| technology | cycles left for the predecoder (cap 6 / 10 / 12 / 14) | caps that do not fit | best cap | errors per block | over budget | ratio to MWPM |
|---|---|---|---|---|---|---|
| FPGA, 250 MHz | 238 / 126 / - / - | 12, 14, 16 | 6 | 3.5e-4 | 2.5e-4 | 112x [106, 120] |
| SFQ, 20 GHz | 19,198 / 19,086 / 17,946 / 2,898 | 16 | 14 | 1.9e-5 | 0 | 6.0x [5.7, 6.4] |
| SFQ, 50 GHz | 47,998 / 47,886 / 46,746 / 31,698 | 16 | 14 | 1.9e-5 | 0 | 6.0x |
| SFQ, 90 GHz library | 86,398 / 86,286 / 85,146 / 70,098 | 16 | 14 | 1.9e-5 | 0 | 6.0x |

The same table for every point is in `tables.md`. The pattern is the same everywhere: the FPGA is held back
by the cycle budget (best cap 6 or 10), every SFQ clock gives the same result, cap 14, because 20 GHz
already removes every timeout, and cap 16 never fits because the exact matcher alone would need 2.7
microseconds even at 90 GHz. At d = 9, p = 1e-3 the best-cap ratio to MWPM is 9.6x on the FPGA and 1.61x on
SFQ; at d = 13, p = 1e-3 (operational) 0.53% of blocks are lost on the FPGA.

Upstream's own design softens the FPGA row in two ways that the cycle definition of the prompt does not
include: four pipelines in parallel and a cap that drops to 8 and 6 when time runs short. With both (our
verified copy of its logic), 198 blocks in 323 M exceed 240 cycles at d = 11, p = 1e-3 (6e-7) instead of
1.6e-4, and 5.5e-5 instead of 3.9e-3 at d = 13.

### C4. Verdict (rule fixed in advance)

**Speed matters.** Going from 240 cycles to the 90 GHz budget (86,400 cycles) cuts the error rate, timeouts
included, by 5.0x at d = 11, p = 1e-3 with cap 10 (65,769 to 13,125 errors; MWPM has 1,015), and by 18.8x
when each technology uses its best cap and the matcher time is charged (114,119 to 6,073). At d = 13 the
factor is 178x (operational). At d = 7 and d = 9 with cap 10 it is 1.0x to 1.04x. But the whole effect is
reached at 1,000 cycles, about 1 GHz: beyond that, more speed buys only a larger cap, and no more than cap
14.

## Part D: state

### D1. Bits

Sizing: working arrays for the 99.99th percentile flag count F at p = 1e-3; vertex array F entries of a
node number plus a valid bit; neighbour array F rows of 13 slots (12 neighbours and the boundary), each an
index into the vertex array; degree and dependents arrays 4 bits per entry; edge table 8 bits per edge of
the decoding graph (this reproduces the paper's 3.6 KB at d = 11); path table 2 bits for each ordered pair
of nodes (reproduces the paper's 129 KB and 345 KB).

| d (ours, p = 1e-3) | nodes | edges | F | vertex | neighbour | degree + dependents | edge table | path table | total | without path table |
|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 192 | 883 | 20 | 180 | 1,300 | 160 | 7,064 | 73,728 | 82,432 | 8,704 |
| 9 | 400 | 1,945 | 32 | 320 | 2,496 | 256 | 15,560 | 320,000 | 338,632 | 18,632 |
| 11 | 720 | 3,631 | 47 | 517 | 3,666 | 376 | 29,048 | 1,036,800 | 1,070,407 | 33,607 |
| 13 | 1,176 | 6,085 | 68 | 816 | 6,188 | 544 | 48,680 | 2,765,952 | 2,822,180 | 56,228 |

The path table is 89% (d = 7) to 98% (d = 13) of all bits and grows with the sixth power of the distance (the number of nodes squared).
The state that depends on the flags (everything but the two tables) is under 8,000 bits at d = 13.

### D2. Replacing the path table by a computed estimate

The estimate uses the row, column and round offsets of the two nodes and each node's distance to the
boundary (five fitted constants), and is cut into the same four groups. The paper gives no group boundaries;
we used 2.5, 3.5 and 4.5 times the median edge weight.

| | d = 9, p = 1e-3 | d = 11, p = 1e-3 | d = 13, p = 1e-3 (operational) |
|---|---|---|---|
| pairs of nodes in the same group as the table | 76.0% | 77.6% | 83.5% |
| pairs off by more than one group | 1.0% | 1.0% | 0.7% |
| blocks above 10 flags that use Step 3 | 671 of 33.6 M | 44,210 of 309 M (0.014%) | 260,723 of 267 M (0.10%) |
| of those: same matches as with the table | 76.2% | 83.7% | 85.9% |
| logical errors: table / estimate | 4,104 / 4,120 | 13,125 / 13,473 | 5,889 / 6,425 |
| estimate minus table [95%] | +16 [7, 26] | +348 [307, 392] | +536 [488, 590] |

The estimate agrees with the table for only about three quarters of all node pairs, but Step 3 is so rare
that dropping the table costs 0.4% more errors at d = 9, 2.7% at d = 11 and 9% at d = 13. Full path weights
instead of four groups would save 1.8% at d = 11 (12,886 errors against 13,125), so the 2-bit grouping is not
the weak point either. At d = 7 and in the paper regime Step 3 was used in at most 7 blocks per point and no
difference is visible.

### D3. Area

Storage only, bits times cell area: 2.4 square microns per bit for the dense flip-flop of Razmkhah and
Pedram 2024 (simulation only, not fabricated), 625 for a standard SFQ flip-flop, and 5 as our own cautious
estimate for a dense cell.

| mm^2 | d = 9 | d = 11 | d = 13 |
|---|---|---|---|
| dense 2.4, with path table / without | 0.81 / 0.045 | 2.57 / 0.081 | 6.77 / 0.135 |
| 5 (our estimate), with / without | 1.69 / 0.093 | 5.35 / 0.168 | 14.1 / 0.281 |
| standard 625, with / without | 212 / 11.6 | 669 / 21.0 | 1,764 / 35.1 |

Logic is not included: we did not synthesize the pipeline, so we have no gate count. For scale, every
10,000 logic gates would add 0.093 mm^2 at 9.3 square microns per gate (dense, simulation only) or 25 mm^2
at 2,500 (standard); the paper reports 3% of the look-up tables of its FPGA for the pipeline, without naming
the part.

With standard cells the path table alone is several chips' worth of area (669 mm^2 at d = 11); with the
dense cell or without the table the state is small.

## Part B: which rule carries the safety

Cap 10, no cycle limit, same blocks for every row of a point. "No stranded-flag rule": always pair the most
likely neighbouring pair, whatever it strands. "No early stop": keep pairing until no neighbouring flags
are left. "No rescan": apply every Step 2 candidate found in a scan before scanning again (in more than
99.9% of blocks the first scan then decides everything; a strict single-scan version is in the supplementary
table below). "Phase 5 partial forwarding": the unchanged phase 5 code; Pinball's pairings are kept and
only the flags it leaves go to MWPM.

Ratio to MWPM [95% interval], on the blocks of the chain runs (which include phase 5 partial forwarding):

| variant | d = 7, p = 1e-3 (9.1 M blocks, MWPM 1,023) | d = 9, p = 1e-3 (26 M, MWPM 507) | d = 11, p = 1e-3 (83 M, MWPM 251) |
|---|---|---|---|
| full Promatch | 1.20x (+203 errors) | 3.43x (+1,232) | 13.6x (+3,154 [3,040, 3,260]) |
| no rescan | 1.21x (+217) | 3.34x (+1,186) | 10.1x (+2,295 [2,200, 2,390]) |
| no stranded-flag rule | 3.51x (+2,569) | 17.6x (+8,423) | 74x (+18,332 [18,100, 18,600]) |
| no early stop | 2.98x (+2,027) | 14.6x (+6,909) | 43x (+10,638 [10,400, 10,800]) |
| phase 5 partial forwarding | 17.4x (+16,777) | 78x (+39,127) | 201x (+50,116 [49,700, 50,600]) |

The main pass repeats the four Promatch rows on ten times more blocks with the same result (d = 11,
p = 1e-3, 323 M blocks, MWPM 1,015: 12.9x, 9.6x, 71x, 42x; d = 9, p = 5e-4, 1,713 M blocks, MWPM 909: 2.17x,
2.17x, 19.0x, 20.1x). Operational points agree in direction: d = 13, p = 1e-3 (268 M blocks, MWPM 158):
5,889 / 3,416 / 29,490 / 12,990 errors for full / no rescan / no stranded-flag rule / no early stop;
paper regime d = 11, p = 5e-4 (319 M blocks, MWPM 2): 8 / 8 / 310 / 214.

- **The stranded-flag rule and the early stop carry the safety, about equally.** Removing either multiplies
  the excess errors by 3 to 6 at d = 11, p = 1e-3 and by more where Promatch's own excess is small (15 to
  16 times at d = 9, p = 5e-4). The stranded-flag rule matters more at d = 7 and at p = 1e-3; the early stop
  slightly more at d = 9 and 11 below p = 1e-3. We predicted the early stop first.
- **The rescan carries none.** Applying all Step 2 candidates of a scan at once is as good at d = 7 and 9
  and clearly better at d = 11 and 13 (excess errors down 28% and 43%), and it needs fewer cycles (14.5
  against 19.3 on average at d = 11). A likely reason, not tested: after a rescan, pairs that became
  "isolated" only because their neighbours were just removed are taken first, and those are weaker
  evidence than candidates of the original subgraph.
- **Phase 5 partial forwarding is 15 times worse than Promatch at d = 11** and worse than every crippled
  Promatch variant. It has neither rule: Pinball pairs greedily everywhere and what it has paired cannot be
  reopened.
- Upstream's control flow (our verified copy) is within 6% of Algorithm 1 everywhere (12,561 against
  13,125 errors at d = 11, p = 1e-3).

**Where the extra errors come from** (diagnostic, d = 11, p = 1e-3, 20 M blocks, 738 blocks where Promatch
is wrong and MWPM right): blocks where Step 1 was enough are 70% of the blocks and 5% of the failures (3
per million); blocks that needed Step 2.1 are 27% and 52%; blocks that needed Step 2.2 are 2.2% and 37%
(640 per million); blocks that needed Step 3 are 0.014% and 5% (1.4% of them fail). The risk is in the
blocks where Promatch has to go beyond isolated pairs, and those blocks become common at p = 1e-3.

## Part K: chaining

### K1. Pinball first, then Promatch on the untouched block

If Pinball resolves the block, its answer is final; otherwise the untouched block goes to Promatch (cap 10)
and the exact matcher. p = 1e-3.

| | d = 7 | d = 9 | d = 11 | d = 13 (operational) |
|---|---|---|---|---|
| blocks | 9.1 M | 26 M | 83 M | 5.6 M |
| resolved by Pinball | 92.4% | 83.4% | 70.7% | 55.4% |
| forwarded with at most 10 flags (exact matcher only) | 6.1% | 4.1% | 0.4% | 0.0% |
| reach Promatch | 1.4% | 12.5% | 29.0% | 44.6% |
| Promatch alone would act on | 5.7% | 53.9% | 96.0% | 100% |
| errors: MWPM | 1,023 | 507 | 251 | 1 |
| errors: Pinball then MWPM | 1,080 | 515 | 251 | 1 |
| errors: Promatch alone | 1,226 | 1,739 | 3,405 | 131 |
| errors: chain | 1,259 | 1,695 | 3,336 | 128 |
| chain minus Promatch alone [95%] | +33 [12, 55] | -44 [-59, -30] | -69 [-85, -53] | -3 [-7, 0] |
| chain / Pinball then MWPM | 1.17x | 3.29x | 13.3x | - |
| blocks reaching Promatch: flags mean / 99.99th | 12.7 / 24 | 15.7 / 34 | 23.3 / 49 | 36.5 / 69 |
| same, Promatch alone | 12.5 / 24 | 14.7 / 33 | 21.3 / 47 | 34.4 / 68 |
| blocks reaching Promatch: cycles mean / 99th / 99.99th / max | 12.6 / 51 / 128 / 200 | 14.6 / 71 / 187 / 347 | 25.4 / 124 / 304 / 831 | 50.6 / 222 / 488 / 1,041 |
| same, Promatch alone | 11.1 / 39 / 113 / 200 | 11.8 / 53 / 154 / 347 | 19.3 / 98 / 262 / 831 | 40.9 / 192 / 450 / 1,041 |
| blocks over 240 cycles: chain / alone | 0 / 0 | 60 / 79 | 10,771 / 13,428 | 17,740 / 21,931 |

The d = 11 column merges two runs (125 and 30 minutes); the first alone had 183 MWPM errors.

- **The chain cuts Promatch's workload, not its errors.** At d = 11 Pinball takes 71% of the blocks, so
  Promatch runs on 29% of blocks instead of 96%. But the chain makes 3,336 errors against 3,405 for
  Promatch alone: 2% fewer. The blocks Pinball resolves are the ones Promatch also gets right; in 83 M blocks
  Promatch alone failed on 69 blocks that Pinball resolved, and the chain never failed where Promatch alone
  succeeded.
- **The slow blocks are not removed either.** The blocks that reach Promatch are the hard ones (more flags,
  30% more cycles on average), and four fifths of the blocks that exceed 240 cycles are still there (10,771
  against 13,428 at d = 11).
- Against the upstream scheme (Pinball, then MWPM for everything unresolved), the chain is 13 times worse at
  d = 11 and 3.3 times worse at d = 9. Pinball in front of MWPM costs nothing measurable at d = 9 and 11 (+8
  and +0 errors); Promatch in the middle is what costs.
- At d = 7 the chain is slightly worse than Promatch alone (+33 errors), because Pinball's own 160 errors in
  resolved blocks outweigh what it saves.

### K2. A team of N copies with a referee

Copy 0 is plain Promatch (cap 10); the other copies multiply every edge weight used for choosing by a
random factor between 0.9 and 1.1 (fixed per copy and edge). Each copy's leftovers go to the exact matcher
and the referee keeps the answer with the lowest total weight (true weights).

| | d = 7, p = 1e-3 | d = 9, p = 5e-4 | d = 9, p = 1e-3 | d = 11, p = 1e-3 | d = 13, p = 1e-3 (operational) |
|---|---|---|---|---|---|
| blocks; MWPM errors | 18 M; 2,100 | 1,713 M; 909 | 62 M; 1,192 | 323 M; 1,015 | 268 M; 158 |
| N = 1: errors (ratio to MWPM) | 2,535 (1.21x) | 1,975 (2.17x) | 4,104 (3.44x) | 13,125 (12.9x) | 5,889 |
| N = 2 | 2,451 (1.17x) | 1,790 (1.97x) | 3,756 (3.15x) | 11,683 (11.5x) | 5,112 |
| N = 4 | 2,387 (1.14x) | 1,648 (1.81x) | 3,449 (2.89x) | 10,559 (10.4x) | 4,555 |
| N = 8 | 2,360 (1.12x) | 1,539 (1.69x) | 3,267 (2.74x) | 9,940 (9.8x) | 4,288 |
| excess removed by N = 8 [95%] | 40% [35, 46] | 41% [38, 44] | 29% [27, 31] | 26% [25, 27] | 28% [26, 29] |
| winner's weight equals MWPM's, N = 1 / N = 8 (blocks above 10 flags, supplementary pass) | 99.60% / 99.81% | 99.96% / 99.99% | 99.69% / 99.85% | 99.25% / 99.66% | 97.86% / 99.02% |

Eight copies remove a quarter to two fifths of the excess errors, with diminishing returns after four. The
team does not bring Promatch near MWPM at d = 11 (9.8x). Whenever Promatch's answer differed from MWPM's,
its total weight was higher (0 exceptions in 5,101 such blocks at d = 11), so a weight referee is sound; the
limit is that all copies tend to make the same early mistake.

### K3. Which limit the chain reaches first

At 240 cycles (the FPGA budget) and d = 11, p = 1e-3 the chain loses 1.3e-4 of blocks to timeouts, three
times its own accuracy errors (4.0e-5) and forty times MWPM's rate (3.0e-6): speed first. From 1,000 cycles
(about 1 GHz) no block times out and accuracy is the limit (13x the upstream Pinball-then-MWPM scheme). State
is the same as for Promatch alone, since the chain needs the whole Promatch state for the blocks it gets,
plus Pinball's.

## Part E: are wrong readouts behind Promatch's failures?

Our regime, cap 10, no cycle limit. A *misread* is a readout flipped by an odd number of pure measurement
faults in the true fault record (this class also holds reset-type faults that look the same, so the numbers
are an upper bound, as in earlier phases). A *misread path* joins two flags that are not neighbours through
one unflagged node, where one of the two links is a misread. The oracle adds an "honorary neighbour" edge
for every misread path.

### E1. How often a misread path is present (d = 11, p = 1e-3; 118 M blocks, MWPM 382 errors)

| | count | share with a misread path |
|---|---|---|
| stranded flags at the start | 64.7 M | 27.9% |
| flags stranded by Step 4 | 1,671 | 19.5% |
| Step 3 uses | 17,130 | 41.2% |
| Step 4 uses | 1,025 | 12.5% |
| Promatch failures (wrong where MWPM is right): path at a stranded flag or a Step 3/4 flag | 4,445 | 29.7% |
| same failures: path anywhere in the block | 4,445 | 42.2% |
| for comparison, all blocks above 10 flags: at a stranded or Step 3/4 flag / anywhere | 113 M | 9.0% / 10.8% |

Failures are three to four times more likely than an average block to contain a misread path. d = 9:
27.3% of stranded flags, 39.8% of Step 3 uses, 22.9% of failures (6.0% of all blocks). d = 13
(operational): 29.8%, 41.6%, 37.8% (14.5%).

### E2. Oracle: honorary neighbour edges

| p = 1e-3 | d = 9 (51 M blocks, MWPM 1,005) | d = 11 (118 M, MWPM 382) | d = 13 (32 M, MWPM 10; operational) |
|---|---|---|---|
| plain Promatch: errors (excess) | 3,438 (+2,433) | 4,713 (+4,331) | 690 (+680) |
| oracle: errors (excess) | 2,762 (+1,757) | 3,419 (+3,037) | 457 (+447) |
| **excess errors removed [95%]** | **27.8% [25.7, 29.8]** | **29.9% [28.3, 31.5]** | 34.3% [30.4, 38.3] |
| Step 3 uses, plain to oracle | 560 to 116 | 17,130 to 3,263 (-81%) | 34,498 to 6,419 |
| Step 4 uses | 76 to 33 | 1,025 to 385 (-62%) | 1,335 to 489 |
| stranded flags at start | -27% | -28% | -30% |
| mean cycles | 11.82 to 11.91 | 19.34 to 19.44 (+0.5%) | 40.91 to 40.99 |
| oracle plus (also near-zero weight for a misread link between two flags): excess removed | 41.6% [39.4, 43.8] | 41.5% [39.8, 43.2] | 45.4% |

At d = 11, p = 5e-4 (operational, 21 Promatch errors in 57 M blocks) the oracle removes 4 errors.

### E3. Stop rule

**Passed:** the oracle removes 28% to 30% of the excess errors at the two points with enough MWPM errors
(the rule needed 20% at one point). Part F is therefore reported. It was computed in the same pass as E, on
the same blocks, so its numbers were visible together with E's; had E3 failed, F would have been dropped.

## Part F: one confidence bit per readout

Existing readout model (`src/soft_readout.py`, Gaussian, readout error p), one bit: "low confidence" when
the analog value is within a threshold that flags 1% of correct readouts. The model parameter f_hard is the
share of misreads drawn as fully confident; even at f_hard = 0 a misread can land outside the threshold, so
the measured share of misreads that look confident is given too. Promatch gets an honorary edge for every
path whose middle readout is low-confidence, and a low-confidence link between two flags gets the weight
that follows from the warning. The exact matcher and MWPM stay on hard decisions.

| p = 1e-3 | measured share of misreads that look confident | d = 9: excess removed | d = 11: excess removed | d = 11: share of oracle gain kept | d = 11: share of oracle-plus gain kept |
|---|---|---|---|---|---|
| oracle | 0 | 27.8% | 29.9% | 100% | 72% |
| model f_hard = 0 | 29% | 30.7% [28.6, 32.9] | 30.0% [28.4, 31.6] | 100% [96, 105] | 72% [70, 75] |
| model f_hard = 0.5 | 64% | 16.8% [14.8, 18.8] | 16.2% [14.7, 17.7] | 54% [50, 59] | 39% [36, 42] |
| model f_hard = 0.85 | 88.5% | 3.4% [1.9, 4.9] | 3.7% [2.5, 4.8] | 12% [8, 16] | 9% [6, 12] |

Step 3 uses at d = 11 fall from 17,130 to 4,793 / 9,116 / 14,106 for the three rows; mean cycles rise by
1.8% / 1.4% / 1.1% (1.5% / 1.3% / 1.1% of readouts are flagged low-confidence). d = 13 (operational):
32.9% / 20.6% / 2.4% of the excess removed.

- With a warning on most misreads, one bit does as well as the oracle's honorary edges. It keeps 72% of
  what an oracle that also reweights flagged links gets, because it both misses 29% of misreads and raises
  1% false alarms.
- The gain falls in step with the share of misreads that give a warning. The share measured on the real
  device in phases 8 and 9 (about 0.85 confident) lies between the last two rows, close to the last: a few
  percent of the excess errors.
- Even the oracle leaves 70% of Promatch's excess errors, so wrong readouts are a real but minor part of
  why Promatch fails.

## Supplementary pass (not in the prompt)

Run after the main pass on fresh blocks (`pm_extra.py`), for two reasons. (1) The main pass compared total
weights with a tolerance of 1e-6, below the rounding of PyMatching's reported weights, so its "weight equals
MWPM's" shares were too low and its referee broke exact ties by rounding noise; the shares quoted in K2 come
from this pass (tolerance 1e-4). Logical error counts of the main pass are not affected in any systematic
way: the team results of the two passes agree (d = 11, p = 1e-3: 26% and 27% of the excess removed by N = 8).
(2) "No rescan" was better than Promatch, so a stricter version was added: one scan only, then hand over
whatever is left.

| d = 11, p = 1e-3 (128 M blocks, MWPM 393) | errors | minus full Promatch [95%] | blocks left above 10 flags |
|---|---|---|---|
| full Promatch | 5,220 (13.3x) | | 0 |
| no rescan (as in Part B) | 3,990 (10.2x) | -1,230 [-1,350, -1,100] | 0 |
| single scan only | 3,875 (9.9x) | -1,345 [-1,470, -1,210] | 11,127 (0.009%) |

The first scan settles more than 99.9% of blocks, so the two versions are almost the same decoder. At d = 9,
p = 1e-3 no rescan saves 144 errors [59, 226] of 3,778; at d = 7 and at p = 5e-4 the difference is not
resolved; at d = 13 (operational) it nearly halves the errors (1,866 to 1,022).

## Unexpected

1. Promatch needs tens of cycles per block at p = 1e-3, not thousands (largest seen: 1,128).
2. Its accuracy, not its speed, is the problem at p = 1e-3: 12.9 times MWPM's errors at d = 11 with the
   paper's cap of 10, and still 6.0 times at the largest cap whose exact matcher fits (14).
3. The rescan after every match, which the paper presents as part of the design, lowers accuracy at d = 11
   and 13 and costs a third more cycles.
4. Putting Pinball in front removes 70% of Promatch's blocks and 2% of its errors.
5. One confidence bit matches the honorary-edge oracle when most misreads give a warning; we predicted 60%.
6. The paper's mean latency (68 to 70 ns) is not reproduced by its own code under probability-weighted
   averaging (41 ns serial, 25 ns with four pipelines).

## Prediction score

66 hits and 34 misses out of 100 scored predictions (`artifacts/phase10/score.md`). By part: gates 11 of
11; C1 13 of 27; C2 7 of 15; C3 5 of 7; C4 2 of 2; D 9 of 11; B 4 of 7; K 7 of 8; E 7 of 9; F 1 of 3.

- Right: every gate outcome, including that the latency would not reproduce; the cycle distributions at
  d = 11 and 13 (mean, 99th, 99.99th, max all inside the ranges); timeout shares at 240 cycles; "speed
  matters"; all bit counts and areas; the chain barely changing Promatch's errors (0.98, predicted 0.9);
  the team of 8 (26%, predicted 40% with range 10 to 70); the oracle cut (29.9%, predicted 30%); E3 passing.
- Wrong, same direction every time: I underestimated the number of flags per block by a factor of about 1.6
  at every point (10 misses), and with it how often Promatch acts and how much accuracy it loses: predicted
  3 times MWPM at d = 11, p = 1e-3, measured 12.9 (all five caps missed low). So "accuracy at SFQ speeds"
  was predicted as the limit, but its size was not.
- Wrong: the best FPGA cap (6, not 10); the stranded-flag rule, not the early stop, matters most at
  p = 1e-3; removing the rescan helps instead of hurting a little; the computed path estimate agrees with
  the table for 78% of node pairs, not 97%, and its cost in errors is resolved (+2.7%); the oracle removes
  81% of Step 3 uses, not 35%; one bit keeps 100% and 54% of the oracle gain at f_hard 0 and 0.5, not 60%
  and 30%; chain against Pinball-then-MWPM is 13x, not 2.7x.

## Deviations from the prompt, and what could not be verified

1. Blocks are sampled from the detector error model (as in earlier phases), not from the circuit.
2. 46 worker processes. Deadlines shorter than 25 minutes at points that cannot reach 200 MWPM errors and in
   the paper regime (2 to 12 minutes). Longer for the d = 11 chain run: 125 minutes, then 30 more on fresh
   blocks after the first stopped at 183 MWPM errors; Pinball runs at about 220 blocks per second per core.
3. d = 13, p = 1e-3 was run in every part but is operational everywhere (158 MWPM errors in 268 M blocks in
   the main pass after the full 25 minutes).
4. A Step 3 scan is charged the larger of edges and paths (the paper's rule), not edges plus that.
5. The four path groups, the size of the weight perturbation in K2 (10%) and the D1 array layouts are our
   choices; the paper gives none of them.
6. Pinball, the chain and phase 5 partial forwarding exist only for our regime (the Pinball code is written
   for this repository's memory-X layout), so Part B in the paper regime has the three Promatch variants
   only.
7. Parts E and F were computed in one pass, so the stop rule E3 did not save any compute (see E3). The first run of that pass lost MWPM's errors for
   blocks above 10 flags through a bug in the bookkeeping; it was fixed and the whole pass rerun.
8. The supplementary pass and the failure diagnostic were not asked for. `pm_run.py` keeps the weight
   tolerance it was run with, with a note, so that stored results can be reproduced.
9. Not verified: the paper's latency averages (Tables 4 and 5), its Table 2 logical error rates, the SFQ
   cell areas (taken from the literature, simulation only), the gate count of the pipeline, and the
   exact-matcher timing model (456 ns at cap 10, scaled by pairings and clock). The technology table is a
   model, not a measurement. No experiment here uses real hardware or real readout data.

Compute: about 350 core-hours in 8.5 hours of wall time (main pass 117, chain 154, misread and soft pass 37
plus 20 lost to the bug, supplementary 18, gates and upstream about 4), at nice priority on at most 48
processes.

# Phase 11: do the Promatch fixes combine? (branch `promatch-combined`)

Code: `promatch_combined/` (nothing from phases 1 to 10 and nothing upstream was modified; every decoder is
the phase 10 code, imported). Results: `artifacts/phase11/` (`results.json` has every number below,
`tables.md` the full tables, `score.md` the predictions against results). Rerun: `./run_phase11.sh`.
Predictions and the decision rules were committed before any phase 11 code or run
(`artifacts/phase11/predictions.json`, commit 95fd427); the pass style was committed before the main pass
(`partA_choice.json`, commit 5627b7b).

**Bottom line.** The fixes combine, but they overlap, and together they are not enough. At d = 11,
p = 1e-3 the best design that fits the timing model at an SFQ clock (no rescan, cap 14, team of 8) makes
4.53 times MWPM's logical errors [4.29, 4.80], down from 13.1 for baseline Promatch. Had the single gains
multiplied it would be at 3.9. By the rule fixed in advance: **Design is not viable at p = 1e-3.** At
p = 7e-4 it is at 3.01 [2.80, 3.24]: **marginal.** From d = 11 to d = 13 the gap is **still growing** (4.5 to
12.6 times MWPM). The cap of the exact matcher carries half of the gain and is the lever that cannot be
pushed further in the timing model (cap 16 would give 3.3 but needs 12 microseconds at 20 GHz).

**Terms** are those of phase 10. *Flag* = detection event. *Block* = one memory experiment of d rounds.
*Promatch* = predecoder that pairs neighbouring flags and stops when at most *cap* flags are left; the
*exact matcher* (PyMatching on the leftover flags) pairs the rest. *MWPM* = PyMatching on the untouched
block. *Rescan* = recomputing who neighbours whom after each pairing. *Excess errors* = logical errors minus
MWPM's on the same blocks. *Ratio* = errors divided by MWPM's, stated only where MWPM has at least 200
errors (otherwise the point is *operational*). Brackets are 95% paired bootstrap intervals over blocks.
*Over time* = predecoder time plus exact-matcher time above 960 ns under the phase 10 timing model; such a
block counts as a logical error at that clock.

**Design** = (pass style, cap, team size N, path lengths, confidence bit). Baseline = (full Promatch, 10, 1,
table, none). *Full combination* = (no rescan, 14, 8, formula, none). Pass styles: full Promatch; *no
rescan* (every Step 2 candidate of a scan is applied, then a new scan; phase 10 Part B); *one scan only*
(phase 10 supplementary pass). Team: copy 0 plain, copies 1 to 7 with weights perturbed by 10% (phase 10
seeds), referee keeps the lowest total weight, tolerance 1e-4, ties keep the earlier copy. Formula = the
phase 10 Part D2 estimate as the Step 3 ordering key. Confidence bit = phase 10 Part F at model settings
f_hard = 0 and 0.85 (29% and 88.5% of wrong readouts look confident at p = 1e-3), exact matcher and MWPM on
hard decisions.

**Timing, per block.** time = cycles / f + 456 ns x pairings(flags left) / 945 x (250 MHz / f), with
pairings(k) = (k - 1)!! for even k and k!! for odd k (945, 10,395, 135,135, 2,027,025 for 10, 12, 14, 16
flags, as in phase 10). A team's time is that of its slowest copy. Phase 10 charged the exact matcher at the
cap for every block; here it is charged at the flags the block actually left, as the prompt asks. For the
SFQ clocks this changes nothing (see below).

Figures (`artifacts/phase11/plots/`): `fig1_ladder.png` (the ladder at each point),
`fig2_ratio_vs_p_and_d.png` (ratio to MWPM against error rate and distance, baseline and best design),
`fig3_weight_precision.png` (logical errors against weight precision).

## Gates

**G1, pass.** Dedicated run on new seeds, d = 11, p = 1e-3, 176.7 M blocks, MWPM 550 errors; rule: inside the
phase 10 interval, or within 2 combined standard errors.

| number | phase 10 | phase 11, gate run | phase 11, main pass (329 M blocks) |
|---|---|---|---|
| baseline, ratio to MWPM | 12.93 [12.17, 13.73] | 12.82 [11.85, 13.97] | 13.06 [12.29, 13.91] |
| cap 14, ratio | 5.98 [5.65, 6.37] | 6.00 [5.56, 6.49] | 6.15 [5.81, 6.54] |
| no rescan, excess errors removed | 28.1% [26.7, 29.5] | 28.8% [26.9, 30.7] | 26.6% [25.2, 28.0] |
| team of 8, ratio | 9.79 [9.21, 10.39] | 9.55 [8.82, 10.39] | 9.92 [9.34, 10.51] |
| formula, more errors | 2.65% [2.34, 2.99] | 2.65% [2.23, 3.09] | 2.37% [2.06, 2.70] |

All ten new values pass (largest difference 1.5 combined standard errors). Before the gate run, the phase 11
chunk decoder was compared with the phase 10 workers (`pm_extra.py`, `pm_run.py`) on the same 150,000 blocks:
errors, total weights, cycles, flags left and referee counts were identical for every shared decoder.

**G2, pass.** With a cap of one million, Promatch makes no match and outcome and total weight equal MWPM's
on every block: 900,000 blocks over the five points, three pass styles, each plain, perturbed and with the
formula.

**Confidence sampler (not a named gate).** The confidence rungs need a confidence value per readout. Phase
10 drew them in a per-block Python loop; phase 11 draws the same one-bit law in vectorized form. Check at
cap 10, one copy, table, 88 M blocks: excess removed 29.4% [27.4, 31.4] and 3.0% [1.7, 4.4] (phase 10: 30.0%
[28.4, 31.6] and 3.7% [2.5, 4.8]); 28.8% and 88.5% of wrong readouts look confident, 1.54% and 1.08% of
readouts are flagged (phase 10: 29%, 88.5%, 1.5%, 1.1%).

## Part A: the pass style, chosen on a pilot

Pilot: 20 M blocks at d = 11, p = 1e-3, cap 14, one copy, seeds not used anywhere else. Rule (written
before the pilot): fewest logical errors at SFQ 20 GHz with over-time blocks counted; a style with fewer
scans is preferred if it is within the paired interval of the best.

| pass style | errors, no time limit | errors at SFQ 20 GHz | blocks left above 14 flags | mean cycles (blocks above 14 flags) |
|---|---|---|---|---|
| full Promatch | 362 | 362 | 0 | 18.0 |
| no rescan | 337 | 337 | 0 | 15.5 |
| one scan only | 337 | 362 | 25 | 15.5 |

MWPM: 51 errors. Full minus no rescan: +25 [-5, 55]. One scan only minus no rescan at 20 GHz: +25 [16, 35]:
it decodes every block as no rescan does, but the 25 blocks it leaves above 14 flags are over time at every
clock (16 flags need 12 microseconds at 20 GHz). **Chosen: no rescan.** The main pass confirms it on 329 M
blocks at cap 14, one copy: full 6,258, no rescan 5,602, one scan only 5,595 with no time limit and 5,934 at
20 GHz (339 blocks over time).

At cap 14 the gain of no rescan over full Promatch is 12% of the excess errors, not the 27% it has at
cap 10.

## Part B: ladder, leave-one-out, grid

### B1. Ladder at the main point (d = 11, p = 1e-3; 329.3 M blocks, MWPM 1,017 errors)

Every design decodes the same blocks. At the three SFQ clocks no block of any ladder design is over time,
so errors and ratios at 20, 50 and 90 GHz equal those with no time limit.

| design | errors | ratio to MWPM | excess removed vs baseline | this step removes | over time, FPGA 250 MHz / SFQ | winner's weight = MWPM's (blocks above the cap) |
|---|---|---|---|---|---|---|
| baseline (full Promatch, cap 10, one copy, table) | 13,281 | 13.06 [12.29, 13.91] | | | 0.38% / 0 | 99.25% |
| + no rescan | 10,018 | 9.85 [9.30, 10.45] | 27% [25, 28] | 27% [25, 28] | 2.9e-6 / 0 | 98.54% |
| + cap 14 | 5,602 | 5.51 [5.21, 5.84] | 63% [62, 64] | 49% [48, 50] | 96.0% / 0 | 99.58% |
| + team of 8 | 4,612 | 4.53 [4.29, 4.80] | 71% [70, 72] | 22% [20, 23] | 96.0% / 0 | 99.80% |
| + formula (full combination) | 4,616 | 4.54 [4.29, 4.80] | 71% [70, 72] | -0.1% [-0.3, 0] | 96.0% / 0 | 99.80% |
| full combination + confidence bit, 29% look confident | 3,755 | 3.69 [3.49, 3.91] | 78% [77, 79] | 24% [22, 26] | 96.0% / 0 | |
| full combination + confidence bit, 88.5% look confident | 4,545 | 4.47 [4.22, 4.73] | 71% [70, 72] | 2.0% [1, 3] | 96.0% / 0 | |

On the 250 MHz FPGA every block that hands 11 or more flags to the exact matcher is over time (12 flags
need 5 microseconds), so no cap-14 design fits there. The winner's weight equals MWPM's less often after "no
rescan" (98.54%) although errors fall: the single pass makes more non-minimal choices, but fewer of them
change the logical outcome.

### B1. The other points

| point | blocks | MWPM errors | baseline | + no rescan | + cap 14 | + team of 8 | full combination | excess removed by the full combination |
|---|---|---|---|---|---|---|---|---|
| d = 9, p = 1e-3 | 59 M | 1,082 | 3.62 [3.43, 3.82] | 3.50 | 1.71 | 1.49 | 1.49 [1.43, 1.54] | 81% [80, 83] |
| d = 13, p = 1e-3 | 1,013 M | 469 | 49.0 [45.0, 54.0] | 27.6 | 15.4 | 12.6 | 12.7 [11.7, 13.9] | 76% [75, 76] |
| d = 11, p = 7e-4 | 1,465 M | 514 | 11.3 [10.4, 12.4] | 8.76 | 3.66 | 3.01 | 3.01 [2.80, 3.24] | 81% [79, 82] |
| d = 11, p = 5e-4, operational | 1,176 M | 45 | 505 errors | 399 | 146 | 108 | 108 errors; 0.21 of baseline [0.18, 0.25] | 86% [83, 89] |

No block of a ladder design is over time at an SFQ clock at any point (largest block time of the full
combination at 20 GHz: 834 ns at d = 11, 857 ns at d = 13). Share of blocks above 14 flags: 23% (d = 9), 84%
(d = 11), 99.7% (d = 13) at p = 1e-3; 48% and 18% at p = 7e-4 and 5e-4.

Confidence rungs on top of the full combination (decoded on every block at d = 9, on a quarter of the
blocks at the other three points; compared with the full combination on the same blocks):

| point | blocks | errors: full combination / + bit (f_hard = 0) / + bit (f_hard = 0.85) | excess removed, f_hard = 0 | excess removed, f_hard = 0.85 | measured share of wrong readouts that look confident |
|---|---|---|---|---|---|
| d = 9, p = 1e-3 | 59 M | 1,607 / 1,454 / 1,600 | 29% [24, 34] | 1.3% [-2, 4] | 28.8% / 88.5% |
| d = 13, p = 1e-3 | 253 M | 1,477 / 1,070 / 1,485 | 30% [27, 33] | -0.6% [-3, 2] | 28.8% / 88.5% |
| d = 11, p = 7e-4 | 366 M | 370 / 307 / 358 | 26% [19, 32] | 4.9% [0, 10] | 21.0% / 87.3% |
| d = 11, p = 5e-4 | 294 M | 25 / 22 / 25 | not resolved | not resolved | 14.9% / 86.4% |

The same model settings give a different share of confident-looking misreads at lower p, because the
readout model's separation depends on p.

### B2. Leave one out of the full combination

Cells: ratio to MWPM, and the share of the excess errors that the lever removes inside the full combination
(excess of the full combination against the design without the lever).

| removed lever | d = 11, p = 1e-3 | d = 9, p = 1e-3 | d = 13, p = 1e-3 | d = 11, p = 7e-4 | d = 11, p = 5e-4 (errors) |
|---|---|---|---|---|---|
| none (full combination) | 4.54 (4,616 errors) | 1.49 (1,607) | 12.7 (5,958) | 3.01 (1,545) | 108 |
| no rescan (full Promatch instead) | 4.67; 4% [1, 6] | 1.42; -16% [-24, -8] | 18.4; 33% [31, 35] | 2.99; -1% [-5, 4] | 109; not resolved |
| cap 14 (cap 10 instead) | 8.25; 51% [50, 53] | 2.95; 75% [73, 77] | 23.6; 48% [47, 49] | 7.11; 67% [65, 69] | 315; 77% [71, 82] |
| team of 8 (one copy instead) | 5.51; 22% [20, 23] | 1.71; 32% [28, 35] | 15.5; 19% [18, 21] | 3.66; 25% [22, 27] | 146; 38% [27, 48] |
| formula (table instead) | 4.53; -0.1% | 1.49; 0 | 12.6; -0.7% [-1.0, -0.5] | 3.01; 0 | 108; 0 |

- **Cap 14 is the largest lever everywhere** (half to three quarters of the excess errors).
- **The team is second at d = 9 and 11** (a fifth to a third), with 77% of the gain of eight copies reached
  by four.
- **No rescan depends on distance.** Inside the full combination it removes 33% at d = 13, 4% at d = 11,
  nothing at p = 7e-4, and at d = 9 it costs 5% more errors (1,607 against 1,536). Alone on the baseline it
  removes 45%, 27%, 25% and 5% at those points.
- **The formula is free inside the full combination**: 4 more errors in 4,616 at d = 11 and 40 more in 5,918
  at d = 13 (0.7%), against 2.4% and 9% at cap 10 in phase 10. Step 3, the only user of path lengths, runs
  in 410 of 277 M blocks at cap 14 with no rescan (44,934 of 316 M for the baseline).

### Do the levers add up, overlap or help each other?

Rule (fixed in advance): g(X) = excess errors of X / excess errors of the baseline on the same blocks, no
time limit; compare g(full combination) with the product of the four single-lever g's.

| lever | alone on the baseline: excess errors times | inside the full combination: times | inside / alone |
|---|---|---|---|
| no rescan | 0.734 [0.720, 0.748] | 0.964 [0.937, 0.991] | 1.31 [1.27, 1.35] |
| cap 14 | 0.427 [0.417, 0.438] | 0.488 [0.474, 0.502] | 1.14 [1.11, 1.18] |
| team of 8 | 0.739 [0.730, 0.748] | 0.784 [0.769, 0.799] | 1.06 [1.04, 1.08] |
| formula | 1.026 [1.022, 1.029] | 1.001 [1.000, 1.003] | 0.98 [0.97, 0.98] |

Full combination: 0.293 [0.284, 0.303]. Product of the four: 0.238 [0.229, 0.247]. Ratio 1.23 [1.19, 1.27]:
**the levers overlap.** If the gains had multiplied the full combination would be at 3.87 times MWPM; it
is at 4.54. Most of the overlap is between no rescan and cap 14: both remove errors made in the later,
riskier matches, and with cap 14 Promatch stops before most of them. The confidence bit does not overlap
with the others: it removes 24% [22, 26] on top of the full combination, against 29% alone at cap 10.

### B3. Grid at the main point (no rescan, formula; ratio to MWPM, same at every SFQ clock)

| cap | N = 1 | N = 4 | N = 8 |
|---|---|---|---|
| 10 | 10.07 [9.49, 10.71] | 8.64 [8.15, 9.17] | 8.25 [7.77, 8.77] |
| 12 | 7.39 [6.97, 7.86] | 6.41 [6.04, 6.80] | 6.12 [5.78, 6.50] |
| 14 | 5.51 [5.22, 5.84] | 4.76 [4.51, 5.04] | 4.54 [4.29, 4.80] |
| 16, reference, does not fit | 4.07 [3.86, 4.30] | | 3.33 [3.16, 3.52] |

Cap 16 with no time limit; under the timing model 84% of blocks are over time at every SFQ clock (16 flags:
2,027,025 pairings, 12.2 / 4.9 / 2.7 microseconds at 20 / 50 / 90 GHz). Each two flags of cap multiply the
errors by about 0.74, at every N; four copies reach 77% to 79% of the gain of eight.

## Part C: verdict (rule fixed in advance)

Best design that fits the timing model at an SFQ clock and does not use the confidence bit, chosen as the
one with the fewest errors at SFQ 20 GHz at the main point: **no rescan, cap 14, team of 8, with the path
table**: 4,612 errors. The same design with the formula has 4,616 (difference 4 [0, 9]).

- d = 11, p = 1e-3: 4.53 times MWPM [4.29, 4.80]. **Design is not viable at p = 1e-3.**
- d = 11, p = 7e-4: 3.01 times MWPM [2.80, 3.24] (1,545 errors, MWPM 514). **Marginal.**
- d = 11 to d = 13 at p = 1e-3: 4.53 to 12.62 [11.58, 13.85], a factor 2.78 [2.50, 3.09]. **Still growing.**
  (d = 9: 1.49 [1.43, 1.54].)

The numbers are the same at 20, 50 and 90 GHz. With one confidence bit and 29% of wrong readouts looking
confident the design would be at 3.69 [3.49, 3.91]; at the real device's level (about 88.5%) at 4.47.
Neither is part of the verdict.

## Part D: what the hardware would have to do

For the full combination (the formula variant of the best design: 4 more errors in 4,616, 94% fewer bits).
No synthesis, no gate counts.

### D1. State

Phase 10 layout (`state_bits`), working arrays sized for the 99.99th percentile flag count at p = 1e-3. The
working arrays (vertex, neighbour, degree, dependents) are per copy. The edge table (8 bits per edge) is
needed once if a copy derives its 10% perturbation from the edge number, and once per copy if each copy
stores its own perturbed weights; both are given.

| bits | d = 9 | d = 11 | d = 13 |
|---|---|---|---|
| flags the arrays are sized for | 32 | 47 | 68 |
| working arrays, one copy | 3,072 | 4,559 | 7,548 |
| edge table | 15,560 | 29,048 | 48,680 |
| one copy, formula | 18,632 | 33,607 | 56,228 |
| 8 copies, formula, edge table per copy | 149,056 | 268,856 | 449,824 |
| 8 copies, formula, one shared edge table | 40,136 | 65,520 | 109,064 |
| path table (2 bits per pair of nodes), if kept, shared | 320,000 | 1,036,800 | 2,765,952 |
| area, 8 copies, formula, edge table per copy: dense cell 2.4 / our 5 / standard 625 square microns per bit | 0.36 / 0.75 / 93 mm^2 | 0.65 / 1.3 / 168 mm^2 | 1.08 / 2.2 / 281 mm^2 |
| same with one shared edge table | 0.10 / 0.20 / 25 mm^2 | 0.16 / 0.33 / 41 mm^2 | 0.26 / 0.55 / 68 mm^2 |

Not counted, as in phase 10: logic, and whatever the exact matcher itself stores (it needs a path weight
for every pair of leftover flags; eight matchers run in parallel).

### D2. Exact-matcher work per block (d = 11, p = 1e-3, 329 M blocks)

| | value | source |
|---|---|---|
| flags handed to the exact matcher, per block: mean / 99.99th percentile / largest | 13.3 / 14 / 14 (13.6 on blocks above 14 flags) | measured |
| predecoder cycles, blocks above 14 flags: mean / 99.99th percentile / largest | 15.5 / 47 / 384 (baseline: 19.3 / 262 / 733) | measured |
| pairings examined per block, per copy / all 8 copies | 124,000 / 992,000 | measured flags, pairings formula |
| pairings at 10 / 12 / 14 / 16 flags | 945 / 10,395 / 135,135 / 2,027,025 | model |
| work per pairing at 14 flags | 6 additions and 1 comparison (k/2 - 1 additions for k flags) | model |
| exact-matcher time at 14 flags: FPGA / 20 / 50 / 90 GHz | 65,208 / 815 / 326 / 181 ns | model |
| whole block, slowest copy, 20 / 50 / 90 GHz: mean | 749 / 299 / 166 ns | model on measured blocks |
| whole block, slowest copy, 20 / 50 / 90 GHz: largest (window 960 ns) | 834 / 334 / 185 ns | model on measured blocks |

At 20 GHz the exact matcher takes 85% of the window and the predecoder at most 19 ns of it. The margin at
20 GHz is 126 ns: a matcher 15% slower than the model assumes would not fit.

### D3. Weight precision (separate pass, 316.8 M blocks, MWPM 1,003 errors)

Every edge weight becomes an integer from 1 to 2^b - 1 (uniform step from zero to the largest weight). The
exact matcher works on the integer weights, the referee compares integer totals. The decoding graph has
edge weights from 4.15 to 8.23 and only 23 distinct values.

| bits | distinct levels used | team of 8: errors | change | one copy: errors | change | referee ties between copies with different answers (267 M blocks) | bits for a total weight |
|---|---|---|---|---|---|---|---|
| unquantized | | 4,462 | | 5,315 | | 0 | |
| 3 | 4 | 4,641 | +4.0% [2.5, 5.5] | 5,581 | +5.0% [3.7, 6.3] | 261 | 8 |
| 4 | 8 | 4,499 | +0.8% [-0.2, 1.9] | 5,379 | +1.2% [0.2, 2.2] | 141 | 9 |
| 6 | 15 | 4,459 | -0.1% [-0.6, 0.4] | 5,303 | -0.2% [-0.7, 0.2] | 28 | 11 |
| 8 | 23 | 4,456 | -0.1% [-0.4, 0.1] | 5,311 | -0.1% [-0.3, 0.1] | 8 | 13 |

Six bits per edge weight lose nothing measurable; four bits cost about 1%; three bits 4%. The predecoder's
own ordering of candidate pairs was not quantized.

A design without the path table has no true path weight for a Step 3 pair. With the referee charging such a
pair by the formula's estimate instead: 4,461 errors against 4,462; a Step 3 pair exists in 432 blocks and
the answer changes in 1.

### D4. Referee work

Eight total weights and seven comparisons per block. In the main pass, of the 277 M blocks above 14 flags:
all eight copies have the same total weight in 99.34%; the winner is not the unperturbed copy in 0.25%;
some copy has a different weight in 0.66%; the lowest weight is shared by two or more copies in 99.93%. Two
copies never shared the lowest weight with different answers (0 blocks in 277 M) at full precision, so the
tie rule does not matter there. Whenever a design's answer had a weight different from MWPM's it was
higher (0 blocks below).

## Part E (exploratory, not part of the verdict): hand over by groups

The leftover flags are split into groups such that two flags in different groups are farther apart than T
(path weight inside the lattice, not through the boundary). Each group is matched exactly on its own
(PyMatching on that group's flags; every flag may match the boundary), and the predecoder hands over as soon
as the sum over groups of pairings(group size) is at most 135,135. Blocks that end with at most 14 flags
are matched in one piece. The predecoder is the phase 10 loop, copied by a script into
`promatch_combined/core/pc_core.cpp` with this one stop test added; with the test switched off the copy is
identical to phase 10 on every output (24 variant combinations, 20,000 blocks). T in units of the typical
edge weight (6.18), the phase 10 path-group limits. d = 11, p = 1e-3, 177.2 M blocks, MWPM 597 errors; the
full combination on these blocks: 2,483 errors, 4.16 [3.88, 4.49]; all designs are no rescan, team of 8,
formula.

| T | blocks above 14 flags handed over untouched | flags left: mean / largest | groups per block | grouped answer has the same total weight as PyMatching on all leftover flags | errors (ratio to MWPM) | against the full combination | same leftovers matched in one piece (not affordable) |
|---|---|---|---|---|---|---|---|
| 2.5 | 85.5% | 21.5 / 55 | 6.4 | 99.914% (126,356 blocks differ) | 29,001 (48.6 [44.9, 52.7]) | 11.7 times | 1,211 (2.03 [1.91, 2.16]) |
| 3.5 | 44.5% | 18.6 / 44 | 3.8 | 99.9964% (4,694 differ) | 3,053 (5.11 [4.77, 5.50]) | 1.23 times [1.19, 1.27] | 1,761 (2.95 [2.76, 3.16]) |
| 4.5 | 14.9% | 15.8 / 37 | 2.4 | 99.99976% (201 differ) | 2,231 (3.74 [3.50, 4.01]) | 0.90 times [0.88, 0.92] | 2,185 (3.66 [3.43, 3.93]) |

No block is over time at an SFQ clock (the pairings are capped at 135,135 by construction; the time to form
the groups is not in the timing model).

- The grouped answer almost always has the minimum weight, but "almost" is not enough at T = 2.5: one block
  in 1,200 gets a heavier answer, about 210 such blocks for every logical error of MWPM, and the design
  ends at 49 times MWPM.
- At T = 4.5 the group rule beats the fixed cap by 10% [8, 12] (3.74 against 4.16 on the same blocks). It
  hands over only 15% of blocks untouched, so most of the possible gain is not reached.
- The last column is what an exact matcher would get on what the group rule hands over: 2.0 times MWPM at
  T = 2.5, where 86% of the blocks are never touched by the predecoder. So the errors of the full combination come
  from the predecoder's pairings, and a matcher that could take about 22 flags in groups without losing the
  minimum would halve them. A grouping test that is exact (rather than a distance threshold) was not tried.

## Unexpected

1. No rescan, the cheapest lever, contributes almost nothing inside the full combination at d = 11 (4%
   [1, 6] of the excess, against 27% alone), costs 5% at d = 9, and is the second-largest lever at d = 13
   (33%).
2. No rescan nearly removes the FPGA's timeouts at cap 10: at d = 11, p = 1e-3 it leaves 960 blocks in 329 M
   above the 126-cycle budget of the 250 MHz FPGA (baseline: 1.26 M), which gives 10.8 times MWPM on the
   FPGA (9.5 with a team of 8) against 1,254 for baseline Promatch at cap 10 and 112 for the best FPGA
   design of phase 10. At d = 13: 195 against 84,900.
3. "One scan only" leaves just 25 blocks in 20 M above 14 flags (predicted: 400), yet that is enough to
   lose to "no rescan" once those blocks count as errors.
4. The formula costs nothing once the cap is 14 and the rescan is gone (Step 3 runs in 1.5 blocks per
   million).
5. Four bits per weight are nearly enough; the graph has only 23 distinct edge weights.
6. Part E: an exact matcher on what a group rule hands over would be at 2.0 times MWPM, but a distance
   threshold that makes this affordable is wrong once in 1,200 blocks and ruins it.

## Prediction score

88 hits and 7 misses out of 95 scored predictions (`artifacts/phase11/score.md`). By part: gates 11 of 11; A
8 of 9; ladder at the main point 10 of 10; leave-one-out 5 of 5; grid 12 of 12; combine 2 of 2; timing 7 of
7; weights 2 of 2; other points 10 of 13; verdict 5 of 6; hardware 12 of 13; Part E 3 of 4; throughput 1 of
1.

- The ranges were wide, and many hits sit in the upper half: the full combination was predicted at 3.9
  times MWPM (range 2.9 to 5.0) and came out at 4.54. So the one miss that matters is the verdict at
  p = 1e-3: predicted "marginal" (50%, with "not viable" at 45%), measured not viable.
- Other misses: blocks that "one scan only" leaves above 14 flags (25, predicted 400); the baseline at
  d = 13 (49 times MWPM, predicted 37); MWPM errors collected at p = 7e-4 and 5e-4 (514 and 45, predicted
  200 and 15: the decoder ran 3 times faster than assumed); 3-bit weights (+4%, predicted +60%); the share
  of grouped answers with minimum weight at the smallest T (99.91%, predicted 97%).
- Right: every gate; the pass style; all rungs and all grid cells within 20%; cap 14 as the largest
  lever; "overlap"; "marginal" at p = 7e-4; "still growing"; that the table variant would be best by a hair.

## Deviations from the prompt, and what could not be verified

1. Preflight: `git status` showed no change to any tracked file and no job was running, but untracked log
   folders of phases 3, 4, 4b and 10 and `phase10.log` were present (last written on 18 December), and the
   branch `promatch-combined` already existed at 2e2eb88 with no commits of its own. The run went ahead on
   that branch; the old logs were left untouched and are not committed.
2. Timing: the exact matcher is charged at the flags a block actually leaves (prompt), where phase 10
   charged it at the cap for every block. A team's time is that of its slowest copy. Both are stated in
   `predictions.json`. At the SFQ clocks no result depends on either choice.
3. The Part A rule (errors at SFQ 20 GHz with over-time blocks counted) is our reading of "compare the three
   pass styles"; it was written down before the pilot. With errors under no time limit as the metric, "one
   scan only" and "no rescan" tie and the fewer-scans rule would have picked "one scan only".
4. G1 was checked on a dedicated 12-minute run before the pilot, and again on the main pass.
5. The best design by the Part C rule keeps the path table (4 errors fewer than with the formula). Part D
   is given for the formula variant, with the table's bits listed beside it.
6. The confidence rungs were decoded on every block at d = 11, p = 1e-3 and d = 9, and on every fourth chunk
   of blocks at the other three points (they need the true fault record, which is slower to sample). They
   are compared with the full combination on those same blocks. Confidence values come from a vectorized
   re-implementation of the phase 10 sampler (checked above). For the confidence designs the referee
   compares totals in which honorary and low-confidence pairs carry the weights the predecoder used.
7. "29%" and "88.5%" are the phase 10 model settings f_hard = 0 and 0.85; the measured shares are 28.8% and
   88.5% at p = 1e-3 but 21% and 87% at p = 7e-4 and 15% and 86% at p = 5e-4.
8. As in phase 10, the formula replaces the path table only as the ordering key of Step 3. The weight and
   the logical parity of a Step 3 pair are still those of the true shortest path, and the referee uses true
   total weights. Hardware without the table would have to compute both from coordinates; only the
   referee's side of this was tested (D3: 1 answer changes in 317 M blocks).
9. Deadlines: d = 11, p = 1e-3 stopped at 1,000 MWPM errors after 75 minutes and d = 9 after 4 minutes; the
   other three points ran to their deadlines. d = 11, p = 5e-4 is operational (45 MWPM errors).
10. Weight precision (D3): uniform quantization from zero to the largest weight; the predecoder's own
    ordering weights were left unquantized; MWPM stays unquantized.
11. Part E: T is in units of the typical edge weight, distances are lattice paths not through the boundary,
    blocks that end with at most 14 flags are matched in one piece, and the time to form groups is not
    modelled. The stop test needed a copy of the phase 10 loop (new file, generated, verified identical with
    the test off); `promatch_study/` is unchanged.
12. Not verified: the timing model itself (456 ns at 10 flags, scaling with pairings and clock; from the
    paper and the phase 10 prompt), SFQ cell areas (literature, simulation only), logic area, the exact
    matcher's own storage, and anything on real hardware or real readout data. Blocks are sampled from the
    detector error model, one check type, as in phase 10.

Compute: 339 core-hours in the stored runs (gate 9, pilot 0.5, main 58, other points 222, weight precision
19, groups 31), 46 processes at nice priority, 7.6 hours of wall time from the first command to the last
run, plus the write-up.

# Phase 12: does a cluster-growing (union-find) decoder clear the accuracy bar? (branch `uf-baseline`)

Code: `uf_study/` (nothing from phases 1 to 11 and nothing upstream was modified; graph, block sampling, MWPM
and the statistics are the phase 10/11 code, imported). Results: `artifacts/phase12/` (`results.json` has
every number below, `tables.md` the full tables for all 35 variants, `score.md` the predictions against
results). Rerun: `./run_phase12.sh`. Predictions, the definition of every variant and the rule for choosing
the "pulse-friendly" decoder were committed before any decoder code was written or run
(`artifacts/phase12/predictions.json`, commits 219576d and 4703ab4).

**Bottom line.** Union-find is accurate enough, provided the edges have weights. At d = 11, p = 1e-3, with all
odd clusters growing at once, weights rounded to 3 bits and an exact matcher inside each cluster, it makes
**1.09 times** MWPM's logical errors [1.06, 1.12] (1,510 against 1,389 on the same 458 M blocks). With the
plain peeling step instead of the matcher and 4-bit weights: 1.29 [1.24, 1.35]. By the rule fixed in advance:
**Union-find clears the bar at p = 1e-3**, and also at d = 11, p = 7e-4 (1.18 [1.12, 1.25]). From d = 11 to
d = 13 the ratio is **level** (1.09 to 1.12; factor 1.03 [0.96, 1.11]), where the Promatch full combination
went from 4.5 to 12.7 (factor 2.8; different blocks). With equal edge lengths and peeling, the simplest
pulse design, it does **not** clear the bar: 4.76 times MWPM [4.52, 5.01], and that ratio grows with distance.

**How many things were compared.** 35 union-find variants were decoded on every block: 3 growth orders x 5
edge-length sets x 2 corrections (30), plus 5 variants with a capped matcher. The verdict uses one of them,
chosen by a rule written down before the run from a pool of 8 (all clusters at once; equal lengths or 2, 3,
4-bit weights; peeling or exact matching inside clusters): the one with the fewest errors at the main point.
It is chosen on the same blocks it is scored on. The four matching variants of the pool lie between 1,510 and
1,603 errors and the winner is 9 errors ahead of the runner-up (4-bit weights, 1,519; paired interval of the
difference [-43, +24]), so "3 bits" against "4 bits" is not a finding. Every one of the four clears the bar,
as do 3-bit and 4-bit peeling (1.43, 1.29), so the verdict does not depend on the choice. Two groups were
added after the first test and are outside the pool: growth order c and the capped matcher (see Deviations).

**Terms.** *Flag* = detection event. *Block* = one memory experiment of d rounds (SI1000 noise, X-check
detectors, sampled from the error model, as in phases 10 and 11). *MWPM* = PyMatching on the whole block.
*Cluster* = a connected set of vertices; it starts as one flag. *Odd cluster* = holds an odd number of flags
and does not touch the boundary; only odd clusters grow. *Link* = an edge of the decoding graph. *Ratio* =
logical errors divided by MWPM's on the same blocks, stated only where MWPM has at least 200 errors
(otherwise the point is *operational*). Brackets are 95% paired bootstrap intervals over blocks.
*Pairings* of k flags = the number of ways to pair them up, (k - 1)!! (k!! for odd k, the boundary being the
extra partner); 14 flags give 135,135, the budget of the phase 11 exact matcher.

**Variant names** `order_lengths_correction`.
Order (V1): `a` all odd clusters grow in every step; `b` only the odd cluster with the fewest vertices grows,
strictly one at a time, ties to the lowest vertex number (the definition committed before the run); `c` all
odd clusters that share the fewest vertices grow together (added after the first test).
Lengths (V2): `eq` every link is 2 units long, so a step is half a link; `q2`, `q3`, `q4` weight rounded to b
bits by the phase 11 rule (q = round(weight / step), step = largest weight / (2^b - 1), at least 1), link
length 2q units; `full` the same with 16 bits. The weights here run from 4.15 to 8.23, so 2 bits leave two
levels (2, 3), 3 bits four (4 to 7), 4 bits eight (8 to 15).
Correction (V3): `peel` the standard peeling step (spanning forest of each cluster, started from all of the
cluster's boundary links at once; an edge is in the correction when an odd number of flags hangs below it);
`match` PyMatching, with unrounded weights, on the flags of each cluster separately, answers combined by
XOR; `cap14` the same, but a cluster with more than 14 flags keeps its peeling answer.

**The mesh-style decoder** (`uf_study/core/uf_core.cpp`, C++). Vertex state: flag, occupied, cluster
membership. Link state: a growth counter. One synchronous step: every link gains one unit for each of its ends
that is occupied and belongs to an odd cluster; afterwards every link that reached its length is fused (its
clusters join, an empty end becomes occupied, a fused boundary link puts the cluster at the boundary), then
parities are recomputed. Every boundary link ends in its own boundary vertex. Nothing is sorted. The
simulation skips steps in which no link completes and counts them. Self-check (`uf_study/uf_check.py`): a
literal Python model that updates every link in every unit step and rebuilds the clusters from scratch gives
the same clusters and the same step count on every block tried (360 blocks x 12 configurations, including
random link lengths), for all three orders.

**Reference implementation: fusion-blossom 0.2.13**, `SolverSerial(initializer, max_tree_size=0)`, its
union-find mode (checked: its answer is heavier than its own exact matching on 1.2% of the d = 7 blocks and
4.6% of the d = 11 blocks and never lighter; without the limit it gives PyMatching's outcome on all but 1 of
78.9 M blocks). It grows
all clusters at once on the weighted graph, so it corresponds to order `a`, not `b`. `ldpc` 2.4.1 does have
`ldpc.union_find_decoder.UnionFindDecoder(pcm, uf_method)`, read from the installed `.pyx`; its C++ header
is not shipped. Its peeling mode (`uf_method=""`; the default value `False` is rejected by the type check)
does not return on some of our blocks (first seen: d = 7, flags at nodes 156, 159, 160). Its matrix-solve
mode (`uf_method="inversion"`) returns valid corrections but is a different and much less accurate decoder
here (12 to 36 times MWPM), and with `llrs` and `bits_per_step=1` it is wrong on 17% to 23% of blocks. It was
run as a second reference and is not used for any conclusion.

Figures (`artifacts/phase12/plots/`): `fig1_ratio_vs_distance.png` (ratio to MWPM against distance,
union-find and the two Promatch designs), `fig2_steps_and_diameter.png` (growth steps and cluster diameter).

## Gates

**G1, pass.** MWPM at d = 11, p = 1e-3: 1,389 errors in 458.1 M blocks, 3.03e-6 per block, against 3.09e-6
in phase 11 (1,017 in 329.3 M): 0.44 standard errors apart.

**G2, pass.** Every peeling correction is replayed inside the compiled decoder and compared with the block's
flags, for all 15 growth configurations: 0 invalid corrections in 112 M (d = 7), 154 M (d = 9), 458 M and
812 M (d = 11), 518 M (d = 13) blocks.

**G3, pass by the letter; the letter is weak, so here is the rest.** The gate asks that order b, full
precision, peeling agree with the reference on the logical outcome in at least 99.5% of blocks. It does
(99.985%, 99.997%, 99.9993% at d = 7, 9, 11). But logical errors are so rare that almost any two decoders
agree that often, and the error rates do **not** agree: order b makes 6,279 / 1,287 / 176 errors where
fusion-blossom makes 3,756 / 720 / 87 (38, 18 and 7 standard errors apart). The reason is the growth order,
not a defect: fusion-blossom grows all clusters at once, and against the matching order the agreement is
nearly exact.

| same blocks, p = 1e-3 | d = 7 (28.8 M) | d = 9 (29.0 M) | d = 11 (21.1 M) |
|---|---|---|---|
| errors: MWPM / fusion-blossom union-find (full weights) | 3,213 / 3,756 | 568 / 720 | 66 / 87 |
| `a_full_peel`: errors; blocks where it and fusion-blossom differ | 3,755; 11 | 718; 2 | 87; 0 |
| `c_full_peel`: errors; blocks that differ | 3,729; 93 | 706; 28 | 86; 3 |
| `b_full_peel` (the gate's variant): errors; blocks that differ | 6,279; 4,431 | 1,287; 1,009 | 176; 151 |
| fusion-blossom, equal lengths / `a_eq_peel`: errors; blocks that differ | 8,771 / 8,987; 7,806 | 1,971 / 2,013; 1,760 | 287 / 326; 247 |

With equal lengths there are many ties and the two decoders break them differently (fusion-blossom returns a
matching inside its clusters, ours peels a tree); ours is 2.4, 1.0 and 2.5 standard errors worse. ldpc's
matrix-solve mode on 5.3 M (d = 7) and 2.2 M (d = 9) blocks: 6,665 and 1,263 errors against 568 and 35 for
MWPM. No existing, tested decoder with a strict smallest-first order on weighted half-link growth was
available, so order b is checked only against the literal Python model.

**G4, pass.** Every one of the 35 variants has a logical error rate that falls from d = 7 to 9 to 11 (and on
to 13). Pulse-friendly decoder: 1.21e-4, 2.04e-5, 3.30e-6, 5.04e-7 per block at d = 7, 9, 11, 13; MWPM:
1.16e-4, 1.91e-5, 3.03e-6, 4.48e-7.

## Part A: accuracy

Errors; ratio to MWPM [95% paired interval]. Same blocks within a column. Promatch rows are quoted from phase
11 and were measured on **different blocks**.

| decoder | d = 9, p = 1e-3 | d = 11, p = 1e-3 (main) | d = 13, p = 1e-3 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| blocks | 154 M | 458 M | 518 M | 812 M |
| MWPM errors | 2,943 | 1,389 | 232 | 261 |
| `a_eq_peel` equal lengths, peeling | 10,523; 3.58 [3.45, 3.70] | 6,609; 4.76 [4.52, 5.01] | 1,448; 6.24 [5.52, 7.07] | 1,242; 4.76 [4.27, 5.36] |
| `a_q2_peel` 2 bits, peeling | 6,692; 2.27 [2.20, 2.35] | 3,847; 2.77 [2.64, 2.91] | 790; 3.41 [3.03, 3.85] | 655; 2.51 [2.27, 2.81] |
| `a_q3_peel` 3 bits, peeling | 4,020; 1.37 [1.33, 1.40] | 1,990; 1.43 [1.37, 1.49] | 346; 1.49 [1.35, 1.66] | 394; 1.51 [1.39, 1.66] |
| `a_q4_peel` 4 bits, peeling (best with peeling) | 3,689; 1.25 [1.22, 1.28] | 1,797; 1.29 [1.24, 1.35] | 317; 1.37 [1.25, 1.50] | 349; 1.34 [1.23, 1.46] |
| `a_full_peel` full precision, peeling (reference) | 3,548; 1.21 [1.18, 1.23] | 1,706; 1.23 [1.19, 1.27] | 303; 1.31 [1.20, 1.42] | 323; 1.24 [1.15, 1.33] |
| `a_eq_match` equal lengths, matching in clusters | 3,149; 1.07 [1.06, 1.08] | 1,546; 1.11 [1.08, 1.14] | 282; 1.22 [1.13, 1.31] | 286; 1.10 [1.04, 1.15] |
| `a_q2_match` 2 bits, matching | 3,253; 1.11 [1.09, 1.12] | 1,603; 1.15 [1.12, 1.19] | 290; 1.25 [1.16, 1.35] | 320; 1.23 [1.15, 1.31] |
| **`a_q3_match` 3 bits, matching (pulse-friendly, used for the verdict)** | 3,144; 1.07 [1.05, 1.08] | **1,510; 1.09 [1.06, 1.12]** | 261; 1.12 [1.05, 1.21] | 308; 1.18 [1.12, 1.25] |
| `a_q4_match` 4 bits, matching (runner-up) | 3,176; 1.08 [1.06, 1.09] | 1,519; 1.09 [1.07, 1.12] | 270; 1.16 [1.09, 1.25] | 301; 1.15 [1.09, 1.22] |
| `a_full_match` full precision, matching (reference) | 3,257; 1.11 [1.09, 1.12] | 1,545; 1.11 [1.08, 1.14] | 280; 1.21 [1.13, 1.30] | 303; 1.16 [1.10, 1.23] |
| `a_q3_cap14` 3 bits, matcher capped at 14 flags (added) | 3,187; 1.08 [1.07, 1.10] | 1,613; 1.16 [1.13, 1.20] | 304; 1.31 [1.20, 1.43] | 317; 1.21 [1.14, 1.29] |
| `a_eq_cap14` equal lengths, capped matcher (added) | 3,874; 1.32 [1.29, 1.34] | 3,142; 2.26 [2.17, 2.36] | 984; 4.24 [3.78, 4.81] | 431; 1.65 [1.52, 1.80] |
| `c_full_peel` smallest first, ties together (reference, added) | 3,511; 1.19 [1.17, 1.22] | 1,673; 1.20 [1.16, 1.25] | 296; 1.28 [1.18, 1.38] | 322; 1.23 [1.15, 1.33] |
| `b_full_peel` smallest first, one at a time (reference) | 6,671; 2.27 [2.20, 2.34] | 3,800; 2.74 [2.60, 2.87] | 764; 3.29 [2.93, 3.72] | 789; 3.02 [2.74, 3.39] |
| Promatch baseline (phase 11, different blocks) | 3.62 [3.43, 3.82] | 13.06 [12.29, 13.91] | 49.0 [45.0, 54.0] | 11.3 [10.4, 12.4] |
| Promatch full combination (phase 11, different blocks) | 1.49 [1.43, 1.54] | 4.54 [4.29, 4.80] | 12.7 [11.7, 13.9] | 3.01 [2.80, 3.24] |

Blocks where the decoder is wrong and MWPM right / right and MWPM wrong:

| decoder | d = 9 | d = 11 | d = 13 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| `a_eq_peel` | 8,544 / 964 | 5,749 / 529 | 1,307 / 91 | 1,069 / 88 |
| `a_q3_peel` | 1,613 / 536 | 909 / 308 | 169 / 55 | 178 / 45 |
| `a_q4_peel` | 1,201 / 455 | 679 / 271 | 128 / 43 | 128 / 40 |
| `a_q3_match` | 335 / 134 | 216 / 95 | 52 / 23 | 54 / 7 |
| `a_q4_match` | 377 / 144 | 239 / 109 | 59 / 21 | 53 / 13 |
| `a_q3_cap14` | 398 / 154 | 362 / 138 | 109 / 37 | 68 / 12 |
| `b_full_peel` | 4,302 / 574 | 2,726 / 315 | 607 / 75 | 579 / 51 |

**How the ratio changes with distance** (p = 1e-3; factor = ratio at the larger distance over ratio at the
smaller, interval from the two independent runs):

| decoder | d = 9 | d = 11 | d = 13 | 11 over 9 | 13 over 11 |
|---|---|---|---|---|---|
| `a_eq_peel` | 3.58 | 4.76 | 6.24 | 1.33 [1.25, 1.42] | 1.31 [1.15, 1.51] |
| `a_q2_peel` | 2.27 | 2.77 | 3.41 | 1.22 [1.15, 1.29] | 1.23 [1.09, 1.41] |
| `a_q3_peel` | 1.37 | 1.43 | 1.49 | 1.05 [1.00, 1.10] | 1.04 [0.94, 1.17] |
| `a_q4_peel` | 1.25 | 1.29 | 1.37 | 1.03 [0.99, 1.08] | 1.06 [0.96, 1.17] |
| `a_q3_match` (pulse-friendly) | 1.07 | 1.09 | 1.12 | 1.02 [0.99, 1.05] | 1.03 [0.96, 1.11] |
| `a_q4_match` | 1.08 | 1.09 | 1.16 | 1.01 [0.98, 1.04] | 1.06 [0.99, 1.15] |
| `a_q3_cap14` | 1.08 | 1.16 | 1.31 | 1.07 [1.04, 1.11] | 1.13 [1.03, 1.24] |
| `a_eq_cap14` | 1.32 | 2.26 | 4.24 | 1.72 [1.64, 1.80] | 1.88 [1.66, 2.15] |
| Promatch baseline (phase 11) | 3.62 | 13.06 | 49.0 | 3.61 | 3.75 |
| Promatch full combination (phase 11) | 1.49 | 4.54 | 12.7 | 3.05 | 2.80 |

Readings:

- **Weights are the lever.** With peeling: equal lengths 4.76, 2 bits 2.77, 3 bits 1.43, 4 bits 1.29, full
  precision 1.23. Two bits leave only two length levels and are not enough. Equal lengths and 2 bits also
  lose ground with distance (factor 1.2 to 1.3 per step of 2 in d); 3 bits and more do not, within the
  intervals.
- **An exact matcher inside the clusters removes most of what is left**: 1.07 to 1.25 at every point and
  every edge-length set, equal lengths included (1.11 at the main point). It removes 15% of the errors of
  4-bit peeling (1,797 to 1,519) and 77% of the errors of equal-length peeling.
- **But the matcher must take whatever cluster it is given.** Capped at 14 flags per cluster (the phase 11
  matcher's 135,135 pairings), with peeling for larger clusters: 1.16 with 3-bit weights at d = 11 and 1.31
  at d = 13, still growing; with equal lengths 2.26 and 4.24, because equal lengths make larger clusters.
- **Growth order.** All at once (a) and smallest first with ties together (c) are the same within 2%
  (1,706 against 1,673 errors at full precision). Strict one-at-a-time smallest first (b) is far worse: 2.74
  at full precision, 76 with equal lengths. A cluster that grows alone claims all its neighbours before the
  others move, and then joins clusters it should not.
- **Against Promatch** (different blocks): the full combination is at 1.49, 4.54, 12.7 for d = 9, 11, 13;
  union-find with 3-bit weights is at 1.37, 1.43, 1.49 with peeling and 1.07, 1.09, 1.12 with the matcher.

## Part B: what a pulse design would have to do

Measured on every block of each run, for growth order a. First block: the pulse-friendly lengths (3 bits; a
link is 8 to 14 units long, so 22 units are about two links). Second block: equal lengths (a link is 2 units).
Each cell: mean / 99.99th percentile / largest.

| 3-bit weights | d = 9 | d = 11 | d = 13 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| B1 growth steps (units) | 6.96 / 22 / 38 | 7.62 / 22 / 42 | 8.12 / 24 / 48 | 7.03 / 20 / 40 |
| B2 clusters per block | 5.64 / 15 / 21 | 10.18 / 22 / 30 | 16.67 / 32 / 42 | 7.34 / 18 / 26 |
| B2 flags per cluster | 2.02 / 10 / 26 | 2.05 / 10 / 30 | 2.06 / 10 / 40 | 2.00 / 8 / 29 |
| B2 cluster diameter (links) | 1.25 / 8 / 19 | 1.23 / 9 / 21 | 1.23 / 9 / 23 | 1.19 / 8 / 20 |
| B3 pairings per cluster: 99.99th percentile / largest | 945 / 7.9e12 | 945 / 6.2e15 | 945 / 3.2e23 | 105 / 6.2e15 |
| B3 pairings per block: median / 99th / 99.99th percentile | 6 / 24 / 10,403 | 11 / 114 / 135,145 | 19 / 127 / 135,260 | 8 / 24 / 960 |
| B3 blocks above 135,135 pairings (the phase 11 budget) | 0.0070% | 0.0175% | 0.0346% | 0.0016% |
| B4 state bits: growth only / with peeling / with stored lengths | 8,980 / 12,925 / 18,760 | 16,684 / 23,915 / 34,808 | 27,868 / 39,833 / 58,088 | as d = 11 |
| B5 blocks with three clusters meeting at one vertex in one step | 21.1% | 36.1% | 53.1% | 20.3% |
| B5 blocks with two fronts reaching the same empty vertex in one step | 4.3% | 7.7% | 12.3% | 4.0% |

| equal lengths | d = 9 | d = 11 | d = 13 | d = 11, p = 7e-4 |
|---|---|---|---|---|
| B1 growth steps (half links) | 1.51 / 4 / 8 | 1.67 / 4 / 10 | 1.80 / 6 / 10 | 1.51 / 4 / 10 |
| B2 clusters per block | 5.19 / 13 / 19 | 9.28 / 20 / 28 | 15.11 / 28 / 37 | 6.88 / 17 / 23 |
| B2 flags per cluster | 2.19 / 12 / 30 | 2.24 / 14 / 41 | 2.28 / 14 / 44 | 2.14 / 10 / 28 |
| B2 cluster diameter (links) | 1.40 / 10 / 20 | 1.40 / 10 / 23 | 1.40 / 10 / 25 | 1.30 / 8 / 20 |
| B3 pairings per block: median / 99th / 99.99th percentile | 6 / 113 / 2,027,027 | 12 / 954 / 34,459,429 | 22 / 981 / 34,459,464 | 8 / 112 / 135,139 |
| B3 blocks above 135,135 pairings | 0.040% | 0.109% | 0.229% | 0.012% |
| B4 state bits: growth only / with peeling | 5,090 / 9,035 | 9,422 / 16,653 | 15,698 / 27,663 | as d = 11 |
| B5 blocks with three clusters meeting at one vertex in one step | 49.1% | 72.8% | 89.2% | 49.4% |
| B5 blocks with two fronts reaching the same empty vertex in one step | 8.4% | 15.1% | 23.9% | 8.0% |

- **B1.** With equal lengths, 99.99% of blocks finish within 4 half-link steps at d = 11 and none of 458 M
  needed more than 10. With 3-bit weights the counts are in finer units: 22 units at the 99.99th percentile,
  42 at most. The number of steps barely moves with distance.
- **B2.** The typical cluster is a pair of neighbouring flags (mean 2.05 flags, diameter 1.2 links), but the
  tail is long: one cluster in 10,000 has 10 flags or a diameter of 9 links, and the largest seen at d = 11
  had 30 flags and spanned 21 links. The odd-or-even signal has to cross that.
- **B3.** The mean number of pairings is not a useful number: it is set by the single largest cluster (30
  flags are 6.2e15 pairings). The median block needs 11 pairings, 99% of blocks need at most 114, against
  135,135 for every block in the phase 11 design. One block in 5,700 at d = 11 (one in 2,900 at d = 13) is
  above 135,135; those are the blocks the capped variant hands to peeling.
- **B4** is a count of the state the decoder model uses, not a circuit and not measured in hardware. Per
  vertex 3 bits for growth (flag, occupied, "my cluster is odd") and 5 more for peeling (leftover parity, and
  4 bits for which of up to 13 links leads to the tree parent). Per link a growth counter (2 bits for equal
  lengths, 4 for 3-bit weights) and 1 bit "in the correction"; 3 more if the length is stored and not wired.
  Vertices / links: 400 / 1,945 (d = 9), 720 / 3,631 (d = 11), 1,176 / 6,085 (d = 13). Not counted: the
  cluster bookkeeping of the software model (a 10-bit root pointer per vertex at d = 11; a pulse design
  replaces it by the travelling parity signal), any control or arbiter logic, and the exact matcher. For
  scale, the phase 11 design held 65,520 to 268,856 bits at d = 11.
- **B5.** Two fronts meeting inside a link is the normal join (10.7 per block at d = 11) and needs no
  arbiter. Joins that land on the same vertex in the same step are common, not rare: with 3-bit weights 36%
  of blocks at d = 11 have at least one vertex where three clusters meet in one step (0.67 such vertices per
  block; about 7% of all joins are of one of these two kinds), and 7.7% have an empty vertex reached by two different clusters in the same step.
  Equal lengths make it worse (73% and 15%), because everything moves in the same two steps. Finer weights
  spread the events in time (4 bits: 30% and 5.7%).

## Part C: verdict (rule fixed in advance)

Pulse-friendly decoder by the rule: all clusters at once, 3-bit weights, exact matching inside clusters
(`a_q3_match`).

- d = 11, p = 1e-3: 1,510 errors against 1,389 for MWPM on 458.1 M blocks, ratio 1.09 [1.06, 1.12]; wrong
  where MWPM is right on 216 blocks, right where MWPM is wrong on 95. At most 2.0 with the interval below
  3.0: **Union-find clears the bar at p = 1e-3.**
- d = 11, p = 7e-4: 308 against 261 on 812.5 M blocks, ratio 1.18 [1.12, 1.25] (54 / 7 blocks):
  **Union-find clears the bar at p = 7e-4.**
- d = 11 to d = 13 at p = 1e-3: 1.09 to 1.12, factor 1.03 [0.96, 1.11]: **level** (the interval contains 1;
  a growth of up to 11% per step of 2 in d is not excluded). Promatch full combination: 4.5 to 12.7, factor
  2.8; baseline 13.1 to 49.0, factor 3.75 (different blocks).

The same statements for the variants a reader may prefer: 4-bit weights with peeling only, no matcher: 1.29
[1.24, 1.35] and 1.34 [1.23, 1.46], clears the bar at both, factor 11 to 13 of 1.06 [0.96, 1.17]. 3-bit
weights with the matcher capped at 14 flags: 1.16 [1.13, 1.20] and 1.21 [1.14, 1.29], clears the bar at both,
but its ratio is still growing (factor 1.13 [1.03, 1.24]). Equal lengths with peeling: 4.76 [4.52, 5.01] and
4.76 [4.27, 5.36], which taken alone would be "does not clear the bar", still growing (1.31 [1.15, 1.51]).

## d = 15, p = 1e-3 (operational: raw counts only)

Started late and cut to 30 minutes (see Deviations). 141.5 M blocks, MWPM **8** errors, far below 200, so no
ratio and no statement. 0 invalid corrections. Logical errors (wrong where MWPM right / right where MWPM
wrong): verdict decoder `a_q3_match` 12 (5 / 1); `a_q4_match` 14 (6 / 0); `a_q3_cap14` 14 (7 / 1);
`a_q3_peel` 16 (9 / 1); `a_q4_peel` 17 (9 / 0); `a_full_peel` 13 (6 / 1); `a_eq_match` 13 (6 / 1);
`a_q2_peel` 53 (46 / 1); `a_eq_peel` 76 (72 / 4); `b_full_peel` 37 (31 / 2). The ordering is the one seen at
the other distances; the counts are too small to say more. Part B at d = 15 (52.9 flags per block), 3-bit
weights: growth steps 8.5 / 24 / 44 units, clusters per block 25.5 / 44 / 56, flags per cluster 2.08 / 10 /
35, diameter 1.22 / 9 / 22 links, pairings per block median 29, 99th percentile 154, 99.99th 2,027,054,
blocks above 135,135 pairings 0.059%, state 43,180 bits for growth and 61,591 with peeling (1,792 vertices,
9,451 links), three clusters at one vertex in 69% of blocks, two fronts on one empty vertex in 18%. Equal
lengths: 1.9 / 6 / 10 half-link steps, 0.41% of blocks above 135,135 pairings, three at one vertex in 97%.

## Unexpected

1. I expected union-find with weights at about 3 times MWPM and a "marginal" verdict. It is at 1.2 to 1.4
   with peeling and 1.1 with the matcher, and the ratio hardly moves with distance.
2. Equal lengths cost far more than expected (3.7 times the errors of 4-bit weights; I predicted 1.3 to
   2.5), and 2 bits are not enough either. SI1000 has link weights from 4.15 to 8.23, and a decoder that
   treats them as equal is a different decoder.
3. The exact matcher inside clusters rescues even equal lengths (1.11), but only if it has no cap; with the
   phase 11 cap of 14 flags equal lengths are back at 2.26.
4. Strict smallest-first growth, the order I wrote down as "the original algorithm", is much worse than
   growing everything at once, the opposite of my prediction. Serving ties together removes the whole
   difference.
5. Three clusters meeting at one vertex in the same step happens in a third to three quarters of all
   blocks. An arbiter is the common case, not a corner case.
6. The installed `ldpc` union-find decoder could not serve as the reference: its peeling mode hangs on some
   blocks and its other mode is 10 to 36 times worse than MWPM.

## Prediction score

`artifacts/phase12/score.md`: **21 of 45 right.** The misses point one way. I was too pessimistic about
union-find with weights: six ratio predictions for weighted or matched variants at the main point and the
three for the other points were too high by a factor of 1.9 to 3.6 (predicted 2.0 to 4.0, measured 1.07 to
1.43), and with them both verdicts ("marginal" predicted, "clears the bar" measured), the trend ("still
growing" predicted, "level" measured) and the comparison with Promatch at d = 9. I was too optimistic about
equal lengths relative to weights (3.7 times against a predicted 1.3 to 2.5) and wrong about the growth
order (smallest first predicted "not worse", measured 2.2 times the errors). In Part B I overestimated the
steps (1.7 half links against 3.0), underestimated the clusters per block (10.2 against 8.0) and badly
underestimated three-way meetings (73% of blocks against 5%); my "mean pairings per block" was not a
meaningful quantity. Right: the five gate predictions, equal-length peeling (4.76 against 5.0), 2-bit
peeling (2.77 against 3.6), the share of peeling errors the matcher removes (15.5% against 15%), the tails
of cluster size and diameter, the state count, the share of blocks above 135,135 pairings, and that
union-find's ratio grows more slowly than Promatch's. The prediction for order b (2.9, measured 2.74) was
right for the wrong reason.

## Deviations from the prompt, and what could not be verified

1. **Start.** Tracked files were clean and no run was active; old untracked logs of phases 3, 4 and 10 were
   present. `uf-baseline` did not exist and was created from `promatch-combined`.
2. **Reference.** fusion-blossom is the reference; ldpc's decoder was run but is not comparable (above).
   fusion-blossom 0.2.13 was installed with `pip install --no-deps`; no other package was installed or changed.
3. **G3** passes by its 99.5% wording, but that wording cannot fail at these error rates. The error rate of
   the gate's own variant (order b) is not within 2 standard errors of the reference; the difference is
   explained by the growth order and shown by order a, which differs from the reference on 13 blocks of 79 M.
4. **Two groups of variants were added after the first test**, outside the pre-registered list: order c
   (after order b came out far worse than order a at d = 7), and the capped matcher (after the dry run
   showed how many pairings the largest clusters need). Both are reported, neither can be chosen as the
   pulse-friendly decoder. The main run and all later runs contain them.
5. **The pulse-friendly decoder was chosen on the blocks it is scored on** (fewest errors of 8 candidates
   at the main point). The winner and the runner-up are 9 errors apart.
6. **"Full precision" is 16-bit integers**, not floating point.
7. **V3(b).** Clusters of one or two flags are answered from tables that PyMatching filled with exactly
   those syndromes; larger clusters go to PyMatching directly, equal clusters once. Checked equal to
   PyMatching on every cluster separately on all 24,000 blocks x 12 configurations tried. The matcher uses
   unrounded weights even when growth uses rounded ones.
8. **Peeling with several boundary links** in one cluster (0.5% of clusters): the tree is started from all
   of them at once, so each flag is sent to the nearest one. The prompt does not say.
9. **"Still growing / level / shrinking"** is decided by whether the interval of ratio(13) / ratio(11)
   excludes 1 (written in `predictions.json` before the run).
10. **B3**: percentiles instead of means for pairings; a per-block count above 4e18 is stored as 4e18.
    **B4** is counted from the model, not measured.
11. **Sizes.** Runs were sized from measured throughput (about 210 core-microseconds per block for all
    variants at d = 11): main 35 minutes, d = 13 70 minutes, p = 7e-4 40 minutes, d = 9 6 minutes; d = 7 (2 minutes)
    only for gate G4. MWPM errors: 1,389 / 2,943 / 232 / 261, all above the targets.
12. **A watcher script of mine failed** (its process test matched its own command line), so the machine was
    idle from 10:37 to 11:57 and the optional d = 15 run started late, with 91 minutes left, and was cut from
    45 to 30 minutes.
13. `.gitignore` (an existing file) was not changed; build products and logs are ignored through new
    `.gitignore` files inside `uf_study/` and `logs/phase12/`. The palette checker of the plotting guide
    needs node, which is not installed; the figures use its documented colour order unchecked.

**Not verified:** anything about hardware (no pulse-level or SFQ model exists here; B4 and B5 describe the
decoder model, not a circuit); timing (growth steps are counted, not converted to nanoseconds); the exact
matcher's cost for the rare large clusters (the pairing count is a model of an exhaustive matcher, PyMatching
does not work that way); order b against an independent implementation; ldpc's internal growth rule (source
not shipped); real readout data; any noise model other than SI1000; the other check type.

**Compute.** 46 worker processes under `nice`; 151 core-hours in the stored runs (main point 35 minutes, d = 13
70, p = 7e-4 40, d = 15 30, d = 9 6, d = 7 2, gate G3 about 12). Wall clock 07:28 to about 12:45 of the 6 hours
allowed, of which 80 minutes were idle (deviation 12).
