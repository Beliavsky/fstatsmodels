# Continuation 0.307.0 — Moving statistics

`src/movstat.f90` translates the four public routines of
`statsmodels.sandbox.tsa.movstat` (statsmodels 0.14.6) with incremental
algorithms and corrected window alignment. There are no external library
dependencies. The functions are exported by the `statsmodels` umbrella module.

## API and window conventions

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : movmean, movmoment, movvar, movorder
! x(:) or x(:,:) is a real(real64) array, with observations in rows.
print *, movmean(x, windowsize=20)
print *, movmoment(x, 3, windowsize=20, lag='centered')
print *, movvar(x, windowsize=20, ddof=1)
print *, movorder(x, 'med', windsize=20)
print *, movorder(x, 0, windsize=20, lag='leading')
```

- `movmean(x,windowsize,lag)` returns the moving arithmetic mean.
- `movmoment(x,k,windowsize,lag)` averages the individually computed
  powers `x**k` for nonnegative integer `k`. The zeroth moment is one.
- `movvar(x,windowsize,lag,ddof)` returns the centered sum of squares
  divided by `windowsize-ddof`. `ddof=0` (population variance) is the
  default; `ddof=1` gives the usual sample variance of the padded window.
- `movorder(x,order,windsize,lag)` returns an order statistic. Integer
  `order` is zero-based, as in SciPy's upstream order filter. Character
  choices are `'min'`, `'max'`, `'med'` (default) and `'median'`.
  Even-sized medians are the lower middle order statistic, not the average
  of the two middle values. For an averaged median use a weighted average
  of `movorder(x,w/2-1,w)` and `movorder(x,w/2,w)` for even `w`.

The default window size is three, and the default lag is `'lagged'`.
For index `i` and window length `w`, the inclusive logical index range is:

| lag | start | end |
| --- | --- | --- |
| lagged | i-w+1 | i |
| centered | i-floor(w/2) | i+w-1-floor(w/2) |
| leading | i | i+w-1 |

Indices outside the physical array are clamped to the nearest endpoint.
Every result has exactly the input shape; rank-two inputs are processed
independently by column, including strided sections. These conventions agree
with upstream's documented endpoint replication, while repairing its
incorrect slicing for several even/leading windows. The upstream string
order dispatch and SciPy's odd-window restriction are also repaired.

Zero-length arrays produce empty results. Invalid window lengths, lag or
order strings, integer ranks, negative moment orders, invalid `ddof` and
nonfinite inputs cause an `error stop`. Powers must be representable as
finite binary64 values. An unrepresentably large true variance can overflow.
This version does not implement partial or missing-value windows, explicit
NA padding, or arrays of rank greater than two.

## Algorithms

Means and raw moments use a two-stack sliding aggregate queue. Each physical
observation is inserted, transferred and removed at most once. Aggregate
sums are compensated and scaled by powers of two where needed, and padding
is represented by endpoint multiplicities rather than allocated entries.
Variances use the parallel centered-moment identity. Each aggregate keeps
a compensated mean and a population standard deviation, and combines
standard deviations with `hypot`, avoiding both subtractive cancellation
and unnecessary intermediate overflow in an unnormalized sum of squares.
These calculations are O(n) in time and O(min(n,w)) aggregate storage per
column; raw moments with k>1 additionally hold n powered values. Unsafe
floating-point reassociation (e.g. `-ffast-math`) is not recommended for
compensated arithmetic. Extreme mixed-scale cancellation and underflow
remain subject to the limits of binary64.

Order statistics sort the input indices once, map each observation to its
sorted position, and maintain a Fenwick tree of integer counts. An update
and a rank query cost O(log n), so total time is O(n log n) and storage is
O(n). The offline sort requires the full input column. Repeated boundary
values use integer multiplicities; logical bounds and tree counts use
64-bit integers internally, so large default-integer windows do not
require proportionately large allocations. No future observations enter
lagged windows, although their order-statistic implementation is offline.

## Verification

`tools/generate_movstat_reference.py` generates 594 fixtures (10,674
positions, 42,696 numerical comparisons) using exact rational arithmetic
on binary64 inputs and rounded powers, including 999 direct comparisons
with valid upstream statsmodels windows. The maximum scaled errors were
2.205425e-16 for means, 2.197221e-16 for raw moments, and 1.456263e-15
for variances. Order statistics matched exactly. Raw-moment errors for
orders greater than one are scaled by the larger of the reference magnitude
and the largest powered input; other errors use the reference magnitude
(with a tiny-value floor and subnormal absolute tolerance).

Additional tests cover matrix overloads, all default arguments, named and
numeric order statistics, empty arrays, eight fail-fast invalid argument
cases, large offsets, extreme scales, removal of an outlier, windows up to
2,000,000,000, and a 200,000-observation series with a 10,001-point window.
The complete reference and edge suite passed both GNU Fortran 14.2 with
`-std=f2018 -Werror=implicit-interface -fcheck=all -O0` and a separate
`-O3 -march=native` build of the new module and test.

```sh
python tools/generate_movstat_reference.py
python tools/verify_movstat_gfortran.py --all --jobs 4
```

The verifier compiles and runs the new test and example, checks invalid
arguments and, with `--all`, checks all source files. Add `--regressions`
to run seven earlier suites (tsa, tsatools, rolling OLS/WLS, incremental
rolling OLS/WLS, filters, filtertools and Hamilton filtering). Older fixtures
listed in `OMITTED_PREVIOUS_FIXTURES.txt` must first be restored or regenerated.
The integrated build compiled or reused 228 library source units and 639
test/example source files; all seven earlier runtime suites passed. Unchanged
source files were verified against the v0.306.0 reduced archive before reuse.
FPM was not available. The linker emitted a pre-existing executable-stack
warning from `glm_power_enet.o`.

## Suggested next development

Translate and extend the direct vector AR/MA filtering recursions in
`statsmodels.sandbox.tsa.varma`, complementing the existing VAR and VARMAX
estimators with standalone conditional VARMA prediction, innovations,
impulse responses, simulation and forecasting from supplied matrix lag
polynomials. Explicitly document the orientation and order of lag matrices,
and allow initial observations and residuals to be supplied.
