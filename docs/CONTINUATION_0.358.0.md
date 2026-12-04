# Continuation 0.358.0: paired proportions and one-sided HP filtering

## Scope and provenance

Two upstream numerical algorithms are translated in this release. Neither is
an independent supplementary extension. The upstream API descriptions and
formulas were consulted; the Fortran implementations are independent and no
third-party source code was copied.

- https://www.statsmodels.org/dev/generated/statsmodels.stats.proportion.confint_proportions_paired.html
- https://www.statsmodels.org/dev/_modules/statsmodels/stats/proportion.html#confint_proportions_paired
- https://www.statsmodels.org/devel/generated/statsmodels.tsa.filters.hp_filter.hpfilter.html
- https://www.statsmodels.org/devel/release/
- R. G. Newcombe (1998), Improved confidence intervals for the difference
  between binomial proportions based on paired data, Statistics in Medicine
  17(22), 2635–2650, methods 1 and 10.
- Stock and Watson (1999), Forecasting inflation, Journal of Monetary Economics
  44(2), 293–335 (one-sided HP filtering).

## Paired risk-difference confidence intervals

`confint_proportions_paired(table,method,alpha)` is available from
`statsmodels_proportion` and `statsmodels`. It returns the existing
`proportion_interval_result` with `lower`, `upper`, `status` and `message`.
The input is a 2 by 2 table (default integer, integer(int64), or real(real64));
integer counts are converted to double precision. Real-valued nonnegative
counts are accepted as upstream. Rows correspond to the first classification,
columns to the second, success first. For example:

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: confint_proportions_paired, proportion_interval_result
integer :: table(2,2)
type(proportion_interval_result) :: ci
! Python table [[10,5],[2,20]], in Fortran column-major storage:
table=reshape([10,2,5,20],[2,2])
ci=confint_proportions_paired(table)
ci=confint_proportions_paired(table,method='wald',alpha=0.05_dp)
```

The default method is `newcomb` (`newcombe` is an alias); the other method is
`wald`. The estimated difference is p1-p2=(n12-n21)/n. Wald uses the paired
sample variance with denominator n, not n-1. It is not clipped and has zero
width if all observations have the same paired difference. Newcombe combines
marginal Wilson distances using the phi correlation, correcting only positive
covariance by subtracting n/2 and flooring at zero. A constant marginal has
phi=0. The interval is bounded by [-1,1], with positive width even for complete
agreement for ordinary finite counts.

The calculation uses normalized counts, independently formed success/failure
margins, a nonnegative variance identity for Wald, rationalized Wilson
half-widths, a stable expression for 1-phi and a rationalized difference of
Wilson radii for nearly concordant pairs. These avoid overflow in count
products and cancellation for large counts. Newcombe limits are explicitly
clipped to [-1,1] to suppress roundoff excursions. A nonfinite or negative
entry, wrong shape, zero or unrepresentable total, invalid method, or invalid
alpha produces nonzero status, not a Python exception. The count total and
half-tail probability must be representable in binary64; integer64 conversion
is subject to the usual double-precision rounding. Extremely disparate
fractional count magnitudes can lose subnormal relative contributions.
Paired risk ratios, odds ratios, Tango score intervals and bootstrap intervals
are outside the translated public upstream method.

## One-sided HP

`hpfilter(x,lamb,one_sided)` adds an optional logical argument. Default false
retains the original banded Cholesky solver and its original admissible inputs.
The true branch requires finite nonempty x and a finite strictly positive lamb,
with the first min(n,2) trend values exactly equal to the observations and
initial cycles exactly zero. `filter_results` is unchanged. The HP routine
and its result type are also exported from `statsmodels_tsa`.

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: hpfilter, filter_results
type(filter_results) :: r
r=hpfilter(x,lamb=1600.0_dp,one_sided=.true.)
```

The state is current level and slope (first difference), with transition
`level_new=level+slope+e`, `slope_new=slope+e`, Var(e)=1/lamb, observation
variance 1. After processing the first two observations, exact diffuse
initialization gives level=x(2), slope=x(2)-x(1), posterior covariance
[[1,1],[1,2]]. The subsequent two-state recursion evaluates the Kalman gains
and covariance using nonnegative algebraic expressions. For small lamb it
scales the prediction denominator by lamb before inversion, avoiding an
explicit overflow-prone 1/lamb. It computes the cycle from the innovation
and inverse prediction variance rather than subtracting two nearly equal
trends. A running data magnitude scale preserves causality of the arithmetic;
it never uses a future observation to scale a past estimate. Trend and cycle
reconstruct x to floating-point accuracy. For very small lamb the reported
cycle can be nonzero even if the rounded trend equals x exactly.

The one-sided trend at index t equals the last trend value from two-sided HP
on x(:t), in exact arithmetic. This does not require repeated batch solves.
Runtime is O(n) and the filter state uses constant storage besides result
arrays and their Fortran allocation/assignment. Nonfinite inputs and
unrepresentable outputs return nonzero status. Missing-value handling,
streaming continuation objects, and multivariate HP filtering are not added.

## Verification

Clean builds of **all 250 library source units** with GNU Fortran 14.2.0:
`-std=f2018 -Werror=implicit-interface` with both
`-O0 -fcheck=all,no-array-temps -fbacktrace` and `-O3 -march=native`.
No FPM executable was available. The actual public umbrella modules (not stubs)
were linked into both new tests and the example.

The installed statsmodels 0.14.6 lacks the new APIs. Reference generation uses
NumPy 2.3.5, SciPy 1.17.0, statsmodels 0.14.6 and mpmath 1.3.0. It evaluates the
published paired formulas at high precision, cross-checking ordinary tables
against existing Wilson intervals, and an independent high-precision HP
Kalman representation in current/previous-level coordinates, cross-checking
ordinary penalties against batch HP endpoints from the installed package.

- 376 paired tables, 1,118 reference confidence intervals (1,014 cross-checks
  with ordinary Python formulas), 14,598 numerical/validation checks in each
  build. All small nonempty tables with cells 0 through 3, fractional counts,
  transpose symmetry, large counts through order 1e300, and alpha down to
  1e-20. Max scaled difference 6.54e-14, including rounded published example
  endpoints; max relative error for nonzero tiny limits 8.89e-16.
- 94 HP series, 18,442 checks in each build. 1,668 cross-checks against
  two-sided endpoints in both Python and Fortran. Penalties from 1e-300 to
  1e300, data scales 1e-280 to 1e280, singleton series, constant and affine
  cases, prefix bitwise equality even with large later observations, and a
  1,000,000-observation affine series. Max scaled error 5.68e-15 and maximum
  relative maximum-norm cycle error for small penalties 3.79e-16.
- Earlier regression suites passed in both builds: 1,768 proportion cases,
  180 omnibus and 280 pairwise proportion chi-square families, 2,935 binomial
  power/rejection cases, 5,874 one-sided CI cases, 478 HP/BK/CF filter cases,
  and 180 Hamilton-filter cases. Six omitted fixtures were restored.
- Integrated example prints the published paired intervals and causal HP
  estimates. All eight selected runtime suites pass, but the complete
  historical runtime suite was not rerun. An existing unrelated executable
  stack linker warning remains.

Reference generation and build commands:

```sh
python tools/generate_paired_hp_reference.py
python tools/verify_paired_hp_gfortran.py
python tools/verify_paired_hp_gfortran.py --optimized
# Alternatively: fpm test test_paired_proportion; fpm test test_hp_one_sided
```

## Next development

Translate the upstream `vif`, `vif_ridge` and `collinear_index` methods, then
extend the innovations estimator to general ARMA orders. The `min_diag`
option for `cov_nearest` is also an outstanding upstream API gap. See
[upstream translation gaps](UPSTREAM_TRANSLATION_GAPS.md). Supplementary
extensions remain deferred.
