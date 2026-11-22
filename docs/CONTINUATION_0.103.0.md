# Continuation v0.103.0 — Modified Denton temporal disaggregation

Date: 2026-11-16. This release adds `statsmodels.tsa.interp.denton.dentonm`
to the original and portable statsmodels-to-Fortran FPM variants. The new
module `src/denton.f90` uses independent Fortran 2008 code and
requires no additional BLAS/LAPACK/third-party dependencies.

## Implemented algorithm

Given a high-frequency indicator `I(t)` and low-frequency benchmark totals
`A(j)`, find the adjusted high-frequency series `X(t)` minimizing

```
sum(t=2..m*k) (X(t)/I(t) - X(t-1)/I(t-1))**2
```

subject to the **exact aggregation constraints**

```
sum(t=(j-1)*k+1..j*k) X(t) = A(j),  j=1..m.
```

This is the modified *proportional first-difference* Denton method used by
Python statsmodels 0.14.6. The first ratio is free rather than fixed to a
presample value. `freq='aq'` uses `k=4` (annual totals, quarterly indicator),
`freq='qm'` uses `k=3` (quarterly totals, monthly indicator), and
`freq='other', k=...` sets an arbitrary positive integer stride. The first
high-frequency observations align with the first benchmark. If there are
indicator observations after the last benchmark, these are extrapolated by
holding the **last fitted indicator ratio** constant, as in statsmodels.

For longer series, the Fortran implementation does **not** allocate the dense
saddle-point system used by Python statsmodels. It eliminates one ratio per
benchmark interval and solves the remaining positive-definite normal equations
using a lower-band Cholesky factorization. For a stride `k`, the reduced system
has `m*(k-1)` variables and half-bandwidth `k-1`, giving `O(m*k**3)` time and
`O(m*k**2)` storage. Annual-to-quarterly and quarterly-to-monthly cases have
small, fixed bandwidths. An additional rank-two overload fits independent
columns of indicators and benchmarks; statsmodels 0.14.6's direct rank-two
implementation does not handle multiple series reliably, so each column is
compared independently against the Python implementation.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : dentonm, denton_results, denton_results_matrix
implicit none
integer, parameter :: dp=real64
real(dp) :: indicator(20), annual(5)
type(denton_results) :: fit
! Fill indicator with 20 nonzero high-frequency indicator values.
! Fill annual with five annual benchmark totals.
fit = dentonm(indicator,annual,freq='aq')
if (fit%status/=0) error stop 'Denton disaggregation failed'
print *, fit%adjusted
```

- `dentonm(indicator(:), benchmark(:), freq, k)` returns `denton_results`.
- `dentonm(indicator(:,:), benchmark(:,:), freq, k)` returns
  `denton_results_matrix`, where columns are independent series and the
  aggregation stride is shared.
- Result `%adjusted` contains `N` high-frequency values, including extrapolation.
- `%max_benchmark_error` reports the maximum absolute aggregation discrepancy
  (per column for rank two); `%penalty` is the squared first-difference ratio
  penalty evaluated over benchmarked periods.
- `%status=0` means success; otherwise `%message` explains why the computation
  was rejected. The routine never silently changes an indicator or benchmark.

All indicators, including the unbenchmarked tail, must be finite **and nonzero**.
All benchmarks must be finite, with at least `m*k` indicator observations.
Zero **benchmarks** are permitted; an indicator containing zero is not.
Signed nonzero indicators are accepted when the reduced normal equations are
well conditioned. The Fortran solver returns an error for singular or severely
ill-conditioned problems instead of returning misleading estimates.

Unlike generic interpolation, the resulting high-frequency values are not
required to be nonnegative: under large or inconsistent benchmark changes,
Denton's unconstrained smoothing can produce negative values even from positive
indicators. Users requiring positivity constraints need a different algorithm.

## Validation

`tools/generate_denton_fixtures.py` uses actual Python statsmodels 0.14.6 to
generate **240 numerical reference configurations**: 1–4 independent series,
1–12 benchmark periods, fixed and custom strides (1,2,3,4,5,6,7,12), varying
indicator scales including negative indicators, zero or negative benchmark
totals, and unbenchmarked indicator tails. The Fortran rank-one and rank-two
procedures are checked against Python per-column solutions, along with exact
benchmark sums. Maximum scaled absolute discrepancy is approximately
`3.04e-12`, with test tolerance `2e-9`.

Additional tests cover invalid inputs (NaN, zero indicator, insufficient
indicator observations, unmatched columns, unknown frequency and missing `k`),
the unambiguous single-observation special case (Python statsmodels 0.14.6
has an `IndexError` there), and a **4,004-observation** scalability case with
1,000 annual benchmarks and a four-observation unbenchmarked tail.

Run from either package root:

```bash
bash tools/verify_denton_gfortran.sh
```

To regenerate the numerical fixtures (requires Python statsmodels 0.14.6):

```bash
python tools/generate_denton_fixtures.py
```

The verification script compiles with GNU Fortran using
`-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface`, runs
the independent reference tests, then compiles and runs a public-API example
through a minimal umbrella. It also checks the actual public module's export
statements. This is **not** a completely clean whole-library build.

The complete `fpm test` suite is not verified in this environment because FPM
is unavailable. No previously implemented algorithms were modified.

## Attribution

The algorithm is the proportional first-difference Denton method described by:

- Denton, F. T. (1971), *Adjustment of Monthly or Quarterly Series to Annual
  Totals*, Journal of the American Statistical Association.
- Bloem, A. M., Dippelsman, R. J., and Maehle, N. O. (2001), *Quarterly
  National Accounts Manual*, IMF.
- Python statsmodels 0.14.6 `statsmodels/tsa/interp/denton.py` (BSD-3-Clause)
  provides compatibility conventions and independently evaluated fixtures.
  No Python implementation code has been copied into the Fortran module.

## Recommended next development

Implement `statsmodels.stats.correlation_tools`: nearest valid correlation and
covariance matrices (`corr_nearest`, `cov_nearest`) and eigenvalue clipping or
thresholding. This adds a distinct numerical-statistics family useful in
portfolio risk, simulation, and multivariate model diagnostics.
