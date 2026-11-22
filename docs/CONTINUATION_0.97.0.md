# Continuation v0.97.0 — Hodrick–Prescott, Baxter–King, and Christiano–Fitzgerald filters

Date: 2026-11-16. This checkpoint extends v0.96.0 with independent Fortran
implementations of `statsmodels.tsa.filters` from Python statsmodels **0.14.6**.
The original and portable FPM variants include identical implementations,
numerical reference fixtures, tests, and examples.

## New module, public API, and error handling

The new `src/filters.f90` module exports:

| API | Input | Parameters | Returned values |
|---|---|---|---|
| `hpfilter(x, lamb)` | 1-D real64, n >= 2 | Nonnegative penalty `lamb=1600` | Trend and cycle (n each) |
| `bkfilter(x, low, high, k)` | 1-D or 2-D real64 | Shortest/longest periods 6/32; lead-lag `k=12` | Cycle of length n-2k, or shape `(n-2k, nseries)` |
| `cffilter(x, low, high, drift)` | 1-D or 2-D real64 | Periods 6/32, `drift=.true.` | Cycle and trend at every observation |

The derived types `filter_results` (1-D) and `filter_results_2d`
(multivariate) have allocatable `cycle`, `trend`, integer `status`,
character `message`, and **1-based** `first_index` and `last_index`.
`status=0` means success. On invalid input, the routines return a nonzero
status and a descriptive error message rather than terminating execution;
result arrays are left unallocated. The BK result does **not** populate
`trend` because Python's Baxter–King function produces only a cycle.

All routines are available through `use statsmodels` as well as through
`use statsmodels_filters`. They require finite observations and sensible
periods. The BK filter also requires at least `2*k+1` observations. The
Christiano–Fitzgerald method requires a low period of at least 2, while
Baxter–King follows the original filter's less restrictive positive-period
convention (including `low=1.5`, sometimes used for annual data).

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : hpfilter, bkfilter, cffilter, filter_results
implicit none
integer, parameter :: dp = real64
integer :: i
real(dp) :: x(160)
type(filter_results) :: hp, bk, cf
x = [(100.0_dp + 0.2_dp*real(i,dp) + sin(real(i,dp)/4.0_dp), i=1,160)]
hp = hpfilter(x, lamb=1600.0_dp)
bk = bkfilter(x, low=6.0_dp, high=32.0_dp, k=12)
cf = cffilter(x, low=6.0_dp, high=32.0_dp, drift=.true.)
if (hp%status/=0 .or. bk%status/=0 .or. cf%status/=0) error stop 'filter failed'
print *, hp%trend(60), hp%cycle(60)
print *, size(bk%cycle), bk%first_index, bk%last_index ! 136, 13, 148
print *, cf%cycle(60), cf%trend(60)
```

`example/tsa_filters.f90` is a complete program illustrating multivariate
BK/CF calls and public-module access.

## Algorithms

**Hodrick–Prescott** solves the convex penalized least-squares problem

\[
\min_{\tau} \sum_{t=1}^{n} (x_t-\tau_t)^2 +
\lambda \sum_{t=2}^{n-1} (\tau_{t+1}-2\tau_t+\tau_{t-1})^2.
\]

The new solver constructs the five diagonals of
`I + lambda * D^T * D` and uses **banded Cholesky factorization**.
It requires O(n) storage and arithmetic, instead of a dense n-by-n matrix
and cubic-time factorization. `lamb=0` returns trend `x` and a zero cycle.

**Baxter–King** constructs symmetric weights

\[
b_0=(\omega_2-\omega_1)/\pi, \qquad
b_j=(\sin(j\omega_2)-\sin(j\omega_1))/(\pi j),
\]

where `omega1=2*pi/high` and `omega2=2*pi/low`. It subtracts their
average so the `2*k+1` weights sum to zero, then applies the centered
moving average. Exactly `k` observations are dropped from each endpoint.
A constant series consequently produces a zero cycle to floating-point
roundoff. For a multivariate input, each **column** is filtered separately.

**Christiano–Fitzgerald** uses the finite-sample asymmetric random-walk
weights, including distinct boundary adjustments at the first and last
observations. Its coefficients change with the observation index, so all
n observations can be retained. The implementation uses O(n²) arithmetic
per series and O(n) temporary memory. With `drift=.true.`, statsmodels
first subtracts the endpoint slope `t*(x(n)-x(1))/(n-1)` and then returns
`trend = adjusted_x - cycle`. **The removed slope is not added back to
`trend`**, matching statsmodels 0.14.6. Thus, when drift removal is enabled,
`trend + cycle` reconstructs the *detrended* input, not the original input.
Pass `drift=.false.` if exact decomposition of the original input is desired.

## Numerical tests and verification

Reference generator: `tools/generate_filters_fixtures.py`, requiring Python
statsmodels 0.14.6, NumPy, and SciPy. It stores source inputs and independent
Python results to 17-digit precision. Tests do not run Python at build time.

| Method | Cases | Input and parameter coverage | Maximum scaled absolute error |
|---|---:|---|---:|
| HP | 88 | n=2..520, penalty=0..1e6, deterministic and random series | 1.15426e-8 |
| BK | 126 | k=0..24, univariate/multivariate, low=1.5..10, endpoint trimming | 5.45262e-14 |
| CF | 264 | n=2..251, univariate/multivariate, both drift choices, multiple passbands | 1.61165e-13 |
| **Total** | **478** | Finite-value validation, invalid parameters, constant-data and identity checks | **All passed** |

Scaled error is `abs(fort - python) / (1 + abs(python))`. The largest HP
error occurs in a high-penalty case. Python uses SciPy's sparse solver,
whereas the Fortran code uses a different, O(n) banded Cholesky method.

To reproduce the tests in **either** variant:

```bash
bash tools/verify_filters_gfortran.sh
```

This builds the new module under GNU Fortran 2008 with bounds checking,
executes the 478-case suite, compiles a minimal public-API umbrella, and
runs the example. The filters do not need an external BLAS/LAPACK library.

To regenerate the independent fixtures:

```bash
python tools/generate_filters_fixtures.py
```

This release also reruns selected earlier regression suites to detect
unexpected integration changes. A full `fpm test` and a clean compilation
of all older project modules are separate validation tasks; they should
not be inferred from the standalone tests.

## Scope, compatibility, and limitations

- The HP filter takes 1-D observations, as in statsmodels 0.14.6. The BK and
  CF filters accept either a vector or an `(nobs, nseries)` matrix.
- The BK output does not include observations with unavailable symmetric
  leads and lags; its `trend` result is deliberately unallocated.
- The CF endpoint behavior and drift-adjusted `trend` reproduce statsmodels
  0.14.6 even where the naming can be surprising.
- All filters require finite observations; there is no automatic treatment
  of missing values. For extremely large HP penalties, loss of precision is
  possible, and a nonpositive/invalid Cholesky pivot yields an error status.
- There are no time-index objects or pandas integration. Users align a BK
  cycle with its input using `first_index:last_index`.

## Attribution and next recommendation

The methods are due to Hodrick and Prescott (1980/1997), Baxter and King
(1999), and Christiano and Fitzgerald (2003). Implementations are independent
MIT-licensed Fortran based on published weights and mathematical definitions.
Python statsmodels **0.14.6** (BSD-3-Clause) provides numerical references;
see `THIRD_PARTY_NOTICES.md` and
https://www.statsmodels.org/v0.14.6/tsa.html.

**Recommended next distinct algorithm family:** `statsmodels.tsa.seasonal`,
starting with `seasonal_decompose` and `STL` (seasonal-trend decomposition
using LOESS) rather than additional optimizer infrastructure for existing
estimators. Another option is to add Hamilton's regression filter where
supported by newer statsmodels versions.
