# v0.218.0 — Burg autoregressive parameter estimation

## New algorithm

The Fortran module `src/burg_ar.f90` translates the AR parameter estimator
`statsmodels.tsa.arima.estimators.burg.burg(endog, ar_order=0, demean=True)`
and adds the array-oriented interface corresponding to
`statsmodels.regression.linear_model.burg`.

The existing `statsmodels_pacf_burg` calculated reflection coefficients,
but the package previously lacked the full Burg **AR coefficient estimator**.
The new module computes the Burg PACF, then performs the step-up/Levinson–Durbin
recursion

\[
  \phi_{k,j}=\phi_{k-1,j}-\kappa_k\phi_{k-1,k-j},\qquad
  \phi_{k,k}=\kappa_k,\quad k=1,\ldots,p,
\]

where \(\kappa_k\) is the Burg partial autocorrelation at lag \(k\).
The residual innovation-variance estimate comes from the final entry of
`pacf_burg_result%sigma2`; this is **not** in general the conditional OLS
mean squared residual. For order zero, as in statsmodels, the estimator
returns the population variance about the sample mean, even if `demean=.false.`.

The input is assumed to be a stationary time series. If `demean=.true.`
(default), `fit%mean` is the sample mean and
`fit%intercept = fit%mean*(1-sum(fit%ar))`; if false, the implied mean and
intercept are zero. The estimated constant is used for conditional forecasting,
but is not treated as another free AR coefficient in the Python Burg estimator.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : burg_ar_fit, burg_ar_results, burg_ar
real(dp) :: x(100), s2
real(dp), allocatable :: ar(:), next_values(:)
type(burg_ar_results) :: fit
integer :: ierr
! Fill x with a stationary time series.
fit = burg_ar_fit(x, ar_order=3, demean=.true.)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%ar, fit%sigma2, fit%mean
next_values = fit%forecast(5)
ar = burg_ar(x, order=3, sigma2=s2, status=ierr)
```

- `burg_ar_fit(x,ar_order,demean)` returns `burg_ar_results`, with
  `ar(1:p)`, `pacf(0:p)`, `variance_path(0:p)`, `sigma2`, `mean`,
  `intercept`, `history`, `fittedvalues`, `resid`, `nobs`, `order`,
  `status`, and `message`.
- `burg_ar(x,order,demean,sigma2,status)` returns an AR coefficient vector;
  the optional `sigma2` and `status` outputs expose estimation results. The
  vector is empty for order zero or failed estimation.
- `fit%forecast(steps,valid)` computes future conditional means, recursively
  using forecasts after the observed history ends; zero steps are accepted.
- `fittedvalues(1:p)` and `resid(1:p)` are NaN, since there are not enough
  preceding values for ordinary one-step conditional predictions.
- Orders must satisfy `0 <= ar_order < size(x)`; order zero allows a single
  finite observation. Invalid orders, nonfinite observations, and degenerate
  Burg recursions produce a nonzero status, without an `error stop`.
- All interfaces are independent of BLAS, LAPACK, and external dependencies.

## Reference verification

The deterministic Python generator
`tools/generate_burg_ar_reference.py` creates
`test/fixtures/burg_ar_reference.dat` from **statsmodels 0.14.6**.
For AR orders greater than zero, it crosschecks
`statsmodels.tsa.arima.estimators.burg` against
`statsmodels.regression.linear_model.burg` before writing fixtures.

**96/96 datasets and 19,500 scalar comparisons passed**, with maximum scaled
absolute discrepancy **5.0104e-14**. Inputs cover AR(0) through AR(9),
mean removal on/off, multiple sample lengths, stationary AR noise,
sinusoids, contaminated series, and correlated observations. The test checks
AR coefficients, Burg PACF, intermediate and final innovation variances,
means, implied intercepts, fitted values, residuals, and five- to seven-step
forecasts, including invalid-input handling.

Compile with:

```bash
python tools/generate_burg_ar_reference.py
python tools/verify_burg_ar_gfortran.py --all
python tools/verify_burg_ar_regressions.py
```

Or with FPM installed:

```bash
fpm build
fpm test --target test_burg_ar
fpm run --example burg_ar_example
```

## Validation and limitations

- **174 library source units** and **461 test/example sources** compile
  with GNU Fortran 13 using the project's existing strict-interface flags.
- **13 representative previous runtime test suites** pass, including Burg
  PACF, Levinson–Durbin, ARIMA, Hannan–Rissanen, and selected GLM and
  regression models.
- The new module also compiles at `-O3 -march=native -Wall -Wextra`
  without compiler warnings.
- The estimator assumes a single stationary series and a consecutive AR
  order; it does not estimate seasonal AR terms, ARMA moving-average terms,
  model order, or standard errors.
- Forecasts are conditional mean forecasts, not forecast intervals;
  this module does not calculate forecast uncertainty.
- Native Windows FPM execution and the entire historical runtime test suite
  remain unverified.

**Recommended next development:** Implement another missing statsmodels
algorithm family rather than extending the Burg recursion's optimizer or
forecast-interval machinery.
