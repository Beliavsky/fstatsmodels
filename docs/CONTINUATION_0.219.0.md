# v0.219.0 — Durbin–Levinson / Yule–Walker AR estimation

## New statistical algorithms

This version translates two related estimation interfaces from Python
statsmodels 0.14.6:

- `statsmodels.tsa.arima.estimators.durbin_levinson.durbin_levinson`, which
  estimates AR(k) models at **all orders from zero to p** in a single run;
- `statsmodels.tsa.arima.estimators.yule_walker.yule_walker`, which estimates
  an AR(p) model from the Yule–Walker normal equations.

The new independent module `src/ar_moment_estimators.f90` exposes
`durbin_levinson_ar_fit`, `yule_walker_ar_fit`, and `ar_moment_results`.
Both algorithms solve the same finite sample moment equations when the same
sample autocovariance convention is used, so the Fortran functions deliberately
share one Durbin–Levinson recursion. This is distinct from the *Burg*
estimator introduced in v0.218.0, which computes reflection coefficients
without first constructing sample autocovariances.

For a series `x(1:n)`, the lag-k covariance is

\[
\hat\gamma_k = {1\over n - a k}
\sum_{t=k+1}^{n}(x_t-m)(x_{t-k}-m),
\]

where `m=mean(x)` if `demean=.true.` (the default) and zero otherwise,
and `a=1` for `adjusted=.true.` and zero otherwise. Define
`v(0)=gamma(0)`, and at each AR order `k` form

\[
\kappa_k = {\gamma_k - \sum_{j=1}^{k-1}\phi_{k-1,j}\gamma_{k-j}
             \over v(k-1)},\quad
\phi_{k,k}=\kappa_k,\quad
\phi_{k,j}=\phi_{k-1,j}-\kappa_k\phi_{k-1,k-j},\quad
v(k)=v(k-1)(1-\kappa_k^2).
\]

`res%coefficients(1:k,k)` holds the AR(k) coefficients, and
`res%variance_path(k)` holds its innovation variance. `res%ar`
and `res%sigma2` are the final-order estimates. `res%reflection(0:p)`
contains the recursion's partial autocorrelations. The intercept is
`mean*(1-sum(ar))`, and the `forecast(steps)` method uses it to compute
recursive conditional means. The first `p` fitted observations are undefined
(NaN), as in the existing Burg fit.

## Public API and example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : ar_moment_results, durbin_levinson_ar_fit, &
    yule_walker_ar_fit
real(dp) :: observations(100)
real(dp), allocatable :: ar2(:), forecasts(:)
type(ar_moment_results) :: fit, yw
! Populate observations with a stationary series.
fit = durbin_levinson_ar_fit(observations, ar_order=5, &
    demean=.true., adjusted=.false.)
if (fit%status /= 0) error stop trim(fit%message)
ar2 = fit%coefficients_at_order(2)
forecasts = fit%forecast(5)
yw = yule_walker_ar_fit(observations, ar_order=5)
```

The `statsmodels_tsa` module also re-exports these routines. Inputs use
explicit `intent(in)` declarations. Invalid input/order and nonpositive
innovation variances are reported with nonzero `status`, without `error stop`.

## Numerical reference tests

`tools/generate_ar_moment_reference.py` creates
`test/fixtures/ar_moment_reference.dat` using **Python statsmodels 0.14.6**.
It also verifies final-order Durbin–Levinson coefficients and variances
against `statsmodels.tsa.arima.estimators.yule_walker` **and**
`statsmodels.regression.linear_model.yule_walker`, independently of the
Fortran implementation.

The Fortran suite includes 160 deterministic datasets with AR orders 0–10,
optional demeaning, both autocovariance denominators, time series with
AR(1)/AR(2) dependence, additive mean shifts, sinusoidal structure,
contaminated observations, and cumulative shocks. It compares all
intermediate AR coefficients and innovation variances, reflection
coefficients, autocovariances, final estimates, intercepts, fitted values,
residuals, and 3–6-step forecasts. Additional tests exercise invalid orders,
empty/nonfinite input, zero-variance series, AR(0) and invalid forecasts.

**160/160 cases passed; 35,971 scalar numerical comparisons passed.**
The maximum discrepancy normalized by `1 + abs(reference)` was
**2.5408 × 10^-13**. The test threshold is `2e-10`.

Reproduce with:

```bash
python tools/generate_ar_moment_reference.py
python tools/verify_ar_moment_estimators_gfortran.py --all --jobs 4
python tools/verify_ar_moment_regressions.py
```

Or, if FPM is installed:

```bash
fpm build
fpm test --target test_ar_moment_estimators
fpm run --example ar_moment_estimators_example
```

## Limitations and scope

- These are moment-based **stationary, consecutive-lag AR(p)** estimators;
  they are not full likelihood ARIMA/SARIMAX optimizers and do not handle
  seasonal or non-consecutive AR parameters.
- The `adjusted` covariance estimator can be indefinite for high orders or
  small samples. The Fortran implementation rejects nonpositive innovation
  variances with a clear status instead of propagating NaNs.
- For order zero the estimated innovation variance is the lag-zero sample
  covariance, which can legitimately equal zero.
- No standard errors or confidence intervals are estimated. Forecasts are
  conditional means, without forecast intervals.
- No new external numerical or optimization library is required.
- Native Windows FPM execution and the complete historical runtime suite
  have not been verified.

**Recommended next development:** Translate a different missing statsmodels
algorithm family, rather than extending these AR recursion implementations.
