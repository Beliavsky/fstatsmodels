# v0.227.0 — Iterative ARMAX feasible GLS

## New algorithm

`src/armax_gls.f90` implements the stationary, nonseasonal portion of
`statsmodels.tsa.arima.estimators.gls.gls`, which fits a regression with
autoregressive-moving-average disturbances:

\[
 y_t = x_t'\beta + u_t, \qquad
 \phi(L)u_t = \theta(L)\varepsilon_t,\quad
 \varepsilon_t \sim (0,\sigma^2).
\]

The algorithm begins with ordinary least squares. Each iteration estimates
an ARMA(p,q) process in the current regression residuals, computes the
stationary theoretical covariance matrix with
`statsmodels_arma_process.arma_acovf`, and updates the mean coefficients by
full-covariance GLS. Repeating this process estimates the regression and
serial-correlation parameters jointly by feasible GLS. The numerical
implementations are all already part of this FPM package; no new numerical
library dependency was introduced.

Python statsmodels transforms the response and predictors using the exact
normalized innovations algorithm. This Fortran implementation instead
constructs the **mathematically equivalent finite-sample Toeplitz covariance**
for stationary ARMA errors and calls the existing `gls_fit`. This is an
independent implementation, not copied source code. It costs O(n^3)
for dense Cholesky, so it is suitable for moderate sample sizes; an innovations-
form O(n^2) implementation would be preferable for very long time series.

## API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : armax_gls_fit, armax_gls_results
type(armax_gls_results) :: fit
! y(n), x(n,k): real(real64) data, x has no intercept unless specified.
fit=armax_gls_fit(y,x,ar_order=1,ma_order=0, &
    arma_estimator='yule_walker',n_iter=3,add_intercept=.true.)
if (fit%status/=0) error stop trim(fit%message)
print *, fit%params,fit%ar,fit%ma,fit%sigma2
print *, fit%params_history(:,0:fit%iterations)
```

The default `arma_estimator='innovations_mle'` matches Python statsmodels.
Other supported choices are `yule_walker` (AR only), `burg` (AR only),
`innovations` (MA only), and `hannan_rissanen` (general ARMA).
`n_iter`, when supplied, specifies an exact number of feasible GLS iterations.
Otherwise, the algorithm stops when every coefficient changes by less than
`tol` (default 1e-8), up to `max_iter` (default 50).

The default is to insert a constant unless X already has a nonzero constant
column. Pass `add_intercept=.false.` to retain the design exactly. `X` may have
zero columns when an intercept is inserted. `predict(x_new)` returns the
regression mean, not a forecast of the future ARMA disturbances.

Result fields include `params`, `ar`, `ma`, `sigma2`, `fittedvalues`, `resid`,
`params_history(:,0:iterations)`, `ar_history`, `ma_history`,
`sigma2_history`, `changes`, `regression` (GLS standard errors and covariance),
`status`, `message`, and `iterations`. Invalid sample shape, incompatible
estimation method, nonstationary AR covariance, and failed Cholesky whitening
return nonzero status with a message. There is deliberately no automatic
repair of nonstationary models.

## Scope and verification

- The implementation is for undifferenced, stationary, nonseasonal ARMA(p,q)
  errors, with p and q between 0 and 10. It does not yet implement integrated
  or seasonal ARIMA errors, unit-root differencing, missing observations, or
  prediction intervals that incorporate the disturbance process.
- The fitted conditional *mean regression* is distinct from a full joint
  maximum-likelihood SARIMAX estimate. Feasible GLS alternates two separate
  estimation problems.
- The fixed-iteration setting matches statsmodels `n_iter` behavior; the
  `converged` flag is meaningful only when iterations are controlled by
  `max_iter` and `tol`.
- The sample covariance in full GLS is built using an innovation variance of
  one, since multiplying the covariance by a common positive constant does
  not change regression coefficients. The separately reported `sigma2`
  retains the ARMA error estimator's innovation-variance estimate.

The reproducible numerical generator
`tools/generate_armax_gls_reference.py` runs Python statsmodels 0.14.6,
including regression intercept choices, AR(1)/AR(2), MA(1), ARMA(1,1), and
all five estimation methods. The Fortran test additionally verifies fitted
means, residuals and independently calculated GLS coefficient covariances.

```bash
python tools/generate_armax_gls_reference.py
python tools/verify_armax_gls_gfortran.py --all --jobs 6
fpm build
fpm test --target test_armax_gls
fpm run --example armax_gls_example
```

See `docs/BUILD_VERIFICATION_0.227.0.md` for final numerical counts, compiler
settings and regression-test scope. Windows FPM execution remains unverified.

## Source and attribution

Algorithmic reference: Python statsmodels 0.14.6,
`statsmodels.tsa.arima.estimators.gls` (BSD-3-Clause). The Fortran code
is independently written under this project's MIT license. No third-party
source implementation was copied.
