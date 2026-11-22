# v0.77.0 — Multivariate VARMAX state-space models

This release adds a **new statistical algorithm family** corresponding to
`statsmodels.tsa.statespace.varmax.VARMAX` in Python statsmodels **0.14.6**.
Both bundled FPM variants now include a standalone Fortran 2008 module
`src/varmax.f90`, publicly exported as `varmax_fit`,
`varmax_results`, and `varmax_forecast_results` through `use statsmodels`.
The new module has no Python runtime dependencies and does not change the
previous VAR/VECM, SARIMAX, dynamic factor, structural, or Markov APIs.

## Model specification

For `n` observed variables, lag orders `p` and `q`, innovation covariance
`Omega`, and optional measurement error, VARMAX is defined as

```
y(t) = a(t) + A(1)*y(t-1) + ... + A(p)*y(t-p)
             + eps(t) + M(1)*eps(t-1) + ... + M(q)*eps(t-q)
eps(t) ~ N(0, Omega)
observed(t) = y(t) + measurement_error(t), measurement_error ~ N(0,H)
```

`a(t)` may contain a constant, a linear time trend, and/or exogenous
regressors. This implementation supports orders `0..3`, requiring `p+q>=1`.
It uses the **same companion state ordering and transition-intercept timing
as statsmodels 0.14.6**:

- The first state block is the observed process without measurement noise;
  subsequent AR blocks hold lags of the process, and MA blocks hold lagged
  innovations. The MA block follows `n * max(1,p)` state components.
- The same innovations enter the first process block and the first MA block
  through the state selection matrix. Consequently `R Omega R'` includes
  cross-covariance between these two blocks; it is **not** a block diagonal
  state covariance matrix.
- Constant, trend, and exogenous contributions enter the **state transition**
  for the next observation, not a separate observation intercept. The default
  stationary initial-state *mean* is the solution to the first transition
  intercept (the deterministic component for observation 2), matching
  statsmodels' stationary initialization convention.
- The stationary covariance is computed by discrete Lyapunov doubling;
  optional known first-period predicted state and covariance are supported.

Gaussian filtering and likelihood evaluation use Cholesky solves, with
partial missing multivariate observations represented by quiet NaN. The
Durbin–Koopman information-form backward smoother handles singular state
covariances when no direct measurement error is present.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : varmax_fit, varmax_results, varmax_forecast_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(120,2), x(120,1), future_x(6,1)
type(varmax_results) :: fit
type(varmax_forecast_results) :: pred
! ... initialize y, x and future_x ...
fit=varmax_fit(y,1,1,trend='c',exog=x,error_cov_type='unstructured', &
               max_iter=1600)
if (fit%status==0) then
    pred=fit%forecast(6,exog_future=future_x)
    if (pred%status==0) print *, pred%mean, pred%variance
end if
```

The complete reproducible example is `example/varmax_forecast.f90`.

`varmax_fit(y,ar_order,ma_order,...)` accepts these optional inputs:

| Argument | Meaning / shape |
|---|---|
| `ar(n,n,p)` | Fixed AR coefficient matrices, lag in third dimension |
| `ma(n,n,q)` | Fixed MA coefficient matrices, lag in third dimension |
| `trend` | `'n'`, `'c'` (default), `'t'`, or `'ct'` |
| `trend_coeff(n,k_trend)` | Fixed constant and/or slope; `k_trend=0,1,2` |
| `trend_offset` | Time index for the first trend entry (default 1) |
| `exog(nobs,k)` | Finite exogenous regressors |
| `beta(n,k)` | Fixed exogenous coefficients, observed variable in rows |
| `error_cov(n,n)` | Symmetric positive definite innovation covariance |
| `error_cov_type` | `'diagonal'` or `'unstructured'` (default) |
| `measurement_error` | Include independent Gaussian measurement error (default false) |
| `measurement_variance(n)` | Optional fixed diagonal measurement variances, nonnegative |
| `optimized` | By default, estimate any parameter groups not fixed by caller |
| `max_iter`, `tol` | Nelder–Mead iteration cap (default 1200), convergence tolerance |
| `initial_state(s)` | Known predicted state for first observation |
| `initial_covariance(s,s)` | Known first predicted covariance; required with `initial_state` |

The companion state dimension is `s = n * (max(1,p)+q)`. The model requires
`nobs>=3`, `n>=2`, and at least two finite scalar observations. It is intended
for moderate-sized systems (state size at most 64 and at most 50 free parameters).
Parameter arrays are *whole-block* fixed or estimated; partial elementwise
restrictions are not implemented. Omitting an array leaves its whole block free
for bounded / log-scale Nelder–Mead estimation (unless `optimized=.false.`).

`varmax_results` includes parameter estimates (`ar`, `ma`, `trend_coeff`,
`beta`, `error_cov`, `measurement_variance`), full predicted, filtered, and
smoothed state histories and covariances, per-time fitted values, NaN-preserving
residuals, one-step forecast error covariance, `loglikeobs`, Gaussian `llf`,
AIC/BIC, `iterations`, `converged`, and `message`. `status=0` denotes a
numerically evaluated fit; if `converged=.false.`, inspect the optimizer message.

`fit%forecast(steps,exog_future)` provides the `(steps,n)` mean,
variance and 95%-normal lower/upper interval arrays and
`covariance(n,n,steps,steps)` with joint forecast covariance across variables
and horizons. Supply `(steps,k)` `exog_future` if the fitted model includes
exogenous regressors.

## Independent validation

The reproducible Python fixture generators are:

- `tools/generate_varmax_reference.py`
- `tools/generate_varmax_ml_reference.py`

**25 fixed-parameter comparisons pass** against statsmodels 0.14.6 with
relative-scaled tolerances of `5e-7`. Each tests model likelihood,
`predicted_state`, `filtered_state`, `smoothed_state`, predicted state
covariance, one-step fitted observations and their covariance, individual
observation log likelihood, transition and noise matrices, forecast means,
marginal variances, and full cross-horizon covariance. Cases include all
`p=0..3` and `q=0..3` representations, both covariance types, trend variants,
trend offsets, missing data, known initial states, exogenous regressors, and
measurement error.

**Nine likelihood-estimation checks pass** using independently optimized
Python statsmodels/SciPy benchmarks. Eight resulting Fortran likelihoods
agree with SciPy's optimum to numerical precision on tested synthetic data;
the combined unrestricted AR+MA estimate finds a *higher* likelihood than
one independently fitted local Python optimum, illustrating the
multiple-local-optima/identification issue with unrestricted VARMA.

Run from either package's root:

```sh
bash tools/verify_varmax_gfortran.sh
fpm test
fpm run --example varmax_forecast
```

The standalone test script uses GNU Fortran with `-std=f2008 -O2 -fcheck=all`
and runs the 25 fixed-parameter cases, nine estimation checks, and a public
API example without BLAS, LAPACK, or Python. Python is needed only to
*regenerate* reference fixtures, not to compile or execute Fortran tests.

## Limitations and next work

- The model does not provide automatic AR/MA order selection, parameter
  standard errors, state or observation simulation, or impulse-response
  confidence bands.
- Nelder–Mead is practical for modest numbers of unknown parameters; large
  unrestricted VARMA estimation may converge to different local optima.
- Stationarity is verified indirectly via the discrete Lyapunov equation
  (candidate unstable dynamics are rejected). The dedicated statsmodels
  multivariate stationarity/invertibility parameter transforms are not
  reproduced, and moving-average invertibility is not enforced.
- Gaussian innovations, time-invariant AR/MA parameters, and independent
  diagonal measurement errors are assumed. There is no nonlinear filtering
  or time-varying matrix model.
- The full `fpm test` suite and clean whole-library build are not guaranteed
  by the standalone module tests; report these separately after trying them.

**Recommended next new algorithm family:** implement
`statsmodels.tsa.statespace.dynamic_factor_mq.DynamicFactorMQ`, a dynamic
factor model for mixed-frequency monthly/quarterly series (including
ragged-edge missingness). That adds genuinely new mixed-frequency estimation
and avoids spending further cycles on VARMAX optimizer infrastructure.
