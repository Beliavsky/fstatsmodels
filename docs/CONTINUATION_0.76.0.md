# v0.76.0 — Multivariate dynamic factor state-space models

This release adds a **new algorithm family**, corresponding to the conventional
`statsmodels.tsa.statespace.dynamic_factor.DynamicFactor` model in Python
statsmodels **0.14.6**. Both complete FPM variants gain the same dependency-free
Fortran 2008 module, `src/dynamic_factor.f90`, and its new public
exports `dynamic_factor_fit`, `dynamic_factor_results`, and
`dynamic_factor_forecast_results` from `use statsmodels`.

The implementation is independent of Python at runtime. It reuses no code from
the earlier structural/ETS modules, and does not alter their APIs.

## Model and algorithms

For an observed vector `y(t,:)` of length `n` and `m` latent factors, the
observation equation is

```
y_t = Lambda f_t + B x_t + u_t
f_t = A_1 f_(t-1) + ... + A_p f_(t-p) + eta_t,   eta_t ~ N(0,I_m)
```

The factor innovation covariance is the identity to match statsmodels' scaling
and identification conventions. `factor_order=0` supplies independent,
contemporaneous random factors. With `m=0` and `error_order>0`, the model becomes
a pure multivariate error-process model (without an explicit factor block).

The observation error is either white Gaussian noise (when `error_order=0`) or
its own autoregressive process:

```
u_t = C_1 u_(t-1) + ... + C_q u_(t-q) + epsilon_t,
epsilon_t ~ N(0,Sigma).
```

With `error_var=.false.` (default), each `C_i` is diagonal, so the observation
error processes are separate autoregressions. With `error_var=.true.`, `C_i`
are unrestricted matrices and the errors follow a **joint vector
autoregression**. `Sigma` may be **scalar**, **diagonal**, or **unstructured**
(symmetric positive definite), and can be known or estimated.

The full companion state has `m * max(1,p) + n*q` components (with no factor
block if `m=0`). Its transition and design matrices are returned in the
results. The implementation provides:

- Multivariate Gaussian Kalman filtering with Cholesky solves and observation-
  by-observation handling of **partially observed rows** (NaN means missing).
- Stationary Gaussian initialization by solving the state covariance discrete
  Lyapunov equation via repeated doubling; alternatively, known first-period
  predicted state and covariance.
- Durbin–Koopman information-form backward smoothing, including smoothed
  state estimates and state covariance, without a singular-filtered-covariance
  inversion.
- Exact stationary Gaussian log likelihood and individual log densities;
  fitted values, residuals, one-step observation error covariance, AIC/BIC.
- Maximum-likelihood estimation of any **unspecified parameter groups** via
  bounded/unbounded Nelder–Mead coordinates: factor loadings, exogenous
  coefficients, observation covariance (including Cholesky-parameterized
  unstructured covariance), factor VAR coefficients, and separate or joint
  observation-error AR/VAR coefficients.
- Forecast means, pointwise 95% normal intervals, per-series forecast variance
  and the **full joint covariance** across series **and forecast horizons**.
  The joint covariance array has shape `(n,n,steps,steps)`.

## Quick start

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : dynamic_factor_fit, dynamic_factor_results, &
    dynamic_factor_forecast_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(100,3), loadings(3,1), ar(1,1,1)
real(dp) :: x(100,1), future_x(5,1)
type(dynamic_factor_results) :: fit
type(dynamic_factor_forecast_results) :: fc
! ... supply y, x, future_x, loadings and ar ...
fit = dynamic_factor_fit(y,1,1,loadings=loadings,factor_ar=ar, &
    exog=x,error_cov_type='diagonal',max_iter=1200)
if (fit%status == 0) then
    fc = fit%forecast(5,exog_future=future_x)
    if (fc%status == 0) print *, fit%llf, fc%mean, fc%variance
end if
```

Here omitted `beta` and `error_cov` are estimated by maximum likelihood.
For a completely fixed model, provide all active parameter groups and use
`optimized=.false.`. The complete executable example is
`example/dynamic_factor_forecast.f90`.

To turn on **joint autoregressive observation errors** (as opposed to
individual AR errors):

```fortran
! error_var_ar(n,n,1) contains the full error-transition matrix.
fit = dynamic_factor_fit(y,1,1,loadings=loadings,factor_ar=ar, &
    error_order=1,error_var=.true.,error_var_ar=error_var_ar, &
    error_cov_type='unstructured',max_iter=1500)
```

### Input conventions and dimensions

`dynamic_factor_fit(y,k_factors,factor_order,...)` expects:

| Argument | Meaning / shape |
|---|---|
| `y(nobs,n)` | Observed multivariate series; finite or quiet NaN; `n>=2` |
| `k_factors` | Number of factors `0..n`; may be zero only if `error_order>0` |
| `factor_order` | Factor VAR order `p=0..3`; zero if there are no factors |
| `loadings(n,m)` | Observation design / latent-factor loadings `Lambda` |
| `factor_ar(m,m,p)` | Factor VAR transition matrices, with lag in the last dimension |
| `error_order` | Error AR/VAR order `q=0..2`; default zero |
| `error_ar(n,q)` | Fixed individual-series AR coefficients when `error_var` is false |
| `error_var` | Optional logical; `.true.` selects a full error VAR instead of diagonal error AR |
| `error_var_ar(n,n,q)` | Fixed joint observation-error VAR coefficients when `error_var` is true |
| `error_cov(n,n)` | Positive-definite covariance `Sigma` (observation H for q=0, innovation covariance for q>0) |
| `error_cov_type` | `'diagonal'` (default), `'scalar'`, `'unstructured'` |
| `exog(nobs,k)` | Finite exogenous regressors; include a column of ones for an intercept |
| `beta(n,k)` | Coefficients of the exogenous regressors (each observation series is a row) |
| `initial_state(s)` | First-period *predicted* state (requires initial covariance) |
| `initial_covariance(s,s)` | First-period predicted state covariance (requires initial state) |
| `optimized` | Default: estimate any absent parameter groups; `.false.` evaluates initialized/fixed parameters only |
| `max_iter`, `tol` | Nelder–Mead iteration cap (default 1200) and tolerance (default `1e-7`) |

`error_ar` and `error_var_ar` are exclusive. If `error_var=.true.`,
`error_order` must be positive. Missing `error_cov` is initialized with a
positive diagonal matrix, even for the unstructured model, before estimation.

`dynamic_factor_results` stores complete time histories and states:

- `predicted_state(s,nobs)`, `filtered_state(s,nobs)`,
  `smoothed_state(s,nobs)`, and corresponding covariance arrays `(s,s,nobs)`.
- `fittedvalues(nobs,n)`, `resid(nobs,n)` (NaNs preserved),
  `forecast_error_cov(n,n,nobs)`, and `loglikeobs(nobs)`.
- `last_state(s)`, `last_covariance(s,s)`, `design`, `transition`,
  `state_noise`, `obs_noise`; estimated `loadings`, `factor_ar`,
  `error_ar`, `error_var_ar`, `beta`, and `error_cov`.
- `llf`, `aic`, `bic`, `n_params`, `iterations`, `optimized`, `converged`,
  `status`, and `message`.

`fit%forecast(steps,exog_future)` returns `mean(steps,n)`,
`variance(steps,n)`, `lower(steps,n)`, `upper(steps,n)`,
`covariance(n,n,steps,steps)`, `status`, and `message`. Future exogenous
regressors must be supplied if the fitted model has exogenous coefficients.

`status=0` means the model was evaluated successfully; check `converged` for
an optimizer reaching its termination criterion. A valid fit that reaches its
iteration cap has `status=0`, `converged=.false.`, and a diagnostic message.

## Independent numerical verification

The two reproducible Python scripts

- `tools/generate_dynamic_factor_reference.py`
- `tools/generate_dynamic_factor_ml_reference.py`

produce frozen text fixtures from Python statsmodels 0.14.6 and SciPy's
independent L-BFGS-B optimizer. **All 26 fixed-parameter cases pass** with
`3e-7` relative-scaled tolerances; each case checks the Gaussian likelihood,
every predicted/filtered/smoothed state, one-step observation mean and
covariance, individual log densities, forecast mean and variance, and full
**cross-horizon** forecast covariance. Cases cover:

- 0, 1, and 2 factor VAR lags, 1 or 2 factors, and 2–4 observed series;
- 0, 1, and 2 observation-error AR or joint VAR lags, plus an error-only model;
- scalar, diagonal and correlated full error covariance;
- exogenous regressors, partially missing rows and fully missing rows;
- known initial states and covariance as well as stationary initialization.

**All eight maximum-likelihood comparisons pass**, separately estimating
observation variances, factor AR persistence, factor loadings, exogenous
regression slopes, individual error AR coefficients, all three primary groups
jointly, unstructured error covariance, and a joint error VAR. Log-likelihood
shortfalls relative to the independent Python optima are below `1e-5` in
these synthetic-data checks. A stationary-spectrum guard is included in the
Python joint-error-VAR reference search to prevent evaluating nonstationary
candidates with inappropriate stationary initialization.

Run both packages with:

```sh
cd statsmodels-fortran # or statsmodels-fortran-portable
bash tools/verify_dynamic_factor_gfortran.sh
fpm test
fpm run --example dynamic_factor_forecast
```

The standalone script compiles the new module, its reference tests, and an
example through a minimal public-API export module with GNU Fortran using
`-std=f2008 -O2 -fcheck=all`. It does **not** require BLAS, LAPACK, or Python.
The full FPM suite requires FPM (not installed in the development environment).

## Remaining scope

The intended emphasis is **new statistical algorithms**, not further optimizer
infrastructure. The following are not implemented:

- Time-varying factor loadings/transition matrices and time-varying exogenous
  coefficients; only deterministic exogenous observation effects are supported.
- Observation-error stochastic-volatility or non-Gaussian models.
- Externally fixed parameter *elements* within otherwise free groups (fixing
  whole parameter arrays is supported).
- Asymptotic standard errors and constrained identification of loadings.
- Statsmodels' full stationarity-preserving multivariate parameter transforms;
  the implementation checks candidate stationarity via the state covariance
  equation and rejects unstable candidates, and bounds optimized individual
  AR entries to magnitude 0.95.
- A generic high-performance large-scale sparse Kalman backend. This version
  limits the companion state dimension to **64** and free optimizer dimension
  to **50**.

Compared with Python statsmodels' generic MLE implementations, the independent
Nelder–Mead search can converge to different local likelihood optima on larger
models; check `converged` and use fixed parameters where appropriate.

### Recommended next new algorithm family

Implement `statsmodels.tsa.statespace.varmax.VARMAX`: vector autoregressive
moving-average models with exogenous regressors, using multivariate Kalman
filtering and smoothing but a different state transition and covariance
structure. This extends algorithmic coverage rather than refining existing
DynamicFactor optimization machinery.
