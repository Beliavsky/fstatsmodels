# v0.72.0 — Linear-Gaussian state-space exponential smoothing

This release ports the distinct `statsmodels.tsa.statespace.exponential_smoothing.ExponentialSmoothing`
family to dependency-free Fortran 2008, **in addition to** the Holt–Winters and
nonlinear ETS implementations from v0.70.0. The state-space algorithm uses the
same linear-Gaussian model and *state timing* as Python **statsmodels 0.14.6**,
including the seasonal lag convention. It supports an additive level, an
additive or damped trend, additive seasonality, Kalman filtering and smoothing,
concentrated Gaussian maximum likelihood, and forecast uncertainty.

Both FPM variants contain identical code in `src/ss_exponential_smoothing.f90`,
with **no BLAS, LAPACK, SciFort, Python, or NumPy dependency for this module**.
The public umbrella `statsmodels` module re-exports its types and fit function.

## Quick start

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : ss_exponential_smoothing_fit, &
    ss_exponential_smoothing_results, ss_es_forecast_results
implicit none

type(ss_exponential_smoothing_results) :: model
type(ss_es_forecast_results) :: fc
real(real64) :: y(100)
! ... supply your 100 observations ...

! Estimate smoothing coefficients and the initial states.
model = ss_exponential_smoothing_fit(y,trend=.true.,seasonal_periods=4)
if (model%status==0 .or. model%status==2) then
    fc = model%forecast(8)
    print *, 'log likelihood, sigma^2:', model%llf,model%sigma2
    print *, 'forecasts:',fc%mean
    print *, '95% lower/upper:',fc%lower,fc%upper
    print *, 'forecast covariance:',fc%covariance
end if

! Exactly evaluate fixed parameters and known pre-observation state.
model = ss_exponential_smoothing_fit(y,trend=.true., &
    smoothing_level=0.4_real64,smoothing_trend=0.08_real64, &
    initialization_method='known',initial_level=10.0_real64, &
    initial_trend=0.2_real64,optimized=.false.)
```

For a runnable example, use `fpm run --example ss_exponential_smoothing_forecast`.

## Model and results

For the state vector (in **Python's actual order**)

`[error, level, trend (optional), seasonal, seasonal.L1, ..., seasonal.L(m-1)]`,

the equations are

\[
    x_t = T x_{t-1} + R\,\epsilon_t,\qquad y_t = Z x_t,
    \qquad \epsilon_t\sim N(0,\sigma^2).
\]

The observation design `Z` has ones for `error`, `level`, and the
current seasonal effect, if present. The disturbance-loading vector has
`R(error)=1-alpha-gamma`, `R(level)=alpha`, `R(trend)=beta`, and
`R(seasonal)=gamma` (with terms absent when their components are off).
This guarantees `Z R = 1`: with complete data and *known initial states*,
observed innovations exactly identify each one-dimensional state shock.
With missing observations, covariance accumulates and the Kalman smoother
may revise earlier states when subsequent data arrive.

The initial state is interpreted as the **time-zero filtered** state. Before
the first observation, the transition `T` advances the level, trend, and
seasonal cycle. In particular, with seasonality, `initial_seasonal(1)` is
`seasonal.L0` at time zero and `initial_seasonal(m)` is `seasonal.L(m-1)`;
the latter is the seasonal effect used by the first observation after the
transition. This differs from season patterns ordered by observation phase
in `holt_winters_fit` and `ets_fit`.

### Fit function

`ss_exponential_smoothing_fit(y,trend,damped_trend,seasonal_periods,`
`smoothing_level,smoothing_trend,smoothing_seasonal,damping_trend,`
`initialization_method,initial_level,initial_trend,initial_seasonal,`
`optimized,max_iter,tol)`

| Argument | Meaning |
|---|---|
| `y(:)` | Univariate `real(real64)` observations; quiet NaN indicates missing, infinity is invalid |
| `trend` | Additive trend, default false |
| `damped_trend` | Damped trend, default false, requires `trend=true` |
| `seasonal_periods` | Optional additive seasonal cycle length `m >= 2`; omitted for no seasonality |
| `smoothing_level` | Optional fixed level coefficient `alpha` in `[0,1]` |
| `smoothing_trend` | Optional fixed `beta` in `[0,alpha]`, requires trend |
| `smoothing_seasonal` | Optional fixed `gamma` in `[0,1-alpha]`, requires seasonality |
| `damping_trend` | Optional fixed `phi` in `(0,1]`, requires damped trend |
| `initialization_method` | `'estimated'` (default), `'simple'`, or `'known'` |
| `initial_level`, `initial_trend` | Required initial components for `'known'` when active |
| `initial_seasonal(:)` | Required for known seasonal state: `m` states in L0...L(m-1) order, or `m-1` with the last inferred as minus their sum |
| `optimized` | Default true: estimate unspecified smoothing coefficients and initial states when `'estimated'`; false evaluates supplied/default values |
| `max_iter`, `tol` | Optimization controls; default 3000 Nelder–Mead iterations and `1e-8` tolerance |

For `'simple'` and `'estimated'` initialization, first-cycle data must be
complete: at least two observations if there is a trend, and at least two
complete cycles of finite data for seasonality. The simple initializer follows
statsmodels' `_initialization_simple` convention, including reversing
seasonal effects into the time-zero lag order. The estimated method uses
that starting state and jointly optimizes initial level/trend and `m-1`
seasonal factors subject to their zero-sum constraint.

### Result fields

| Field | Description |
|---|---|
| `status`, `message`, `converged`, `optimized`, `iterations` | Validation / optimization diagnostics |
| `nobs`, `nvalid`, `k_states`, `seasonal_periods` | Time-series length, observed count, state dimension, cycle length |
| `smoothing_level`, `smoothing_trend`, `smoothing_seasonal`, `damping_trend` | Final parameters |
| `initial_level`, `initial_trend`, `initial_seasonal(:)`, `initial_state(:)` | Final time-zero filtered-state initialization |
| `fittedvalues(:)`, `resid(:)` | In-sample one-step forecasts and innovations; NaN residual for missing observations |
| `forecast_error_variance(:)` | One-step forecast variance, incorporating missing-data gaps |
| `predicted_state(:,:)`, `filtered_state(:,:)`, `smoothed_state(:,:)` | Arrays of shape `(k_states,nobs)` in the ordering defined above |
| `last_covariance(:,:)` | Conditional state covariance after the final observation |
| `transition(:,:)`, `design(:)`, `selection(:)` | Time-invariant Kalman system matrices |
| `sigma2`, `sse`, `llf`, `aic`, `bic`, `aicc` | Concentrated Gaussian scale, sum of normalized squared errors, log-likelihood and information criteria |

`status=0` means success, `1` invalid/unusable, `2` that the optimizer hit its
iteration limit **but filter states, likelihood and forecasts are available**.

### Forecasts and intervals

`fc = model%forecast(steps,z_score)` returns a `ss_es_forecast_results` value:

- `fc%mean(:)`: out-of-sample means;
- `fc%variance(:)`, `fc%stderr(:)`: conditional Gaussian forecast uncertainty;
- `fc%lower(:)`, `fc%upper(:)`: pointwise mean ± `z_score` standard errors;
- `fc%covariance(:,:)`: **joint** covariance between all forecast horizons;
- `fc%status`, `fc%message`: errors for invalid horizons or an unfitted model.

`z_score` defaults to **1.959963984540054**, giving conventional pointwise
95% normal intervals. The state-space variance recursion includes both
future disturbances and remaining state uncertainty after missing values:

\[
P_{t+1|t}=T P_{t|t}T^\top+\sigma^2 RR^\top,\qquad
\operatorname{Var}(y_{t+1|t})=ZP_{t+1|t} Z^\top.
\]

Intervals are conditional on the estimated parameters; they do **not**
include parameter-estimation uncertainty or simultaneous-coverage adjustments.

## Validation

Two independent fixture suites, generated by Python **statsmodels 0.14.6**:

1. **18 fixed-parameter cases** (`test/data/ss_es_ref_*.txt`) covering SES,
   Holt trend, damping, seasonal periods 4/5/6, known and simple initialization,
   and missing values (including entire missing runs at the start). Each checks
   exact log-likelihood, innovation variance, fitted values, residuals, predicted
   and filtered states, smoothed states, and multistep forecast means/variances.
   Absolute tolerance is `3e-8` across these quantities.
2. **Four optimizer comparison cases** use independently fitted statsmodels
   log-likelihoods (known initial state) and allow `0.03` absolute likelihood
   difference for differing optimizers and parameter-bound conventions.

The test also checks invalid initial-state data, infeasible coefficient
constraints, non-finite inputs, NaN gaps, forecast interval/covariance
consistency, and estimated initialization.

Run from **either** FPM package root:

```bash
bash tools/verify_ss_exponential_smoothing_gfortran.sh
bash tools/verify_exponential_smoothing_gfortran.sh
bash tools/verify_theta_gfortran.sh
fpm test
fpm run --example ss_exponential_smoothing_forecast

# Optional: rebuild numerical fixtures using Python statsmodels 0.14.6
python tools/generate_ss_exponential_smoothing_reference.py
```

The GNU Fortran standalone test compiles this new module with
`-std=f2008 -fcheck=all -Wall -Wextra -Werror=implicit-interface`, then
builds and runs its public-module example. The full-package `fpm test` still
requires an FPM installation and appropriate legacy dependencies; it is
not a substitute for the standalone verification script.

## Differences and deferred work

- The model is **linear/additive only**; for multiplicative exponential
  smoothing use the earlier nonlinear ETS implementation (`ets_fit`).
- Initial-state methods `'heuristic'` and `'concentrated'` are **not**
  implemented here; use `'simple'`, `'known'`, or `'estimated'`.
- The innovation variance is concentrated out of the Gaussian likelihood;
  separate non-concentrated sigma² parameter estimation is deferred.
- The optional optimization routine is bounded Nelder–Mead rather than
  statsmodels' SciPy MLE solver. Fitted smoothing coefficients may differ,
  especially near the edge of admissible parameter regions.
- Missing values are handled by the full Kalman covariance and backward
  information recursions, but the simple/estimated *initial state* still
  requires complete first cycles.
- Prediction intervals are **conditional** Gaussian intervals. Analytic
  parameter uncertainty, simulation smoothing, and non-Gaussian intervals
  are not yet implemented.
- Unlike Python, inputs are plain numeric arrays; frequency detection,
  pandas date indexes and forecast date labels are not included.

**Recommended next substantial algorithm:** `statsmodels.tsa.statespace.structural.UnobservedComponents`,
beginning with local-level, stochastic-trend, and seasonal structural models.
This adds a new family of state-space time-series algorithms rather than
refining the optimization infrastructure for already-covered models.
