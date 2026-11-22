# v0.73.0 — Structural time-series / UnobservedComponents

This release ports an initial, substantial subset of
`statsmodels.tsa.statespace.structural.UnobservedComponents` to dependency-free
Fortran 2008. It introduces **structural (unobserved-components) state-space
models**, separate from the innovations ETS and the state-space exponential
smoothing models introduced in v0.70.0 and v0.72.0.

Both FPM package variants contain identical `src/structural.f90`.
The `statsmodels` umbrella module exports the new fit function and result types.

## Quick start

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : unobserved_components_fit, &
    unobserved_components_results, uc_forecast_results
implicit none

type(unobserved_components_results) :: model
type(uc_forecast_results) :: fc
real(real64) :: y(100)
! ... supply observations ...

! Estimate observation, level, trend, and seasonal disturbance variances.
model = unobserved_components_fit(y,model='local linear trend', &
    seasonal_periods=4,stochastic_seasonal=.true.)
if (model%status==0 .or. model%status==2) then
    fc = model%forecast(8)
    print *, 'Gaussian log likelihood:',model%llf
    print *, 'Point forecasts:',fc%mean
    print *, '95% intervals:',fc%lower,fc%upper
    print *, 'Full forecast covariance:',fc%covariance
end if

! Exactly evaluate given variances and a known initial state.
model = unobserved_components_fit(y,model='local level', &
    sigma2_irregular=1.2_real64,sigma2_level=0.3_real64, &
    initial_state=[12.0_real64],optimized=.false.)
```

The runnable example is `example/structural_forecast.f90`.

## Implemented models

| `model` value | State-space formulation | Free variance components |
|---|---|---|
| `'local level'` | Random-walk level plus optional irregular | Irregular and level |
| `'local linear trend'` | Stochastic level and stochastic slope | Irregular, level, trend |
| `'smooth trend'` | Level integrates the stochastic slope; no independent level disturbance | Irregular, trend |
| `'random walk'` | Random-walk level with no irregular noise | Level |

Any model can optionally include a **dummy seasonal** component of period
`seasonal_periods=m` (`2 <= m <= 120`). Seasonal disturbances are fixed to zero
by default; `stochastic_seasonal=.true.` estimates or accepts an additional
seasonal variance.

The model uses **additive and Gaussian** components. No frequency inference or
Pandas metadata is required; observations are a one-dimensional numeric array.
Missing observations are represented by IEEE quiet NaN, including runs at the
beginning and end.

For `model='local level'` with optional seasonal states, the observation and
state equations are

\[
  y_t = \mu_t + s_t + \varepsilon_t,
  \qquad \varepsilon_t\sim N(0,\sigma_\varepsilon^2),
\]
\[
  \mu_{t+1} = \mu_t + \eta_t,
  \qquad \eta_t\sim N(0,\sigma_\eta^2).
\]

For a local-linear-trend model, a slope `b_t` is added:

\[
  \mu_{t+1}=\mu_t+b_t+\eta_t,
  \quad b_{t+1}=b_t+\zeta_t,
  \quad \zeta_t\sim N(0,\sigma_\zeta^2).
\]

The smooth-trend model sets `sigma2_level=0`, leaving the slope disturbance.
A dummy seasonal period `m` adds `m-1` states:

\[
  s_{t+1}=-\sum_{j=0}^{m-2}s_{t-j}+\omega_t,
  \quad \omega_t\sim N(0,\sigma_\omega^2).
\]

The state vector is `[level, trend (if present), seasonal, seasonal.L1, ...]`.
The structural transition `T`, observation vector `Z`, and process covariance
`Q` agree with `statsmodels 0.14.6` for this subset. Process noises and
observation noise are mutually independent.

## API

```text
unobserved_components_fit(y,model,seasonal_periods,stochastic_seasonal,
    sigma2_irregular,sigma2_level,sigma2_trend,sigma2_seasonal,irregular,
    initial_state,initial_covariance,diffuse_variance,loglikelihood_burn,
    optimized,max_iter,tol)
```

- `y(:)`: finite `real(real64)` observations and optional quiet NaNs for missing.
- `model`: one of the four strings in the table; defaults to `'local level'`.
- `seasonal_periods`: optional integer `m` between 2 and 120.
- `stochastic_seasonal`: default false; requires seasonality.
- `irregular`: observation noise enabled by default, except with `'random walk'`
  (which requires false). Unlike Python's `level='local level'` string,
  this explicit flag is honored even when false.
- `sigma2_irregular`, `sigma2_level`, `sigma2_trend`, `sigma2_seasonal`:
  nonnegative variances; a value fixes that parameter and removes it from the
  optimizer. A variance for an inactive component is rejected.
- `initial_state(:)`: known mean at the **first observation prediction** in
  the state ordering above. Omit for zero-mean approximate diffuse initialization.
- `initial_covariance(:,:)`: optional symmetric, positive semidefinite known
  prior covariance, requires `initial_state` and has dimension `(k,k)`.
  If an initial state is given without covariance, the initial state is known
  exactly (`P0=0`).
- `diffuse_variance`: default `1e6`, applied to the diagonal of the initial
  covariance for each state when no known initial state is supplied.
- `loglikelihood_burn`: default `k_states` under approximate diffuse
  initialization and `0` for known initial state; initial likelihood terms
  are excluded from ML, AIC, BIC.
- `optimized`: default true; estimate active variances not explicitly supplied
  using log-variance Nelder–Mead. If false, unspecified active variances use
  deterministic data-scale initial guesses rather than being estimated.
- `max_iter`: default 1400; `tol`: default `1e-8`.

The Kalman filter updates each scalar observation with

\[
  v_t=y_t-Z a_{t|t-1}, \qquad
  F_t=ZP_{t|t-1}Z^\top+H,
\]
\[
  K_t=P_{t|t-1}Z^\top/F_t, \qquad
  a_{t|t}=a_{t|t-1}+K_t v_t,
\]

followed by `a(t+1|t) = T a(t|t)`, `P(t+1|t) = T P(t|t) T' + Q`.
An information-form backward state smoother supports deterministic components
and missing data without inverting possibly singular state covariances.

### Results

`unobserved_components_results` exposes:

- `status`: 0 OK, 1 invalid/undefined likelihood, 2 iteration limit with a
  usable filtered/smoothed fit; `message`, `optimized`, `converged`, `iterations`.
- `model`, `nobs`, `nvalid`, `k_states`, `seasonal_periods`,
  `loglikelihood_burn`, `n_likelihood`, `n_params`.
- `sigma2_irregular`, `sigma2_level`, `sigma2_trend`, `sigma2_seasonal`.
- `llf`, `aic`, `bic`: Gaussian log likelihood and information criteria.
- `fittedvalues(n)`, `resid(n)`, `forecast_error_variance(n)`,
  `loglikeobs(n)`; residuals are NaN for missing input, loglikeobs is zero
  for missing and burned-in observations.
- `predicted_state(k,n)`, `filtered_state(k,n)`, `smoothed_state(k,n)`.
- `last_covariance(k,k)` and structural `transition(k,k)`, `design(k)`,
  `state_covariance(k,k)`, `initial_state(k)`, `initial_covariance(k,k)`.

`fc = fit%forecast(steps,z_score)` returns `uc_forecast_results` containing
`mean(steps)`, `variance(steps)`, `stderr(steps)`, `lower(steps)`,
`upper(steps)`, and a full `covariance(steps,steps)` matrix.
The default `z_score=1.959963984540054` produces pointwise Gaussian 95%
forecast intervals conditional on fitted parameters. The joint covariance
includes correlated future latent-state uncertainty and independent future
observation irregulars.

## Verification

Both package variants include independent frozen Python **statsmodels 0.14.6**
reference data generated by `tools/generate_structural_reference.py`.

- **20 fixed-parameter cases:** local level, stochastic trend, smooth trend,
  random walk, deterministic and stochastic seasonality (periods 2, 4, 5, 6),
  known vs approximate diffuse initialization, deterministic zero variances,
  missing observations including leading runs, and noise-free observations.
  The standalone Fortran test compares one-step fits and residuals, forecast
  error variances, predicted/filtered/smoothed states, exact Gaussian
  log likelihoods, and 7-step forecast means and variances. Absolute tolerance
  is `3e-6`.
- **Six MLE reference fits:** independently optimized statsmodels results
  for local level, local linear trend, seasonal, and smooth trend, including
  missing observations. The Fortran optimizer must reach log likelihood no
  worse than statsmodels by `0.1` absolute units. In this release all six
  matched statsmodels to the displayed six decimal places.
- **Additional regression tests:** malformed parameters and initial states;
  random-walk full forecast covariance `cov(h,j)=min(h,j)*sigma2_level`;
  Gaussian interval status checks; automatic fitting.

Run from either FPM package root:

```sh
bash tools/verify_structural_gfortran.sh
bash tools/verify_ss_exponential_smoothing_gfortran.sh
bash tools/verify_exponential_smoothing_gfortran.sh
bash tools/verify_theta_gfortran.sh
fpm test
fpm run --example structural_forecast

# Optional: regenerate frozen fixtures (requires statsmodels 0.14.6)
python tools/generate_structural_reference.py
```

The standalone verifier compiles with `gfortran -std=f2008 -O2 -fcheck=all`
and tests the module, fixtures, and an example through a lightweight public
API stub. FPM is not installed in the creation environment, so full
`fpm test` and complete library linking have not been verified there.

## Current limitations and suggested next development

- Only the four listed structural model specifications are implemented;
  cycles, trigonometric Fourier seasonal components, autoregressive states,
  and regression exogenous variables are not yet supported.
- Approximate diffuse initialization uses variance `1e6`, like statsmodels
  0.14.6 by default. **Exact diffuse** filtering is not implemented.
- Gaussian likelihood and fitted-variance inference only; no analytic
  parameter standard errors or confidence intervals for estimated variances.
- Nelder–Mead in log variances differs from statsmodels' optimizer, although
  the tested ML objectives agree closely. Free variances are strictly positive
  during search and may approach, but not attain, zero; fix a variance to
  exactly zero to represent a deterministic component.
- Prediction intervals are pointwise and conditional on fitted parameters;
  they omit parameter-estimation uncertainty.
- State vectors are plain numeric arrays; no date-index or frequency metadata.

**Suggested next new algorithms:** Extend structural models with **stochastic
cycles and trigonometric seasonal components**, using the same Kalman
infrastructure, or move to another statsmodels family such as Markov switching
regression. Prefer additional algorithms over extra optimizer infrastructure.
