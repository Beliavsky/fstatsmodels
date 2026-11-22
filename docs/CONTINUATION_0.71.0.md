# v0.71.0 — Theta forecasting (`statsmodels.tsa.forecasting.theta`)

This release adds an independent **Theta forecasting** implementation, following
`statsmodels.tsa.forecasting.theta.ThetaModel.fit(use_mle=False)` in Python
**statsmodels 0.14.6**. Both FPM variants include exactly the same dependency-free
Fortran 2008 source (`src/theta.f90`) and tests.

The new `theta_fit` function implements the Assimakopoulos–Nikolopoulos Theta
method using OLS for the deterministic slope, simple exponential smoothing
(SES) for the level forecast, an optional ACF seasonality test, and classical
centered moving-average seasonal adjustment, with additive or multiplicative
seasonality. Forecasts can use any \(\theta\ge1\) (including infinity),
not just the standard \(\theta=2\).

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: theta_fit, theta_results, theta_components

type(theta_results) :: res
 type(theta_components) :: parts
real(real64) :: y(72)        ! assign observed quarterly data

res = theta_fit(y,period=4,method='additive',use_test=.true.)
if (res%status == 0) then
    print *, 'OLS slope',res%b0,'SES smoothing',res%alpha
    print *, 'next 8 forecasts (theta=2)',res%forecast(8)
    print *, 'less-damped next 8',res%forecast(8,theta=4.0_real64)
    parts = res%forecast_components(8)
    print *, 'trend contribution',parts%trend
end if

! For nonseasonal numeric arrays, explicitly turn off deseasonalization
res = theta_fit(y,deseasonalize=.false.)

! Reproducibly evaluate a given SES smoothing parameter
res = theta_fit(y,deseasonalize=.false.,smoothing_level=0.4_real64)
```

### `theta_fit` arguments

`theta_fit(y,period,deseasonalize,use_test,method,difference,smoothing_level,max_iter,tol)`:

- `y(:)`: finite real64 series with at least 3 observations.
- `period` (optional): seasonal period >=2. When `deseasonalize` is true,
  *period is required for numeric arrays*, and at least two complete cycles
  are needed. When `deseasonalize=false`, period can be omitted.
- `deseasonalize` (default **true**): perform classical seasonal adjustment
  if the seasonality test (if enabled) finds a significant seasonal component.
- `use_test` (default **true**): apply a lag-period ACF chi-square test at
  10% significance; test uses
  `n * acf(period)**2 / sum(acf(0:period-1)**2)` with a critical value
  `2.705543454095404`. Only meaningful when deseasonalizing.
- `method` (default `auto`): `auto`, `add` / `additive`, or `mul` /
  `multiplicative`. `auto` picks multiplicative for strictly positive data,
  additive otherwise. A multiplicative decomposition with a non-positive
  estimated seasonal factor is recomputed additively, as in statsmodels.
- `difference` (default **false**): use first differences in *the seasonality
  test only*; the decomposition and fitted model still use levels.
- `smoothing_level` (optional): fixed SES \(\alpha\) in `[0,1]` (no parameter
  fitting); otherwise minimize the one-step SES SSE with a bounded
  golden-section search over `[0.0001,0.9999]`.
- `max_iter` (default **400**) and `tol` (default `1e-11`): numerical SES
  parameter-search controls. Exhaustion returns status `2` with usable outputs.

### Results

| Property / method | Meaning |
|---|---|
| `b0` | slope of OLS linear time-trend regression on deseasonalized data |
| `alpha`, `one_step` | SES smoothing coefficient and first out-of-sample SES forecast |
| `seasonality_stat` | seasonality test statistic (0 if not tested) |
| `deseasonalized`, `method`, `seasonal_factors(:)` | seasonal adjustment performed, additive/multiplicative method, and phase-indexed seasonal pattern |
| `adjusted_y(:)` | deseasonalized observations; unchanged if no adjustment performed |
| `fittedvalues(:)`, `resid(:)`, `level(:)` | SES fitted one-step values, errors, filtered states on adjusted scale |
| `ses_sse`, `ses_sigma2` | SES one-step SSE and its value divided by n; **not** the ARIMA ML innovation variance |
| `status`, `message`, `optimized`, `converged`, `iterations` | estimation diagnostics (`0` success, `1` invalid input, `2` search limit) |
| `forecast_components(steps)` | derived type with `trend(:)`, `ses(:)` and `seasonal(:)` |
| `forecast(steps,theta)` | re-seasonalized forecast (default theta = 2) |

The forecast for horizon h is

\[
\hat{y}_{T+h|T} = \tilde{y}_{T+1|T} + \frac{\theta-1}{\theta}
\hat{b}_0\left(h-1+\frac{1-(1-\hat{\alpha})^T}{\hat{\alpha}}\right),
\]

before multiplying by or adding back the seasonality. `theta=1` removes the
trend term; `theta=2` is the classical Theta forecast; `theta=+infinity` leaves
it undamped. `alpha=0` is evaluated using the correct continuous limit.

Invalid fitted models and negative/zero forecast horizons return an allocated,
zero-length forecast, consistent with the other Fortran estimators. Unlike
Python, this API uses `status` results rather than raising exceptions.

## Validation

There are **13 independent Python statsmodels 0.14.6 fixtures** in
`test/data/theta_ref_*.txt`. They cover:

- Nonseasonal positive and negative series, and both automatic and forced
  seasonal modes.
- Additive periods 4 and 5; multiplicative periods 4 and 6; centered moving
  average decompositions with both even and odd periods.
- ACF seasonality decisions with and without first differences; cases where
  the test rejects and where it skips deseasonalization.
- Exact SES residuals, filtered levels, adjusted data, seasonal factors,
  regression slopes, trend/SES/seasonal components, and horizons 1–9 for
  theta 1, 2, 4, and +infinity.
- Independent numerical SES smoothing-parameter fitting compared against
  statsmodels estimates (small optimizer-tolerance differences permitted).
- Input validation, invalid theta, alpha=0 continuity and infinite theta.

Every fixed-parameter reference case compares predictions and model states
within absolute tolerance **3e-8**. Both the fixed-parameter and numerically
fitted paths are tested. Run the following in either FPM variant:

```bash
bash tools/verify_theta_gfortran.sh      # uses only gfortran; no FPM, Python or LAPACK
fpm test                                # full package tests if FPM is installed
fpm run --example theta_forecast

# Optional Python 0.14.6 fixture regeneration
python tools/generate_theta_reference.py
```

## Known differences and deferred work

- **ThetaModel.fit(use_mle=True) is not implemented.** That alternate approach
  fits an ARIMA(0,1,1) with drift to jointly estimate the Theta parameters.
  This release implements the default OLS+SES approach instead.
- Prediction intervals, which depend on ARIMA(0,1,1) innovation variance in
  statsmodels, are deliberately not reported based on a substitute variance.
- In unusual constant-series cases, Python statsmodels' `add_trend` helper
  can suppress the constant column and return a different OLS slope. The
  Fortran model uses the mathematically defined OLS intercept-plus-trend
  regression.
- The smoothing coefficient minimizer uses deterministic golden-section
  search instead of the Python statespace MLE optimizer; fitted `alpha` and
  therefore forecasts can differ slightly, particularly near boundaries.
  The fixed-alpha forecast recursions and seasonal adjustment are matched
  against independently generated Python results.
- Dates and pandas index frequency inference are not applicable to numeric
  Fortran arrays. Specify `period` explicitly for seasonal models.

**Recommended next substantial algorithm:** the separate linear-Gaussian
state-space exponential smoother
(`statsmodels.tsa.statespace.exponential_smoothing.ExponentialSmoothing`),
which has different Kalman-filter state timing and supports uncertainty
quantification. Continue with new model families before revisiting optimizer
infrastructure.
