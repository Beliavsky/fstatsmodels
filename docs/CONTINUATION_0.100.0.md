# Continuation v0.100.0 — STLForecast (STL-adjusted forecasting)

Date: 2026-11-16. This update extends the two-variant Fortran translation of
Python statsmodels 0.14.6 with `statsmodels.tsa.forecasting.stl.STLForecast`.
The new independent Fortran 2008 implementation is in
`src/stl_forecast.f90` in both FPM packages. It reuses the existing
`statsmodels_seasonal` STL implementation and
`statsmodels_exponential_smoothing` for the nonseasonal SES/Holt options.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: stl_forecast_fit, stl_forecast_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(120)
real(dp), allocatable :: next_24(:)
type(stl_forecast_results) :: fit
! Populate y with seasonal data.
fit=stl_forecast_fit(y,period=12,model='autoreg',lags=2,seasonal=9)
if (fit%status/=0) error stop 'STLForecast failed'
next_24=fit%forecast(24)
```

`stl_forecast_fit(y, period, model, lags, ar_trend, seasonal, trend, low_pass,
seasonal_deg, trend_deg, low_pass_deg, robust, seasonal_jump, trend_jump,
low_pass_jump, inner_iter, outer_iter, smoothing_level, smoothing_trend,
initial_level, initial_trend, optimized)` accepts a finite one-dimensional
series and a known seasonal `period>=2`. All options except `y` and `period`
are optional; omitted STL options have the defaults of `stl_fit`.

Supported nonseasonal forecasting backends:

| `model` | Implementation and options |
|---|---|
| `'autoreg'` (default, alias `'ar'`) | Conditional OLS AutoReg with `lags>=0`, default `lags=1`, intercept controlled by `ar_trend='c'` (default) or `'n'`. For `lags=0`, an intercept is required. |
| `'ses'` | Simple exponential smoothing, via existing `holt_winters_fit`, with optional fixed `smoothing_level`. |
| `'holt'` | Additive Holt linear trend, via existing `holt_winters_fit`, with optional fixed `smoothing_level` and `smoothing_trend`. |
| `'external'` | STL decomposition only. Fit any existing Fortran model (ARIMA, SARIMAX, Theta, etc.) on `fit%adjusted` and compose its forecast via `fit%reseasonalize(base_forecast)`. |

For SES/Holt, supply `initial_level` (and also `initial_trend` for Holt) for
known initialization. `optimized=.false.` with all smoothing parameters fixed
reproduces the fixed-parameter statsmodels tests. Otherwise the existing
Holt–Winters optimizer estimates the unspecified smoothing parameters and
initial state, subject to its convergence limitations.

`stl_forecast_results` includes:

| Member | Description |
|---|---|
| `decomposition` | Complete STL result, including trend, seasonal, residual and robust weights. |
| `adjusted(:)` | Additively deseasonalized series `y - decomposition%seasonal`. |
| `model_fitted(:)` | In-sample base-model one-step fitted values; the initial AutoReg lags are NaN. |
| `smoothing_fit` | Fitted `holt_winters_results` when using SES or Holt. |
| `ar_coeff(:)`, `ar_intercept`, `sigma2` | Fitted conditional OLS autoregression parameters and innovation variance. |
| `status`, `message`, `model`, `nobs`, `period`, `lags` | Fit diagnostics and model configuration. |

Type-bound procedures:

- `fit%forecast(steps)` — forecast means on the original scale, `steps>=0`.
  Returns an empty array if not fitted or if `model='external'`.
- `fit%forecast_components(steps)` — a `stl_forecast_components` instance with
  `%nonseasonal`, `%seasonal`, `%mean` arrays. The seasonal forecast reproduces
  the final full STL seasonal cycle with correct phase.
- `fit%seasonal_forecast(steps)` — the extrapolated seasonal component.
- `fit%reseasonalize(base_forecast)` — add the extrapolated STL seasonality to
  **any externally computed** nonseasonal forecast vector.
- `fit%predict(start_index,end_index)` — in-sample one-step forecasts plus
  multistep forecasts, using **1-based, inclusive observation indices**. The
  first `lags` AutoReg fitted values are NaN. Unlike Python's `get_prediction`,
  this method does not support dynamic in-sample forecasting.
- `fit%forecast_variance(steps)` — exact conditional AutoReg forecast-error
  variance based on the fitted AR impulse response and MLE innovation
  variance. For SES and Holt, returns NaNs rather than unvalidated intervals.

This implementation models only **one seasonal period**. To handle several
periods, first use the separate `mstl_fit` routine and fit a nonseasonal
model to the resulting adjusted series, then add the chosen seasonal components
back to its forecast with an appropriate extrapolation rule.

## Algorithm and numeric details

1. Fit `stl_fit` with the requested seasonal, trend, low-pass and robust options.
2. Form adjusted observations `z_t = y_t - s_t`; STL *trend is retained*.
3. Fit a nonseasonal backend to `z`. AutoReg uses a twice-reorthogonalized
   modified Gram–Schmidt QR solver for stable conditional OLS estimation;
   smoothing backends use the existing Holt–Winters implementation.
4. At forecast horizon `h`, repeat the last `period` fitted seasonal values:
   `s_future(h) = s(n-period+mod(h-1, period)+1)` (1-based).
5. Add the base forecast to that seasonal value.

The variance calculation for AutoReg is
`Var(e_{n+h}) = sigma2 * sum(psi(j)**2, j=0..h-1)` with
`psi(0)=1`, `psi(j)=sum_k phi(k)*psi(j-k)`, where the sum is over valid lags.
This treats estimated seasonality as deterministic, just as Python
`STLForecastResults.get_prediction` does: it does not account for STL
seasonal-estimation uncertainty.

## Independent reference tests

`tools/generate_stl_forecast_fixtures.py` generates deterministic
Python statsmodels 0.14.6 reference results in
`test/fixtures/stl_forecast_reference.txt`, using its **actual STLForecast
class** with `AutoReg` and `ExponentialSmoothing` models. A model-independent
STL composition case covers `model='external'`.

The **120 cases** vary seasonal periods (4, 6, 7, 12, 24), sample lengths,
STL windows, robust fitting, AutoReg order (0–5), intercept/no intercept,
known-initial-state SES/Holt parameters, and forecast horizons spanning
multiple periods and truncated cycles. Tests independently check complete
STL seasonal and adjusted series, base fitted values, base forecasts,
seasonal extrapolation, combined forecasts, in-sample one-step predictions,
and AutoReg forecast-error variances.

**Observed results:** 120/120 reference cases pass in both FPM variants using
GNU Fortran 2008 (`-O2 -fcheck=all`), with largest relative-scaled difference
`8.356e-13`. Extra tests cover SES/Holt optimization without known initial
states and input-validation failures. The example demonstrates both an
AutoReg backend and composition with an arbitrary external base forecast.

Run from either package root:

```bash
bash tools/verify_stl_forecast_gfortran.sh
```

Regenerate references with:

```bash
python tools/generate_stl_forecast_fixtures.py
```

The standalone scripts compile the actual new modules and test them without
FPM. They also verify the public re-exports via a minimal umbrella module
and a runnable example. They **do not** substitute for a clean full-library
build of the older code or a complete `fpm test` run.

## Limitations

- Only one additive STL seasonal period, with finite 1-D data and an explicit
  period; no pandas date/frequency inference.
- Native forecasting backends: AutoReg with constant or no constant, SES,
  and additive-trend Holt. More models can be composed externally, including
  the existing Fortran ARIMA/SARIMAX/Theta forecasters.
- AutoReg's conditional OLS is stable for well-conditioned designs but rejects
  rank-deficient predictor matrices. No exogenous regressors, arbitrary lag
  subsets, deterministic time trends or seasonal autoregression in this wrapper.
- Seasonal uncertainty is ignored. Only native AutoReg supports a verified
  analytical forecast variance. No confidence-interval API or date-indexed
  `get_prediction`; in-sample forecasting is nondynamic.
- The existing Holt–Winters optimizer can converge to different local minima
  from Python statsmodels. Parameter-optimized comparisons here were smoke
  tests, not exact optimizer-equivalence claims.

## Attribution

The STLForecast decomposition/forecast composition follows the algorithm in
statsmodels 0.14.6 (`statsmodels/tsa/forecasting/stl.py`; BSD-3-Clause).
The LOESS/STL core has its attribution and licensing in the earlier
v0.98.0 release. Existing statsmodels notices remain in
`THIRD_PARTY_NOTICES.md` and
`licenses/statsmodels-BSD-3-Clause.txt`.
Reference: <https://www.statsmodels.org/v0.14.6/generated/statsmodels.tsa.forecasting.stl.STLForecast.html>.

## Suggested next algorithm family

`statsmodels.tsa.forecasting` is substantially covered. Extend the existing
nonparametric subsystem with `statsmodels.nonparametric.smoothers_lowess`
uncertainty or `statsmodels.nonparametric.kernel_density.KDEMultivariate` new
bandwidth selectors, **or** add `statsmodels.tsa.x13` seasonal adjustment where
external executables are available. Prioritize distinct algorithms rather than
continued optimizer polishing.
