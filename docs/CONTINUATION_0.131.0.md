# Statsmodels-to-Fortran continuation — v0.131.0

Release date: 2026-11-17. Extends the complete v0.130.0 original and portable FPM packages, retaining existing APIs, algorithms, tests, and examples.

## New family: Diebold–Mariano equal predictive accuracy test

`src/diebold_mariano.f90` independently implements the forecast-comparison statistic from `statsmodels.tsa.stattools.diebold_mariano_test`. The Python test was introduced in statsmodels 0.15.0; the two one-sided alternatives and uniform HAC kernel used here are documented in the 0.15.1 API. This version contains the entire expanded interface. No code from the Python project is copied into the Fortran module.

The loss differential is **loss(A) - loss(B)**. Positive statistics favor forecast B (smaller loss), negative statistics favor forecast A. Given `T` paired forecast errors, the statistic is their mean loss differential divided by its HAC standard error, with lagged centered autocovariances divided by `T`. Kernel choices:

- `kernel='bartlett'` (default): Newey–West weighted autocovariances, with weight `1 - lag/(lags+1)`; default lag count `max(horizon-1, ceil(T**(1/3)))`.
- `kernel='uniform'`: equal weights up to `lags`; default lag count `horizon-1`.

`harvey_adj=.true.` rescales the statistic by `sqrt((T+1-2*h+h*(h-1)/T)/T)` and uses a Student-t reference distribution with `T-1` degrees of freedom. Without adjustment, the asymptotic standard normal is used. The Harvey correction was derived for the uniform HAC estimator at `lags=horizon-1`; applying it to other bandwidths/kernels follows the documented statsmodels behavior but does not have the same derivation.

### Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : diebold_mariano_test, diebold_mariano_results
implicit none
integer, parameter :: dp = real64
type(diebold_mariano_results) :: fit
! y, model_a and model_b are equal-length real(dp) rank-1 arrays.
fit = diebold_mariano_test(y, model_a, model_b, criterion='mse', &
    horizon=3, kernel='uniform', harvey_adj=.true., &
    alternative='two-sided')
if (fit%status /= 0) error stop 'DM undefined for these forecast errors'
print *, fit%statistic, fit%pvalue, fit%lags
```

Signatures:

```fortran
fit = diebold_mariano_test(y, forecast_a, forecast_b, &
    lags, criterion, power, harvey_adj, horizon, alternative, kernel)
fit = diebold_mariano_from_losses(loss_a, loss_b, &
    lags, harvey_adj, horizon, alternative, kernel)
fit = diebold_mariano_from_diff(loss_a_minus_loss_b, &
    lags, harvey_adj, horizon, alternative, kernel)
```

All arguments after the input arrays are optional and can be supplied by keyword. Supported criteria: `'mse'` (default), `'mad'`, `'mae'`, `'mape'`, and `'poly'` with optional `power` (default 2). For nonstandard loss functions, call `diebold_mariano_from_losses` with caller-computed per-observation loss vectors, rather than requiring an implicit procedure interface. All public dummy arguments have explicit `INTENT`.

`diebold_mariano_results` fields: `statistic`, `raw_statistic`, `pvalue`, `mean_loss_diff`, `long_run_variance`, `variance_mean`, `harvey_adj_factor` (1 when not selected), `mean_loss_a`, `mean_loss_b`, `nobs`, `lags`, `horizon`, `criterion`, `kernel`, `alternative`, `status`, and `message`.

Status 0 = successful test; 1 = invalid or nonfinite input / constant loss differential; 2 = nonpositive or nonfinite HAC long-run variance. Constant loss differentials are rejected using the published `sqrt(eps)*max(abs(d))` threshold. An inadmissible uniform bandwidth is rejected instead of silently switching kernels or lag order. MAPE requires all observed values to be nonzero. An explicitly provided `lags` count is permitted with `horizon>=T` only if Harvey correction is not selected, matching statsmodels 0.15.1.

### Numeric implementation and dependencies

The Fortran code uses only O(T) storage for the loss differential and O(T*lags) time for centered lag covariances. The cumulative probability calculations reuse existing SciFort `scifort_student_t` and the Fortran `erfc` intrinsic; **no new third-party libraries** are added. Both variants use their existing SciFort numerical modules. The portable package links without external BLAS/LAPACK; the original retains its existing BLAS/LAPACK dependency.

### Tests and provenance

- Python reference generator: `tools/make_diebold_mariano_reference.py`.
- Reference fixture: `test/fixtures/diebold_mariano_reference.dat`.
- Fortran numerical and input-validation suite: `test/test_diebold_mariano.f90`.
- Standalone portable compiler verification: `bash tools/verify_diebold_mariano_gfortran.sh`.
- Complete GNU Fortran compilation / example link: `python3 tools/verify_full_diebold_mariano_gfortran.py`.
- Example: `example/diebold_mariano_example.f90`.

**Reference source caveat:** Local Python statsmodels is 0.14.6, which lacks `diebold_mariano_test`. The fixture is independently calculated using **statsmodels 0.14.6 OLS with a HAC covariance estimator** (kernel and bandwidth from the published 0.15.1 test implementation) and **SciPy normal and Student-t CDFs**. This verifies the Python regression and probability calculations but is not a direct call to `statsmodels 0.15.1.diebold_mariano_test`. The Python source and API were cross-checked with the official development documentation: https://www.statsmodels.org/devel/generated/statsmodels.tsa.stattools.diebold_mariano_test.html .

The fixture contains 280 deterministic forecast datasets with multiple horizons, HAC lag counts, one- and two-sided alternatives, both kernels, all five criteria, and corrected/uncorrected inference. Both variants passed **280/280 cases** and **1520** scalar reference comparisons, with maximum scaled numerical difference **2.7387e-15**. Custom-loss and custom-differential entry points are compared with the built-in criterion for a regular subset of cases. Further tests cover unequal lengths, invalid criterion/kernel/alternative/horizon/bandwidth, zero observations for MAPE, nonfinite data, constant differential, invalid uniform lags and negative long-run variance, and permissive horizon validation with explicit lag counts.

### Building and regression checking

Native Windows FPM builds were unavailable in this environment. The module, tests and both complete package trees were compiled under GNU Fortran 14 with `-std=f2018 -fcheck=all -Werror=implicit-interface`. A complete-library example exercises `use statsmodels`. See `docs/BUILD_VERIFICATION_0.131.0.md` for completed build and regression details.

### Suggested next distinct algorithm

`statsmodels.stats.diagnostic.pesaran_timmermann`: the Pesaran–Timmermann directional prediction accuracy test, introduced in Python statsmodels 0.15.0. It adds a different type of forecast evaluation focused on predicted direction rather than loss magnitudes.
