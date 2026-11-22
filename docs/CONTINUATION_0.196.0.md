# Statsmodels-to-Fortran continuation: v0.196.0

Date: 2026-11-20

## Added: Hannan–Rissanen ARMA parameter estimation

New module: `src/hannan_rissanen.f90` in both FPM variants.
This port implements the three-stage estimator in
`statsmodels.tsa.arima.estimators.hannan_rissanen` (Python statsmodels 0.14.6):

1. For an ARMA model containing MA terms, estimate a long autoregression using
   Yule–Walker equations with the MLE autocovariance denominator `n`, and use
   the resulting residuals as estimated innovations. The long-AR order defaults
   to `max(floor(log(n)**2), 2*max(p,q))`.
2. Regress the demeaned observations on selected lags of the dependent series
   and selected lags of the long-AR innovations; compute the OLS residual
   variance with the residual degrees of freedom.
3. Optionally perform the Brockwell–Davis bias correction via the filtered
   innovation regressions. The default applies this step only when the
   second-stage AR and MA polynomials are stationary and invertible. The
   corrected variance uses the number of stage-two observations as divisor,
   matching the Python implementation.

Pure AR models use OLS without a long-AR initialization, and ARMA(0,0) returns
its maximum-likelihood variance (including for `demean=.false.`).

## Public interface

```fortran
use statsmodels, only : hannan_rissanen, hannan_rissanen_results

fit = hannan_rissanen(y, ar_order, ma_order, &
    demean=, initial_ar_order=, unbiased=, ar_lags=, ma_lags=)
```

`y(n)` is a finite real(real64) vector; `ar_order=p` and `ma_order=q` are
nonnegative maximum lag degrees. Optional `ar_lags`/`ma_lags` are strictly
increasing positive integer arrays within the respective lag range. They
represent nonconsecutive models, e.g. `ar_lags=[1,3]`, following statsmodels'
list-valued order conventions. All excluded coefficients are zero-filled in
`fit%ar(p)` and `fit%ma(q)`.

`demean` defaults to true; `unbiased` defaults to automatic stabilization check
and may be set explicitly. `initial_ar_order` defaults to the Gomez–Maravall
rule above. An explicit `unbiased=.true.` requests correction and returns a
nonzero status for unstable/invertibility-invalid second-stage estimates.

`hannan_rissanen_results` reports:

- `ar(:), ma(:)` (zero-filled at excluded lags);
- `resid(:)` for the second-stage sample, re-evaluated after correction;
- `sigma2`, `mean`, `nobs`, `n_effective`, and `initial_ar_order`;
- `bias_corrected`, `status` (zero is successful), and `message`.

All dummy arguments have explicit `intent` declarations. The implementation is
portable Fortran 2018 and uses existing OLS, Yule–Walker and polynomial
stability facilities; no new dependencies or vendored libraries were added.

## Verification

- `tools/generate_hannan_rissanen_reference.py` regenerates 320 datasets and
  expected values using statsmodels 0.14.6 with a fixed NumPy seed.
  Cases include 0/0, AR-only, MA-only and mixed ARMA(0–3,0–3), unequal
  variances, intercept/de-mean choices, sparse AR/MA lag sets, long-AR defaults
  and overrides, and bias-correction true/false/auto.
- `test/fixtures/hannan_rissanen_reference.dat` stores the inputs and Python
  AR/MA coefficients, variance and full second-stage residual vectors.
- `test/test_hannan_rissanen.f90` verifies 48,800 numerical and validation
  comparisons, with maximum scaled discrepancy 3.11e-13 (portable) and
  3.07e-13 (BLAS/LAPACK). It also checks rejected invalid orders, nonfinite
  observations and malformed lag sets.
- `example/hannan_rissanen_example.f90` simulates a reproducible ARMA(1,1),
  fits its AR and MA parameters, and prints variance and bias-correction status.
- `tools/verify_hannan_rissanen_gfortran.py --all` compiles 150/151 portable/
  standard library source files (incrementally reusing ABI-compatible objects),
  runs the new test/example plus retained ARIMA/regression/Poisson-rate tests,
  and compiles all 413 example and test source files in each package.

## Scope and limitations

- This is a stationary **nonseasonal** ARMA estimator, not ARIMA/SARIMAX MLE.
  Use the existing ARIMA / SARIMAX modules for differencing, regressors and
  seasonal components.
- The upstream `fixed_params` dictionary is **not** ported yet. Nonconsecutive
  lag selection is supported, but fixing coefficients at specified numerical
  values is not.
- Bias correction is conditional on stationary and invertible second-stage
  estimates. It is not a constrained-likelihood optimizer, and the final
  corrected coefficients are not re-constrained.
- Missing observations and automatic order selection are not supported by
  this new routine.
- The numerical reference matches Python statsmodels **0.14.6**. Clean Windows
  `fpm build` remains untested; the verification used GNU Fortran 14.2.0,
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -O0 -fcheck=all`.

## Recommended next development

Add another independent estimator from `statsmodels.tsa.arima.estimators`, such
as Innovations MLE, rather than extending generic optimizer infrastructure.
