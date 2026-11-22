# statsmodels-fortran v0.118.0 — ARDL, UECM, PSS bounds testing, and lag-order selection

This release extends **v0.117.0** in the original and portable FPM packages.
The new `statsmodels_ardl` module brings autoregressive distributed lag (ARDL)
models and unrestricted error-correction models (UECM) from
`statsmodels.tsa.ardl` to Fortran, using statsmodels **0.14.6** as the numerical
reference. All earlier algorithms, reference fixtures and examples remain in
both packages.

## New public API

All types and entry points are available using either `use statsmodels_ardl`
or `use statsmodels`.

### ARDL estimation and forecasting

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : ardl_fit, ardl_results
real(real64) :: y(120), x(120,2), xfuture(4,2)
type(ardl_results) :: fit
! Populate y, x, and xfuture.
fit = ardl_fit(y, lags=2, exog=x, order=[1,2], trend='c')
if (fit%status == 0) print *, fit%forecast(4, exog_future=xfuture)
```

`ardl_fit(y, lags, exog, order, trend, causal, hold_back, fixed,
order_scalar)` returns `ardl_results`. Arguments:

- `y`: one-dimensional real64 response; `exog`: optional `n x k` predictors.
- `lags`: nonnegative contiguous AR lag length, including 1 through `p`.
- `order`: optional integer array of length `k` giving maximal exogenous lag
  for each predictor; `-1` excludes a predictor. `order_scalar` alternatively
  assigns the same lag to every predictor. With neither argument, q=0.
- Each predictor enters with lags `0:q` or, if `causal=.true.`, `1:q`.
- `trend`: `n` (none), `c` (constant, default), `t` (linear trend only),
  `ct` (constant and trend), or `ctt` (constant, linear and quadratic trend).
  The last is a Fortran extension, not an accepted statsmodels 0.14.6 trend.
- `hold_back`: number of first observations discarded; if omitted, uses the
  maximum lag across included regressors. Must cover every selected lag.
- `fixed`: optional n-by-r additional **unlagged** regressors.
- Fitted `fit%regression` is the existing `regression_results` from `ols`,
  with coefficients, covariance, t-values, fitted observations and residuals.
- `fit%llf`, `fit%aic`, `fit%bic` follow statsmodels' Gaussian conditional
  maximum-likelihood convention: AIC/BIC count the innovation variance as
  one additional parameter beyond OLS regression coefficients.
- `fit%forecast(steps, exog_future, fixed_future)` recursively forecasts
  beyond the sample. Future exogenous and fixed values must be provided when
  their associated regressors are active. Returns an allocatable vector.

### ARDL order selection

`ardl_select_order(y, maxlag, exog, maxorder, ic, trend, causal,
hold_back, fixed)` selects a **hierarchical contiguous** specification,
like Python `ardl_select_order(..., glob=False)`. It enumerates `p=0:maxlag`
and, for each exogenous predictor, exclusion or lag `0:maxorder` (causal:
`1:maxorder`). Selection compares AIC, BIC (default), or HQIC on **the same
estimation sample**, to avoid favoring larger lags due only to different
sample sizes. `ardl_order_selection_results` contains `%lags`, `%order`,
`%criterion`, `%evaluated`, `%model` (the final refit), `%status`, and
`%message`. To avoid combinatorial blowup the implementation rejects more
than 25,000 candidate specifications with a nonzero status.

### Unrestricted ECM and PSS bounds tests

```fortran
use statsmodels, only : uecm_fit, uecm_results, bounds_test_results
type(uecm_results) :: ec
 type(bounds_test_results) :: bt
 ec = uecm_fit(y, lags=2, exog=x, order=[1,2], trend='c')
 if (ec%status == 0) then
     bt = ec%bounds_test(3)
     if (bt%status == 0) print *, bt%statistic, bt%p_values
 end if
```

`uecm_fit` accepts the same model inputs, except the response lag `p` must
be >=1 and at least one exogenous variable must be included with q>=1.
The response is **first differenced**, with regressors in this order:

1. Deterministic terms.
2. Lagged response level, followed by lagged levels of each included predictor.
3. Lagged response differences `Δy(t-1)` through `Δy(t-p+1)`.
4. Exogenous differences `Δx(t-lag)` at lags `0:q-1` or causal `1:q-1`.
5. Any optional unlagged fixed regressors.

The result provides `%regression`, `%adjustment` (coefficient of lagged
response level), and `%long_run(j)` (negative ratio of predictor level
coefficient to adjustment, or NaN for omitted predictors).

`ec%bounds_test(case)` computes the Wald F statistic of the Pesaran–Shin–Smith
(PSS) bounds test of **no long-run levels relationship**. Supported cases:

- **1:** no deterministic terms; test all levels.
- **2:** intercept included and included in the null, with all levels.
- **3:** intercept included, but test only all levels.
- **4:** intercept and linear trend included; test trend and all levels.
- **5:** intercept and linear trend included; test only all levels.

As in statsmodels, each case refits the model with its specified deterministic
terms, independent of the trend in the original UECM. The resulting type
provides `%statistic`, `%critical_values(4,2)` (rows 90%, 95%, 99%,
99.9%; columns lower/I(0) and upper/I(1) bounds), `%p_values(2)`
(lower/upper), `%k` (number of levels variables), and diagnostics.

**Limitations:** Only **asymptotic** PSS tabulations for `1 <= k <= 10` are
implemented; finite-sample simulation, robust/HAC test covariance, seasonal
indicators, noncontiguous lag sets, and pandas-like date indexing are not
implemented. Like Python statsmodels' bounds-test implementation, the case
refit does not retain a custom `hold_back` or `fixed` regressors from the
initial UECM; the PSS statistic refers to the refitted model. Use the
asymptotic bounds only under appropriate modeling assumptions.

Invalid data or unsupported configurations return nonzero status and
explanatory messages rather than silently returning a successful fit. The
forecast method uses `error stop` for an invalid fitted result or missing /
misdimensioned future exogenous data, consistent with other forecasting
methods already present in the project.

## Algorithms and attribution

ARDL and UECM are constructed by expanding lagged levels and differences into
an ordinary least-squares design matrix. Both packages reuse the existing
`statsmodels_regression` module and its rank-revealing OLS calculations. The
original variant retains NumPy-backed LAPACK/BLAS dependencies, while the
portable variant uses the already bundled SciFort self-contained SVD.
ARDL forecasting uses recursive substitution of predictions in the response
lags. Hierarchical lag selection enumerates candidate designs on a common
sample and computes Gaussian likelihood information criteria.

The file `src/pss_tables.f90` contains the BSD-3-Clause-licensed
asymptotic PSS critical-value table and fitted p-value response surface
coefficients from Python statsmodels 0.14.6,
`statsmodels/tsa/ardl/pss_critical_values.py`, transcribed for k=1:10 and
five deterministic cases. See `THIRD_PARTY_NOTICES.md` and
`licenses/statsmodels-BSD-3-Clause.txt`. Its reproducible generator is
`tools/generate_pss_tables.py`, which requires Python statsmodels 0.14.6.
The rest of `ardl.f90` is a new Fortran implementation of the
standard statistical definitions.

## Numerical and build verification

From either package root:

```bash
bash tools/verify_ardl_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

Optional fixture regeneration with statsmodels 0.14.6:

```bash
python tools/reference_ardl.py
python tools/reference_ardl_selection.py
python tools/generate_pss_tables.py
```

- **255** deterministic Python reference ARDL/UECM datasets passed **9,271**
  numerical comparisons (parameters, log likelihoods, information criteria,
  sums of squares, recursive out-of-sample forecasts, UECM adjustments,
  long-run coefficients, and the PSS statistics, p-values and critical values
  for all five cases). Maximum scaled discrepancy: **1.9941e-13** for the
  portable package, **7.9702e-15** for the original package.
- **48** separate Python ARDL selection datasets passed (selected AR/exogenous
  orders and fitted coefficients), with maximum scaled coefficient difference
  **6.5364e-15** portable and **2.3870e-15** original.
- Input-validation tests cover short/nonfinite observations, unsupported
  trends, insufficient observations, too-short `hold_back`, and invalid UECM
  lag orders.
- Complete GNU Fortran compile and link: **90/90 portable files** (without
  BLAS/LAPACK) and **91/91 original files** (with LAPACK/BLAS), using Fortran
  2018, runtime checking and `-Werror=implicit-interface`. Both packages'
  `example/ardl_example.f90` compiled via `use statsmodels` and executed.
- **12** earlier targeted regression-suite runs passed (BDS, specification,
  canonical correlation, goodness-of-fit, inter-rater reliability, regularized
  covariance, each in both variants).

**Platform note:** FPM was not installed in the verification environment.
The GNU Fortran full-library compilation, linking and example tests succeeded
on Linux, but a native Windows `fpm build` has not been verified.

## Suggested next distinct family

Implement `statsmodels.regression.rolling`, especially **RollingOLS** and
**RollingWLS**, with time-window coefficient paths, missing-observation
handling and confidence-interval inference. This introduces a new regression
estimation family rather than extending infrastructure around existing models.

## References

- statsmodels 0.14.6, `statsmodels.tsa.ardl.ARDL`, `UECM`,
  `ardl_select_order`, `UECMResults.bounds_test`.
- Pesaran, M. H., Shin, Y., & Smith, R. J. (2001), *Bounds testing
  approaches to the analysis of level relationships*, Journal of Applied
  Econometrics 16(3), 289–326.
