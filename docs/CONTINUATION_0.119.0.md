# Statsmodels-to-Fortran continuation — v0.119.0

Release date: 2026-11-16 (America/New_York)
Base: v0.118.0 dual-package ZIP, with previous ARDL/UECM and all earlier code retained.

## New family: rolling regression (RollingOLS / RollingWLS)

Both FPM packages now include `src/rolling.f90`, which implements
`statsmodels.regression.rolling.RollingOLS` and `RollingWLS`-style coefficient
paths and inference.

New umbrella-module public procedures and type:

```fortran
use statsmodels, only : rolling_ols_fit, rolling_wls_fit, rolling_results, &
    rolling_ols, rolling_wls
real(real64) :: y(100), x(100,3), weights(100)
type(rolling_results) :: fit
real(real64), allocatable :: intervals(:,:,:)
! Populate y, X and weights. Include an explicit constant column in X if desired.
fit = rolling_ols_fit(y, x, window=30, min_nobs=18, &
                      missing='drop', expanding=.true.)
if (fit%status == 0) then
    intervals = fit%conf_int(alpha=0.05_real64)
    print *, fit%params(100,:), fit%bse(100,:), intervals(100,:,2)
end if
fit = rolling_wls_fit(y, x, weights, window=30, cov_type='HC0')
```

Alternative names `rolling_ols` and `rolling_wls` are generic interfaces to
the same procedures. These accept an observation vector `y(n)`, regressor
matrix `x(n,k)`, and, for WLS, strictly positive inverse-variance weights.
As in statsmodels, an intercept is **not** automatically added: include a
column of ones in `x`, or use `add_constant` separately.

### Arguments

- Required `window`: positive observation count, with `k < window <= n`
  to ensure positive residual degrees of freedom in full windows.
- Optional `min_nobs`: minimum valid observations in a window, default `k`;
  requires `k <= min_nobs <= window`. Actual estimation requires more than
  `k` valid rows so that covariance inference is defined.
- `expanding` (default `.false.`): start as early as `min_nobs` rows, then
  move to a fixed rolling window after enough observations become available.
- `missing='drop'` (default): omit nonfinite response, predictor or weight
  observations *within each* window; `'skip'`: suppress any fit for a window
  containing a nonfinite value; `'raise'`: return nonzero status if any input
  observation is nonfinite.
- `cov_type='nonrobust'` (default); `HC0` and alias `HCCM` agree with
  statsmodels 0.14.6. The underlying Fortran regression implementation also
  supplies `HC1`, `HC2` and `HC3` as additional options.
- `use_t=.false.` (default) selects standard normal p-values/confidence
  intervals; `.true.` selects a Student-t reference distribution with each
  window's residual degrees of freedom.
- `params_only=.false.` (default): when true, only `params`, `nobs`, and
  degrees of freedom are populated; other numerical results remain NaN.

### Result layout

`rolling_results` includes `params(n,k)`, `bse(n,k)`, `tvalues(n,k)`,
`pvalues(n,k)`, `cov_params(n,k,k)`, `rsquared(n)`, `rsquared_adj(n)`,
`ssr(n)`, `scale(n)`, `llf(n)`, `aic(n)`, `bic(n)`, `fvalue(n)`,
`f_pvalue(n)`, `nobs(n)`, `df_model(n)`, `df_resid(n)`, and
`valid_window(n)`. The method `fit%conf_int(alpha)` returns a rank-3
array `(n,2,k)` with lower/upper bounds on the second axis. The default
alpha is 0.05. The entire result is aligned with the input observation
indices; unavailable windows contain NaN and `nobs(i)=0`.

Validation errors return a nonzero `%status` and `%message`. No estimable
windows result in status 2. A zero status means at least one window was
estimated; inspect `%valid_window` for the status of each endpoint.

### Implementation and portability

Each eligible window is freshly fitted using the existing rank-revealing
`statsmodels_regression` OLS/WLS routines. Unlike statsmodels' fast rolling
cross-product updater, this approach does not reuse sufficient statistics.
This avoids accumulated cancellation and allows correct recovery immediately
after `missing='skip'` windows. As a trade-off, it is slower than incremental
updates for very long series. Rank-deficient windows are skipped, consistent
with the default inverse-method behavior of Python RollingOLS. No new
third-party Fortran numerical dependencies were introduced.

**Known reference difference:** In statsmodels 0.14.6, the incremental
`missing='skip'` path can leave stale cross-products and observation counts
after a skipped window, especially when `expanding=True`. The Fortran version
recomputes the window and thus does not reproduce those stale-update cases.
The numerical reference fixtures therefore use actual missing observations
with `missing='drop'`, and test `'skip'` with missing data independently against
fresh per-window least-squares fits. Cases without missing values also cover
`'skip'` and `'raise'` against statsmodels.

Limitations: The interface is array-only (no pandas dates), provides no
incremental rolling normal-equation update, and intentionally excludes
inference with zero residual degrees of freedom. Positive finite weights are
required wherever observations are usable. The optional Python `.fit(method)`,
`reset`, and `cov_kwds` control arguments are not implemented; the Fortran
solver always uses the rank-revealing OLS/WLS backend.

## Verification

Reproduce deterministic Python statsmodels 0.14.6 reference fixtures:

```bash
python tools/reference_rolling.py
```

From either package root, build and run strict focused Fortran tests:

```bash
bash tools/verify_rolling_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

The Python fixture generator produced **200** deterministic datasets (100 OLS,
100 WLS), spanning 6,803 fitted endpoints. **330,013** cross-language and
independent validation comparisons passed (coefficients, robust and classical
standard errors, covariances, t statistics, p-values, R-squared, SSR, AIC,
BIC, log likelihoods, overall F statistics and 95% confidence intervals).
The maximum scaled difference was **1.69298e-12** in the portable package,
and the same in the original. Further validation covered truly missing skip/
drop windows, singular designs, and invalid parameters without terminating
the program. The primary test fixture is
`test/fixtures/rolling_reference.dat`.

A clean GNU Fortran compilation with `-std=f2018 -O0 -fcheck=all -Wall
-Werror=implicit-interface -fmax-errors=1` passed **91/91** portable source
files and **92/92** original source files. The full umbrella module linked
and executed `example/rolling_regression.f90` in each package. The portable
variant links without external BLAS/LAPACK; the original still needs
`-llapack -lblas` because of its existing NumPy compatibility module.

**22/22 previous regression-suite runs passed**: ARDL/UECM, BDS, specification
checks, canonical correlation, goodness-of-fit, inter-rater reliability,
regularized covariance, distance dependence, SIR/PHD/SAVE, CORE and knockoff
selection — each in the original and portable package.

**FPM limitation:** The Linux test environment has GNU Fortran but not FPM.
Consequently, complete GNU Fortran library compilation, linking and execution
have been verified, but `fpm build` itself, particularly the native Windows
build, remains unverified.

## Recommended next distinct family

Implement `statsmodels.regression.recursive_ls.RecursiveLS` with recursive
least-squares / state-space Kalman updates, time-varying coefficient estimates,
recursive residuals and cumulative-sum stability tests. This would introduce
a new estimator family rather than additional rolling-regression refinements.
