# Continuation v0.95.0 — OLS influence and outlier diagnostics

Date: 2026-11-15. This checkpoint extends **v0.94.0** with the OLS subset of
`statsmodels.stats.outliers_influence` (independent implementation targeting
Python statsmodels **0.14.6**). The new source is
`src/outliers_influence.f90`, built into both FPM package variants.
The umbrella `statsmodels` module exports all new public entry points.

## Public API

| Procedure | Input | Returned type / quantities |
|---|---|---|
| `ols_influence(fit)` | `regression_results` from `ols` | `ols_influence_results`: leverage, PRESS residuals and sum of squares, internal/external studentized residuals, Cook's distance and approximate F p-values, DFFITS, DFBETAS, deleted observation coefficients and MSE, covariance ratios |
| `outlier_test(fit,method,alpha,order,cutoff)` | successful OLS fit; correction method (default Bonferroni), alpha (default 0.05), optional sorting and significance filtering | `outlier_test_results`: original **1-based** indices, external studentized residuals, raw and adjusted two-sided Student t p-values and rejection decisions |
| `variance_inflation_factor(exog,index)` | complete design matrix and **1-based** predictor column | `vif_results`: VIF and auxiliary OLS R-squared |

The `ols_influence_results` type also provides the type-bound
`%test_outliers(method,alpha)` convenience method, which leaves the results in
original observation order.

All derived results use `status=0` on success and nonzero status plus an
explanatory `message` when the input is invalid or the deleted fit is
singular. The new code uses existing regression, Student-t, incomplete-beta,
and multiple-testing modules; no additional numerical-library dependency.

## Numerical methods

For each observation i, let `h(i) = x(i,:)' (X'X)^(-1) x(i,:)`, `e(i)` be the
residual, `s^2 = SSR / (n-k)`, and `s_i^2 = (SSR-e(i)^2/(1-h(i))) / (n-k-1)`.
Then:

- PRESS residual: `e(i)/(1-h(i))`.
- Internally and externally studentized residuals:
  `e(i)/sqrt(s^2*(1-h(i)))` and `e(i)/sqrt(s_i^2*(1-h(i)))`.
- Cook's D: internal studentization squared times `h(i)/(k*(1-h(i)))`.
- DFFITS: external studentization times `sqrt(h(i)/(1-h(i)))`.
- Deletion change in coefficients: `(X'X)^(-1)*x(i,:)*e(i)/(1-h(i))`.
- DFBETAS: each coefficient change divided by
  `sqrt(s_i^2 * diag((X'X)^(-1)))`.
- Covariance ratio: `(s_i^2/s^2)^k / (1-h(i))`.

The leave-one-out statistics use Sherman–Morrison identities. They are
mathematically equivalent to refitting OLS on each deleted sample for
full-rank designs, but avoid repeated regression fits. The VIF helper
uses one auxiliary OLS fit per selected predictor.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : ols, regression_results, ols_influence, &
    ols_influence_results, outlier_test, outlier_test_results
implicit none
type(regression_results) :: fit
type(ols_influence_results) :: infl
type(outlier_test_results) :: tests
real(real64) :: y(20), x(20,2)
integer :: i

do i=1,20
    x(i,:)=[1.0_real64,real(i,real64)]
    y(i)=1.0_real64+2.0_real64*x(i,2)+0.1_real64*sin(real(i,real64))
end do
y(10)=y(10)+1.5_real64
fit=ols(y,x)
infl=ols_influence(fit)
tests=outlier_test(fit,method='bonf')
if (fit%status/=0 .or. infl%status/=0 .or. tests%status/=0) error stop
print *, maxval(infl%cooks_distance), minval(tests%adjusted_pvalue)
```

A complete runnable example is at `example/outliers_influence.f90`.

## Verification

`tools/generate_outliers_influence_fixtures.py` creates fixtures with a fixed
NumPy random seed using `sm.OLS(...).fit()`, `OLSInfluence`,
`outlier_test`, and `variance_inflation_factor`. The source fixtures include
**103 independent regression models** with 18–145 observations and 2–6
regressors; constant and no-constant designs, variable predictor scales,
heteroskedastic errors, injected outliers, multicollinearity and high leverage.
The Fortran suite checks 14 per-observation diagnostics, three deletion
matrices, four adjusted p-value methods, PRESS, DFFITS thresholds and VIFs.
Selected adjusted p-values also match the actual statsmodels `outlier_test`
result directly. Invalid-input and sorted/filtered-outlier tests are included.

```bash
python tools/generate_outliers_influence_fixtures.py
bash tools/verify_outliers_influence_gfortran.sh
```

Both original and SciFort-portable variants passed the standalone test suite
with strict `-std=f2008 -fcheck=all` runtime checks. The largest scaled
numerical difference from Python statsmodels 0.14.6 was approximately
**5.9e-13**.

## Limitations and future development

- The influence identities are for **unweighted, full-column-rank OLS** with
  `n > k+1` and positive residual variance. HC covariance variants are not
  supported. Weighted regression and near-perfect leverage return a status.
- This release does **not** implement GLM or MLE influence diagnostics, robust
  sandwich versions, or influence plotting.
- VIF uses the ordinary auxiliary regression, not an automatic feature
  selection or ridge regularization.
- Only standalone tests have completed; the complete clean whole-library
  compilation and `fpm test` have not been verified in this environment.

**Suggested next addition:** `statsmodels.stats.diagnostic.het_goldfeldquandt`
and `linear_rainbow`, plus regression break-location diagnostics, or new
`statsmodels` algorithms in `statsmodels.tsa.stattools`.
