# Statsmodels-to-Fortran continuation — v0.143.0

**Date:** 2026-11-18. **Base:** v0.142.0. This release implements two distinct non-nested OLS regression comparison tests from `statsmodels.stats.diagnostic`: **`compare_j`** and **`compare_cox`**, in both the portable and original FPM packages.

## What was implemented

`src/nonnested.f90` provides the public generic functions `compare_j` and `compare_cox`, and the `nonnested_results` derived type. Both are re-exported by `statsmodels_diagnostic` and the top-level `statsmodels` module.

For two regression designs **X** and **Z** and the same response **y**, these are *directional* comparisons. Calling the procedures again with X and Z reversed is a different test; rejecting both (or neither) is possible.

**J-test (Davidson–MacKinnon):** Fit OLS(y,X), augment Z with the fitted X response as the first design column, fit OLS(y,[yhat_X,Z]), and calculate the usual first-coefficient Student t statistic and its two-sided p-value using the augmented regression's residual degrees of freedom. This follows Python statsmodels 0.14.6's `compare_j` code.

**Cox test (Gaussian non-nested models):** Fit OLS(y,X) and OLS(y,Z), define `sigma2_x = SSR_X/n` and `sigma2_z = SSR_Z/n`, regress the fitted values from X on Z, and regress those residuals on X. Denote their residual vectors by `e_zx` and `e_xzx`. Form:

```
sigma2_zx = sigma2_x + dot(e_zx, e_zx)/n
c01 = (n/2) * (log(sigma2_z) - log(sigma2_zx))
v01 = sigma2_x * dot(e_xzx, e_xzx) / sigma2_zx**2
q = c01 / sqrt(v01)
pvalue = 2 * normal_sf(abs(q))
```

The normal-reference p-value (not Student's t) matches statsmodels. The code uses the previously implemented `statsmodels_regression:ols`, SciFort SVD numerical-rank check and normal survival function; no third-party dependency was introduced.

### Fortran public API

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: compare_j, compare_cox, nonnested_results, &
    regression_results, ols
real(real64) :: y(80), x(80,2), z(80,2)
type(nonnested_results) :: j, c, j_fitted
 type(regression_results) :: rx, rz
! Fill y and both designs, including intercept columns if required.
j = compare_j(y, x, z)
c = compare_cox(y, x, z)
if (j%status /= 0 .or. c%status /= 0) error stop 'Non-nested test failed'
print *, 'J test statistic / p:', j%statistic, j%pvalue
print *, 'Cox test statistic / p:', c%statistic, c%pvalue
! Alternatively, pass fitted OLS result objects, like Python statsmodels:
rx = ols(y, x)
rz = ols(y, z)
j_fitted = compare_j(rx, rz)
```

`nonnested_results` contains `statistic`, `pvalue`, `distribution` (`t` or `normal`), `df_resid` (the augmented-model J degrees of freedom), `nobs`, `status` and `message`, and the Cox diagnostic fields `c01`, `v01`, `sigma2_x`, `sigma2_z`, and `sigma2_zx`.

Status 0 means successful computation. Positive status codes distinguish invalid inputs / invalid fit objects (1), different dependent data or nonfinite inputs (2 for fit objects; raw nonfinite inputs return 1), nested models (3), failed SVD/auxiliary fit or insufficient augmented-model degrees of freedom (4), and degenerate or nonfinite variance/standard error (5). Check the status before interpreting numerical outputs.

### Modeling choices and limitations

- **No automatic intercept.** Add a constant column to both X and Z explicitly if desired. Each design must have at least one column and positive residual degrees of freedom; the J augmented regression also needs `n > number_of_columns(Z) + 1`.
- **Same dependent observations and order** for both result objects; otherwise a diagnostic is returned. Supplied array variants fit both OLS models internally.
- **Nested model rejection** uses the SVD rank of X, Z, and `[X,Z]` to test containment of their column spaces, including exactly rank-deficient designs. This robust span-based criterion is not guaranteed to match all corner cases of statsmodels' rank-based nested-model heuristic when the design is ill-conditioned or redundant.
- **Inapplicable covariance variants:** This release implements the default nonrobust OLS covariance, as in statsmodels' `compare_j` and `compare_cox`; robust sandwich covariance selection, a Python-style `store=True` auxiliary regression object, and automatic row-alignment are not provided.
- **Degenerate scales:** An exact zero residual scale, zero Cox variance, or nonfinite result returns a nonzero diagnostic instead of Python NaN/Infinity.

## Reproducible tests

`tools/generate_nonnested_reference.py` uses statsmodels 0.14.6 and NumPy to generate `test/fixtures/nonnested_reference.dat` from a fixed RNG seed. There are **818 successful directional comparison pairs** drawn from 420 generated samples (each successful direction includes both J and Cox calculations). The cases cover different regressor counts, intercept/no-intercept designs, reversed models, and some redundant columns. Python-rejected nested cases are excluded from numerical fixtures and tested as Fortran error paths.

`test/test_nonnested.f90` compares J statistics and p-values, residual DF, Cox test statistics and p-values, Cox contrast `c01`, its variance `v01`, and all three Cox variance diagnostics. It also exercises the fitted-object overloads and status paths. In both variants **8,304 numerical, DF and overload checks** passed across 818 fixture cases. Maximum relative-scaled discrepancy was **3.8362e-10 portable** and **1.9181e-10 original** (tolerance 2e-6 relative with 2e-8 absolute fallback).

`tools/verify_full_nonnested_gfortran.py` compiles all Fortran modules with GNU Fortran 14.2.0 and strict interface checking, links the umbrella example, runs the new comparison suite, reruns Goldfeld–Quandt and general diagnostic tests, and reruns six preceding nonparametric reference suites. Full-library compilation: **108 modules portable** and **109 modules original**. Native MinGW-Windows FPM builds were **not** performed. The original package links to system BLAS/LAPACK, while the portable package does not.

To verify locally:

```bash
cd statsmodels-fortran-portable   # or statsmodels-fortran
python3 tools/generate_nonnested_reference.py   # optional: regenerates fixture
python3 tools/verify_full_nonnested_gfortran.py
fpm build --flag '-Werror=implicit-interface'    # if FPM is installed
```

A runnable usage demonstration is `example/nonnested_example.f90`.

## Upstream reference

- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.diagnostic.compare_j.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.diagnostic.compare_cox.html
- https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/stats/diagnostic.py
- Greene, *Econometric Analysis*, 5th edition, sections 8.3.3–8.3.4.

**Suggested next new algorithm:** `statsmodels.stats.diagnostic.linear_lm`, the functional-form Lagrange multiplier specification test. It adds an additional distinct regression-diagnostics algorithm instead of further polishing existing estimators.
