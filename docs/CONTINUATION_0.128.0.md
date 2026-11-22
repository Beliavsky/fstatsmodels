# Statsmodels-to-Fortran continuation — v0.128.0

Release date: 2026-11-17. This continues the complete v0.127.0 dual-package repository. Both packages retain all previous source files, tests, examples, documentation and checked-in reference fixtures. The portable package requires no external BLAS/LAPACK.

## New statistical algorithms: Hotelling multivariate means and confidence intervals

`src/multivariate_mean.f90` implements these `statsmodels.stats.multivariate` algorithms (Python reference **0.14.6**):

| Fortran procedure | Description |
|---|---|
| `test_mvmean(data, mean_null, alpha)` | One-sample Hotelling's T² test for a multivariate population mean; optional `mean_null(:)` defaults to zero |
| `test_mvmean_2indep(data1, data2, alpha)` | Equal-covariance Hotelling T² test for two independent multivariate sample means |
| `test_mvmean_fromstats(mean, cov, nobs, mean_null, alpha)` | One-sample test using mean and **unbiased** (`ddof=1`) sample covariance |
| `test_mvmean_2indep_fromstats(mean1, cov1, nobs1, mean2, cov2, nobs2, alpha)` | Two-sample pooled-covariance test using group means and **unbiased** (`ddof=1`) sample covariances |
| `confint_mvmean(data, lin_transf, alpha, simult)` | Pointwise or simultaneous confidence intervals for linear contrasts `lin_transf(:,:)` of the multivariate mean; default identity contrasts |
| `confint_mvmean_fromstats(mean, cov, nobs, lin_transf, alpha, simult)` | Same intervals from a mean and **population-denominator** (`ddof=0`) sample covariance, matching Python statsmodels' convention |
| `hotelling_region_contains(fit, candidate)` | Test whether a candidate population mean (or mean difference) lies in the Hotelling confidence ellipsoid |

Inputs to the raw-data procedures have shape `(nobs, nvars)`, i.e. observations in rows, variables in columns. Optional `alpha` defaults to 0.05; `simult` defaults to `.false.`. The `lin_transf` matrix has shape `(ncontrasts, nvars)`. The confidence interval procedures compute Student-t pointwise limits and simultaneous Hotelling/Scheffé limits.

**Important statsmodels convention:** `confint_mvmean` internally calls `np.cov(data, rowvar=False, ddof=0)` before using `confint_mvmean_fromstats`; consequently, the latter takes a `ddof=0` covariance to match the reference. The Hotelling T² tests instead use unbiased `ddof=1` sample covariances. Converting between the conventions is essential if calling these routines from summary statistics.

### Results and confidence ellipsoids

`hotelling_t2_results` exposes `t2`, `statistic` (F), `pvalue`, `df(2)`, `mean(:)`, `cov_mean(:,:)`, `alpha`, `critical_t2`, `status`, and `message`. `mean` is the estimated population mean for the one-sample test and estimated difference `mean1-mean2` for the two-sample test. `cov_mean` is the estimated covariance of that mean (or difference). The ellipsoid contains a candidate `mu` when `(mu-mean)' cov_mean^-1 (mu-mean) <= critical_t2`. `critical_t2` corresponds to the chosen `1-alpha` confidence level. The F quantile is evaluated with SciFort's inverse regularized incomplete beta function; F survival probabilities use the regularized incomplete beta function.

`mvmean_confint_results` exposes `lower(:)`, `upper(:)`, `values(:)`, `critical_value`, `alpha`, `simultaneous`, `status`, and `message`.

Status meanings for Hotelling tests: **0** success; **1** invalid shapes, sizes or significance level; **2** nonsymmetric, nonfinite or non-positive-definite covariance; **3** other nonfinite numerical result. Confidence interval routines use 0 success, 1 invalid input, 2 invalid covariance contrasts, 3 numerical failure. Singular or malformed inputs return a diagnostic rather than stopping the program.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : hotelling_t2_results, test_mvmean, test_mvmean_2indep

type(hotelling_t2_results) :: result
! x and y are rank-two real(dp) arrays with observations in rows.
result = test_mvmean(x, mean_null=[0.0_dp, 0.0_dp])
if (result%status /= 0) error stop 'One-sample Hotelling test failed'
print *, result%t2, result%statistic, result%pvalue, result%df
result = test_mvmean_2indep(x, y)
if (result%status /= 0) error stop 'Two-sample Hotelling test failed'
print *, result%t2, result%pvalue
```

See the complete runnable `example/multivariate_mean_example.f90`, which also exercises simultaneous intervals and confidence-ellipsoid membership.

### Numerical validation

- Fixture generator: `tools/make_multivariate_mean_reference.py` (requires Python statsmodels 0.14.6, SciPy and NumPy to regenerate; pre-generated fixture requires none of these).
- Fixture: `test/fixtures/multivariate_mean_statsmodels_reference.dat` with **480** deterministic one- and two-sample datasets (240 each). For each one, references include Hotelling T², F, p-values, degrees of freedom, F critical values, pointwise and simultaneous confidence bounds, and linear-contrast estimates.
- Fortran regression and edge cases: `test/test_multivariate_mean.f90`.
- Standalone GNU Fortran verification: `bash tools/verify_multivariate_mean_gfortran.sh`.
- **480/480 datasets**, **19,472 numeric and invariance assertions** per package; maximum scaled difference **3.6392e-14** relative to independently computed Python statsmodels 0.14.6 / SciPy values.
- Also covered: summary-statistics and raw-data equivalence, ellipsoid/test consistency, univariate special cases, default zero-null mean, singular covariance, mismatched response columns, NaN, invalid alpha, insufficient observations, and malformed contrast matrices.
- The covariance is factored using a diagonally rescaled Cholesky decomposition. No inverse covariance matrix is materialized to evaluate T².

### Full-library builds and regressions

Both packages were compiled in full under GNU Fortran 14.2 with `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`. The original package's pre-existing `numpy_fortran.f90` exception uses `-w`, as in earlier releases. The **portable build compiled 98/98 source modules**, and the **original build compiled 99/99**; both linked and executed the example via `use statsmodels`. The portable link needs no BLAS/LAPACK; the original link uses `-llapack -lblas`.

The focused new test and six previous suites passed in **both** packages: multivariate covariance, canonical correlation, GLSAR, QIF, categorical GEE, and incremental rolling regression. Full verification is recorded in `docs/BUILD_VERIFICATION_0.128.0.md`. A native Windows or Linux FPM invocation itself was not performed because FPM is not installed here.

### Limitations

Both Hotelling tests rely on independent multivariate-normal samples and use the classical **equal-covariance** assumption for the two-sample case. With small group sizes, high dimension, or severely ill-conditioned covariance, the F approximation or Cholesky solve may not be reliable. The implementation checks positive definiteness but does not provide shrinkage or unequal-covariance (James/Yao) corrections. FPM on Windows is not directly tested.

## Recommended next algorithm family

Implement `statsmodels.stats.multitest.local_fdr` (Efron's empirical-Bayes local false-discovery rate using Poisson ridge regression), which would extend existing FWER/FDR procedures with a distinct **local** false-discovery probability estimator. This prioritizes new statistical algorithms instead of further refinement of existing routines.
