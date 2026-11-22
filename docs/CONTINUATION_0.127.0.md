# Statsmodels-to-Fortran continuation — v0.127.0

Release date: 2026-11-17. This release extends the complete v0.126.0 dual-package repository. Both packages include every existing algorithm, test, example and numerical fixture. The portable package still has no external BLAS/LAPACK requirement.

## New algorithm family: multivariate covariance hypothesis tests

`src/multivariate_cov.f90` independently implements the five functions provided by Python `statsmodels.stats.multivariate` (reference: statsmodels **0.14.6**):

| Function | Null hypothesis | Approximation |
|---|---|---|
| `test_cov_oneway(cov_list, nobs_list)` | All group covariance matrices are equal | Box's M chi-square **and** F |
| `test_cov_spherical(cov, nobs)` | Covariance is an unknown multiple of the identity | Bartlett-corrected chi-square |
| `test_cov_diagonal(cov, nobs)` | Covariance is diagonal | Bartlett-corrected chi-square |
| `test_cov_blockdiagonal(cov, nobs, block_len)` | Covariance is block diagonal according to supplied block sizes | Bartlett-corrected chi-square |
| `test_cov(cov, nobs, cov_null)` | Covariance equals a specified positive-definite matrix | Bartlett-corrected chi-square |

Inputs are **sample covariance matrices computed with denominator nobs-1** (unbiased sample covariances). For `test_cov_oneway`, the dimensions are `(p,p,ngroups)` and `nobs_list(ngroups)`, versus Python's list of `(p,p)` arrays. The contiguous diagonal block lengths must sum to `p`. At least `p+1` observations are required per sample; this ensures a full-rank unbiased sample covariance is possible. The module checks matrix shape, finiteness, symmetry, and positive definiteness and returns status/errors rather than crashing on singular input.

All routines return `covariance_test_results` with `status` (0 success; 1 invalid shape or sample size; 2 invalid covariance; 3 degenerate pooled/block covariance; 4 invalid Box approximation) and `message`. The common fields are `statistic` (primary test statistic), `pvalue`, and `df`. For Box's M, the default statistic/p-value use the F approximation, consistent with Python statsmodels; additional fields are `statistic_base`, `statistic_chi2`, `pvalue_chi2`, `df_chi2`, `statistic_f`, `pvalue_f`, and `df_f(2)`. The primary `df` field is only meaningful for the one-sample chi-square tests; for Box M use `df_f` and `df_chi2`.

The numerical implementation uses a diagonally rescaled Cholesky decomposition for positive-definite covariance matrices, stable log determinants, a triangular solve for `tr(Sigma0^-1 S)`, the SciFort regularized incomplete gamma function for chi-square survival, and the regularized incomplete beta function for the F survival. No plotting or external numerical library was added.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : covariance_test_results, test_cov_oneway

type(covariance_test_results) :: fit
! covariance(:,:,g) contains group g's unbiased sample covariance.
fit = test_cov_oneway(covariance, [35, 43])
if (fit%status /= 0) error stop 'Box M covariance test failed'
print *, fit%statistic_f, fit%pvalue_f
print *, fit%statistic_chi2, fit%pvalue_chi2
```

See `example/multivariate_cov_example.f90` for runnable invocations of all five functions.

### Numerical validation

- Python generator: `tools/make_multivariate_cov_reference.py`.
- Checked-in numeric fixture: `test/fixtures/multivariate_cov_statsmodels_reference.dat`.
- Fortran reference and invariance checks: `test/test_multivariate_cov.f90`.
- Self-contained focused build: `bash tools/verify_multivariate_cov_gfortran.sh` (compiles only the SciFort dependency closure and new module).
- Direct comparison: **425 datasets**, **2,380 numerical and scale-invariance assertions**, maximum scaled difference **2.44e-13**; both variants passed.
- Invalid sample sizes, indefinite matrices, nonsymmetric null covariances, invalid block partitions, and nonfinite input are checked. Exact-null examples are included, along with positive-definite correlated matrices.

The approximation formulas (including Box's M small-sample F/chi-square corrections) agree with Python statsmodels 0.14.6 for the tested finite positive-definite data. Very ill-conditioned or nearly singular sample covariance matrices, and approximations at extremely small sample sizes, warrant caution. A numerically valid covariance test is not necessarily well calibrated when multivariate normality or independence assumptions fail.

### Build and integration

The two FPM package `src/statsmodels.f90` umbrella modules re-export all five test procedures and `covariance_test_results`. The `fpm.toml` metadata is updated to 0.127.0. Both packages retain their previous APIs; the original package still links LAPACK/BLAS, and the portable package does not.

From either package directory:

```bash
bash tools/verify_multivariate_cov_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The first command was run successfully on Linux. Actual FPM execution and Windows-specific build compatibility were **not** verified in this environment.

## Recommended next addition

Implement Hotelling's one-sample and two-sample multivariate mean tests from `statsmodels.stats.multivariate.test_mvmean` and `test_mvmean_2indep`, including T-squared statistics, F approximations, and optional confidence-region calculations. This would add another statistical hypothesis-testing family rather than more infrastructure work.
