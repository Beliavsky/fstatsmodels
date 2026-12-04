# Continuation 0.361.0: covariance variance flooring and multivariate least squares

## Scope and upstream references

Both developments are upstream numerical translations, not supplementary
extensions. Consulted sources:

- https://www.statsmodels.org/dev/generated/statsmodels.stats.correlation_tools.cov_nearest.html
- https://www.statsmodels.org/dev/_modules/statsmodels/stats/correlation_tools.html
- https://www.statsmodels.org/stable/_modules/statsmodels/multivariate/multivariate_ols.html
- https://www.statsmodels.org/devel/generated/statsmodels.multivariate.multivariate_ols.MultivariateLSResults.html

## Covariance variance flooring

`cov_nearest(cov,method,threshold,n_fact,min_diag)` adds an optional final
real argument. It must be finite and strictly positive. Variances smaller
than this floor are raised before correlation normalization; original
covariances off the diagonal are retained as input to the correlation repair.
Both clipped and nearest methods are available. The result's
`n_diagonal_raised` records the specification warning's information without
printing to the console, and the output diagonal is restored exactly. The
input is not modified. Existing calls with positive variances remain valid;
nonpositive variances still produce an invalid-input status without a floor.
The Frobenius-change diagnostic uses a scaled norm and the final covariance
eigenvalue diagnostic works in normalized units. Nearest iteration can still
reach its limit (status 2); the correlation eigenvalue floor is not a lower
bound on the covariance eigenvalues. Very poorly scaled, nonrepresentable
normalizations are not supported. This is not a constrained nearest-covariance
optimization in the original covariance units.

## Multivariate least squares

```fortran
use statsmodels, only: multivariate_ls_fit, multivariate_ls_results
 type(multivariate_ls_results) :: fit
 fit = multivariate_ls_fit(y,x,use_t=.true.)
 if (fit%status == 0) then
     print *, fit%params, fit%bse, fit%conf_int()
     print *, fit%cov_resid, fit%resid_distance
 end if
```

Observations occupy rows of Y and X; the p regressors and k responses occupy
columns. Include a constant explicitly if desired. `params`, `bse`, `tvalues`,
`pvalues` have shape (p,k); `conf_int(alpha)` returns (p,k,2), with lower then
upper limits. A single SVD of the column-scaled X supplies all least-squares
estimates, inverse design cross-product and leverage. Residual covariance is
E'E/(n-p), and the coefficient covariance is its Kronecker product with
(X'X)^(-1). The coefficient covariance is ordered by Fortran column-major
vectorization of the coefficient matrix (all regressors for each response).
`predict()` returns the training fitted means; `predict(xnew)` accepts explicit
new design rows. `t_test(r,q)`, `f_test(R,q)`, `wald_test(R,q)` reuse the existing
regression inference machinery on the flattened coefficients. These are linear
coefficient tests, not the separate Wilks/Pillai/Hotelling/Roy MANOVA tests.
The latter remain available via `manova_fit` and `manova_mv_test`.

The Mahalanobis distance diagnostic uses the left singular vectors of the
column-scaled residual matrix instead of explicitly inverting residual
covariance. Singular residual covariance returns NaN distances and sets
`resid_distance_valid=.false.` without invalidating otherwise valid regression
estimates. The fit requires a numerically full-rank design with n>p, finite
inputs and representable covariance calculations. There is a cap of 2048
flattened coefficients to limit dense covariance storage. Column-scaled relative
rank detection differs from upstream's fixed absolute tolerance; zero standard
errors produce NaN t-values and p-values. `df_model=k*(p-1)` follows the upstream
summary convention even for explicit designs without an intercept. There are
no formula, labeled-array, alternative pinv fitting, fitted-result `mv_test`,
robust covariance, or likelihood-specific interfaces in this release.

## Verification

GNU Fortran 14.2.0 clean runtime-checked build: 252 library source units compiled
using `-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
The 240 covariance-floor cases (2,925 checks) compare both methods against
statsmodels 0.14.6 with explicitly floored input, including covariance scales
1e-140 and 1e140, zero and negative diagonal entries, invalid floors, and
legacy-call parity. Maximum absolute discrepancy in scaled comparisons:
1.14e-14 across checked and optimized runs.

The 72 multivariate regression datasets (36,945 checks) compare independent
NumPy SVD and SciPy covariance/distribution formulas, cross-checking coefficients
against separate Python statsmodels OLS regressions. Includes t/normal
inference, cross-response contrasts, large/small scales, rank-deficient designs,
singular residual covariance and a 100,000-observation fit. Maximum scaled
numerical discrepancy: 1.83e-12 across both builds. The full newer Python
MultivariateLS class was not executed directly (installed statsmodels is 0.14.6).
Both new suites and the previous 365-case covariance repair suite and MANOVA
suite passed with checked library objects, then with the two new numerical
modules rebuilt at `-O3 -march=native`. The integrated example compiled and ran
against the actual library umbrella module. FPM was unavailable; the entire
historical runtime suite was not rerun. Existing unrelated executable-stack
linker warning remains.

Reproduce fixtures: `python tools/generate_cov_mls_reference.py`.
Reproduce full clean checked/optimized build and tests:
`python tools/verify_cov_mls_gfortran.py` (option `--optimized` for full optimized
build). Fixtures are included in the archives.

## Next

TreatmentEffect nuisance-adjusted joint GMM standard errors and inference:
existing IPW, RA, AIPW, AIPW-WLS and IPW-RA routines are point-estimation only.
Also audit newer AIPW target-group functionality, then general GLM marginal
effects. See `UPSTREAM_TRANSLATION_GAPS.md`. Supplementary extensions remain deferred.
