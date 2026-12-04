# Continuation 0.368.0: fitted-result multivariate hypothesis tests

## Scope

Upstream numerical translation of `MultivariateLSResults.mv_test`, not a
supplementary extension. References:

- https://www.statsmodels.org/devel/generated/statsmodels.multivariate.multivariate_ols.MultivariateLSResults.mv_test.html
- https://www.statsmodels.org/stable/_modules/statsmodels/multivariate/multivariate_ols.html

## API

The fitted `multivariate_ls_results` now exposes a generic `mv_test`:

```fortran
use statsmodels, only: multivariate_ls_fit, multivariate_ls_results, manova_results
 type(multivariate_ls_results) :: fit
 type(manova_results) :: test
 type(manova_results), allocatable :: terms(:)
 fit = multivariate_ls_fit(y,x)
 test = fit%mv_test(l,m,c)
 terms = fit%mv_test(skip_intercept_test=.true.)
```

With B of shape (p,k), the affine null is L B M = C. L has shape (q,p),
M has shape (k,r) and C has shape (q,r); omitted M and C mean identity and
zero respectively. With no L, the method returns one hypothesis per design
column, in design order. `skip_intercept_test` skips exactly constant columns;
`coefficient_index` records the original 1-based column number. Explicit
contrasts can express tests of groups of regressors (including dummy columns).
There is no formula/label parser. Use repeated calls for a collection of
arbitrary contrasts. A failed original fit returns a failed single hypothesis
or an empty default-test array.

`manova_from_fit(beta,inv_xtx,residual_sscp,df_resid,l,m,c)` is also available
through `statsmodels` and `statsmodels_manova` for externally computed OLS
sufficient statistics. The results contain H and E, the original regression
coefficients and residual SSCP, the three contrast matrices, eigenvalues of
(H+E)^(-1) H in ascending order, and four-element arrays `statistic`, `df_num`,
`df_den`, `fvalue` and `pvalue`. Their order is Wilks, Pillai, Hotelling–Lawley,
and Roy. Test approximations assume classical homoskedastic multivariate
normal errors; the `use_t` setting of the original fit does not alter them.

## Numerical method and limitations

Set D=L B M-C, T=L (X'X)^(-1) L', H=D' T^(-1) D, and E=M' residual_sscp M.
Equilibrate T and E by their diagonal standard deviations before Cholesky
factorization. A whitened D has squared singular values equal to the H/E
roots. Compute Wilks in log units, Pillai using a directly evaluated
complementary sum, and Hotelling–Lawley and Roy from the roots themselves.
This avoids subtracting an eigenvalue that has rounded to one. The fit is not
repeated, nor is the original observation matrix required. The shared MANOVA
statistic routine also removes a removable singularity in the Hotelling–Lawley
F approximation at (df_resid-r-1)/2=1. The legacy `manova_fit` retains its
original fitting and eigenvalue path; both paths retain their input contrasts.
All finite roots are retained (rather than discarding roots below upstream's
1e-8 cutoff on H/(H+E)); zero-effect tests return zero statistics except
Wilks=1, with p=1 where the F approximation is defined. Nonpositive F degrees
of freedom produce NaN F and p values in the new fitted-result API.

Requires full-row-rank L and numerically positive-definite transformed E.
Singular full residual covariance is allowed if the chosen M yields positive-
definite E. Singular transformed E, nearly dependent contrasts below the
Cholesky tolerance, and nonrepresentable covariance/SSCP products are rejected.
The previous 2048-coefficient limit of the MLS fit remains. No robust MANOVA
covariance, formula term grouping, labeled constraints, or pseudoinverse
handling of singular transformed error matrices is provided. The shared
F approximations are not exact finite-sample tests in general.
No new external Fortran dependencies; independent mathematical implementation.

## Verification

`python tools/generate_mls_mv_test_reference.py` generates 72 deterministic
reference datasets using scaled NumPy least squares, SciPy triangular solves,
SVD and F survival functions, with 31 direct comparisons to the Python
statsmodels 0.14.6 MANOVA API. The newer MultivariateLS class was not executed
directly. The included fixture has 72 general affine hypotheses and 230
per-column hypotheses. Checks include default and skipped intercepts, no
intercept, exact zero effects, weak/strong roots, nonzero C, independent
scaling of regressors, responses and contrasts, small residual degrees of
freedom, singular/invalid inputs, and valid contrasts of singular responses.

GNU Fortran 14.2: clean compile of all 252 library sources with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
New test passed 14,443 checks (maximum scaled statistic error 4.724081e-13;
normalized SSCP error 1.335809e-13). The previous MANOVA suite and 72-case
multivariate LS suite (36,945 checks) passed. The integrated example passed.
Recompiled `manova`, `multivariate_ls` and `statsmodels` plus the three tests
and example at `-O3 -march=native`, reusing other checked objects. All passed;
maximum new statistic error 2.702415e-13. FPM was unavailable, and the entire
historical runtime suite was not rerun. Existing unrelated executable-stack
linker warning remains.

To reproduce with a clean build, run `python tools/verify_mls_mv_test_gfortran.py`
(or `--optimized` for a full optimized build). Fixtures are included.

## Next

Translate non-log-link Gamma and inverse Gaussian GLM fitting and inference.
Supplementary extensions remain deferred.
