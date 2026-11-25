# v0.225.0 — Simultaneous-equations two-stage least squares

## Newly translated algorithm

`statsmodels_sem2sls` implements the classical simultaneous-equations two-stage
least-squares algorithm provided by `statsmodels.sandbox.sysreg.Sem2SLS`.
The previously implemented `IV2SLS` handles one equation, and `SUR` exploits
cross-equation error correlations given exogenous regressors. **Sem2SLS** is
distinct: it instruments specified right-hand-side endogenous regressors in
each equation of a system, then fits the equations using the projected design.
The method estimates each equation separately and does not perform 3SLS.

```fortran
use statsmodels, only : sem2sls_fit, sem2sls_results
type(sem2sls_results) :: result
! Fill y(n,m), x(n,kmax,m), nreg(m), z(n,l), and selected(kmax,m).
result = sem2sls_fit(y,x,nreg,z,selected)
if (result%status /= 0) error stop 'Sem2SLS estimation failed'
print *, result%params
```

All arrays are in Fortran order. The response matrix `y(n,m)` holds `m>=2`
equations. `x(n,kmax,m)` holds the padded equation-specific design matrices,
with only columns `1:nreg(e)` active in equation `e`. `selected(j,e)=.true.`
marks a regressor that must be instrumented. `z(n,l)` is a *common* first-stage
instrument matrix; include intercepts and exogenous regressors in it. Supply
a constant explicitly if desired; no column is inserted automatically.
The equation's coefficient slice is
`result%params(result%offsets(e):result%offsets(e+1)-1)`.

## Method

For each selected column `X_e(:,j)`, regress it on `Z` and replace it in the
second-stage design by `Z(Z'Z)^(-1)Z'X_e(:,j)`. Leave unselected columns
unchanged. Estimate the equation by OLS on the resulting design `Xhat_e`:
`beta_e = (Xhat_e' Xhat_e)^(-1) Xhat_e' y_e`. The Fortran port uses the existing
rank-aware SVD least-squares solver for each regression, rather than
explicitly forming matrix inverses. This agrees with Python's `Sem2SLS.fit()`.

Results include structural predictions `X_e beta_e`, structural residuals,
second-stage predictions `Xhat_e beta_e`, the padded projected design,
first-stage R-squared statistics, and a `predict` method for new original
regressor matrices.

**Inference distinction:** Python's sandbox `Sem2SLS` returns coefficient
vectors only. The Fortran port additionally exposes `cov_stage2` and
`bse_stage2`, matching naive second-stage OLS output, **which should not be
mistaken for valid 2SLS standard errors**. When every unselected exogenous
regressor is in the span of `Z`, `iv_cov_valid` is true and conventional
homoskedastic equation-wise IV covariance is reported as
`cov_iv = (e'e/(n-k))*(Xhat'Xhat)^(-1)` with structural residuals `e=y-X beta`.
The corresponding `bse_iv` gives conventional IV standard errors. If these
instrument-span conditions fail, `iv_cov_valid` is false and the IV covariance
fields are zeros, not interpretable estimates. There are no heteroskedastic-
robust, cluster-robust, cross-equation efficient (3SLS), or weak-instrument
robust standard errors in this release. Valid causal interpretation still
requires exogeneity, exclusion and instrument-relevance assumptions.

## Tests

`tools/generate_sem2sls_reference.py` produces 48 reproducible simulated
systems and compares against Python statsmodels 0.14.6. The Fortran test
compares coefficients, first-stage design projections and R-squared values,
structural and projected fitted values, residuals, separate naive and IV
covariance estimates, scales, predictions, and input validation. Case counts
range from two to four equations, different regressors per equation, shared
instruments, and some intentionally out-of-instrument-space exogenous columns.

```bash
python tools/generate_sem2sls_reference.py
python tools/verify_sem2sls_gfortran.py --all --jobs 8
python tools/verify_sem2sls_regressions.py
fpm build
fpm test --target test_sem2sls
fpm run --example sem2sls_example
```

The code is independently implemented under the project's MIT license;
reference computations use Python statsmodels, which is not a Fortran runtime
dependency. The existing third-party notices remain in effect.
