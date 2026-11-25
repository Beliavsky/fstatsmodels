# v0.202.0 — generalized least squares (GLS) for arbitrary covariance matrices

This release extends v0.201.0 with a **distinct statsmodels regression
estimator**: `statsmodels.regression.linear_model.GLS` (Python statsmodels
0.14.6). It is independently implemented using standard GLS formulas and the
existing portable SVD regression routines; no additional third-party source,
license or runtime dependency is introduced.

## Why GLS

The existing package already covered ordinary and weighted least squares and
`GLSAR` with autoregressive error structures. Full GLS is useful when
observation errors have a *known shape* of covariance matrix, not necessarily
just a diagonal or AR(p) covariance:

```
     y = X beta + epsilon,     Var(epsilon) = s^2 Sigma

     L L' = Sigma              (Cholesky factorization)
     y_w = L^(-1) y
     X_w = L^(-1) X
     beta_hat = argmin_beta ||y_w - X_w beta||^2
     Var(beta_hat) = (RSS / (n-rank(X_w))) (X_w' X_w)^+
```

`Sigma` is the specified positive-definite covariance shape. Its overall scale
is estimated from the whitened residuals. The least-squares solution uses the
existing rank-aware SVD algorithm rather than solving normal equations. When
`Sigma` is not symmetric positive definite it is rejected (not silently
regularized). A full covariance requires O(n^2) storage and O(n^3) Cholesky
factorization; use diagonal covariance when appropriate.

## Fortran API

New source: `src/gls.f90`. Public exports from the umbrella `statsmodels` module:

```
use statsmodels, only : gls_fit, gls, gls_results

fit = gls_fit(y, x, sigma)                       ! full Sigma(n,n)
fit = gls_fit(y, x, diagonal_variance)           ! positive diagonal variances(n)
fit = gls(y, x, positive_scalar)                 ! scalar variance times identity
fit = gls_fit(y, x)                             ! identity covariance
fit = gls_fit(y, x, sigma, add_intercept=.true.) ! optionally insert intercept
```

`x` is `(n,k)` with observations in **rows**, matching the other regression
estimators. The required `sigma` for a full-matrix fit is **covariance**, NOT a
precision/inverse covariance matrix. The vector argument contains **variances**,
NOT WLS weights (which would be their inverses). No intercept is inserted by
default, matching statsmodels. A request to insert an intercept is ignored when
an explicit nonzero constant column already exists.

`gls_results` extends `regression_results`, so its fields `%params`, `%bse`,
`%pvalues`, `%cov_params`, `%normalized_cov_params`, `%fittedvalues`, `%resid`,
`%ssr`, `%scale`, `%llf`, `%aic`, `%bic`, `%rsquared`, `%rsquared_adj`,
`%fvalue`, `%f_pvalue`, `%rank`, `%df_model`, `%df_resid`, `%status`, and
`%message` are available. Its inherited `%predict`, `%conf_int`, `%t_test`,
`%f_test`, `%wald_test` methods remain usable.

New GLS-specific fields:

- `%wresid(:)` — errors whitened by the supplied covariance shape;
- `%whitened_endog(:)`, `%whitened_exog(:,:)` — transformed data;
- `%logdet_sigma` — log determinant of supplied Sigma;
- `%sigma_kind` — `full`, `diagonal`, `scalar`, or `identity`.

The Gaussian *concentrated* log likelihood matches statsmodels:

```
  llf = -n/2 * (log(2*pi) + 1 + log(RSS/n)) - log|Sigma|/2
```

`centered_tss` and centered R-squared use the covariance-weighted intercept,
including when whitening transforms an original intercept column into a
nonconstant column.

Input validation: `%status=0` indicates success, 1 invalid input, 2 nonsymmetric
or non-positive-definite covariance, 3 regression solver failure. Missing-data
handling and direct GLS `cov_type` options beyond default nonrobust covariance
are not implemented. Full covariance is supplied, not estimated (so this is
GLS, not feasible GLS); GLSAR remains a separate estimator.

## Reference verification

`tools/generate_gls_reference.py` generates seeded Python statsmodels 0.14.6
reference data in `test/fixtures/gls_reference.dat`. There are **220 cases**:
55 each for full correlated covariance, positive diagonal covariance, scalar
covariance, and identity covariance. Cases include nonconstant or already-
constant design matrices, inserted intercepts, rank-deficient regressors,
AR-like and mixed covariance matrices, and widely varying marginal variances.

`test/test_gls.f90` compares coefficients, asymptotic inference, full coefficient
covariances, fitted values, original/whitened residuals, determinant, likelihood,
AIC/BIC, R-squared, model F statistics, and predictions. It independently
crosschecks diagonal GLS against WLS and identity GLS against OLS, and tests
invalid input rejection. **24,016 numerical comparisons** passed with largest
scaled discrepancy **3.736e-13**. `example/gls_example.f90` shows regression
with a correlated AR(1)-shaped covariance.

From the FPM project directory:

```
python tools/generate_gls_reference.py
python tools/verify_gls_gfortran.py --all
fpm test --target test_gls
fpm run --example gls_example
```

`--all` compiles all source modules and each test/example program and runs the
new GLS test/example. It does **not** execute every older test program. Native
Windows FPM execution was not available in this environment; the documented
checks use GNU Fortran with `-Werror=implicit-interface -fcheck=all`.

## Suggested next work

Continue adding distinct statsmodels estimation and test algorithms or missing
subpackages rather than refining infrastructure or adding more GP variants.
