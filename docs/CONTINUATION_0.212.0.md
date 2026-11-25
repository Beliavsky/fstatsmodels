# v0.212.0 — Nonlinear least-squares regression

## New algorithm and scope

`src/nonlinear_ls.f90` independently implements nonlinear regression by
least squares, analogous to `statsmodels.miscmodels.nonlinls.NonlinearLS`.
The Fortran model is supplied by a **prediction callback**, in place of
subclassing a Python model and implementing `_predict`.

For observed `y_i` and predicted `f(x_i, theta)`, it minimizes

```
SSR(theta) = sum_i w_i * [y_i - f(x_i, theta)]**2,
```

with `w_i = 1` unless an optional **inverse-variance weight** is given.
The algorithm is damped Gauss-Newton / Levenberg–Marquardt with diagonal
scaling, adaptive damping and acceptance checks. The caller can provide a
Jacobian callback `d f / d theta`, or use five-point central finite
differences computed by the library. The latter option works with ordinary
real-valued prediction functions; complex-step compatibility is not required.

The Fortran implementation is independent and copies no Python code. It
needs only the existing SciFort Cholesky solver and Student-t survival
function. No external BLAS, LAPACK or Python runtime is required.

## Public API

```fortran
use statsmodels, only : nonlinear_ls_fit, nonlinear_ls_results

type(nonlinear_ls_results) :: fit
fit = nonlinear_ls_fit(y, x, decay, [1.0_dp, 0.5_dp, 0.0_dp], &
                       jac=decay_jac, tol=1.0e-9_dp)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%ssr
print *, fit%predict(new_x, decay)
```

`decay(x,params,prediction)` is a user-defined subroutine with arguments
`real(dp), intent(in) :: x(:,:), params(:)` and
`real(dp), intent(out) :: prediction(:)`. The optional analytic Jacobian
subroutine `decay_jac(x,params,jac)` returns `(n,p)` derivatives.

```fortran
fit = nonlinear_ls_fit(y, x, prediction, initial_params, &
    weights=precision_weights, max_iter=300, tol=1.0e-9_dp)
```

`weights` are **positive inverse-variance precision weights**, not
standard deviations. Optional `jac`, `weights`, `max_iter`, and `tol` may be
omitted; the starting parameter vector is required. No intercept is added,
because the supplied nonlinear model defines its own parameters.

`fit` provides `params`, `cov_params`, `bse`, `tvalues`, `pvalues`,
`jacobian`, `fittedvalues`, `resid_response`, `ssr`, `scale`, `llf`, `aic`,
`bic`, `iterations`, `gradient_inf_norm`, and `predict`.
Status `0` indicates fitted parameters and covariance available; `1`
invalid input, `2` nonconvergence, and `3` unavailable final covariance.

The parameter covariance is `(SSR/(n-p)) * (J' W J)^(-1)` evaluated at
the final estimate, matching the conventional local-linearization
approximation. `tvalues` and `pvalues` use residual degrees of freedom
`n-p`. The concentrated Gaussian log likelihood, AIC and BIC include a
fitted common variance parameter; because these are nonlinear least-squares
statistics, results should not be conflated with the exact finite-sample
distribution for arbitrary nonlinear models.

## Reference comparisons and known Python limitation

`tools/generate_nonlinear_ls_reference.py` generates **48 deterministic
reference cases** for four distinct nonlinear mean functions:

1. Three-parameter exponential decay.
2. Three-parameter logistic growth.
3. Michaelis–Menten saturation with an offset.
4. A two-covariate exponential-plus-linear model.

The fixtures compare Fortran fits, covariance matrices, standard errors,
predictions, residuals, SSR, scale, likelihood and information criteria to
independent SciPy `least_squares` optimization and analytic Jacobian
calculations. Both analytical and finite-difference Jacobians and
heteroskedastic precision weighting are tested. Unweighted fitted
coefficients are also cross-checked against the `NonlinearLS` optimizer
from the installed Python statsmodels 0.14.6.

**Compatibility qualification:** the historical statsmodels 0.14.6
`NonlinearLS.fit` references `RegressionResults` through an import path
that is no longer valid; the reference generator uses an import shim only
for comparing its optimizer parameters. Its prediction method and weighted
results have additional historical limitations, so SciPy independently
supplies the statistical reference results. The Fortran precision-weight
convention differs from the Python class's `sigma` convention, and the
weights are used consistently for fitting and covariance in Fortran.

The focused Fortran test passed **9,432 scalar comparisons** over **48
cases**, with maximum scaled discrepancy **8.1823e-9**. Invalid input
cases cover negative or mismatched precision weights, invalid iteration
limits and tolerance, insufficient observations, and nonfinite response.

Run:

```bash
python tools/generate_nonlinear_ls_reference.py
python tools/verify_nonlinear_ls_gfortran.py --all
fpm build
fpm test --target test_nonlinear_ls
fpm run --example nonlinear_ls_example
```

## Limits and next development

This implements unconstrained nonlinear least squares with full-rank
Jacobian-based covariance, not parameter bounds, multistart global search,
correlated observations, robust M-estimators, or nonlinear constraints.
Rank-deficient final designs are reported rather than silently using
an unidentified covariance matrix. Finite-difference derivatives require
model functions to be defined in a small neighborhood of the fitted
parameter values.

For the next release, prioritize another distinct statsmodels algorithm,
not optimizer embellishments for the new nonlinear regression module.
