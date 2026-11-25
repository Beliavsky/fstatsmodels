# v0.226.0 — Feasible generalized least squares with estimated heteroskedasticity

## New algorithm: `statsmodels.regression.feasible_gls.GLSHet`

The new independent Fortran module `src/feasible_gls.f90` translates the
iterative, **variance-model-based feasible GLS** algorithm in Python
statsmodels. This is different from the previously implemented `gls_fit`
(supplied covariance), `glsar_fit` (autoregressive disturbances), and `sur_fit`
(cross-equation covariance). It estimates observation-specific error variances
from a separate regression using a design matrix `Z`.

The default is three WLS passes. At each pass, fit a mean regression `y ~ X`
using the current positive inverse-variance weights. Except after the final
pass, fit OLS of `link(residual**2) ~ Z`, predict the variances, compute
inverse-variance weights, normalize by their maximum and clip normalized
weights below `1e-14` to that floor. The supported variance links are:

- `identity`: `var_i = Z_i gamma` (the default, as in Python GLSHet).
- `log`: `var_i = exp(Z_i gamma)` (positive for finite linear predictors).

The Fortran implementation rejects predicted nonpositive, nonfinite or
reciprocally overflowing variances instead of passing them to WLS. For an
identity link with an unsuitable auxiliary model, this can be a meaningful
failure; use the log link or adjust the variance-model regressors. The model's
weights are estimated from the same data, so standard WLS covariance
estimates assume the variance model is adequate; see the original experimental
statsmodels model's caution about misspecification.

## Fortran example

```fortran
use statsmodels, only : feasible_gls_fit, feasible_gls_results
type(feasible_gls_results) :: fit
! y(n), x(n,p), z(n,q), all real(real64). Provide intercept columns explicitly.
fit = feasible_gls_fit(y, x, z, variance_link='log', max_iter=4)
if (fit%status /= 0) error stop 'Feasible GLS failed'
print *, fit%mean_model%params, fit%mean_model%bse
print *, fit%variance_model%params
```

`fit%mean_model` and `fit%variance_model` contain existing
`regression_results` objects. `fit%mean_param_history` has shape
`(p,max_iter)` and `fit%variance_param_history` has shape `(q,max_iter-1)`,
including any automatically inserted intercepts. `fit%weights` are the
actual final WLS weights; `fit%fitted_variance` is the last auxiliary model's
variance prediction (not necessarily the inverse of normalized weights).
The methods `fit%predict(x_new)` and `fit%predict_variance(z_new)` accept
new regression rows. Variance prediction requires `max_iter >= 2`.

Inputs: `y(:)`, `x(:,:)`, `z(:,:)`; optional `max_iter` (default 3),
`variance_link` (`identity` or `log`), `weights(:)` (initial positive
precision weights), `add_intercept` and `add_variance_intercept` (both false
by default). With `max_iter=1`, the result is the initial WLS regression
and no variance model is fitted. Rank-deficient regressions or invalid inputs
return nonzero `status` and a descriptive `message`.

The alias `gls_het_fit` is also public. Use `fpm run --example feasible_gls_example`
for a standalone complete example.

## Numerical verification

The reproducible Python generator
`tools/generate_feasible_gls_reference.py` produces 48 datasets against
Python statsmodels 0.14.6: four intercept patterns, both variance links,
three iteration counts (1, 2 and 4), and default or supplied initial weights.
These include all mean and variance coefficients over iterations, coefficient
covariances, standard errors, residuals, fitted values, final weights,
variance predictions, likelihoods and regression statistics.

```bash
python tools/generate_feasible_gls_reference.py
python tools/verify_feasible_gls_gfortran.py --all --jobs 6
fpm build
fpm test --target test_feasible_gls
fpm run --example feasible_gls_example
```

All 12,080 scalar numerical checks passed, with the maximum scaled discrepancy
`1.5758e-13`. The full GNU Fortran library (182 units) and all 477 test and
example source files compiled, and ten historical runtime suites passed. See
`docs/BUILD_VERIFICATION_0.226.0.md`. Native Windows FPM execution and the
entire historical runtime suite are not verified.

## Attribution and license

The algorithm and tests follow `GLSHet` in Python statsmodels,
`statsmodels.regression.feasible_gls` (the Python source identifies Josef
Perktold and a BSD-3-Clause license). The Fortran implementation is newly
written and independently integrated under this project's MIT license; no
Python source code or external library is copied into the Fortran module.
