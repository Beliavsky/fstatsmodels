# v0.260.0: Square-root LASSO

Added `sqrt_lasso_fit` and `sqrt_lasso_results` as public interfaces for
`statsmodels.regression.linear_model.OLS.fit_regularized(method='sqrt_lasso')`.
The previous recommendation to extend quantile-regression bandwidths was
already implemented in `src/quantile.f90` (Hall–Sheather, Bofinger and
Chamberlain; Epanechnikov, biweight, Gaussian, cosine and Parzen; robust and
IID covariance). The existing quantile regression is unchanged.

```fortran
use statsmodels, only: sqrt_lasso_fit, sqrt_lasso_results
type(sqrt_lasso_results) :: fit
fit = sqrt_lasso_fit(y, x, alpha=2.0_dp, add_intercept=.true., refit=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%penalized_params
print *, fit%selected, fit%duality_gap
```

## Objective and method

Minimize

    ||y-X beta||_2/sqrt(n) + sum_j alpha_j*abs(beta_j)/n.

This matches the upstream scalar-penalty objective (Belloni, Chernozhukov
and Wang's square-root LASSO). The square-root loss permits penalty
calibration without knowing the residual noise scale. Unlike the upstream
CVXOPT SOCP implementation, this routine uses alternating direction method
of multipliers (ADMM) with an explicit second-order-cone norm proximal
operator and a weighted L1 proximal operator. No external solver is needed.

The response is scaled by its maximum absolute value (one if identically
zero). Columns are scaled by their root-mean-square magnitudes (one if
identically zero). The internal objective is divided by the response scale;
penalties are transformed consistently with column scaling. With the
resulting scaled design A and response c, let r and z be auxiliary variables
satisfying A*b+r=c and b=z. The b update uses a Cholesky factorization of
I+A^T*A, or I+A*A^T with the Woodbury identity for wide designs. The remaining
updates use Euclidean-norm shrinkage and scalar soft thresholding. The
factorization is computed once; both split constraints use the same ADMM
penalty, which is adaptively balanced every 25 iterations. Over-relaxation
uses factor 1.6. Exact-zero residuals are supported without differentiating
or dividing by the residual norm.

A dual candidate is projected away from the unpenalized column space using
pivoted reorthogonalized Gram-Schmidt, then scaled to satisfy the dual ball
and box constraints. In original units, a dual vector d has

    ||d||_2 <= 1/sqrt(n),   abs(X^T*d) <= alpha/n.

The dual objective is y^T*d. The primal objective minus this lower bound
certifies approximate global optimality (to numerical tolerances). Convergence
requires scaled primal and dual ADMM residuals, dual feasibility, and absolute
primal-dual gap within 10*tol*(1+scaled objective). The optimizer is convex but
coefficients need not be unique for redundant or underdetermined designs.
Unpenalized directions may also have nonunique solutions. This implementation
does not promise minimum-norm coefficients when the minimizer is nonunique.

## Arguments and results

- `alpha` defaults to 1 (explicit `alpha=0` requests an unpenalized fit).
  `alpha_vector` is an alternative with one nonnegative entry per final
  design column, including any inserted intercept. Unlike the upstream
  scalar argument, it permits different penalties and unpenalized columns.
  The scalar penalty includes the intercept. To leave an inserted intercept
  unpenalized, pass e.g. `alpha_vector=[0.0_dp,2.0_dp,2.0_dp]`.
- `add_intercept` defaults to false. `add_constant` follows the existing
  regression convention of not inserting a duplicate nonzero constant.
- `max_iter` defaults to 20000; `tol` defaults to 1e-9 (allowed range
  [1e-13, 0.01]); `rho` is the initial ADMM penalty (default one, allowed
  range [1e-6, 1e6]). `start_params` is an optional original-scale vector.
- `zero_tol` defaults to 1e-8, measured in original coefficient units. It
  controls which penalized coefficients are selected for refitting; all
  unpenalized columns are eligible, even if their coefficients are zero.
  `refit=.true.` runs ordinary least squares on selected columns, holding
  excluded coefficients at zero. The all-zero selected model is supported.
  A singular refit or one with no residual degrees of freedom is rejected;
  the penalized estimates are retained.
- `params`, `fittedvalues`, `resid` and `rmse` describe the returned fit.
  `penalized_params`, `objective`, `penalty`, `penalized_rmse`, `dual`,
  `dual_objective` and `duality_gap` always describe the penalized fit, in
  original units (even after refitting). `primal_residual`, `dual_residual`
  describe scaled ADMM residuals. `selected` contains one-based coefficient
  indices; `predict(x)` accepts either the full design or the original
  predictors when the fitter inserted an intercept.
- `cov_params`, `bse` and `df_resid` refer to successful unpenalized refits;
  dropped coefficients have zero covariance. Covariance and standard errors
  are absent and `df_resid=-1` for penalized-only fits. Refitted covariance is
  conventional OLS covariance conditional on selection, not selection-adjusted
  inference.
- Status 0: converged (and refit succeeded if requested); 1: invalid input;
  2: iteration limit (approximate coefficients available, not certified);
  3: linear solve/factorization failure; 4: failed refit (converged penalized
  estimates preserved). Check `status` before using the result.

The input design must be finite with n>=2 and at least one supplied column.
Nonzero response and column maximum magnitudes must lie in [1e-60,1e60].
Penalties and starting coefficients are bounded by 1e60, and scaled starting
coefficients by 1e8. The solver is dense, with O(n*p+min(n,p)^2) storage;
there is additional temporary storage for the unpenalized column projection.
Extreme collinearity and very small penalties can increase iteration counts.
Automatic penalty selection, observation weights, sparse optimization and
selection-adjusted inference are not implemented. No new Fortran dependency.

## Build and test

```text
fpm build
fpm test --target test_sqrt_lasso
fpm run --example sqrt_lasso_example
python tools/verify_sqrt_lasso_gfortran.py --all --regressions --jobs 4
```

Reference generation: `python tools/generate_sqrt_lasso_reference.py` uses
SciPy constrained optimization with active-set equation polishing for
noninterpolating solutions, linear programming for exact interpolation,
independent primal-dual certificates for all 48 cases, and statsmodels OLS
for selected-model refits. It optionally compares with the upstream
square-root LASSO when CVXOPT is available. CVXOPT is absent from the
verification environment, so no direct upstream penalized fits were run.
See `docs/BUILD_VERIFICATION_0.260.0.md`.
