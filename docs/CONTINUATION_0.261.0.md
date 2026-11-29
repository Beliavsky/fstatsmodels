# v0.261.0: Elastic-net regularized quantile regression

Added `quantreg_fit_regularized` and `quantreg_regularized_results` as public
interfaces. This is an extension of the quantile regression estimator in
`statsmodels.regression.quantile_regression.QuantReg`, not a translation of a
statsmodels regularized method. The existing `quantreg_fit` (IRLS, bandwidths,
kernels and asymptotic inference) remains unchanged.

```fortran
use statsmodels, only: quantreg_fit_regularized, quantreg_regularized_results
type(quantreg_regularized_results) :: fit
fit = quantreg_fit_regularized(y,x,q=0.75_dp,l1_wt=0.8_dp, &
    alpha_vector=[0.0_dp,0.05_dp,0.05_dp],add_intercept=.true.,refit=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%penalized_params
print *, fit%selected, fit%duality_gap
```

## Objective and algorithm

For q strictly between zero and one, minimize

    mean(rho_q(y-X beta))
        + sum_j alpha_j * (l1_wt*abs(beta_j) + (1-l1_wt)*beta_j**2/2)

where rho_q(r) = q*r for r>=0 and (q-1)*r otherwise. The penalty is not
further divided by n. The L1-only case uses the same mean-loss normalization
as scikit-learn's QuantileRegressor. Ridge corresponds to l1_wt=0 and the
mixed elastic net to 0<l1_wt<1. Unlike iteratively reweighted least squares,
this solver directly minimizes the nonsmooth check loss and supports exact
interpolation and underdetermined systems.

The solver adapts the square-root LASSO ADMM infrastructure in v0.260.0.
Scale y by its maximum absolute magnitude s (one if identically zero),
scale each nonzero design column by its root-mean-square magnitude h_j
(one if the column is identically zero), then use A=X/(h*sqrt(n)),
c=y/(s*sqrt(n)), b=beta*h/s. The scaled objective is the original objective
divided by s, with residual loss coefficients q/sqrt(n) and (q-1)/sqrt(n),
L1 coefficients alpha*l1_wt/h and ridge coefficients
alpha*(1-l1_wt)*s/h**2. Split constraints A*b+r=c and b=z give a Cholesky
solve in I+A^T*A, or a Woodbury solve with I+A*A^T for wide designs.
The residual proximal operator is asymmetric soft thresholding; the coefficient
proximal operator is elastic-net soft thresholding followed by ridge shrinkage.
Both constraints use over-relaxation 1.6. The common penalty rho is adaptively
balanced every 25 iterations for the first 499 iterations, then frozen to
avoid persistent cycles from residual balancing near nondifferentiable faces.

A dual vector d in original units must satisfy

    (q-1)/n <= d_i <= q/n
    abs((X^T d)_j) <= L1_j when L2_j=0,

where L1_j=alpha_j*l1_wt and L2_j=alpha_j*(1-l1_wt).
The dual objective is

    y^T*d - sum_{j:L2_j>0} max(abs((X^T*d)_j)-L1_j,0)**2/(2*L2_j).

The scaled ADMM dual is projected out of the unpenalized column space with
pivoted reorthogonalized Gram-Schmidt, then rescaled to satisfy the box
constraints. Convergence requires the scaled primal and dual ADMM residuals
and dual feasibility to meet the tolerance checks, and the absolute
scaled primal-dual gap to be at most 2*tol*(1+scaled objective).
For fully unpenalized full-column-rank problems with at most 128 columns,
starting at iteration 500 the solver also periodically attempts a vertex
polish: select independent rows with the smallest absolute residuals, solve
the active equations by QR, and solve the dual equations for the same face.
Only a candidate passing both primal and dual feasibility and the same gap
criterion is accepted. This is particularly useful for selected-model refits.
`polished` flags this alternative convergence route; ADMM residual diagnostics
then describe the last ADMM iterate, not the polished point.
These are numerical certificates, not exact arithmetic. The convex problem
may have nonunique coefficients (and sometimes nonunique fitted values),
especially for L1-only or unpenalized designs. No minimum-norm solution is
promised. Nearly unidentified problems may converge slowly.

## Arguments and results

- `q` defaults to 0.5. `l1_wt` defaults to 1 (LASSO). `alpha` defaults to
  0.1; explicitly use zero for unpenalized exact check-loss optimization.
  `alpha_vector` alternatively supplies one nonnegative weight per final design
  column, including any automatically inserted intercept. Scalar alpha
  penalizes every column, including the intercept. Specify a zero weight
  to leave an intercept or other predictor unpenalized.
- `add_intercept` defaults to false and follows the existing `add_constant`
  convention of not inserting a duplicate nonzero constant. `start_params`
  supplies optional starting coefficients in original units.
- `max_iter` defaults to 50000; `tol` defaults to 1e-9 (allowed range
  [1e-13,0.01]); initial `rho` defaults to 1 (range [1e-6,1e6]).
  `zero_tol` is the absolute original-scale coefficient threshold used for
  support selection, default 1e-8. Unpenalized columns always remain eligible.
- `refit=.true.` solves the unpenalized quantile problem on selected columns
  using the same ADMM solver, including an all-zero model if no columns
  remain. If refitting fails, the penalized fit is retained. Refits may
  have nonunique coefficients, including underdetermined designs.
- `params`, `fittedvalues`, `resid`, and `check_loss` describe the returned fit;
  `check_loss` is mean (not total) pinball loss. `penalized_params`, `penalty`,
  `penalized_check_loss`, `objective`, `dual`, `dual_objective`, and
  `duality_gap` describe the penalized fit, even after refitting. The objective,
  penalty and duality gap are in original objective units; `primal_residual`
  and `dual_residual` are scaled ADMM residuals. `iterations` counts penalized
  fit iterations only. `selected` uses one-based indices; `predict(x)` accepts
  the full design or the original predictors if an intercept was inserted.
- Status 0: converged (and refitted successfully if requested); 1: invalid
  input; 2: iteration cap (approximate estimates available, not certified);
  3: linear solve/factorization failure; 4: selected-model refit failed
  (converged penalized estimates available). Check `status` before use.

Inputs must be finite, n>=2, and at least one supplied column. Nonzero
response and column maximum magnitudes must be in [1e-60,1e60]. Penalties
and starting coefficients must not exceed 1e60 in absolute magnitude;
scaled starting coefficients must not exceed 1e8. Numerical tolerances are
in scaled units; very small coefficients or near-boundary quantiles may
require tighter tolerances. The dense solver uses O(n*p+min(n,p)^2) memory,
including the temporary unpenalized-column basis. Sparse designs, observation
weights, simultaneous noncrossing quantiles, automatic penalty selection,
and coefficient covariance/inference are not implemented. In particular no
standard errors are reported after selection, even after an unpenalized refit.
Use ordinary `quantreg_fit` for its existing asymptotic inference where
appropriate; this is not selection-adjusted inference.

## Build and verification

```
fpm build
fpm test --target test_quantile_regularized
fpm run --example quantile_regularized_example
python tools/verify_quantile_regularized_gfortran.py --all --regressions --jobs 4
```

Reference generator `tools/generate_quantile_regularized_reference.py`
uses SciPy HiGHS linear programming for L1 and unpenalized fits, and SLSQP
with active-face polishing for ridge/elastic-net fits, with independent
linear-programming dual certificates for all 54 problems. Six scalar-L1
fits were additionally compared with scikit-learn QuantileRegressor. No
new Fortran dependency; Python reference generation requires NumPy, SciPy,
scikit-learn and threadpoolctl. See `docs/BUILD_VERIFICATION_0.261.0.md`.
