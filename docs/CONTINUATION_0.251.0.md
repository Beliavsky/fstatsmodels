# Version 0.251.0: Elastic-net unconditional multinomial logistic regression

This checkpoint extends `statsmodels_mnlogit` with `mnlogit_fit_regularized`,
corresponding to `statsmodels.discrete.discrete_model.MNLogit.fit_regularized`
(statsmodels 0.14.6). The ordinary `mnlogit_fit` API is unchanged. The likelihood
and exact derivatives already implemented in v0.205.0 are reused with the
proximal Newton solver developed for conditional regression in v0.249.0.

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: mnlogit_fit_regularized, mnlogit_results
integer, parameter :: dp=real64
type(mnlogit_results) :: fit
! y(n) has contiguous integer labels 0,...,J-1; x(n,k) contains predictors.
fit=mnlogit_fit_regularized(y,x,alpha=0.05_dp,l1_wt=0.8_dp, &
    add_intercept=.true.,refit=.true.)
if (fit%status/=0) error stop fit%message
print *, fit%params, fit%regularization%penalized_params
print *, fit%regularization%selected, fit%regularization%kkt_inf_norm
print *, fit%predict(xnew)
```

Arguments in order: `y, x, alpha, l1_wt, alpha_vector, add_intercept,
start_params, refit, max_iter, max_cd_iter, tol`. Only `y` and `x` are required.
Defaults are alpha=0, l1_wt=1, no inserted intercept, zero starting coefficients,
no refit, 100 outer iterations, 3000 coordinate sweeps per outer iteration, and
1e-9 absolute KKT tolerance. All labels 0,...,J-1 must occur; 2<=J<=100. A
nonzero constant already present in the design suppresses intercept insertion.
The result stores coefficients as a (k,J-1) matrix with category zero as the
reference. The starting matrix must have this shape after any insertion.

## Objective and penalty convention

For beta flattened in Fortran column-major order, minimize

    -loglike(beta)/n + sum_i alpha_i * (l1_wt*abs(beta_i)
                                    + (1-l1_wt)*beta_i**2/2).

`l1_wt=1` is LASSO, `l1_wt=0` ridge, intermediate values elastic net. A scalar
`alpha` penalizes every coefficient, including an intercept. Alternatively,
`alpha_vector` specifies k*(J-1) nonnegative weights, first all coefficients
for category 1, then category 2, etc. Supplying both is an error. For three
classes and two predictors plus an inserted intercept, use e.g.

```fortran
fit=mnlogit_fit_regularized(y,x,add_intercept=.true.,l1_wt=1.0_dp, &
    alpha_vector=[0.0_dp,0.05_dp,0.05_dp,0.0_dp,0.05_dp,0.05_dp])
```

The zero weights leave the two intercepts unpenalized. For a pure-LASSO
comparison with Python `MNLogit.fit_regularized`, multiply the Fortran alpha
by n, since Python's discrete-model objective uses the *sum* log likelihood.
Ridge and mixed penalties are extensions beyond that Python method.

The solver uses coordinate descent in a quadratic proximal Newton subproblem,
soft thresholding, backtracking, and a full KKT check on the original objective.
Zero coefficients can re-enter the active set. Ridge and mixed penalties can
identify many rank-deficient or high-dimensional problems; no full-rank or n>d
precondition is imposed in the regularized interface. Pure LASSO may have
nonunique coefficients. Dense information matrices and coordinate sweeps limit
very large problems; this is not a sparse solver.

## Results and inference

`fit%regularization` (type `conditional_enet_result`, reused without renaming)
stores the flattened penalized and final estimates, the weights, objective,
penalty, raw penalized log likelihood, full KKT residual, iteration counts,
and the 1-based indices selected for the refit. All coefficients with no L1
penalty remain selected, even when exactly zero (including ridge and unpenalized
intercepts); other coefficients are selected if nonzero. The conditional-model
solver retains its historical selection convention by default.

With `refit=.true.`, the solver holds excluded coefficients at zero and solves
the unpenalized score equations for the selected coefficients. `fit%params` and
`fit%fittedvalues` then refer to the refit; `fit%regularization%penalized_params`
and `%objective` always describe the penalized estimate. The full covariance
matrix is zero-padded outside the selected block; excluded coefficients have
zero SE and NaN Wald statistics and p-values. Without a successful refit,
`cov_params`, `bse`, `zvalues`, and `pvalues` are unallocated. These standard
errors and Wald tests condition on the selected model; they are not valid
selection-adjusted inference.

A failed or singular refit returns status 4 and preserves the converged penalized
estimates, with `%regularization%converged` true and `%refitted` false. Prediction
remains available in this case. Status 1 denotes invalid input, status 2 an
iteration limit, and status 3 a failed numerical likelihood/line search. Inspect
status and the message; status 0 indicates solver convergence. As in ordinary
logit, complete or quasi-complete separation can make an unpenalized refit lack
a finite MLE; the numerical checks do not constitute a general separation test.

`df_resid=n-size(selected)`, `df_model` excludes selected constant coefficients,
and AIC/BIC use the selected parameter count. These are descriptive counts and
criteria, not effective degrees of freedom for shrinkage or post-selection
adjusted criteria. The likelihood-ratio statistic against the intercept-only
model and McFadden pseudo-R-squared are also descriptive; no ordinary chi-square
inference for penalized likelihood-ratio tests is implied.

## Tests and reproducibility

```text
fpm build
fpm test --target test_mnlogit_regularized
fpm run --example mnlogit_regularized_example
python tools/generate_mnlogit_regularized_reference.py
python tools/verify_mnlogit_regularized_gfortran.py --all --regressions --jobs 4
```

The generator uses independent softmax calculations and split-variable
constrained optimization with selected-score polishing and full KKT checks.
It cross-checks the likelihood, score and Hessian against statsmodels on all
48 datasets and compares 14 LASSO solutions directly with the Python fitter.
The fixture is retained, so Python is not required to execute the Fortran test.
The tests cover binary and 3-5-category cases, both intercept conventions,
per-coefficient and scalar penalties, ridge, LASSO, elastic net, unpenalized
MLE equivalence, duplicate columns, four cases with more coefficients than
observations, all-zero LASSO support, exactly zero unpenalized intercepts,
reordered observations, warm starts, refit covariance, and invalid inputs.
See `BUILD_VERIFICATION_0.251.0.md` for actual verification results.

Not implemented: automatic penalty selection, cross-validation, sparse designs,
selection-adjusted inference, or robust/clustered covariance for the refit.
