# Version 0.249.0: Elastic-net conditional regression

Adds the `fit_regularized` functionality of the statsmodels conditional
logistic and Poisson models and extends it to the exact conditional
multinomial logistic model. All three use the existing analytical
conditional likelihood, score and observed-information calculations.

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: conditional_logit_fit_regularized, &
    conditional_poisson_fit_regularized, conditional_mnlogit_fit_regularized, &
    conditional_results, conditional_mnlogit_results
integer, parameter :: dp=real64
! Supply y, x and integer groups; x must not contain a group intercept.
type(conditional_results) :: fit
fit = conditional_logit_fit_regularized(y, x, groups, &
    alpha=0.05_dp, l1_wt=0.8_dp, refit=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params
print *, fit%regularization%penalized_params
print *, fit%regularization%selected
print *, fit%regularization%kkt_inf_norm
```

`conditional_poisson_fit_regularized` has the same arguments as the binary
logit function. Both accept integer responses `y`, a real predictor matrix
`x(n,p)` and arbitrary integer group labels `groups(n)`. Logistic responses
must be 0 or 1, Poisson responses nonnegative integers. Both accept a
known linear-predictor `offset(n)`. Multinomial responses must use all
integer categories from 0 to K-1 (2 <= K <= 12), with category 0 the
reference; that model does not accept offsets. The three functions all
accept the following optional arguments:

* `alpha`: scalar nonnegative penalty, default zero.
* `alpha_vector`: nonnegative per-coefficient penalties; mutually exclusive
  with `alpha`.
* `l1_wt`: L1 fraction, default 1 (LASSO), 0 for ridge, between 0 and 1
  for a mixed elastic net.
* `start_params`: optional coefficient vector, default all zero.
* `refit`: default false; when true, re-estimate the selected coefficients
  without penalty, fixing all unselected coefficients at exactly zero.
* `max_iter`: maximum outer iterations, default 100.
* `max_cd_iter`: maximum inner coordinate sweeps per iteration, default 3000.
* `tol`: absolute KKT tolerance in normalized objective units, default 1e-9.

The result types are backward-compatible extensions of `conditional_results`
and `conditional_mnlogit_results`. The `regularization` component has type
`conditional_enet_result`, exported from `statsmodels`. Existing unpenalized
fit calls and their outputs are unchanged. Ordinary and regularized multinomial
fits return `params(p,K-1)` with columns for categories 1,...,K-1; the flat
vectors `start_params`, `alpha_vector`, `regularization%params`,
`regularization%penalized_params`, and selected indices use Fortran's
category-major ordering (all p slopes of category 1, then all p slopes of
category 2, etc.). In Python statsmodels, the flat vector is predictor-major;
use `params.reshape((p,K-1)).ravel(order='F')` to convert.

## Objective and solver

Minimize

```
-ll(beta)/n_used + sum_j alpha_j *
    (l1_wt*abs(beta_j) + (1-l1_wt)*beta_j**2/2)
```

where `n_used` counts observations in groups with nonconstant outcomes,
matching the normalization in statsmodels 0.14.6. Homogeneous groups are
filtered as in the existing Fortran likelihoods (including positive constant
Poisson groups). In multinomial logit, the permutation-multiplicity constant
in the likelihood includes homogeneous groups to preserve the statsmodels
reported likelihood convention. It has no effect on the score or optimizer.

The shared solver in `src/conditional_enet.f90` builds a quadratic approximation
using the exact conditional information matrix, adds the ridge curvature and a
tiny diagonal stabilization to that local approximation, and minimizes the
quadratic-plus-L1 problem by cyclic coordinate descent and soft thresholding.
A line search on the original penalized objective accepts the step; a
proximal-gradient direction is available as a fallback. It checks every
coordinate's Karush-Kuhn-Tucker residual before reporting convergence. Unlike
statsmodels' generic elastic-net optimizer, it never permanently discards
zero coordinates, so they can re-enter the selected set.

The same solver supports selected-model refits by fixing all coordinates
outside the selected set and removing both penalties. A Cholesky inversion
of the information for the selected coefficients supplies ordinary model-based
covariance. For an empty selection, the refit is the zero-coefficient model.
If a refit fails or its information is singular, the penalized estimate is
retained with status 4 and no covariance. Covariance, bse, zvalues and pvalues
are allocated only after a successful requested refit; p-values for excluded
coefficients are NaN. These are conventional unpenalized, selected-model
standard errors, **not** valid post-selection inference in general.

`regularization%objective`, `%penalty`, `%penalized_llf` and `%kkt_inf_norm`
refer to the penalized solution even when a subsequent refit succeeds;
`%params`, `%llf`, and the parent result's fitted values/probabilities refer
to the final returned coefficients. The `%selected` vector contains 1-based
indices of nonzero penalized coefficients. `%score_norm` is the raw score
norm at the returned penalized solution or the maximum score on the selected
coordinates for a refit. `%iterations`, `%inner_sweeps`, and `%refit_iterations`
provide diagnostics. Status 0 means success, 1 invalid inputs, 2 iteration
limit, 3 numerical likelihood/line-search or prediction failure, and 4 failed
selected-model refit. A refit failure may still have `%converged=.true.` for
the penalized solution. Check status before using results.

## Compatibility and limitations

The usual conditional fits require identifiable within-group slopes. A
positive ridge component can regularize otherwise rank-deficient designs and
allows more coefficients than observations, although a requested unpenalized
refit can fail. Do not include an intercept in the design. The user chooses
penalties and scaling; automatic standardization, penalty paths, and
cross-validation are not included. The solver works with a dense information
matrix and the existing conditional-logit and multinomial dynamic-programming
limits. It is not intended for very large coefficient/state spaces. Extreme
predictor scaling and separated or nearly separated unpenalized refits may
still cause numerical failure or unreliable inference.

Statsmodels 0.14.6's `ConditionalMNLogit.fit_regularized` forwards to a generic
one-coordinate routine that expects only p coefficients and a scalar offset;
it cannot handle the p*(K-1) vector and does not support this multinomial
penalized fit. The Fortran implementation optimizes the actual multinomial
conditional likelihood for all coefficients simultaneously. The generator
compares the underlying Python likelihood and analytical score, and uses an
independent enumeration/positive-negative split optimizer for the penalized
fit. All 48 datasets also match the upstream likelihood and score functions;
24 binary/Poisson cases match their upstream `fit_regularized` fits directly.

## Build and test

```
fpm build
fpm test --target test_conditional_regularized
fpm run --example conditional_regularized_example
```

Or, with GNU Fortran:

```
python tools/verify_conditional_regularized_gfortran.py --all --regressions --jobs 4
```

To regenerate the reference fixtures:

```
python tools/generate_conditional_regularized_reference.py
```

See `docs/BUILD_VERIFICATION_0.249.0.md` for the tested build and limitations.
