# Continuation v0.270.0: Observation-weighted GEE

The existing `statsmodels_gee` module now implements observation-weighted
Gaussian (identity link), Bernoulli (logit link) and Poisson (log link) GEE
with independence or exchangeable working dependence. This extends the
`weights` functionality of `statsmodels.genmod.generalized_estimating_equations.GEE`.
The implementation is independently written using the existing Fortran GEE
infrastructure. No external numerical libraries are required.

## API

```fortran
use statsmodels, only: gee_fit, gee_weighted_fit, gee_results
! x includes an intercept if desired. w is positive and has length size(y).
fit = gee_fit(y, x, groups, family='poisson', cov_struct='exchangeable', &
    weights=w, cov_type='bias_reduced')
! Equivalent standalone interface:
fit = gee_weighted_fit(y, x, groups, w, family='poisson', &
    cov_struct='exchangeable', cov_type='bias_reduced')
! Upstream right-weighted estimating equation, with corrected sandwich:
fit = gee_weighted_fit(y, x, groups, w, family='poisson', &
    cov_struct='exchangeable', weight_mode='right')
```

`gee_fit` adds optional `weights`, `weight_mode`, and `fixed_rho` arguments
at the end of the previous argument list. When weights are omitted, the
original implementation is used unchanged. The two additional weighting
options require `weights`. The standalone routine takes required weights
as its fourth argument, followed by the same optional family, correlation,
offset, iteration, tolerance, covariance and weighting settings.

- `weights`: finite, strictly positive real weights (zero weights are
  rejected, not interpreted as excluded observations).
- `weight_mode='precision'` (default) or `'right'` (upstream score convention).
- `fixed_rho`: optional fixed exchangeable correlation. Otherwise the
  association is estimated; independence always has correlation zero.
- `cov_type='robust'` (default), `'naive'` or `'bias_reduced'` for the
  precision mode and independence. Right-weighted exchangeable fits support
  robust covariance only; naive covariance is returned as NaN and requesting
  naive or bias-reduced inference is rejected.
- `offset`: fixed link-scale offsets in original observation order.
- `max_iter`: default 200 updates per fitting phase; `tol`: default 1e-9.

The result retains the original `gee_results` interface: `params`,
`fittedvalues`, `bse`, `zvalues`, `pvalues`, `dep_params`, `scale`,
`cov_robust`, `cov_naive`, `cov_robust_bc`, `bias_reduced_available`,
`iterations`, `status`, `message`, and `predict`. Added metadata are
`weighted`, `weight_mode`, and `weight_sum`. `score_inf_norm` reports the
final score in the internally scaled coefficient coordinates and weights
normalized to mean one. `status=0` means the estimating equations converged;
check `bias_reduced_available` separately if requesting bias-reduced inference.

## Estimating equations and weighting conventions

Write D for the derivative of the mean, A for the diagonal variance function,
z = A^(-1/2)(y-mu), J = A^(-1/2)D, R for the working correlation, and W for
positive diagonal observation weights. The default symmetric working precision
uses M = W^(1/2) R^(-1) W^(1/2), with score J^T M z and sensitivity J^T M J.
The alternative right-weighted mode uses M = R^(-1) W, as in statsmodels.
Both modes are identical under independence or when weights are constant
within each cluster, but generally differ otherwise. Right-weighted
sensitivity need not be symmetric or positive definite. The sandwich uses
B^(-1) (sum_g s_g s_g^T) B^(-T), including the transpose required in that
case. The upstream 0.14.6 implementation instead uses B^(-1) on both sides.

For precision weighting the naive covariance uses the inverse raw-weight
sensitivity multiplied by dispersion, following the existing statsmodels
scale convention: the Gaussian Pearson scale is
`sum(w*z**2)/sum(w) * n/(n-p)`; binomial and Poisson scale is one.
Multiplying every weight by a common constant does not change the fit,
correlation, robust or bias-reduced covariance, but rescales naive covariance
by the reciprocal constant. Consequently users should supply appropriately
calibrated precision weights when using model-based inference. This is not a
survey-design variance estimator or a frequency replication procedure.

The Mancl-DeRouen covariance uses the previously implemented coefficient-space
cluster deletion correction `(B-B_g)^(-1) s_g` for the symmetric precision
case. Singular leave-cluster-out sensitivities suppress bias-reduced inference.
At least two independent clusters are required for robust or bias-reduced
inference; a one-cluster naive fit returns NaN for robust covariance.

## Weighted association moments

The exchangeable association is estimated from Pearson residuals, using
observation weights for the scale and geometric pair weights
`a_ij = sqrt(w_i*w_j)`. For P unweighted within-cluster pairs,

```
phi_P = sum(w*z**2)/sum(w) * n/(n-p)
rho_raw = sum_pairs(a_ij*z_i*z_j)/sum_pairs(a_ij) / phi_P / (1-p/P)
```

The pair correction follows the unweighted estimator when weights are all one.
This extends the cluster-constant weighted pair convention without depending
on the input order. In statsmodels 0.14.6 `Exchangeable.update` accesses
`model.weights[i]` using a cluster index, not the weights belonging to that
cluster. The Fortran estimator deliberately does not reproduce that bug.
The association estimator above is used in both weighting modes; `fixed_rho`
can isolate the mean equations from the differing association estimators.
Unsupported pair counts or effectively zero Pearson scale use independence.
Correlation is clipped within positive-definite bounds for the largest
observed cluster; invalid fixed correlations are rejected.

## Computation and limits

The fit starts with weighted independence, then updates the mean and working
correlation. Groups are sorted once and design columns scaled internally.
For the exchangeable inverse, the mean direction and centered directions are
accumulated separately using online centered cross-products. This avoids
cancellation near rho=1. Weighted residual pair sums are accumulated in one
pass per cluster. Memory does not include any cluster-sized square matrices;
for fixed predictor count, iteration cost is linear in n after sorting.
Rank-deficient sensitivities, invalid input and failure to converge are
reported. The pre-existing mean-link numerical bounds are retained. Responses,
design and offsets are bounded in absolute magnitude by 1e60; weights must
lie in [1e-60,1e60], and nonzero design columns must have maximum absolute
magnitude at least 1e-60. These bounds are not guarantees that extreme or
ill-conditioned inputs can be estimated.

Weighted AR(1), nested, unstructured and stationary GEE, categorical and
constrained weighted GEE, regularized weighted GEE and weighted QIC/score tests
remain unimplemented. The existing type-bound QIC and score-test routines
explicitly reject weighted results rather than silently applying an unweighted
formula. Weighted exchangeable right-mode naive and bias-reduced inference
are deliberately unsupported.

## Verification

`tools/generate_gee_weighted_reference.py` generates 54 independent dense
reference datasets spanning all three families, heterogeneous weights, group
constant weights, estimated and fixed positive/negative correlations, and both
weighting modes. It also checks the upstream fit starting from zero with the
working association held fixed, thereby avoiding the upstream association bug:
45 coefficient comparisons and 27 comparisons of both naive and robust
covariance matrices.

```
fpm test --target test_gee_weighted
fpm run --example gee_weighted_example
python tools/verify_gee_weighted_gfortran.py --all --regressions --jobs 4
```

The Fortran suite also tests row-order invariance, weight-unit invariance,
unit-weight equivalence, invalid inputs, post-estimation guards, single-cluster
inference, and two 30,000-row clusters including rho=0.999999.
See `docs/BUILD_VERIFICATION_0.270.0.md` for the actual build record.
