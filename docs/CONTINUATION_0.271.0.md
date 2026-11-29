# Continuation v0.271.0: Precision-weighted structured GEE

All six ordinary GEE working correlation structures now support positive
observation precision weights. This extends the `weights` functionality in
statsmodels' GEE to the existing Fortran grid AR(1), nested, unstructured and
stationary solvers. The new implementation is independently written, based on
the working precision convention introduced in v0.270.0. It has no new
external numerical dependencies.

## API

The four existing functions each add an optional final `weights(:)` argument.
The design includes an intercept if one is required. The weights are finite,
strictly positive, in original observation order, and must have the same
length as `y`.

```fortran
use statsmodels, only: gee_ar1_fit, gee_nested_fit, gee_unstructured_fit, &
    gee_stationary_fit
! Each function returns its existing result type.
a = gee_ar1_fit(y,x,groups,weights=w,family='gaussian')
b = gee_nested_fit(y,x,groups,dep_data,weights=w,family='poisson')
c = gee_unstructured_fit(y,x,groups,time,weights=w,family='binomial')
d = gee_stationary_fit(y,x,groups,time,weights=w,max_lag=3, &
    cov_type='bias_reduced')
```

The inherited `weighted`, `weight_mode='precision'` and `weight_sum` metadata
identify the weighting convention. Omitting weights retains the unweighted
interface. All three covariance selections (`robust`, `naive`, `bias_reduced`)
are supported; `robust` remains the default. When bias-reduced covariance is
requested, check `bias_reduced_available` separately from `status`.

Unlike independence and exchangeable GEE, these four fitters do not currently
support the right-weighted statsmodels estimating equation or a fixed working
association. Use the individual fitters, not `gee_weighted_fit`, for these
four structures. Grid AR(1) uses observation order within each cluster; the
stationary grid mode has the same convention. Elapsed-time stationary and
unstructured GEE retain their existing integer-time semantics.

## Estimating equations

As in v0.270.0, let `z` be the Pearson residual, `J` the standardized mean
derivative, `R` the working correlation and `W` the diagonal precision weights.
The sensitivity and score are

```
M   = sqrt(W) R^(-1) sqrt(W)
B_g = J_g^T M_g J_g
s_g = J_g^T M_g z_g
```

The existing correlation inverse routines are reused by multiplying both
standardized design and residuals by the square root of the normalized
observation weights. The working variance is not multiplied by the weights.
Weights are normalized to mean one during the solve. The raw-weight model-based
covariance is `scale * B^(-1)` in the original coefficient coordinates, with
`B` computed using raw weights. Conventional sandwich and coefficient-space
Mancl-DeRouen covariance are invariant to global weight rescaling, as are the
estimated coefficients and dependence parameters. The naive covariance rescales
by the reciprocal weight factor, so precision weights need an appropriate
absolute calibration if naive covariance is used. These are not frequency
replication weights or design-based survey inference.

Gaussian dispersion uses `sum(w*z**2)/sum(w) * n/(n-p)`; Poisson and Bernoulli
inference use scale one. The Pearson scale for dependence estimation is
calculated using the weighted squared residuals. For weighted fits, at least
two clusters are required unless `cov_type='naive'`.

## Dependence moments

The observation weights for variance moments are `w_i`; the pair weights are
`a_ij = sqrt(w_i*w_j)`. All pair counts in the result types remain ordinary
integer counts, not sums of weights.

* **Grid AR(1):** average adjacent-pair products using `a_ij` within each
  repeated cluster, divide the sum of these averages by the sum of the
  within-cluster weighted residual variances. Singleton clusters do not
  contribute to either moment. Clip to [-0.98,0.98] as before. Exact Gaussian
  fits now suppress roundoff-induced correlation. Clusters are sorted once,
  with original order retained within each cluster; means are returned in the
  original observation order.
* **Nested:** estimate the mean residual product separately for pairs sharing
  exactly each hierarchical prefix, using `a_ij`. Differences of the successive
  means give the variance components. Nonnegative truncation and the existing
  residual-variance floor are unchanged. A bottom-up sum of products of child
  totals computes both the numerator and pair-weight denominator without
  explicit enumeration of observation pairs.
* **Unstructured:** estimate each occasion-pair cross-moment as its weighted
  average multiplied by `count/(count-ddof)` when `count>ddof`; use the weighted
  average without this correction otherwise. Diagonal moments use observation
  weights. Normalize by the diagonal standard deviations and retain the
  existing positive-definite shrinkage and unsupported-pair conventions.
* **Stationary:** average the weighted residual products within each cluster
  at each available lag, then average these cluster-specific moments equally.
  In grid mode, normalize by the equally averaged within-cluster weighted
  variance. In elapsed-time mode, use the pooled weighted residual variance.
  The existing banded positive-definiteness safeguard remains unchanged.

Equal unit weights recover the unweighted estimating equations and association
moments (up to arithmetic roundoff); the exact Gaussian AR(1) roundoff safeguard
also applies to the unweighted case. Cluster-constant weights do not necessarily
produce the same *estimated* association as the Python implementation, which
uses different weighting rules or omits weights in some dependence updates.

## Limits

Weights must be in [1e-60,1e60]; zero and negative weights are rejected. The
inherited design and response magnitude limits, nonlinear link constraints,
convergence tolerances and dependence matrix limits still apply. Unstructured
GEE supports up to 256 distinct observed occasions; stationary GEE supports
integer lags from 0 to 256. Grid AR(1) does not estimate a continuous-time
correlation decay. The original shrinkage safeguards do not guarantee
convergence for every dataset. The weighted AR(1) fit internally scales design
columns, and the nested/unstructured/stationary fits retain their existing
column scaling.

Right-weighted estimating equations for these four structures, zero weights,
weighted score tests and QIC, weighted constrained/regularized GEE, and weighted
categorical GEE remain unimplemented. The existing post-estimation guards
continue to reject weighted fits where the required formula is unavailable.

## Verification

`tools/generate_gee_structured_weights_reference.py` uses independently solved
mean-score equations and explicit dense working precision matrices for 45
reference datasets. All three families, four structures (including both
stationary time conventions), unit weights, heterogeneous observation weights,
and cluster-constant weights are represented. Six fixed-association AR(1)
coefficient comparisons against statsmodels are included. Dense covariance
references independently verify conventional and bias-reduced sandwich and
model-based covariance. The Fortran tests also cover weight-unit invariance,
unit-weight equivalence, reordered observations, zero-weight rejection,
weighted QIC rejection and two 30,000-row clusters.

```
fpm test --target test_gee_structured_weights
fpm run --example gee_structured_weights_example
python tools/verify_gee_structured_weights_gfortran.py --all --regressions --jobs 4
```

See `docs/BUILD_VERIFICATION_0.271.0.md` for the build record.
