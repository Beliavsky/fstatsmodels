# v0.264.0: Stationary working correlation for GEE

This checkpoint extends `statsmodels_gee` with `gee_stationary_fit` and
`gee_stationary_results`, corresponding to statsmodels 0.14.6
`statsmodels.genmod.cov_struct.Stationary`. It retains all previous interfaces
and project files and adds no Fortran dependencies.

## Usage

```fortran
use statsmodels, only: gee_stationary_fit, gee_stationary_results
! x includes an intercept if desired.
fit = gee_stationary_fit(y, x, groups, time, max_lag=4)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%correlation, fit%pair_counts, fit%shrinkage
! Or use within-cluster observation index distances:
fit = gee_stationary_fit(y, x, groups, grid=.true., max_lag=4)
```

The estimator fits Gaussian identity, Bernoulli-logit or Poisson-log marginal
means with a stationary correlation model: `R_ij = r(abs(t_i-t_j))` for lags
up to `max_lag` and zero for greater lags. The diagonal is one. Correlations
are not constrained to an AR(1) pattern.

## Lag moments and sparse schedules

For the current coefficients, form Pearson residuals `z`. For each cluster
and positive lag, average the products `z_i*z_j` of unordered pairs at that
lag. Average the available cluster-specific means (each contributing cluster
has equal weight), then divide by the residual variance moment.
For `grid=.false.` the denominator is the pooled mean squared Pearson residual;
for `grid=.true.` it is the equal-cluster mean of within-cluster squared
residual averages. These are the two conventions in Python statsmodels.
Unlike Python's grid routine, a cluster shorter than a lag is omitted from
that lag average, rather than dividing by zero. An entirely unsupported lag
is assigned zero and reported in `unsupported_lags`; inspect `pair_counts`
and `lag_group_counts` to determine the strength of support for each lag.
Exact Gaussian fits are treated as having no identifiable correlation. Raw
correlations are not clipped; they may exceed one in magnitude.

Integer times are sorted within each cluster, negative values and arbitrary
integer gaps are supported, and differences are calculated in int64 to avoid
32-bit overflow. Each (cluster,time) pair must be unique. Grid mode ignores
any supplied time vector and preserves relative within-cluster input order,
including when clusters are interleaved. It treats retained observations as
consecutive positions, not as the original measurement schedule. Use explicit
time when gaps matter. Real-valued times are not supported; integerize them
using a meaningful common time unit if appropriate.

## Working-correlation safeguards and estimation

To ensure the working matrices for observed schedules have minimum eigenvalue
at least `min_eigen`, first use a sufficient Gershgorin bound, then (if necessary)
check the observed matrices with banded Cholesky and use bisection on a common
shrinkage fraction. The returned coefficients are `r(0)=1` and
`r(k)=(1-shrinkage)*raw_correlation(k)` for positive lags. This changes the
working correlation when needed and differs from upstream cluster-specific
projection. It does not guarantee validity for arbitrary future schedules
not represented in the fitted data. A floor of one forces independence;
`max_lag=0` also specifies independence.

The cluster correlation matrices are never allocated densely. Because distinct
integer times are sorted, nonzero entries are confined within `max_lag`
positions of the diagonal. For a cluster of size m and bandwidth b=min(m-1,
max_lag), banded Cholesky uses O(m*(b+1)) storage and O(m*(b+1)^2) time.
The design/residual whitening costs O(m*(b+1)*(p+1)), and the association
moments need only scan pairs with distance <= max_lag. The total workspace
also includes O(n*p) for the design and O(p^2) for the regression system.

Fit the independent model first, then alternate Fisher-scoring coefficient
updates and the lag moments. `relaxation` optionally damps correlation updates.
Both coefficient and correlation changes must be small; a final coefficient
step check guards against falsely reporting convergence after recomputing
moments. Convergence is not guaranteed for arbitrary data. Model-based
covariance is inverse sensitivity times the family scale. The Gaussian scale
is sum of squared Pearson residuals/(n-p); binomial and Poisson use unit
family scale. Robust covariance is CR0 cluster sandwich, with no finite-sample
correction. One cluster is permitted but robust SEs and tests are unavailable.

## Arguments and result fields

Required `y(n), x(n,p), groups(n)`, n>p>=1, n>=3. No automatic intercept.
Optional `time(n)` is required unless `grid=.true.`. Other options:

- `family`: `gaussian` (default), `binomial`, `poisson`.
- `max_lag`: integer 0 through 256, default 1.
- `grid`: logical, default false (explicit integer times).
- `offset(n)`: fixed linear predictor offset (log exposure for Poisson).
- `max_iter`: 300 per phase by default; `tol`: default 1e-9, allowed
  [1e-14,0.01].
- `min_eigen`: default 1e-6, allowed [1e-8,1]. A larger floor may improve
  numerical behavior when estimated correlations are poorly supported.
- `relaxation`: default 1, allowed (0,1].

`gee_stationary_results` extends `gee_results` with `raw_correlation`,
`correlation`, `pair_counts` (int64), `lag_group_counts`, all indexed
0:max_lag, `max_lag`, `grid`, `unsupported_lags`, `initial_iterations`,
`pearson_scale`, `shrinkage`, `projected`, `zero_variance`, and
`robust_inference_available`. Lag zero counts observations or clusters,
respectively; positive lag pair counts count unordered pairs. The inherited
scalar `dep_params` is NaN because lag correlations are a vector. Inherited
fields include `params`, `bse`, `cov_naive`, `cov_robust`, `zvalues`, `pvalues`,
`fittedvalues`, `scale`, `score_inf_norm`, `status`, `message`, `converged`,
`iterations`, and the type-bound `predict(x,offset)`. Status 0 is convergence;
1 invalid input or numerical failure; 2 iteration limit or final step check
failure. A status 2 estimate may be available but is not certified converged.

Limits: lag range 0:256; integer times and unique within-cluster observations;
no observation weights, bias-reduced covariance or formal lag-correlation
confidence intervals. The shared mean evaluator retains its existing limits
on extreme binomial and Poisson linear predictors. Numerical input magnitudes
are capped at 1e60 and columns below 1e-60 are rejected. Dense information
matrices are still required in coefficient space.

## Testing

`tools/generate_gee_stationary_reference.py` computes dense independent GEE
solutions and eigenvalue-based correlation shrinkage, then checks compatible
cases against statsmodels. The test includes all three families, grid and
irregular time schedules, absent lags, reversed orders, shrinkage, offsets,
exact fits, single-cluster inference, and a 60,000-observation analytical
example with two 30,000-observation clusters.

```text
fpm build
fpm test --target test_gee_stationary
fpm run --example gee_stationary_example
```

See `docs/BUILD_VERIFICATION_0.264.0.md` for actual verification results.

## Suggested next development

Implement the bias-reduced GEE sandwich covariance of Mancl and DeRouen,
corresponding to `GEE.fit(cov_type="bias_reduced")`, where not already
implemented. This provides a distinct small-sample inference algorithm for
clustered observations and can reuse the working-correlation solvers.
