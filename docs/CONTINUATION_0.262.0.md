# v0.262.0 — nested working correlation for GEE

New API: `gee_nested_fit` and `gee_nested_results`, exported by
`statsmodels_gee` and the public `statsmodels` module. Existing GEE,
AR(1), categorical GEE and SCAD APIs are unchanged. The implementation
follows the moment-estimation convention of
`statsmodels.genmod.cov_struct.Nested` in statsmodels 0.14.6, with documented
changes for rank-deficient hierarchies and positive definiteness.

## Example

```fortran
use statsmodels, only: gee_nested_fit, gee_nested_results
type(gee_nested_results) :: fit
! x includes an intercept column if required. patient has shape (n,1).
fit = gee_nested_fit(y,x,hospital,patient,family='gaussian')
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%variance_components, fit%residual_variance
```

## Statistical model and numerical method

The `groups(n)` labels identify independent clusters, and `dep_data(n,k)`
contains additional nested labels, ordered from outermost to innermost.
A level is identified by its entire prefix, not just the individual label.
Thus, for example, patient IDs may be reused in different hospitals. The
input need not be sorted, and labels may be negative or nonconsecutive.
The zero-column matrix `dep_data(n,0)` is allowed and gives one nonnegative
working-correlation component (not necessarily identical to the legacy
exchangeable GEE moment estimator). The fitter stably sorts labels and uses
contiguous prefix blocks internally, then returns fitted values in the
original observation order.

For each level l, let C_l be the number of unordered pairs sharing exactly
l levels (including the top-level group). Regress the products of the
Pearson residuals z_i z_j on cumulative common-level indicators. When all
C_l>0 this is exactly ordinary least squares; the cumulative fitted moment
at level l is the mean product for that pair class. First differences give
raw variance components. If some pair classes are empty the corresponding
component increments are set to zero; a difference between successive
observed cumulative means is allocated to the later observed level. This
is an identifiable reparameterization convention rather than an assertion
that the underlying individual components are identifiable. Inspect the
`pair_counts` field before interpreting the components. Statsmodels' SVD
formula can divide by zero for redundant hierarchy levels.

The pair products are accumulated by summing across child subgroups within
parents, avoiding enumeration and cancellation from subtraction of large
cumulative cross-product totals. Pair counts use signed 64-bit integers.
The association scale is sum(z_i^2)/(n-p), even for Bernoulli and Poisson
models. Negative moment components are truncated at zero (as in Python).
For numerical positive definiteness the sum of the resulting components is
capped at `(1-min_residual)*pearson_scale`, by proportional rescaling. This
preserves ratios among positive components and enforces a strictly positive
independent variance fraction. This is a safeguard, not constrained least
squares variance component estimation. `projected` reports whether the
cap was active at the returned solution, `clipped` whether any raw estimate
was negative. Correlation is not identifiable when Gaussian residuals are
at arithmetic noise; if max(abs(z)) is at most 32 machine epsilons times
the maximum response/offset magnitude, use independence and report the
actual (near-zero) residual Pearson scale.

With normalized component fractions rho_l, the correlation matrix for a
cluster is

    R = (1 - sum(rho_l))*I + sum_l rho_l Z_l Z_l^T

where Z_l encodes the prefix blocks at level l. The inverse is applied to
standardized design and residual vectors using bottom-up Sherman-Morrison
rank-one updates. The stored inverse applied to the all-ones vector permits
each parent block update using only block sums. No pair-by-observation
matrix, pair-level design matrix or dense cluster correlation matrix is
allocated. Sorting takes O(n*k*log(n)) time; per-update moment and inverse
calculations take O(n*k*(p+1)) time or less, and the coefficient bread
requires O(n*p^2). Memory is O(n*(k+p)+p^2), excluding caller inputs; here k
includes the top-level group. The inverse calculations can lose accuracy
as the independent variance fraction approaches zero.

The independent GLM initializes the coefficients; then Fisher scoring
alternates with updated working-correlation moments until the scaled
coefficient steps and the correlation increments stabilize. Design columns
are scaled by their maximum magnitudes internally, and both coefficients
and covariance are transformed back. The inherited result covariance
conventions are model-based covariance = family scale times inverse bread,
and robust covariance = inverse bread times the top-level cluster score
outer-product sum times inverse bread (CR0, with no small-sample correction).
The final family scale is the Pearson scale for Gaussian, one for Bernoulli
and Poisson. With only one top-level cluster, the coefficient and working
correlation estimates can still be computed but robust inference is not
available; `cov_robust`, `bse`, `zvalues` and `pvalues` are NaN. Even with
multiple clusters, a small number of independent groups or rank-deficient
cluster scores may make sandwich inference unreliable.

## Arguments and result fields

- `y(n)`, `x(n,p)`, `groups(n)`, `dep_data(n,k)` are required. Supply an
  intercept column in `x` if desired. Families: `gaussian` (default),
  `binomial` (Bernoulli-logit), `poisson` (integer counts with log link).
- Optional `offset(n)` supplies a fixed additive linear predictor; use
  `log(exposure)` for Poisson exposure. The inherited `predict(x,offset)`
  accepts new design and offsets and does not require new group labels.
- `max_iter` defaults to 200, separately for initialization and nested
  iteration. `tol` defaults to 1e-9, allowed [1e-14,0.01].
  `min_residual` defaults to 1e-6, allowed [1e-8,1]; setting it to 1 forces
  independence while still computing raw moments.
- The result extends `gee_results`: `params`, `fittedvalues`, `cov_naive`,
  `cov_robust`, `bse`, `zvalues`, `pvalues`, `scale`, `score_inf_norm`,
  `nobs`, `n_groups`, `iterations`, `status`, `converged`, `family`,
  `cov_struct`, `message`, and `predict` are inherited. The scalar
  `dep_params` is the top-level correlation increment only; use the new
  array `correlations` for the complete hierarchy. Its cumulative sums
  give the working off-diagonal correlations by common level.
- `raw_components` gives untruncated, unnormalized moment estimates;
  `variance_components` gives nonnegative feasible increments in Pearson
  variance units; `correlations` gives their normalized increments.
  `pearson_scale` is the normalization and `residual_variance` is the
  remaining independent component. `pair_counts` gives the count of pairs
  whose deepest shared prefix is each level, `level_group_counts` the
  number of distinct prefixes at each level. `initial_iterations` counts
  independent GLM initialization iterations. `robust_inference_available`
  means at least two top-level clusters, not a guarantee of sufficient
  cluster count for reliable asymptotics.
- Status 0: converged; 1: invalid data, invalid moments or singular system;
  2: iteration cap. If the nested iteration reaches its cap, the final
  estimates may be available but are not certified converged. Initialization
  failure can leave result arrays unallocated. Check `status` before use.

Limitations: no observation weights, GEE bias-reduced covariance, noncanonical
links, negative working variance components, automatic selection of the
hierarchy, or formal variance-component inference. GEE iterates need not
converge for every dataset. The existing GEE mean engine clamps extreme
Bernoulli predictors to +/-30 and rejects Poisson predictors above 30 (with
lower bound -30 and a variance floor); separation is not independently
identified. Finite data magnitude must not exceed 1e60; zero or numerically
tiny design columns are rejected. The coefficient solver is for full-rank
dense designs; highly collinear designs may be rejected. No covariance
estimate is promised for data with inadequate independent clusters.

## Build and reference tests

```
fpm build
fpm test --target test_gee_nested
fpm run --example gee_nested_example
python tools/generate_gee_nested_reference.py
python tools/verify_gee_nested_gfortran.py --all --regressions --jobs 4
```

Reference generation enumerates pairs and fits independent dense GEE
systems using NumPy least squares and SciPy Cholesky solves. It also compares
compatible cases against statsmodels 0.14.6. The Fortran algorithm is
independently written, not a verbatim translation of the Python source.
No new Fortran dependency. Python reference generation requires NumPy,
SciPy, statsmodels and threadpoolctl. See `docs/BUILD_VERIFICATION_0.262.0.md`.
