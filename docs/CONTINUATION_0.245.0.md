# Version 0.245.0: Grouped kernel covariance estimation

New independent Fortran implementation of the algorithm in
`statsmodels.stats.correlation_tools.kernel_covariance` (statsmodels 0.14.6).
The module `statsmodels_kernel_covariance` is re-exported by `statsmodels`.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : kernel_covariance, kernel_covariance_model, kernel_covariance_result
! ... declare and populate observations(n,p), loc(n,d), groups(n) ...
type(kernel_covariance_model) :: fit
type(kernel_covariance_result) :: res

fit = kernel_covariance(observations, loc, groups, bw_factor=1.2_real64)
if (fit%status /= 0) error stop fit%message
res = fit%evaluate(x, y)
if (res%status /= 0) error stop res%message
print *, res%covariance
```

`observations` (the `exog` argument) contains process values, one row per
observation and one column per response. `loc` has one row per observation
and one column per spatial/temporal coordinate; a rank-one vector is also
accepted for one-dimensional locations. The integer vector `groups` labels
independent replicates of the process, not distinct spatial locations.
Group labels may be arbitrary integers, and group sizes may differ. The
input rows need not be ordered. Both scalar and vector query locations are
supported (scalar queries require a one-dimensional model).

**Center the observations first if the process has a nonzero mean.** Like
statsmodels, this estimator estimates a smoothed raw cross-moment, without
estimating or subtracting a mean function. `x=y` gives a symmetric positive
semidefinite local covariance estimate up to roundoff. Cross-location
matrices satisfy C(x,y)=transpose(C(y,x)), but are not themselves necessarily
symmetric. The assembled block covariance over multiple locations is not
guaranteed positive semidefinite, because the normalization depends on the
location pair. The method is not a Gaussian process likelihood fit, does not
estimate a covariance of the sample mean, and does not provide standard
errors or confidence intervals. Large groups can contribute more weight
than small groups, as in statsmodels.

## Bandwidths and kernels

- Default bandwidth for coordinate j is
  `0.9*min(population_sd, IQR/1.349)*n**(-0.2)`, with linearly interpolated
  25th and 75th percentiles (same convention as NumPy and statsmodels).
- Optional `bw_factor` multiplies that bandwidth vector. Optional `bw(:)`
  instead specifies explicit positive bandwidths, one per **location**
  coordinate (not one per response column, despite upstream's docstring).
  Do not specify both. If IQR is zero and SD positive, the Fortran version
  uses the SD and marks that coordinate in `bandwidth_fallback`. Constant
  coordinates require explicit positive bandwidth or removal from the
  design. Automatic bandwidths must be positive normal real64 values.
- `kernel='additive'` (default, alias `'gaussian'`) reproduces the
  statsmodels Gaussian multivariate kernel, which **adds** the univariate
  Gaussian factors and divides by the product of bandwidths. It is not a
  product kernel; a large distance in one coordinate can be compensated
  by closeness in another. This matters for multidimensional locations.
- `kernel='product'` instead multiplies the univariate Gaussian factors,
  giving joint locality across coordinates. In one dimension the kernels
  coincide. The omitted common Gaussian normalizing constant cancels in
  the covariance ratio; it is also omitted in the weight diagnostics to
  match the upstream convention. User-defined kernel callbacks are not
  implemented. Automatic bandwidth selection is the rule of thumb above,
  not cross-validation or a likelihood optimization.
- `min_weight` defaults to `1e-10` (the upstream cutoff). It is a threshold
  on the *raw pair weight sum*, not an effective sample size, and depends
  on units of location. Set `min_weight=0.0_real64` to disable it and allow
  log-space evaluation of small nonzero weights. Extrapolation far from
  the observations can still be scientifically unreliable, even when a
  finite estimate is obtained.

`kernel_covariance_model` contains `status`, `message`, `nobs`, `nvars`,
`ndim`, `ngroups`, `bandwidth`, `bandwidth_fallback`, `kernel`, and
`min_weight`. The fitted arrays and group offsets are stored privately;
public fit metadata should be treated as read-only. Create a new model to
change the settings. Input errors return `status=1`.

`kernel_covariance_result` contains `covariance(p,p)`, `log_weight` (the
natural log of the unnormalized total pair weight, including the bandwidth
normalization), `effective_groups` (Kish effective group count based on
normalized group weights, a descriptive diagnostic only),
`contributing_groups` (number of groups with nonzero numerical normalized
weight), `status`, and `message`. Status 0 indicates success, 1 an invalid
model/query, 2 insufficient or unrepresentable shared weight, and 3 a
covariance outside the representable range. Unsuccessful query matrices
are filled with quiet NaNs. `log_weight` is a negative sentinel if no
shared weights are representable. Extremely large standardized distances,
response dynamic ranges or near-canceling cross-products can exceed the
precision of real64; this is not arbitrary precision arithmetic.

## Algorithm and computational complexity

For group g define A_g(x) = sum_i K(x,l_i), and
B_g(x) = sum_i K(x,l_i) z_i, with the sums over observations in group g.
The upstream estimator sums all ordered pairs in each group, including
self-pairs. Factoring these pair sums gives the exact same estimator:

    C(x,y) = sum_g B_g(x) B_g(y)^T / sum_g A_g(x) A_g(y).

The implementation forms group-normalized first moments and combines their
outer products with weights proportional to A_g(x) A_g(y). Log-sum-exp
scaling within and across groups avoids numerical underflow from computing
raw Gaussian products. Response columns are scaled before multiplication.
This does not require a dense within-group pair matrix. Sorting groups and
bandwidth data costs O(n log n * d) during preparation (for d>=1); a
query costs O(n*(d+p)+G*p^2) operations, with O(n+G*p+p^2) query work
space in addition to the stored observations and locations. Here G is
number of groups, p response dimension and d location dimension.

## Verification

```sh
python tools/generate_kernel_covariance_reference.py
python tools/verify_kernel_covariance_gfortran.py --all --regressions --jobs 4
```

The generated fixture contains 96 datasets and 672 query pairs with
varying response dimensions, location dimensions, group sizes, bandwidth
modes, kernel choices, small weight thresholds, and far queries. Reference
values are computed by independently enumerating the ordered observation
pairs with log-space normalization; 312 queries are also checked directly
against statsmodels 0.14.6. Additional tests cover reversal of observations,
relabeling groups, transpose symmetry, local variances, degenerate location
coordinates, scale changes, and 50,000 observations in a single group or
50,000 singleton groups. See `docs/BUILD_VERIFICATION_0.245.0.md` for
actual build results.

```sh
fpm build
fpm test --target test_kernel_covariance
fpm run --example kernel_covariance_example
```

## Recommended next development

Implement `statsmodels.discrete.discrete_model.NegativeBinomialP` for
untruncated generalized negative binomial regression with NB1 and NB2
variance specifications. The existing untruncated negative binomial fit
covers NB2, whereas the separate left-truncated negative binomial module
supports NB1 and NB2. A new implementation can reuse that likelihood
infrastructure for ordinary counts, including offsets, exposure, and
coefficient/dispersion inference.
