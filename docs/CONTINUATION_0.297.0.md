# v0.297.0: Continuous dependence and divergence measures

## Scope

Independent Fortran implementations of `mutualinfo_kde`,
`mutualinfo_kde_2sample` and `mutualinfo_binned` from
`statsmodels.sandbox.distributions.mv_measures` are available through
`statsmodels_mv_measures` and the umbrella module `statsmodels`. These
routines complement the discrete information measures in `infotheo.f90`.
There are no new runtime library dependencies. The full-covariance KDE
uses the existing SciFort Cholesky and triangular-solve routines.

## Gaussian KDE

```
type(gaussian_kde_results) :: kde
kde = gaussian_kde_fit(data,bw_method='cv_ml',bw_multiplier=1.0_dp)
if (kde%status /= 0) error stop 'Invalid KDE'
logdens = kde%logpdf(query)
logdens_loo = kde%training_logpdf(leave_one_out=.true.)
```

`data` can be a rank-one vector or an (n,d) observation matrix. `query`
is an (m,d) matrix, including for a univariate KDE. The Gaussian kernel
covariance is the unbiased sample covariance multiplied by `factor**2`.
The default Scott factor is n**(-1/(d+4)); Silverman's factor is
(n*(d+2)/4)**(-1/(d+4)). `bw_multiplier` scales either reference rule.
`bw_method='cv_ml'` chooses the factor maximizing average leave-one-out
log density on the training sample. It uses the Scott factor times
`bw_multiplier` times each member of the candidate `cv_grid` (default
[0.35,0.5,0.7,0.85,1,1.2,1.5,2,2.8]). A custom positive, strictly
increasing grid is allowed for `cv_ml` only. Results include `factor`,
`cv_factors`, `cv_scores`, and `cv_at_boundary`. Ties choose the first
maximum. Boundary selection suggests expanding the grid; no continuous
or global optimizer is claimed.

`%logpdf(query)` and `%pdf(query)` return rank-one density arrays.
`%logpdf(query,leave_out=indices)` optionally omits one training
component at each query (zero means omit none, otherwise an index in
1:n). `%training_logpdf()` evaluates each training point without
omission; `%training_logpdf(.true.)` excludes its own kernel and
normalizes by n-1. For both tuning and deleted-component evaluation,
the full-sample covariance and bandwidth factor are held fixed rather
than recomputed after each deletion. Gaussian mixture density evaluation
uses log-sum-exp. Rescaling individual columns before factoring covariance
improves stability for data with disparate units; the density normalizer
includes the original scale Jacobian. The implementation requires n>d,
finite observations, and a positive-definite, numerically full-rank sample
covariance. Singular or severely ill-conditioned covariance is rejected,
not automatically regularized. Extremely far queries whose squared
Mahalanobis distance overflows may return negative infinity. Ordinary
probability densities may underflow or overflow even when log densities
remain finite. Status zero means success; status one means invalid input
or numerical failure. `%message` describes failures.

## Information estimates

```
type(kde_information_results) :: mi, kl
mi = mutualinfo_kde_fit(y,x,leave_one_out=.true.,bw_method='cv_ml')
kl = mutualinfo_kde_2sample_fit(reference,evaluation,leave_one_out=.true.)
```

Paired MI accepts two equal-length vectors and estimates the mean of
log f(x,y)-log f(x)-log f(y), fitting a full bivariate KDE and two
univariate KDEs. Two-sample divergence estimates the mean of
log f_x(x)-log f_y(x), i.e. KL(P_x||P_y), with the second argument x
as the evaluation sample, matching upstream argument order. Both samples
may be rank-one vectors or rank-two matrices of the same dimension,
with different sample sizes. Leave-one-out deletes the evaluation point
from its own sample KDE only; the independent reference KDE still uses
all reference observations. Both result types report raw `estimate` in
nats, `normalized`, pointwise `local` log ratios, `bandwidths` in x,y,joint
order (third unused for two samples), `cv_at_boundary`, `status`, `message`.
Optional `bw_method`, `bw_multiplier` and `cv_grid` are forwarded to every
KDE, each with its own dimension- and sample-size-specific reference rule.
The scalar wrappers `mutualinfo_kde` and `mutualinfo_kde_2sample` return
the normalized estimate by default or the raw value with `normed=.false.`.
For compatibility, normalization is sqrt(1-exp(-2*I)); negative finite
sample estimates are preserved in raw form and map to zero in the normalized
form, rather than returning NaN as upstream can. Negative raw estimates
are possible, especially with deleted components. There is no finite-sample
bias correction, confidence interval or independence test. These are KDE
plug-in estimates, not exact population information measures. KDE evaluation
requires O(n*m*d) time for n training and m query observations. Likelihood
cross-validation uses O(n**2*(d+number_of_candidates)) time, with one
row of pair distances at a time rather than an n-by-n distance matrix.

## Binned information

```
type(binned_information_results) :: hist
hist = mutualinfo_binned_fit(y,x,method='auto')
hist = mutualinfo_binned_fit(y,x,bins_x=6,bins_y=4)
hist = mutualinfo_binned_fit(y,x,edges_x=edgesx,edges_y=edgesy)
```

The default or `method='auto'` uses max(1,floor(sqrt(n/5))) bins per
axis and tie-preserving equal-frequency assignments via the existing
`discretize` routine. This implements upstream's approximately five
observations per joint bin heuristic without its broken quantile-grid
construction. `bins` supplies one common count; `bins_x`, `bins_y` may
supply separate counts. Specified counts default to equal-width binning;
`method='ef'`/`'equal-frequency'` requests equal-frequency binning and
`method='ew'`/`'equal-width'` requests equal-width binning. `method='fd'`
chooses marginal Freedman-Diaconis bin counts based on 2*IQR*n**(-1/3),
capped at n; zero IQR falls back to floor(sqrt(n)), and constant samples
use one bin. Explicit strictly increasing `edges_x`/`edges_y` may include
infinite endpoints. Intervals include their lower endpoint and exclude the
upper endpoint except for the last interval, which includes both.
Out-of-range observations are rejected, never silently discarded. A joint
histogram may contain at most ten million cells. The output includes the
`counts`, `joint` probability matrix (ny,nx), `px` and `py` marginal
probabilities, `local` matrix of p*log(p/(px*py)) contributions, `xbins`,
`ybins` assignments, `nx`, `ny`, `estimate`, `normalized`, `status` and
`message`. Empty cells contribute zero, and empty marginals do not cause
logarithm errors. Constant variables yield zero mutual information.
`mutualinfo_binned` is the corresponding scalar wrapper with the same
normalization convention as KDE. The information estimate depends on
bin selection and remains subject to sampling bias.

## Example and verification

`example/mv_measures_example.f90` demonstrates nonlinear dependence in
a quadratic relationship and a two-sample divergence. Regenerate the
reference data and run the compiler/test driver with:

```
python tools/generate_mv_measures_reference.py
python tools/verify_mv_measures_gfortran.py --all --regressions --jobs 4
```

Reference generator uses NumPy, SciPy and statsmodels 0.14.6. The suite
includes 108 Gaussian KDE cases, 192 paired MI cases, 144 two-sample KL
cases and 120 binned MI cases, 60,426 scalar and integer comparisons,
and 63 direct upstream comparisons. Maximum scaled discrepancy
8.2157e-14; scaling is max(1,abs(reference)). References use SciPy
Gaussian KDE, explicit Gaussian component deletion with SciPy logsumexp,
and independently computed histogram counts. Tests also cover rank
deficiency, extreme log tails, negative raw estimates, explicit infinite
histogram endpoints, invariance to observation order and affine scaling
(including factors 1e150 and 1e-150), and malformed inputs. An initial
reference calculation produced a spurious normalized value of about 2e-8
for an exactly independent histogram due to floating-point cancellation;
integer-count independence detection corrected the reference. Verification
uses GNU Fortran 14.2 with runtime checks; FPM is unavailable.
All 218 library units and 619 test/example sources compiled or were reused
from the verified preceding build; all 19 earlier runtime regression suites
passed. The linker emitted pre-existing executable-stack warnings.

## Recommended next development

Implement `prob_bv_rectangle`, `prob_quantize_cdf` and `prob_mv_grid`
from `statsmodels.sandbox.distributions.quantize`: probabilities of
rectangles and multidimensional grids for user-defined multivariate CDFs,
including arbitrary nonuniform bin edges, cached evaluations and diagnostics
for cancellation and invalid negative probabilities. Provide optional
rectangle-probability callbacks for stable tail calculations, and examples
using the existing copula and multivariate probability routines. This
would complement histogram mutual information and provide theoretical
joint probability tables for discretized continuous distributions.
