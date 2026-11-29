# Continuation 0.282.0 — binned continuous-distribution fitting

Added `src/binned_distribution.f90`, a portable independent implementation
of the multinomial likelihood and minimum-distance ideas in
`statsmodels.sandbox.distributions.estimators.fitbinned` and `fitbinnedgmm`
(statsmodels 0.14.6). Unlike the raw-sample `mps_fit` or `dist_quantiles_gmm_fit`,
these estimators require only the histogram counts and bin boundaries.
The public interfaces are exported by the umbrella `statsmodels` module.

## Usage

```fortran
use statsmodels, only : fitbinned, fitbinnedgmm, binned_distribution_fit, &
    binned_distribution_results, binned_probabilities
! freq: integer counts, edges: real(real64), start: real(real64) parameters
! Supply the appropriate callback(s), as in example/binned_distribution_example.f90.
mle = fitbinned(freq,edges,start,cdf=my_cdf,jacobian=my_cdf_jacobian)
gmm = fitbinnedgmm(freq,edges,start,logtails=my_tails,logtails_jacobian=my_tail_jacobian)
fit = binned_distribution_fit(freq,edges,start,cdf=my_cdf,method='identity')
call binned_probabilities(start,edges,prob,status,logtails=my_tails,log_prob=lp)
```

Signatures (optional arguments in brackets):

```
binned_distribution_fit(freq,edges,start[,cdf,logtails,jacobian,logtails_jacobian,
    method,conditional,maxiter,tol,parameter_scale])
fitbinned  ! alias of binned_distribution_fit; default method='mle'
fitbinnedgmm(freq,edges,start[,cdf,logtails,jacobian,logtails_jacobian,
    weight_method,conditional,maxiter,tol,parameter_scale])
binned_probabilities(beta,edges,prob,status[,cdf,logtails,conditional,log_prob])
```

Supply nonnegative integer counts and strictly increasing edges, with
`size(edges)=size(freq)+1`. Empty cells are allowed. The total sample size
is accumulated as `integer(int64)`; individual counts use default integer
kind. There must be at least one free parameter and at least one more
bin than parameters. Identifiability is assessed through the information
or GMM bread matrix at the fit, not just by counting bins. IEEE negative
and positive infinity are allowed at the respective outer boundaries.
Unequal widths are supported: these are **counts**, not histogram density
heights. No expansion into a raw data vector is performed.

With `conditional=.false.` (default), the bin range must cover the entire
distribution up to an absolute mass tolerance of 1e-10, throughout the
optimization. E.g. use open-ended outer bins for an unbounded distribution.
With `conditional=.true.` use the probabilities conditional on an observation
lying in the recorded range. This is appropriate if sampling or retention
is conditional on that range, not if omitted tail counts were recorded as
zero or are informative about the original sample. Add explicit tail bins
in the latter case. Probabilities are normalized to sum one in either mode.
Upstream does not normalize incomplete histograms; this implementation
intentionally rejects them unless conditional fitting is requested.

Exactly one of `cdf` or `logtails` is required. Use the existing
`dist_cdf_callback`, `dist_cdf_jacobian_callback`, `mps_logtails_callback`
and `mps_logtails_jacobian_callback` interfaces (see continuation 0.281.0).
The callback receives `beta(:)` and the finite bin boundaries `x(:)`;
infinite endpoints are evaluated internally. For CDF derivatives fill a
matrix of shape `(size(x),size(beta))`. Log-tail derivatives use two such
matrices, containing derivatives of log CDF and log survival respectively.
Invalid parameter values should return invalid outputs (e.g. quiet NaN).
The callbacks should represent a continuous, regular distribution, with
fixed support across the optimization; no support estimation or discrete
point masses are intended. The Fortran interface accepts user callbacks
rather than SciPy distribution objects. Positive scale/shape parameters
can be optimized in log coordinates. Fixed parameters can be captured
inside the callback; all supplied start elements are treated as free.

## Stable probability calculations

For adjacent edges `a,b`, `p=F(b)-F(a)=S(a)-S(b)`. With ordinary CDFs the
first difference is used directly. With log tails, select the numerically
smaller upper tail value and compute

    log p = h + log(-expm1(l-h)),   h >= l,

using the bundled SciFort `expm1_safe`. Zero probability corresponds to
negative-infinite log probability. Zero-count cells can have structural
zero probability; a positive count with zero probability is rejected.
The log-tail interface can preserve log probabilities even when `exp(log p)`
underflows (including ranges with tiny total mass). Conditional bin
probabilities are normalized with log-sum-exp. This cannot distinguish
adjacent probabilities that coincide in both supplied log-tail differences.

`binned_probabilities` writes into caller-allocated `prob` (and optional
`log_prob`) arrays of length `size(edges)-1`. Its status is 0 on success,
1 on invalid shapes, edges or callback selection, 2 on invalid probabilities.
Analytic log-bin scores are obtained by differentiating the log difference
and normalizing. If no derivative is supplied, use fourth-order centered
differences of log probabilities, shrinking the step on invalid stencils.
The derivative of the normalization is included; scores lie on the
sum-zero probability tangent. Structural zeros need stable support under
perturbation, and are assigned zero scores.

## Estimators

Let `n=sum(freq)`, `r=freq/n`, `p=p(beta)` and `D=dp/dbeta`.

* `method='mle'` (default) minimizes `-sum(r_i log(p_i))`. Zero observed
  counts contribute zero. The returned `llf` includes the multinomial
  coefficient `log(n!) - sum(log(freq_i!))`, and AIC/BIC use that likelihood.
* `method='identity'` minimizes `sum((r_i-p_i)^2)`.
* `method='legacy'` minimizes `sum(r_i*(r_i-p_i)^2)`. This reproduces
  upstream `fitbinnedgmm(weightsoptimal=True)` for complete histograms;
  it is **not** statistically optimal multinomial GMM. Upstream's
  `weightsoptimal=False` corresponds to `identity`.
* `method='optimal'` (default of `fitbinnedgmm`) first fits identity GMM,
  then fixes `w_i=1/p_i(preliminary)` and minimizes
  `sum(w_i*(r_i-p_i)^2)`. For the singular multinomial covariance
  `S=diag(p)-p*p^T`, inverse-probability weighting is equivalent to using
  its generalized inverse on the sum-zero moment space. This is a
  two-step feasible estimator, not iterated GMM or continuously updated
  Pearson minimization. The preliminary fit is returned in
  `preliminary_params` and both iteration counts are available.
  Positive preliminary probabilities below 1e-10 are floored for weighting
  (not for the likelihood or fitted probabilities). `weights_floored`
  marks this case; standard efficient-GMM goodness-of-fit calibration is
  then withheld. Structural zero-probability cells have weight zero.

For all methods a local inverse-BFGS optimizer with backtracking Armijo
line search is used, with positive-curvature checks and direction resets.
Defaults: `maxiter=500` per stage, `tol=1e-9` for maximum absolute scaled
gradient, `parameter_scale=max(1,abs(start))`. The caller may specify a
positive finite parameter scale of length `size(start)`. There is no global
or constrained optimization, no automatic starting values, and no guarantee
against local stationary points (including very flat objectives). Check
convergence and identifiability, and use suitable initial parameters.

## Inference and result fields

The type `binned_distribution_results` contains:

* `status`: 0 converged, 1 invalid input, 2 invalid starting probabilities
  or derivatives, 3 nonconvergence. `message`, `converged`, `iterations`,
  `first_step_iterations`, `params`, `gradient`, `objective` (per-observation
  negative log likelihood for MLE, weighted squared probability discrepancy
  for GMM), `method`, `conditional`, `nobs`, `nbins`, `k_params`.
* `probability`, `log_probability`, `expected`, `weights` (GMM only),
  `preliminary_params` (optimal GMM only). Last valid fit is returned if
  optimization fails with status 3; do not use ordinary inference then.
* `llf`, `aic`, `bic` (AIC/BIC only computed for MLE), `cov_params`, `bse`,
  `covariance_valid`. MLE uses expected Fisher information
  `[n * D^T diag(1/p) D]^-1`; the actual computation uses log-bin scores
  scaled by sqrt(p) to avoid division by tiny probabilities. GMM uses the
  multinomial sandwich `A^-1 B A^-1/n`, with `A=D^T W D` and
  `B=D^T W S W D`. No dense bin-by-bin covariance is formed; covariance
  uses matrices with one row per bin and one column per parameter. Small
  SPD systems use diagonally scaled Cholesky from bundled SciFort. A
  singular information/bread matrix or nonpositive variance withholds
  covariance. Covariances are model-based, in the supplied parameter
  coordinates; use the delta method for transformed parameters.
* `pearson`, `deviance`, `df_gof`, `pearson_pvalue`, `deviance_pvalue`,
  `gof_valid`, `sparse_expected`; Pearson statistic is
  `sum((freq-n*p)^2/(n*p))`, deviance is `2*sum(freq*log(r/p))`, with zero
  count contributions treated appropriately. Degrees of freedom are the
  number of positive-probability cells minus one minus the number of free
  parameters. Chi-square p-values are available for converged, identifiable
  MLE and unfloored optimal GMM fits with positive degrees of freedom.
  Identity/legacy GMM return the statistics but not ordinary chi-square
  p-values, because these estimators are generally not efficient.
* `j_stat`, `j_pvalue`, `j_valid`: the two-step optimal GMM overidentification
  statistic is `n*objective`, with the same asymptotic chi-square degrees
  of freedom and calibration requirements.

Use the validity flags rather than interpreting default zero p-values as
significant. The asymptotic distributions assume independent observations
with fixed bin edges, fixed support and regular identifiable parameters.
Sparse expected counts (`sparse_expected` if any positive-probability bin
has expected count below five) make the chi-square approximation unreliable;
consider pooling bins chosen in advance or a parametric bootstrap. The
implementation does not perform bootstrap inference. Counts grouped using
sample-selected boundaries, censoring beyond the supplied interval scheme,
or survey weights require different inference.

## Verification

`tools/generate_binned_distribution_reference.py` uses independent SciPy
optimization and NumPy linear algebra to generate 192 fits spanning normal,
logistic, exponential and Weibull distributions, varying sample sizes,
unequal widths, empty observed cells, full histograms and conditional
ranges. It also compares 18 estimates directly with statsmodels 0.14.6.
`test/test_binned_distribution.f90` tests each fit with ordinary CDF and
log-tail callbacks, both with analytic and numerical derivatives (768 fits).
All 44,475 scalar comparisons pass with maximum scaled discrepancy
2.63281e-7, using `abs(actual-reference)/(1+abs(reference))`. Additional
checks include extreme log probabilities, conditional mass below ordinary
floating-point range, structural zeros, int64 totals, just-identification,
singular information, invalid inputs and iteration limits.

GNU Fortran 14.2 verification with `-std=f2018 -Werror=implicit-interface`
and `-fcheck=all -O0` passed. The 201 unchanged source units were verified
against the v0.281.0 archive; two changed/new library units were compiled.
All 203 library units and 589 test/example sources compiled or were reused
from the previous verified build (453 dependent or new test/example units
were rebuilt). Six earlier runtime suites passed: maximum spacings,
orthogonal-series density, quantile GMM, kernel ridge, discretized MLE and
general GMM. This was not a full runtime test of all examples and tests.
GNU ld emitted executable-stack warnings for callback code. FPM itself was
unavailable.

```sh
fpm test --target test_binned_distribution
fpm run --example binned_distribution_example
python tools/verify_binned_distribution_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement monotone and two-branch transformations of arbitrary continuous
probability distributions, based on `Transf_gen` and `TransfTwo_gen` in
`statsmodels.sandbox.distributions.extras`. Support CDF, survival, density
via the change-of-variables Jacobian, and quantile evaluation with stable
branch handling. This would add composable transformed distributions and
complement the callback-based fitting algorithms.
