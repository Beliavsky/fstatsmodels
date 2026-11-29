# v0.296.0: Order-statistic distributions

## Scope and upstream relationship

`statsmodels.sandbox.distributions.try_max.MaxDist` implements the maximum
of n iid continuous random variables. The new module
`statsmodels_order_statistics` independently generalizes its formulas to the
kth smallest observation (1 <= k <= n). It uses the existing vendored
SciFort incomplete-beta, inverse-beta, log-beta and numerical utilities.
The public interfaces are also re-exported from `statsmodels`. No new
runtime library dependencies are introduced.

For base CDF F, survival S and density f, the order statistic has CDF
`I_F(k,n-k+1)`, survival `I_S(n-k+1,k)` and density
`f * F**(k-1) * S**(n-k) / B(k,n-k+1)`. Maxima and minima reduce to powers
of F and S respectively. The small-tail limit of the beta integral is used
when a base tail is so small that its probability may underflow; density
calculations use the log-beta kernel to avoid cancellation for large n.

## Public interface

```
type(order_statistic_distribution) :: model
call model%init(n,k,params,lower,upper,status, &
    base_logpdf=logdensity,base_logtails=logtails, &
    base_ppf=quantile,base_isf=inv_survival)
```

`n` and `k` are default integers; `params(:)` is a real64 parameter array
(copied on initialization). `lower` and `upper` are the base distribution
support endpoints, possibly infinite. `status=0` denotes successful
initialization; status 1 denotes invalid configuration. Callbacks must
remain in scope during use of the model, including copies of the model.
The user is responsible for a valid continuous base distribution and
correct support boundaries. All scalar callbacks take `(x,params)` and
return a real64 value. `base_ppf` and `base_isf` take a probability instead
of an observation. `base_logtails` is a subroutine taking `(x,params,lc,ls)`.

- Provide `base_logpdf` or `base_pdf`, and either `base_logtails` or at least
  one of `base_cdf`, `base_sf`. Log callbacks take precedence. Provide both
  ordinary probability callbacks if possible; a rounded CDF alone cannot
  recover extremely small survival probabilities.
- `model%pdf(x)`, `%logpdf(x)`, `%cdf(x)`, `%sf(x)`, `%logcdf(x)`, `%logsf(x)`
  evaluate the fitted distribution. `call model%logtails(x,lc,ls)` computes
  both log tails. Values outside support have zero density and exact tails.
- `model%ppf(p)` and `%isf(q)` invert lower/upper probabilities, respectively.
  Beta inversion supplies the more accurate smaller base tail to the
  corresponding optional inverse callback. Without a usable inverse, the
  implementation brackets and bisects in observation space using log tails.
  Probabilities zero and one return the corresponding support endpoint.
- `call model%rvs(draws)` fills a rank-one real64 array by inverse transform
  sampling. Set the intrinsic random seed for reproducibility. The algorithm
  does not allocate an n-element sample to generate each order statistic.
- `call model%support(lower,upper)` returns support boundaries.
- Pure elemental `order_statistic_logtails(logf,logs,n,k,lc,ls)` and
  `order_statistic_logdensity(logf,logs,logpdf,n,k)` provide the same
  transformations directly, without the derived type.

Invalid rank, malformed probabilities and uninitialized evaluations return
NaN. Log tails must be complementary (to rounding accuracy); inconsistent
callbacks are rejected. At finite endpoints where the base density diverges
and the order-statistic formula has the indeterminate form 0 * infinity,
the density returns NaN rather than assuming an incorrect limit. The
implementation models independent, identically distributed continuous
observations only; discrete, dependent and nonidentical observations and
joint distributions of multiple ranks are not implemented. Quantiles are
limited by representable observation values and by the base callback's
accuracy, particularly with finite support. Sampling is exact in law, up
to floating-point and pseudorandom-generator accuracy.

## Example and tests

`example/order_statistics_example.f90` calculates quantiles and simulated
means of the minimum, 50th and maximum observation in a sample of 100
standard normals. It also computes P(maximum > 4), about 0.00316216.

```
python tools/generate_order_statistics_reference.py
python tools/verify_order_statistics_gfortran.py --all --regressions --jobs 4
```

Reference generator requires NumPy, SciPy, mpmath and statsmodels. The
upstream MaxDist demo has import-time output (suppressed by the generator).
There are 815 probability cases, 1440 quantiles plus 205 additional inversions
without quantile callbacks, 9807 scalar checks and 120000 random variates.
The generator checks 208 upstream MaxDist results against the equivalent
independent formulas. References use 70-digit mpmath integration, small-tail
asymptotics and SciPy beta/normal functions, including a high-precision
fallback for inaccurate or failed SciPy inverse-beta calculations. Tests
cover four base laws, n up to 1e9, log probabilities beyond ordinary
floating-point underflow, input validation, copying and finite support.
Maximum scaled log-probability/density error 6.4000e-10 (including billion-
observation cases); maximum scaled quantile error 5.8672e-14. Probability
errors are scaled by max(1,abs(reference)); quantile errors use this scaling
except that positive exponential/uniform quantiles below 0.01 are scaled
by max(tiny(real64),abs(reference)). GNU Fortran 14.2 with runtime checks
was used. FPM was not installed. The integrated verification compiled or
reused 217 library source units and 617 test/example sources. Previous
source files were compared against the preceding ZIP before reusing their
objects. The linker emitted executable-stack warnings for internal
procedure callbacks and existing source units.

## Recommended next development

Implement continuous dependence measures from
`statsmodels.sandbox.distributions.mv_measures`: `mutualinfo_kde`,
`mutualinfo_kde_2sample` (a two-sample KDE KL-divergence estimator), and
`mutualinfo_binned`. Add full-covariance Gaussian kernel density estimation,
Scott/Silverman or user-specified bandwidths, stable log-sum-exp density
evaluation, optional leave-one-out estimation, and robust equal-frequency
or explicit-bin discretization. Reuse existing KDE and information-theory
utilities where possible. This extends dependence analysis to continuous
samples and complements the discrete-probability mutual information
implemented in v0.289.0.
