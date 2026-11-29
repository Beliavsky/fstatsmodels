# v0.240.0 — Poisson quantile confidence and tolerance intervals

Implements `statsmodels.stats.rates.confint_quantile_poisson` and
`tolerance_int_poisson` from statsmodels 0.14.6 in `src/rates.f90`. No new
Fortran or FPM dependencies. Both functions are re-exported by the public
`statsmodels` module.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: poisson_rate_interval_result, &
    confint_quantile_poisson, tolerance_int_poisson

type(poisson_rate_interval_result) :: ci
ci = confint_quantile_poisson(35, 20.0_dp, prob=0.95_dp, exposure_new=5.0_dp)
if (ci%status /= 0) error stop 'Quantile confidence interval failed'
print *, ci%lower, ci%upper
ci = tolerance_int_poisson(35, 20.0_dp, prob=0.95_dp, exposure_new=5.0_dp)
if (ci%status /= 0) error stop 'Tolerance interval failed'
print *, ci%lower, ci%upper
```

Both functions return the existing `poisson_rate_interval_result` type
(`status=0` indicates success; `message` describes errors). Endpoints are
integer-valued real(dp) counts, not rates, except for positive IEEE infinity
as the upper endpoint of a `smaller` interval. Both finite endpoints are
included in the interval. The positional argument order is
`count, exposure, prob, exposure_new, method, alpha, alternative`.

- `count` is a nonnegative default integer, the total observed events.
- `exposure` is the positive finite total exposure of the observed count.
- `prob` must be strictly between zero and one. For the quantile CI it is the
  quantile probability and is required. For a tolerance interval it is the
  desired probability content and defaults to 0.95.
- `exposure_new` is finite and nonnegative, defaults to 1, and is expressed in
  the same units as `exposure`. At zero future exposure the count is always
  zero; finite endpoints are zero.
- `method` defaults to `exact-c` (Garwood central gamma confidence limits).
  Unlike Python statsmodels, a method is not mandatory. The existing
  `confint_poisson` retains its own `score` default.
  All eleven existing methods work: `exact-c`, `score`, `wald`, `waldccv`,
  `jeffreys`, `sqrt`, `sqrt-cent`, `sqrt-a`, `sqrt-v`, `sqrt-centcc`, `midp-c`;
  aliases `gamma` and `jeff` also work.
- `alpha` defaults to 0.05, with nominal confidence `1-alpha`. Supported
  range is [1e-12, 1) for two-sided limits and [1e-12, 0.5) for one-sided
  limits (the latter are obtained by doubling alpha in `confint_poisson`).
- `alternative` defaults to `two-sided`. `larger` supplies an upper limit
  (lower endpoint zero); `smaller` supplies a lower limit (upper endpoint
  positive infinity). These names follow statsmodels.
- Validated range: observed counts and the finite predicted mean limits used
  in inversion must not exceed 100,000,000. Quantiles may exceed that number;
  search uses default integers with overflow protection. Out-of-range input
  is reported as a nonzero status, not silently approximated.

## Statistical construction

Let L and U denote lower and upper confidence limits for the Poisson mean
at the new exposure, and Q(p,mu) the smallest nonnegative integer k such
that P_mu(X <= k) >= p. For a two-sided quantile confidence interval return
[Q(prob,L), Q(prob,U)]. The Poisson distribution is stochastically ordered
by its mean, so any confidence interval for the mean maps to one for the
quantile; discreteness can give conservative coverage.

For two-sided content c, return [Q((1-c)/2,L), Q((1+c)/2,U)]. For one-sided
content c, return [0,Q(c,U)] or [Q(1-c,L),infinity], using one-sided mean
confidence limits. When the exact-c mean interval covers the true mean,
the resulting tolerance interval contains at least the specified probability
content. This is not an ordinary prediction interval: it separates the
confidence about the distribution from its probability content. Approximate
rate methods inherit their own coverage limitations; they need not give exact
frequentist confidence. In particular, the zero-count Wald interval collapses
to zero and should not be used for reliable tolerance limits.

## Numerical algorithm and compatibility

The discrete inverse uses a bracketed integer bisection; gamma P and Q are
computed directly in the appropriate tail instead of forming `1-P` when
that would destroy a small probability. The shared gamma functions now
use a stable Stirling/deviance log factor for large shapes, a longer
convergent series and a continued fraction. Exact-c and Jeffreys upper
limits invert the gamma survival function directly, and Poisson PMFs use
the same stable log factor. Older rate-test and interval APIs are unchanged.

Mean limits are computed for unit exposure before safely multiplying by
`exposure_new/exposure`, including extreme exposure scales. Upper-tail
probabilities are preserved when the corresponding CDF probability would
round to one, and for one-sided tolerance limits tiny content probabilities
are never lost by premature subtraction. The central mid-p intervals use
the existing accurately inverted half-PMF-adjusted tails, not Python's
approximate optimizer. At exact discrete CDF jump boundaries, numerical
roundoff in the estimated mean or probability can still move an endpoint
by one count; no exact-arithmetic guarantee is made.

## Validation

`tools/generate_poisson_intervals_reference.py` generates 850 intervals
using statsmodels 0.14.6 and SciPy gamma/Poisson functions, including independent
mid-p root finding. The generator uses a 60-digit mpmath log-PMF anchor and
positive Poisson tail recurrence in the large-mean extreme upper tail, where
SciPy 1.17's incomplete-gamma approximation can give incorrect quantiles.
For example, at mean 42826865.394807659 and probability 0.999999999999, the
upper-tail threshold is 9.9997787828e-13. The correct integer quantile is
42872909 (tail 9.9913639382e-13; preceding count tail 1.0002314986e-12), not
42872805, the value obtained by inverting SciPy's incomplete gamma there.

The fixture includes 799 direct statsmodels matches, 45 upstream differences
(e.g., zero-count mid-p numerical inversion and extreme tails), and six
extreme-exposure cases not sent to Python. All 850 reference intervals and
3,423 status, endpoint and validation checks pass the strict optimized
Fortran test. The fixture is included so Python is not required to run it.

```sh
fpm build
fpm test --target test_poisson_intervals
fpm run --example poisson_intervals_example
```

For reference regeneration, install Python numpy, scipy, statsmodels and
mpmath. See `docs/BUILD_VERIFICATION_0.240.0.md` for build and test results.

## Next development

Implement `statsmodels.discrete._diagnostics_count.test_poisson_dispersion`
and its tests for excess zeros (`test_poisson_zeros`,
`test_poisson_zeroinflation_broek`, `test_poisson_zeroinflation_jh`). These
introduce count-model specification tests for departures from Poisson
dispersion and zero frequencies.
