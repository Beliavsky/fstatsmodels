# v0.284.0 — Azzalini skew-normal and skew-t distributions

## Scope and source

`src/skew_distributions.f90` independently implements the skew-normal and
Azzalini–Capitanio skew-t distributions defined by `SkewNorm_gen` and
`ACSkewT_gen` in `statsmodels.sandbox.distributions.extras` (0.14.6).
The skew-t distribution is distinct from Hansen's skew-t. The implementation
adds stable log probabilities, analytic summary moments, numerical quantiles
and portable random draws. It reuses the bundled SciFort normal, Student t,
incomplete beta and logarithmic beta/math routines without changing them.

For the standardized variate `z=(x-loc)/scale`, the densities before the
location-scale Jacobian are

```
skew-normal: 2 phi(z) Phi(alpha*z)
skew-t:      2 t_pdf(z,df) t_cdf(alpha*z*sqrt((df+1)/(df+z**2)),df+1)
```

## API

All interfaces are exported from `statsmodels` and are available directly
from `statsmodels_skew_distributions`. The skew-normal signatures are

```fortran
v = skewnorm_pdf(x,alpha[,loc,scale])
v = skewnorm_logpdf(x,alpha[,loc,scale])
v = skewnorm_cdf(x,alpha[,loc,scale])
v = skewnorm_sf(x,alpha[,loc,scale])
v = skewnorm_logcdf(x,alpha[,loc,scale])
v = skewnorm_logsf(x,alpha[,loc,scale])
x = skewnorm_ppf(p,alpha[,loc,scale])
x = skewnorm_isf(p,alpha[,loc,scale])
s = skewnorm_stats(alpha[,loc,scale])
y = skewnorm_rvs(n,alpha[,loc,scale])
```

Replace the `skewnorm_` prefix with `acskewt_` and insert the real degrees
of freedom `df` immediately before `alpha` for skew-t. In the `stats`
method it is the first argument. All real arguments are `real(real64)`.
`alpha` must be finite; either sign is accepted. `loc` defaults to zero
and `scale` to one; scale must be positive and both must be finite.
`df>0` may be nonintegral or positive infinity (the skew-normal limit).
`alpha=0` yields the corresponding symmetric distribution. All evaluation,
quantile and statistics functions are pure elemental, so conformable array
arguments can be used. Random draw functions return a length-`n` rank-one
array (`n` is a nonnegative default integer) and use the processor's
`random_number` state, controlled by `random_seed`.

`skew_distribution_stats` has fields `mean`, `variance`, `skewness`, and
`excess_kurtosis`. The latter two are standardized central moments, with
three subtracted from ordinary kurtosis. For skew-t, the mean exists for
`df>1`, the variance for `df>2`, the third central moment for `df>3`, and
the fourth for `df>4`. If `df<=1`, all summary moments are NaN. When
`1<df<=2`, variance is positive infinity and the higher moments are NaN.
For `2<df<=4`, excess kurtosis is positive infinity; skewness is NaN if
`df<=3`. Invalid arguments give IEEE quiet NaNs. Quantile probabilities
outside [0,1] are invalid, and endpoint probabilities return signed
infinity. There is no separate convergence/status argument for quantiles.

Example:

```fortran
use iso_fortran_env, only : real64
use statsmodels, only : skewnorm_ppf, acskewt_stats, acskewt_rvs, skew_distribution_stats
implicit none
integer, parameter :: dp = real64
type(skew_distribution_stats) :: moments
real(dp) :: x(1000)
print *, skewnorm_ppf(0.95_dp,3.0_dp)
moments = acskewt_stats(5.0_dp,2.0_dp)
x = acskewt_rvs(size(x),5.0_dp,2.0_dp)
```

The CDF and log-tail functions can be adapted to the callbacks used by
`dist_quantiles_gmm_fit`, `mps_fit` and `fitbinned`. For unconstrained
fitting, transform scale and degrees of freedom using positive parameter
maps as appropriate.

## Numerical methods

Both families satisfy reflection in the skewness parameter and
`f(z;alpha)+f(z;-alpha)=2*f_symmetric(z)`. The smaller restrictive tail
is computed by integrating a positive scaled density, using adaptive
8-point Gauss–Legendre quadrature on expanding intervals. The normal
integrand uses a scaled complementary error function and analytic
exponential differences. For skew-t, the substitution
`z=sqrt(df)*sinh(v)` turns the polynomial decay into exponential decay,
including for degrees of freedom less than one. This avoids truncating
long tails in the original coordinate. The complementary calculations
use log differences, log sums and the central probability of the
symmetric distribution; small probabilities need not be formed by
subtracting two nearly equal ordinary probabilities. The CDF at zero
uses the exact `atan` formula with a reciprocal argument when appropriate.
Quantiles use a doubling bracket and bisection of the smaller log tail,
with direct SciFort quantiles for `alpha=0`.

For moments, let `delta=alpha/hypot(1,alpha)` and `Z` be a standardized
skew-normal. Its first four raw moments are `sqrt(2/pi)*delta`, 1,
`sqrt(2/pi)*delta*(3-delta**2)` and 3. For finite `df`, write the skew-t as
`Z*sqrt(df/V)` with independent chi-square `V` having `df` degrees of
freedom. Its raw moment of order `k` is the corresponding skew-normal
moment times `(df/2)**(k/2)*Gamma((df-k)/2)/Gamma(df/2)`, for `df>k`.
The implementation evaluates these factors using log beta and stable
rational formulas. Random generation uses the normal absolute-value
representation and a Marsaglia–Tsang gamma sampler in logarithmic form
for the chi-square scale mixture.

## Limitations

CDF evaluation requires numerical quadrature for nonzero skewness and
quantiles require repeated CDF evaluations. Quadrature is adaptive with
finite subdivision and tail cutoffs; it is not a certified error bound.
The tested parameter range is broad but finite (the reference grid covers
`0.25<=df<=80` and `abs(alpha)<=30`, in addition to the normal limit and
selected extreme-tail cases). Arbitrarily extreme finite degrees of
freedom or skewness, standardized values that overflow, and quantiles
outside binary64 range can lose precision or return infinities. Do not
use unsafe floating-point optimization flags. Random draws with very
small degrees of freedom can overflow because the mathematical
sample may exceed the floating-point range. Random streams are not
required to match Python or to be identical across Fortran compilers.
The module provides distribution functions, not a dedicated skew-normal
or skew-t maximum likelihood optimizer.

## Verification

`tools/generate_skew_distributions_reference.py` generates independent
SciPy density and original-coordinate quadrature references, 539 direct
upstream PDF comparisons and 29 SciPy skew-normal CDF comparisons.
`test/test_skew_distributions.f90` compares 546 evaluation cases, 77
moment cases, and 243 quantile inversions (4,383 scalar numerical checks).
Maximum scaled error `abs(actual-reference)/(1+abs(reference))` was
2.98936e-13. Additional tests check invalid arguments, probability
endpoints, reflection, the infinite-df limit, log probabilities below
ordinary underflow, quantiles for probabilities as small as 1e-300,
and 300,000 random variates across two seeded distribution samples
using empirical means, variances and CDFs.

GNU Fortran 14.2 (`-std=f2018 -Werror=implicit-interface -fcheck=all`)
verified 205 library units and 593 test/example sources, reusing unchanged
objects after checking the base source tree against the v0.283.0 ZIP.
The 457 new/dependent test and example files compiled. Eight earlier
runtime suites passed: transformed distributions, binned distributions,
maximum spacings, orthogonal-series density, distribution-quantile GMM,
kernel ridge, discretized MLE and general GMM. The new example executed
successfully. FPM was unavailable. The existing internal callback code
produced GNU ld executable-stack warnings. This was not a full runtime
run of every test/example in the package.

```sh
fpm test --target test_skew_distributions
fpm run --example skew_distributions_example
python tools/verify_skew_distributions_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement `statsmodels.sandbox.distributions.multivariate.mvstdnormcdf`
and `mvstdtprob`, with multivariate normal and Student-t rectangular
probabilities for arbitrary positive-definite correlation matrices,
finite or infinite integration limits, randomized quasi-Monte Carlo
integration with numerical error estimates, and multivariate-t random
sampling. This extends the existing bivariate copula and univariate
distribution routines to general multivariate probability calculations.
