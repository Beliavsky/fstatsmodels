# Continuation 0.285.0 — multivariate normal and Student-t probabilities

Base: complete v0.284.0 source archive. All original file bytes were checked
against that ZIP before modifications. This release adds a distinct probability
algorithm family based on `statsmodels.sandbox.distributions.multivariate`.

## Public interfaces

`use statsmodels` or `use statsmodels_multivariate_probability`:

- `mvstdnormcdf(lower, upper, corrcoef [,maxpts,abseps,releps,seed,info])`
  returns a standardized normal rectangular probability.
- `mvstdtprob(lower, upper, corrcoef, df [,maxpts,abseps,releps,seed,info])`
  returns the corresponding multivariate Student-t probability. `df` is real
  and positive, and IEEE positive infinity selects the normal limit.
- `mvnormcdf(upper, mu, cov [,lower,maxpts,abseps,releps,seed,info])`
  standardizes nonstandard multivariate normal bounds. `lower` defaults to
  negative infinity in every dimension.
- `mv_rectangle_probability(lower, upper, corrcoef [,df,maxpts,abseps,releps,seed])`
  returns a `mv_probability_result` directly. Omitted `df` selects normal.
- `multivariate_t_rvs(mu, shape, df, draws, status)` generates observations
  into a caller-allocated `(number_of_draws,dimension)` array. `shape` is
  the scale matrix, not the covariance: when `df>2`, covariance is
  `shape*df/(df-2)`. Infinite `df` yields normal draws. Sampling uses the
  intrinsic Fortran random stream and one common chi-square scale per row.

For both standardized scalar-returning functions, `corrcoef` can be a full
correlation matrix, a scalar for dimension two, or a packed lower triangle
by rows (`r21,r31,r32,r41,r42,r43,...`), matching the order actually used by
upstream statsmodels. The unified result-valued function accepts a full
matrix. All bounds are real64 vectors of equal length. Use IEEE infinities
for unbounded limits. Input matrices must be finite, symmetric, positive
definite and, for standardized functions, have unit diagonal. Singular
matrices are not supported. The sampler accepts a positive-definite shape
rather than a correlation matrix.

```fortran
use statsmodels, only : mv_probability_result, mvstdnormcdf, mv_rectangle_probability
! ... declare real(dp) bounds and correlation matrix ...
! type(mv_probability_result) :: info
! p = mvstdnormcdf(lower, upper, corr, maxpts=131072, info=info)
! info = mv_rectangle_probability(lower, upper, corr, df=5.0_dp, seed=891)
```

`mv_probability_result` contains `probability`, `error`, `evaluations`,
`status` and `converged`. Status constants are `mv_prob_success=0`,
`mv_prob_budget=1`, `mv_prob_invalid=2`. Invalid inputs return NaN probability
and error; valid but unconverged numerical integrations return the best
available estimate with status 1. Exact reductions use no integrand
evaluations and return zero estimated quadrature error. Zero-width
rectangles are allowed; reversed bounds are invalid. The default maximum
budget is 131072, with `abseps=1e-6`, `releps=1e-4`. The minimum permitted
budget is eight evaluations. At most `8*floor(maxpts/8)` evaluations are
used. A budget of zero is not an alias for unlimited computation.

## Algorithm and numerical decisions

This is an independent Fortran implementation of the conditional-normal
separation of variables described by Genz (1992), *Numerical computation
of multivariate normal probabilities*, and the normal/chi-square mixture
representation of the multivariate Student-t distribution. It does not
copy the legacy SciPy `mvndst` routine or implement the same integration
algorithm as the upstream sandbox wrapper.

After validating and Cholesky factoring the correlation matrix, remove
unconstrained coordinates, reorder constrained coordinates by their marginal
rectangle probability, and form the reduced Cholesky factor `L`. For each
unit-cube point, sequentially calculate

```
a_i = (lower_i - sum(L_ij*z_j, j<i))/L_ii
b_i = (upper_i - sum(L_ij*z_j, j<i))/L_ii
w_i = Phi(b_i)-Phi(a_i)
z_i = Phi^{-1}(Phi(a_i)+u_i*w_i), i<dimension
integrand = product(w_i)
```

The implementation uses the smaller normal tail and log differences for
same-sign endpoints, central erf differences for small central intervals,
and direct survival probabilities rather than subtracting rounded CDFs.
For Student-t integration, one extra uniform coordinate generates
`W = chi_square(df)/df` through the existing inverse regularized gamma.
Multiply the finite rectangle limits by `sqrt(W)` before the conditional
normal calculation. No tail truncation of the mixing distribution is
required. Diagonal Student-t probabilities still need integration over
this common scale; they use a one-dimensional quadrature. When every
constraint is a zero-threshold half-line, signs are independent of the
positive mixing scale and the normal integrator is sufficient.

Independent normal rectangles, empty or fully unbounded rectangles,
univariate marginals, and two- or three-dimensional zero-threshold
orthants have analytic reductions. For the latter use the sign-adjusted
correlations and the arcsine orthant identity. Narrow central t intervals
use the incomplete beta representation, avoiding cancellation around
probability 1/2.

The integrator uses eight independently pseudorandomly shifted Halton
sequences, with prime bases and a local Park-Miller generator for shifts.
It does not alter the user's intrinsic random stream. Start with 128
points per replicate when the budget permits, then double and reuse all
previous integrand evaluations until the budget is exhausted or

```
error <= max(abseps, releps*probability)
```

where `error` is three times the between-replicate standard error. No
convergence is reported from an all-zero sampled integrand or with fewer
than 128 points per replicate. Changing `seed` changes the shifts; the
same seed reproduces the same sequence. This is a heuristic estimate, not
a certified bound. It is possible for correlated replicate errors, rare
events, or difficult high-dimensional integrands to cause underestimation.
Increase the budget, choose appropriate absolute and relative tolerances,
and repeat using different seeds for demanding probabilities. Tiny
probabilities can underflow; extreme finite df, almost singular matrices,
and very high dimensions are not exhaustively tested. Plain shifted Halton
sequences can lose efficiency in high dimension. No special high-dimensional
pivoting or minimax tilting is implemented. Avoid unsafe floating-point
optimization flags. The Student-t sampler uses a log-space Marsaglia–Tsang
gamma variate to form the common scale and can overflow for extremely
heavy-tailed distributions.

## Verification

`tools/generate_multivariate_probability_reference.py` generates 109 cases:
46 exact references and 63 numerical references. These include original
coordinate bivariate conditional quadrature (normal and t), independent
one-factor normal quadrature, diagonal-t mixture quadrature and nine
current SciPy multivariate CDF references with larger integration budgets.
The grid covers dimensions 1–10, dense correlations through dimension 8,
finite/open bounds, heavy tails (`df=0.5`), and zero-threshold sign formulas.
The reference generator uses SciPy 1.17.0. The statsmodels 0.14.6 wrapper
cannot be executed with this SciPy installation because `mvndst` was
removed; direct numerical wrapper comparisons were not claimed.

`test/test_multivariate_probability.f90` passed all 109 cases using
`maxpts=65536`, `abseps=2e-6`, `releps=5e-5`, seed 936. The maximum
absolute errors were 4.44089e-16 for exact paths and 3.23445e-5 for
numerical paths. The numerical acceptance threshold was independently
specified as `max(8e-5,8e-4*reference)`; 17 numerical cases reported
convergence and 46 exhausted the budget. One of the 63 actual errors
exceeded the reported error estimate (maximum ratio 1.01631), illustrating
why the error is not a bound. Additional tests passed API overloads,
location-scale standardization, permutation and reflection, repeatability,
RNG isolation, exact normal tails near 4.9e-198, narrow central intervals,
invalid inputs and 200000 random draws using empirical location,
covariance and rectangle probability checks.

GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -fcheck=all -O0`,
verified 206 library source units and 595 test/example sources, using the
previous checked objects for byte-identical sources and recompiling the
new module and umbrella module. 459 new/dependent tests and examples
compiled. The new example executed successfully. Nine earlier runtime
regression suites passed: skew distributions, transformed distributions,
binned distributions, maximum spacings, orthogonal-series density,
distribution-quantile GMM, kernel ridge, discretized MLE and general GMM.
FPM was unavailable; this was not a full runtime run of every example and
test. Existing callback objects produced GNU linker executable-stack warnings.

```sh
fpm test --target test_multivariate_probability
fpm run --example multivariate_probability_example
python tools/verify_multivariate_probability_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement panel-data regression from `statsmodels.sandbox.panel.panelmod`,
including pooled OLS, between estimators and fixed-effects within estimation,
with arbitrary panel identifiers, unbalanced panels, one- and two-way
fixed effects, cluster-robust inference, and rank checks for absorbed
regressors. Subsequently extend the unfinished upstream random-effects
path using variance-component estimates, quasi-demeaning and the covariance
structure from `repanel_cov`. This adds a distinct econometric model family.
