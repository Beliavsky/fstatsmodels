# v0.291.0 — compound Poisson and Merton jump-diffusion processes

## Scope and provenance

Independent MIT implementation of the standard compound-Poisson and Merton
normal-jump process formulas. Motivated by `CompoundPoisson` in
`statsmodels.sandbox.tsa.diffusion` and `JumpDiffusionMerton` in
`statsmodels.sandbox.tsa.diffusion2` (statsmodels 0.14.6). Public interfaces
are available in `statsmodels_jump_diffusion` and the umbrella module
`statsmodels`. All real and complex quantities use `real64`. No new
compiled dependency is required.

Unlike the upstream compound-Poisson class, which generates independent
sums of random jumps, the new implementation also constructs cumulative
paths on arbitrary strictly increasing finite time grids. A two-point
grid returns independent compound-Poisson sums in its final row. The
Merton implementation samples independent increments directly, avoiding
upstream's jump-event indexing problems and its special first-interval
handling. In particular, the first jump is not accidentally dropped.

## Compound Poisson

For intensity `rate` and elapsed time `dt`, the jump count is Poisson with
mean `rate*dt`. Conditional on this count, independent jump sizes are
summed. There is no time-discretization error at requested grid points.

- `poisson_random(lambda)` returns an integer exact-distribution random
  draw, using product inversion for lambda < 30, and Hoermann's PTRS
  transformed rejection method otherwise. The supported range is
  0 <= lambda <= 10000; invalid input returns -1. Reference: W. Hoermann,
  "The transformed rejection method for generating Poisson random
  variables", Insurance: Mathematics and Economics 12 (1993), 39–45.
- `compound_poisson_simulate(rate,t,npaths,jump,x0,counts)` returns paths
  with shape `(size(t),npaths)`. The starting state (default zero) appears
  in row one. `jump()` is a user-defined scalar `compound_jump_callback`
  returning independent draws, one per jump. Optional allocatable integer
  `counts` has shape `(size(t)-1,npaths)` and returns per-interval counts.
  Multiple independent processes with different jump laws can be obtained
  by calling the function separately. A malformed grid/argument returns
  an empty array. The rate is nonnegative, and each expected interval
  count is at most 10000. The routine does not simulate individual jump
  arrival timestamps between the observation times.
- `compound_poisson_cumulants(rate,dt,jump_raw_moments)` returns cumulants
  `rate*dt*E[J**k]`, for the supplied vector of raw moments of orders
  1 through size(vector). The second cumulant is the variance. Moment
  finiteness is the caller's responsibility.
- `compound_poisson_cf(u,rate,dt,jump_cf)` returns
  `exp(rate*dt*(jump_cf(u)-1))` where the callback returns the complex
  characteristic function of the jump distribution at u.

Use the Fortran intrinsic `random_seed` to reproduce draws within a given
runtime. The general jump callback can implement discrete or continuous
laws; its evaluations and finite values are the user's responsibility.

## Merton normal-jump process

`merton_jump_model(drift,sigma,rate,jump_mean,jump_sd)` represents

    dX = drift dt + sigma dW + J dN,    J ~ N(jump_mean,jump_sd**2).

Here X is **log price**, not level price. `drift` is the deterministic log
price drift excluding jumps. It is not the expected simple-return drift;
there is no implicit Ito or risk-neutral compensator. The expected log
return per unit time is `drift+rate*jump_mean`. Require sigma > 0, rate >= 0,
jump_sd >= 0, and finite parameters. A zero jump standard deviation gives
fixed-size jumps. A zero rate reduces to Gaussian log returns. Pure jump
processes with no Brownian component can have atoms, and are not handled
by the Merton continuous density; use the compound-Poisson routines instead.

- `%pdf(r,dt)`, `%logpdf(r,dt)`, `%cdf(r,dt)`, `%sf(r,dt)`,
  `%logcdf(r,dt)`, `%logsf(r,dt)` evaluate the increment distribution at
  log return r. These functions are pure elemental. For level price y>0
  from initial price x>0, substitute `r=log(y)-log(x)` and divide the
  density by y (subtract log(y) from the log density).
- `%cumulants(dt)` returns the first four cumulants of the log return,
  and `%moments(dt,mean,variance)` returns the first two. The normal
  component contributes drift*dt and sigma**2*dt, and the jump component
  contributes the first four normal raw moments times rate*dt.
- `%price_moments(x0,dt,mean,variance)` returns the level-price mean and
  variance from positive **level** price x0. With
  `K(z)=dt*(drift*z + sigma**2*z**2/2 + rate*expm1(jump_mean*z + jump_sd**2*z**2/2))`,
  these are `x0*exp(K(1))` and `x0**2*exp(2*K(1))*expm1(K(2)-2*K(1))`.
- `%cf(u,dt)` returns the log-increment characteristic function, with a
  stable complex exp-minus-one calculation near the origin.
- `%simulate(x0,t,npaths,counts)` returns exact log-price paths, including
  initial **log** price x0 in row one and optional per-interval counts.
  Given a Poisson count n, sample one Gaussian with mean
  `drift*dt+n*jump_mean` and variance `sigma**2*dt+n*jump_sd**2`.
- `%loglike(x,t)` returns the conditional log likelihood for observed
  log prices x, conditioning on the first value. Uses actual time gaps.

Mixture evaluation sums Poisson-weighted normal densities or probabilities
in log space, with compensated recurrence for the log weights. Once the
count exceeds the mode, the omitted Poisson mass is bounded by the first
omitted mass divided by `1-lambda/(n+2)`. Multiply this by the no-jump
normal density peak for a density upper bound, or by one for probability.
The summation stops when that upper bound is below 2e-14 times the
accumulated sum (ignoring floating-point error). The larger tail is
computed using the complement of the smaller tail for accurate log
probabilities near zero. Limits are expected count <= 10000 and 100000
mixture terms; a failure to achieve the truncation criterion returns NaN.
For dt=0 the return is a point mass at zero: CDF/SF have the corresponding
step functions and ordinary density calls return NaN. Extreme input
magnitudes can still exceed floating-point range. Level-price moments
can overflow. No direct support for quantile inversion is included yet.

## Conditional maximum likelihood

```
fit = merton_jump_fit(x,t,start,free=mask,lower=lo,upper=hi,max_iter=1500,tol=1e-7_dp)
```

`start` is a valid `merton_jump_model`; x contains log prices. `free`,
`lower`, `upper` are five-element arrays in parameter order (drift, sigma,
rate, jump_mean, jump_sd). Optional logical mask defaults to all true;
fixed parameters remain unchanged, and bounds are checked for free
parameters. Free sigma, rate and jump_sd must have strictly positive
starts and lower bounds because they are optimized on a log scale. Set
rate or jump_sd to zero and fix that parameter to obtain a boundary model.
Default bounds for positive free parameters are start*exp(-8) to
start*exp(8), with the intensity upper bound additionally restricted by
the maximum observed time gap. Drift and jump-mean bounds are centered
on their starts with widths determined by the observed increments and
initial volatility/jump scale. Use substantive physical-unit bounds to
avoid poorly identified or near-degenerate solutions. All-fixed fitting
simply evaluates the conditional likelihood.

The implementation uses bounded Nelder-Mead in scaled/transformed
coordinates. `fit%model`, `%loglike`, `%ntrans`, `%iterations`,
`%evaluations`, `%converged`, `%at_boundary`, `%status` and `%message`
provide estimates and diagnostics. Status 0 is successful local simplex
termination (or all-fixed evaluation), 1 invalid input, 2 iteration
budget exhausted. The boundary flag uses a transformed-coordinate
proximity tolerance. The local stopping criterion does not prove
stationarity or global optimality, especially with a simplex collapsed
at a bound. Jump intensity and jump sizes can be weakly identified;
Gaussian mixtures can also have near-degenerate likelihood peaks. Use
multiple starts and inspect the likelihood and boundary flag. Standard
errors, confidence intervals, model selection and pricing of derivatives
are not implemented. No optimization over jump-arrival timestamps is
needed; the likelihood marginalizes the latent counts exactly up to the
mixture truncation tolerance.

## Verification

`tools/generate_jump_diffusion_reference.py` constructs 473 transition
cases and eight conditional likelihood fits with independent SciPy
Poisson and normal distributions, a deliberately extended summation
range, and L-BFGS-B plus Nelder-Mead optimization. Two fits estimate all
five parameters; the other cases check fixed parameters and subsets.
The tests cover zero and very small intensity, deterministic jumps,
positive/negative jumps, high expected counts up to 10000, extreme tail
log probabilities, irregular time intervals, and Gaussian limits.
The test also checks 560000 Poisson random draws, 80000 custom compound
Poisson paths and 80000 Merton paths, plus deterministic edge cases,
invalid inputs, boundary fits and exhausted iteration budgets.

6209 scalar checks passed. Maximum scaled discrepancies
(abs(error)/max(1,abs(reference))) were 5.3766e-12 for transition
quantities and 1.1298e-8 for fits. The upstream simulation code was
inspected for compatibility, but direct exact-output comparisons were
not used because random generators and path conventions differ.

```sh
python tools/generate_jump_diffusion_reference.py
python tools/verify_jump_diffusion_gfortran.py --all --regressions --jobs 3
```

See `example/jump_diffusion_example.f90` for full Merton fitting and
custom exponential-jump simulation. The example converges successfully.
All 212 library source units and 607 test/example source files compiled
or were reused from the fresh compilation of this archive; 13 earlier
runtime regression suites passed. GNU Fortran 14.2 with explicit-interface
and runtime checks was used; FPM was not available. The linker emitted
executable-stack warnings for some objects, including callback examples.

## Recommended next development

Implement the variance-gamma (VG), inverse Gaussian (IG) and normal
inverse Gaussian (NIG) Lévy processes from `statsmodels.sandbox.tsa.diffusion2`,
starting with VG exact gamma-subordination simulation, increment densities,
characteristic functions, moments, and likelihood estimation. These add
infinite-activity jump processes rather than just refining Merton's
finite-activity model. Subsequently consider `JumpDiffusionKou` and
stochastic-volatility models such as Heston.
