# v0.290.0 — continuous-time scalar diffusion models

## Scope

Independent MIT implementation of standard scalar stochastic differential
equations, motivated by `statsmodels.sandbox.tsa.diffusion` in statsmodels
0.14.6. Available through `statsmodels_diffusion` and the umbrella
`statsmodels` module. No new external compiled dependency is required.
All real arguments use `real(real64)`.

Construct `diffusion_model(family,mu,sigma,kappa)` (keyword arguments are
also supported). The family constants and model definitions are:

| Constant | Stochastic differential equation |
|---|---|
| `diffusion_arithmetic` | dX = mu dt + sigma dW |
| `diffusion_geometric` | dX = mu X dt + sigma X dW |
| `diffusion_ou` | dX = kappa (mu-X) dt + sigma dW |
| `diffusion_schwartz` | dX = kappa (mu-log(X)) X dt + sigma X dW |

The last equation is the Schwartz one-factor commodity-price model, with
mu the drift target in the price SDE, **not** the long-run mean of log price.
For positive kappa its log-price mean reverts to mu-sigma^2/(2*kappa).
The log models require strictly positive starting states. Sigma and kappa
must be finite and nonnegative; kappa is ignored by the Brownian families.
Kappa=0 is supported for exact transitions, including the Ito correction
in the Schwartz model. Standard Wiener motion is the arithmetic family
with mu=0, sigma=1.

## Public interfaces

- `model%transition(x,dt,mean,sd)` returns conditional Gaussian parameters
  for X (arithmetic/OU) or log(X) (geometric/Schwartz). For mean reversion,
  the integral of exp(-kappa*s) over [0,dt] is computed with `expm1_safe`,
  with a continuous limit at kappa=0. The conditional innovation variance
  is sigma^2 times the same integral with twice the decay rate.
- `model%moments(x,dt,mean,variance)` returns level-scale moments, using
  the lognormal moment formulas for positive-price models.
- `model%pdf(y,x,dt)`, `%logpdf(y,x,dt)`, `%cdf(y,x,dt)` and
  `%ppf(p,x,dt)` evaluate the conditional level-scale distribution, including
  the log-price Jacobian. Lognormal CDF and PDF vanish for y<=0. At zero
  elapsed time or zero volatility the distribution is a point mass;
  density calls return NaN rather than treating it as an ordinary density.
- `model%simulate(x0,t,npaths,normals)` generates exact paths on a finite,
  strictly increasing time grid, including the starting state in row one.
  Arrays have shape `(size(t),npaths)` (time is the first index). Optional
  supplied independent standard normals have shape `(size(t)-1,npaths)`;
  otherwise Box-Muller normal draws use the Fortran intrinsic RNG. Supply
  normals for deterministic cross-language comparisons, or seed the RNG
  explicitly for reproducibility within a compiler/runtime.
- `brownian_bridge_moments(x0,x1,t0,t1,t,sigma,mean,variance)` evaluates
  marginal bridge moments. `brownian_bridge_simulate(x0,x1,t,sigma,npaths,
  normals)` generates paths conditional on both fixed endpoints, including
  them exactly. Uses the sequential conditional Gaussian formula with
  variance sigma^2 * (t_i-t_{i-1}) * (t_end-t_i)/(t_end-t_{i-1}).
  The final supplied innovation is unused, by construction.
- `euler_maruyama(x0,t,npaths,drift,volatility,normals)` uses user-defined
  scalar `diffusion_coefficient(t,x)` functions, the left endpoint of each
  interval, and the same array conventions. This is an approximate solver,
  not a positivity-preserving discretization or adaptive integrator.

Invalid distribution parameters/arguments produce IEEE NaNs; malformed
simulation inputs return a zero-by-zero array. Extreme parameter values
may overflow/underflow on the level scale. The simulation routines retain
all paths in memory and do not implement streaming simulation.

## Conditional maximum likelihood

`diffusion_fit(x,t,family,kappa_min,kappa_max)` returns
`diffusion_fit_results` with `%model`, `%loglike`, `%ntrans`, `%evaluations`,
`%drift_intercept`, `%at_boundary`, `%status` (0 on success) and `%message`.
At least four finite observations with strictly increasing times are
required. Constant observations and nonpositive fitted variances are
rejected. No stationary-initial-distribution likelihood term is included.
The initial observation is conditioned on.

On the appropriate level/log scale, write dY=(a-kY)dt+sigma dW. Conditional
mean is exp(-k*dt)Y_previous+a*g, where g is the decay integral. The
innovation variance is sigma^2*v, with v the decay integral at rate 2k.
For each k, weighted least squares profiles out a, and the residual sum of
squares divided by the number of transitions estimates sigma^2. For the
Brownian families k=0 is fixed and the estimates are closed form. For OU
and Schwartz, a 129-point log-spaced search and golden-section refinement
of grid-local minima profile k in the strictly positive interval
[kappa_min,kappa_max]. Defaults are 1e-8/max(dt) and 20/min(dt). Boundary
fits are flagged. An excessively wide interval can contain weakly
identified regions; the search is not a proof of global optimality.
For Schwartz, the drift target is recovered as (a+sigma^2/2)/k.
Likelihood includes the log-price Jacobian when appropriate. No parameter
standard errors, bias corrections, measurement error, explosive negative
mean-reversion coefficients, or multi-series pooled fitting are implemented.

## Differences from upstream

Upstream arithmetic Brownian simulation uses method objects instead of
calling them and omits the dt multiplier in the drift; some exact
simulations ignore the initial state. The OU exact transition formula is
retained, while the exact paths use additive noise and the correct initial
value. The Schwartz transition is lognormal with log-scale Gaussian mean
and standard deviation and includes the Ito correction. Bridge variance
works for arbitrary start/end times, without dividing by zero at the final
endpoint. Euler-Maruyama multiplies drift by dt and diffusion by sqrt(dt),
correctly includes all intervals, and supports time-dependent callbacks.
The conditional MLE extends upstream's least-squares-only fit routines.

## Verification

`tools/generate_diffusion_reference.py` generates 1440 transition cases
from SciPy normal/lognormal distributions and 96 conditional likelihood
fits using independent weighted least squares and SciPy scalar
optimization. It performs 72 direct upstream OU transition comparisons.
The Fortran test checks conditional moments, densities, probabilities,
quantiles and likelihood fits, including irregular observation times and
near-zero mean reversion. It additionally checks 250000 simulated paths,
bridge covariance and endpoints, common-innovation EM, and invalid inputs.
The 12102 scalar checks passed, with maximum scaled discrepancies
(abs(error)/max(1,abs(reference))) of 1.732e-13 for transitions and
1.848e-7 for fitted quantities. The full build compiled or reused all
211 library units and 605 test/example source files.

```sh
python tools/generate_diffusion_reference.py
python tools/verify_diffusion_gfortran.py --all --regressions --jobs 4
```

See `example/diffusion_example.f90` for a seeded OU simulation and MLE.
FPM was not installed in the verification environment; GNU Fortran 14.2
with explicit-interface and runtime checks was used instead.

## Recommended next development

Implement `CompoundPoisson` from `statsmodels.sandbox.tsa.diffusion`,
including arbitrary jump-size callbacks, compound-Poisson moments,
exact path simulation and independent-increment probabilities for common
jump laws. Extend to Merton jump-diffusion transitions and likelihoods
where feasible. This would add a distinct discontinuous stochastic-process
family rather than continuing to refine the scalar diffusion estimators.
