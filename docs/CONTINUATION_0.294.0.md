# v0.294.0 — Kou double-exponential jump diffusion

## Scope and provenance

Independent MIT implementation motivated by `JumpDiffusionKou` in
`statsmodels.sandbox.tsa.diffusion2` (statsmodels 0.14.6). The upstream class
only simulates paths; its indexing skips the first jump and its time increments
are incorrect for some irregular grids. This implementation uses independent
Poisson counts for the two jump signs and adds analytic moments, characteristic
functions, transition probabilities and conditional maximum likelihood. It
reuses the existing `poisson_random` and adapts the bounded Nelder-Mead fitting
routine from `statsmodels_jump_diffusion`. No external compiled dependency is
introduced. The module `statsmodels_kou_jump_diffusion` is re-exported by
`statsmodels`.

## Model

```
type(kou_jump_model) :: model
model = kou_jump_model(drift,sigma,rate,p,up_scale,down_scale)
```

The log price X has independent increments

    X(t+d)-X(t) = drift*d + sigma*sqrt(d)*Z
                  + sum_{i=1}^{N+} E_i - sum_{j=1}^{N-} F_j

where Z is standard normal, N+ and N- are independent Poisson variables with
means rate*p*d and rate*(1-p)*d, and E_i, F_j are exponential with means
up_scale and down_scale. All components are mutually independent. Scales are
means (not exponential rates), as in the upstream class. Sigma and both scales
must be strictly positive, rate nonnegative, and p in [0,1]. All parameters
must be finite. The drift is the log-price diffusion drift, not the expected
simple return or a risk-neutral compensator. Rate zero reduces to Gaussian
increments, and p=0 or 1 gives a one-sided jump distribution.

`model%valid()` checks parameters. The pure elemental methods `%pdf(r,d)`,
`%logpdf`, `%cdf`, `%sf`, `%logcdf`, `%logsf` take a log-price increment r and
strictly positive interval d. They evaluate the transition law, including both
infinite tails. The distribution of the increment at d=0 is a point mass, so
density and probability methods return NaN at d=0. `%cf(u,d)` evaluates the
characteristic function for real frequency u, with d >= 0:

    exp(d*(i*u*drift - sigma**2*u**2/2
        + rate*(p/(1-i*u*up_scale)+(1-p)/(1+i*u*down_scale)-1))).

`model%cumulants(d)` returns cumulants of orders one through four; the jump
contribution to order j is

    rate*d*j!*(p*up_scale**j+(1-p)*(-down_scale)**j).

`call model%moments(d,mean,variance)` returns the first two. The diffusion
contributes drift*d and sigma**2*d to the first two cumulants. The first four
cumulants and CF at d=0 have their exact degenerate values.

`call model%price_moments(x0,d,mean,variance)` uses initial **price** x0>0,
not its logarithm. If upward jumps are possible, the price mean is infinite
for up_scale >= 1, and the variance is infinite for up_scale >= 1/2. Both
moments are finite for arbitrary down_scale when p=0, and for arbitrary jump
scales when rate=0. Positive infinity is returned for divergent moments.

## Transition probability algorithm and limits

Conditional on the Poisson counts, the positive and negative jump sums are
integer-shape gamma (Erlang) variables. Race their exponential waiting times
until one count is exhausted. Memorylessness gives a remaining signed Erlang
variable. A nonnegative dynamic recursion over the two Poisson counts forms
the weights of the signed Erlang mixture, including the no-jump normal component.
All weights and conditional density/tail calculations are done in log space.

For positive Erlang shape k, write s=sigma*sqrt(d), x=(r-drift*d)/s,
c=s/up_scale, h=x-c. The Gaussian-convolved density multiplied by up_scale
is q(k). Its log is obtained using ratios of the moments
H(j)=integral_0^infinity y**j*phi(y-h)dy. The forward recurrence for ratios is
R(j+1)=h+j/R(j). In the cancellation-prone negative-h regime use the backward
continued fraction R(j)=j/(R(j+1)-h). The positive-jump upper tail equals
Phi(-x)+sum_{j=1}^k q(j), while the lower tail equals sum_{j>k} q(j). The
latter is computed by subtraction only when safe; otherwise a positive tail
series with a geometric bound is used. Negative Erlangs follow by reflection.

To control omitted Poisson terms, choose an exponential tilt t, typically
solving the saddlepoint equation K'(t)=r, and use the upper Poisson tail bounds
under the tilted jump intensities. The tilted Gaussian maximum bounds the
omitted density, and the exponential Markov inequality bounds omitted CDF/SF
terms for the corresponding sign of t. The implementation requires the
estimated omission bound to be below 2e-12 times the computed mixture. It also
bounds the positive Erlang tail series, but the complete calculation is not a
certified floating-point relative-error guarantee. The normal component is
computed directly when rate=0.

There are explicit numerical budgets: at most 512 retained counts per jump
sign, at most 8192 terms in the Erlang tail series, and at most 500000 backward
recurrence steps. Probability evaluation also requires |x| <= 1e7 and
1e-12 <= s/scale <= 1e7 for both jump scales (except the Gaussian limit).
The simulation limit is rate*d <= 10000. Transition probability calculations
can exhaust the count budget well below that simulation limit, particularly
for large intensity or extreme tails. They return NaN when a numerical budget
or relative truncation criterion cannot be satisfied. Ordinary probabilities
can underflow, so use the logarithmic methods for extreme tails. Extreme
floating-point magnitudes of parameters may also overflow or underflow.
Computational cost for the count recursion is quadratic in the retained counts.

## Simulation and fitting

```
paths = model%simulate(x0,t,npaths,positive_counts=pc,negative_counts=nc)
fit = kou_jump_fit(paths(:,1),t,start,free=free,lower=lo,upper=hi)
```

Here x0 is initial **log price**, t is a finite strictly increasing vector,
paths has shape (size(t),npaths), and optional count arrays pc and nc have
shape (size(t)-1,npaths). The result starts at x0, with no discretization error
at the specified time points. Random number generation uses `random_seed`.
Invalid simulation inputs return an empty (0,0) array. The exact compound
Poisson simulation is implemented by summing independent exponential draws.

`model%loglike(x,t)` is the sum of transition log densities given the first
log price. `kou_jump_fit` fits this objective by a bounded local Nelder-Mead
search in transformed coordinates; sigma, rate and jump scales use log
coordinates. The arrays `free`, `lower`, and `upper` have length six and order
(drift,sigma,rate,p,up_scale,down_scale). Defaults are all free, start-dependent
bounds, `max_iter=1500`, `tol=1e-7`. A zero rate can be fixed but not free at
zero. Free positive parameters require positive lower bounds. Probability
bounds are clipped to [0,1]; the free rate upper bound is at most
512/maxval(diff(t)). Inactive parameters are held exactly fixed. Candidate
parameters outside numerical probability budgets are rejected.

The result contains `model`, `loglike`, `converged`, `at_boundary`, `status`
(0 success, 1 invalid start/input, 2 budget exhausted), `message`, `iterations`,
`evaluations`, and `ntrans`. The optimizer is local, mixture likelihoods can
be weakly identified or multimodal, and parameter standard errors are not yet
implemented. Compare several initializations and inspect convergence and
boundary status for real data. A converged result is not proof of a global
optimum. Quantile inversion and option pricing are not included in this release.

## Reproducing tests

```
python tools/generate_kou_reference.py
python tools/verify_kou_gfortran.py --all --jobs 5 --regressions
```

Python uses independent exponentially tilted Fourier inversion (adaptive
SciPy quadrature), analytical cumulants and characteristic functions, and
bounded SciPy optimization with vectorized Gauss-Legendre Fourier density
integration. The fixed-grid fitting references are rechecked by adaptive
quadrature. The test data cover ordinary and extreme log tails, one-sided and
zero jumps, asymmetric jump scales, strong or weak diffusion, and irregular
time intervals. Tests also check reflection, complements, price-moment
existence, simulation means, variances, independent increments, thinning,
empirical characteristic functions, fixed parameters and invalid inputs.
See `example/kou_jump_diffusion_example.f90`.

## Numerical results

GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -fcheck=all`:
307 transition cases, 4912 scalar numerical comparisons and four MLE fits
(including one with all six parameters free) passed. The maximum scaled errors
(absolute error divided by max(1,abs(reference))) were 2.2372e-14 for the
transition cases and 4.9127e-8 for the fitted parameters and likelihoods.
Log-tail benchmarks extend below -125000. Tests of 120000 simulated paths
passed. FPM was not installed in the verification environment.
The full library (215 units) and 613 test/example sources compiled or were
reused after checking the prior source archive. The example converged.

## Recommended next development

Implement generalized Pareto tail modeling and peaks-over-threshold methods,
motivated by `statsmodels.sandbox.distributions.genpareto` and its mean-excess
and threshold conversion utilities. Include stable density/CDF/survival and
quantile methods for positive, negative and zero shape, maximum likelihood
fitting of exceedances, mean-excess plots as numerical outputs, threshold
stability, return levels and tail-risk statistics. Use the conventional
SciPy shape sign by default and document the upstream reversed sign.
