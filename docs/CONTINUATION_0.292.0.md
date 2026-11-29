# v0.292.0 — variance-gamma and inverse Gaussian Lévy processes

## Scope and provenance

Independent MIT implementation of stochastic-clock Lévy process formulas,
motivated by `VG`, `IG`, `NIG` and `schout2contank` in
`statsmodels.sandbox.tsa.diffusion2` (statsmodels 0.14.6). Public interfaces
are exported by `statsmodels_levy_processes` and `statsmodels`. The original
sandbox provides simulation but not densities or MLE. This implementation
uses independent increments on arbitrary strictly increasing grids; unlike
the sandbox, it does not use the second observation time for the first two
increments, and adds no artificial Gaussian standard deviation offset.
No external compiled dependency is introduced.

## Models and parameterization

`levy_model(family,theta,sigma,kappa,drift)` uses real64 parameters. Family
constants are `levy_vg`, `levy_ig`, and `levy_nig`. Default parameters are
VG, theta=0, sigma=1, kappa=1, drift=0. Require positive finite kappa and
(for VG/NIG) positive finite sigma and finite theta and drift.

For elapsed time d>0, VG and NIG increments are

    X(d) = drift*d + theta*T + sigma*sqrt(T)*Z,   Z ~ N(0,1),

with independent Z and T. VG uses T ~ Gamma(shape=d/kappa, scale=kappa).
NIG uses T ~ IG(mean=d, shape=d**2/kappa), with mean d and variance kappa*d.
For the IG family itself, X(d)=T; theta, sigma, and drift are ignored.
The IG clock has positive increments. These are models of additive states
(e.g. log prices), not automatically compensated risk-neutral price models.
The expected VG or NIG increment is (drift+theta)*d.

- `%valid()` checks parameters.
- `%pdf(x,d)` and `%logpdf(x,d)` evaluate the increment density for d>0.
  The VG density is infinite at x=drift*d when d/kappa<=1/2. IG density
  is zero on the nonpositive half-line. Invalid inputs return NaN.
- `%cf(u,d)` returns E[exp(i*u*X(d))], including d=0. The clock cumulant
  generating functions are -d/kappa*log(1-kappa*z) for VG and
  2*d*z/(1+sqrt(1-2*kappa*z)) for IG/NIG. For VG/NIG use
  z=i*u*theta-sigma**2*u**2/2 and multiply by exp(i*u*drift*d).
- `%cumulants(d)` returns an array of the first four ordinary cumulants,
  i.e. mean, variance, third central moment, fourth central moment minus
  three times variance squared. IG gives d*[1,kappa,3*kappa**2,15*kappa**3].
  VG/NIG cumulants are obtained by composition of clock and Gaussian
  cumulant generating functions.
- `%simulate(x0,t,npaths)` returns paths of shape (size(t),npaths), with
  x0 in row one. Each subsequent row uses the actual time difference.
  Gamma sampling uses Marsaglia–Tsang rejection; IG sampling uses the
  Michael–Schucany–Haas transformation with a rationalized quadratic root.
  No time-discretization approximation is used at grid points. Fortran
  `random_seed` controls the draws. Extremely small gamma shapes may
  produce underflow to zero in double precision.
- `%loglike(x,t)` returns the sum of increment log densities conditional
  on the initial observation, for matching finite vectors x,t.
- `inverse_gaussian_random(mean,shape)`, `inverse_gaussian_logpdf(x,mean,shape)`
  and `inverse_gaussian_cdf(x,mean,shape)` provide standalone IG evaluation
  and sampling, using the usual positive mean and shape parameterization.
  These correspond to SciPy `invgauss(mu=mean/shape, scale=shape)`.
- `schout2contank(alpha,beta,delta,theta,kappa,sigma)` converts the usual
  NIG parameters alpha>|beta| and delta>0 to the stochastic clock convention:
  gamma=sqrt(alpha**2-beta**2), theta=delta*beta/gamma,
  kappa=1/(delta*gamma), sigma=sqrt(delta/gamma). The deterministic drift
  is separate. SciPy NIG parameters for interval d are a=alpha*delta*d,
  b=beta*delta*d, scale=delta*d and loc=drift*d.

## Density integration

The density conditional on T is normal; integrate it against the gamma
or IG density. With y=(x-drift*d)/sigma and h=theta/sigma, the log-clock
integral is proportional to exp(p*log(T)-A*T-B/T), integrated in log(T).
VG has p=d/kappa-1/2, A=1/kappa+h**2/2, B=y**2/2. NIG has p=-1,
A=(1/kappa+h**2)/2, B=(d**2/kappa+y**2)/2. Find the mode using the
positive root of A*T**2-p*T-B=0, avoiding cancellation. On log(T/Tmode),
subtract the maximum exponent, bracket the peak to 42 log units below
it and integrate using segmented 16-point Gauss–Legendre quadrature.
Evaluate the original conditional joint log density at the mode instead
of subtracting large normalization constants, using the existing SciFort
stable log-gamma kernel. For B=0 and p>0 the gamma integral is analytic;
for B=0 and p<=0 it diverges. Quadrature has no certified error bound and
returns NaN if the segment budget is exceeded. At extreme floating-point
magnitudes, input squares, clock parameters, or probability calculations
can overflow or underflow; in particular an increment so small that its
squared standardized value underflows may be treated as the central point.
VG and NIG CDF/quantile methods are not included in this release.

## Conditional maximum likelihood

```
fit = levy_fit(x,t,start,free=mask,lower=lo,upper=hi,max_iter=1500,tol=1e-7_dp)
```

`start` is a levy_model. Optional logical `free(3)` and real64 bounds
`lower(3),upper(3)` have the order theta, sigma, kappa. All three are free
by default for VG/NIG. Bounds are finite, contain the starting values and
have strictly positive lower bounds for free sigma/kappa. Fixed parameters
ignore bounds. The family and deterministic drift stay fixed; drift is not
estimated because VG likelihood can become singular when a centered
increment is zero. VG fitting conservatively rejects any exactly zero
centered increment even if a particular constrained fit would be finite.
For IG only kappa is meaningful; its MLE is
mean((increment-d)**2/increment), clipped to the specified valid interval.
If the optimum is zero and no positive lower bound is supplied, the routine
reports failure instead of returning a degenerate clock.

VG and NIG use scaled bounded Nelder–Mead with logarithmic coordinates
for positive parameters (adapted from the package's Merton optimizer).
The result type `levy_fit_results` contains `model`, `loglike`, `ntrans`,
`status` (0 success, 1 invalid input, 2 iteration budget exhausted),
`iterations`, `evaluations`, `converged`, `at_boundary`, and `message`.
Convergence is local, and the result may depend on initialization and
bounds. Parameter standard errors and inference are not yet implemented.

## Verification

Run from the repository root:

```
python tools/generate_levy_reference.py
python tools/verify_levy_processes_gfortran.py --all --jobs 5 --regressions
```

The reference generator uses SciPy 1.17.0 Bessel K (`kve`), `norminvgauss`,
`invgauss` and independent bounded optimization. It produces 673 finite
transition reference rows and 9 MLE cases, testing fixed and free
parameters, irregular times, asymmetric and symmetric distributions,
small and large clock dispersions, and characteristic functions. The test
also includes 180,000 independent two-interval simulated paths and checks
both increment means, variances, independence and an empirical CF.
Additional tests cover singular VG densities, invalid input, near-Gaussian
limits, the CF semigroup property, and IG fitting bounds.
See `example/levy_processes_example.f90` for simulation and estimation.

## Next development

Add square-root (CIR) and Heston stochastic volatility processes, including
exact noncentral chi-square CIR transitions and positivity-preserving
Heston simulation on irregular grids, motivated by `Heston` and
`CIRSubordinatedBrownian` in the same sandbox module. Distinguish exact CIR
marginal simulation from approximate joint price/variance simulation.

### Numerical results

GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -fcheck=all`:
673 transition cases, nine fits and 6,106 numerical comparisons passed.
Maximum scaled discrepancies (absolute error divided by max(1,abs(reference)))
were 3.012e-14 for transition evaluation and 1.377e-7 for fits. The example
converged. FPM itself was not installed in the verification environment.
