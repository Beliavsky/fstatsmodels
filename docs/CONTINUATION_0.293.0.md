# v0.293.0 — CIR and Heston stochastic volatility

## Scope and provenance

Independent MIT implementation of the Cox–Ingersoll–Ross square-root process,
Heston stochastic volatility and Brownian motion subordinated to an integrated
CIR clock, motivated by `Heston` and `CIRSubordinatedBrownian` in
`statsmodels.sandbox.tsa.diffusion2` (statsmodels 0.14.6). The upstream simulator
uses Euler updates that can produce negative variance and scales the price
innovation by an extra square root of the time increment. The new simulator
uses exact CIR marginal draws and a documented approximate joint construction.
The module `statsmodels_stochastic_volatility` is re-exported by `statsmodels`.
No external compiled dependency is introduced.

## CIR process

`cir_model(kappa,theta,sigma)` describes

    dV = kappa*(theta-V)*dt + sigma*sqrt(V)*dW.

All three parameters must be positive finite. The initial state is nonnegative.
The Feller condition 2*kappa*theta >= sigma**2 is not required. Conditional on
V(t)=x, the law at t+d, d>0, is c*chi-square(df,nc), with

    c = sigma**2*(1-exp(-kappa*d))/(4*kappa)
    df = 4*kappa*theta/sigma**2
    nc = x*exp(-kappa*d)/c.

`%moments(x,d)` returns the conditional mean and variance. `%pdf(y,x,d)`,
`%logpdf`, `%cdf`, `%sf`, `%logcdf`, `%logsf` evaluate the conditional law.
`%draw(x,d)` samples the conditional law (returns x at d=0).
`%simulate(x0,t,npaths)` returns an array of shape (size(t),npaths), with
x0 in row one, on any strictly increasing finite grid. No discretization
approximation is used at grid points for the variance process. Fortran
`random_seed` controls the draws. `%loglike(x,t)` is the conditional
log likelihood given the first observation.

The standalone elemental functions `nc_chisquare_pdf`, `nc_chisquare_logpdf`,
`nc_chisquare_cdf`, `nc_chisquare_sf`, `nc_chisquare_logcdf`, and
`nc_chisquare_logsf` take (x,df,nc). `nc_chisquare_random(df,nc)` uses the
Poisson/gamma mixture. The mixture evaluation starts near its maximum term;
the density uses consecutive-term ratios, while the tails use separately
computed log regularized incomplete gamma functions. Terms are summed outward
until negligible relative to the accumulated sum. The error threshold is not
a certified bound. The implementation limits nc to 2e6, the modal/summation
index to 5e6, and each summation direction to 100000 terms. Inputs that exceed
these computational limits return NaN. Extreme real64 magnitudes may overflow
or underflow, and very small gamma shapes can produce sampled zeros due to
underflow. These limits apply to CIR transition probabilities and simulation,
including the Heston and subordinated Brownian simulations. Ordinary probability
values may underflow while log probabilities remain finite.

## Maximum likelihood

```
fit = cir_fit(x,t,start,free=mask,lower=lo,upper=hi,max_iter=1500,tol=1e-7_dp)
```

`start` is a cir_model. Optional `free(3)` logical mask and real64 lower/upper
bounds are ordered kappa, theta, sigma. All parameters are free by default;
free parameters must have finite strictly positive bounds containing the
starting point. Default bounds are the starting value times exp(-5) and exp(5).
Fixed parameters ignore bounds. Estimation uses bounded Nelder–Mead in log
parameters. `cir_fit_results` contains model, loglike, status, iterations,
evaluations, ntrans, converged, at_boundary and message. Status 0 means local
convergence, 1 invalid input or infeasible start, 2 budget exhaustion. The
likelihood requires strictly positive observed endpoints after the initial
nonnegative observation: zero endpoints require a censored or rounded-data
likelihood, which is not implemented. A converged fit is not guaranteed to be
the global optimum; parameter standard errors are not provided.

## Heston model

`heston_model(variance,mu,rho)` contains a cir_model and specifies

    dS/S = mu*dt + sqrt(V)*dW_S,
    corr(dW_S,dW_V) = rho.

Use -1<=rho<=1. `%cf(u,v0,d)` is the characteristic function of the log-price
increment, not the terminal price. It uses the Heston exponential-affine
Riccati solution in the little-trap representation, with cancellation-aware
small-argument expansions and the discriminant with nonnegative real part.
The implementation supports real u only. Pricing and calibration are not
included.

```
call model%simulate(x0,v0,t,npaths,x,v,substeps=16)
```

x0 is the initial log price; outputs x and v are allocatable real64 matrices
of shape (size(t),npaths). The first row is the given initial value. Every
interval is split into `substeps` equal pieces (default 1). Each variance
endpoint b is drawn exactly from the CIR law given a. For each subinterval,
I is approximated by dt*(a+b)/2. Using the CIR SDE identity, the log return is

    mu*dt - I/2 + rho/sigma*(b-a-kappa*(theta*dt-I))
        + sqrt((1-rho**2)*I)*Z,

where Z is an independent standard normal. This gives nonnegative variance
and the correct correlated stochastic integral identity if I is exact. The
integral is only approximated; joint price/variance simulation is therefore
approximate and may have discretization and martingale bias. Refine substeps
and check convergence for the application. Variance marginals at the grid
points are exact up to floating-point and sampling limitations. No claim of
exact joint Heston simulation or martingale-preserving correction is made.

## CIR-subordinated Brownian motion

```
call cir_subordinated_brownian(cir,mu,sigma,x0,v0,t,npaths,x,tau,v,substeps=16)
```

The clock is the integral of V and is approximated by the nonnegative
trapezoidal integral on the refined grid. The independent Brownian increment
conditional on the clock increment I is mu*I+sigma*sqrt(I)*Z. Output tau
starts at zero and is nondecreasing, and v contains exact CIR endpoint draws.
Here sigma is the Brownian motion volatility, distinct from the CIR sigma.

## Verification

Run from the repository root:

```
python tools/generate_stochastic_volatility_reference.py
python tools/verify_stochastic_volatility_gfortran.py --all --jobs 5 --regressions
```

The reference generator compares against SciPy's noncentral chi-square
and central chi-square distributions, squared shifted normal formulas for
extreme log tails, independently integrated complex Riccati equations for
Heston characteristic functions, and independent conditional MLE optimization.
The test suite also checks positivity, conditional moments, empirical
characteristic functions, clock monotonicity, invalid states and fixed
parameter fits. See `example/stochastic_volatility_example.f90`.

## Next development

Implement the Kou double-exponential jump-diffusion model from
`statsmodels.sandbox.tsa.diffusion2.JumpDiffusionKou`, with exact simulation,
characteristic functions, analytic cumulants, transition probability evaluation
and bounded conditional likelihood estimation. This adds asymmetric exponential
jumps and complements the Merton normal-jump implementation.

### Numerical results

GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -fcheck=all`:
483 noncentral chi-square cases, 558 CIR cases, 750 characteristic-function
cases, nine MLE fits, 6258 scalar numerical comparisons and 210000 simulated
paths passed. Maximum scaled discrepancies (absolute error divided by
max(1,abs(reference))) were 2.843e-13, 1.315e-13, 6.979e-13 and 2.029e-7,
respectively. The full library (214 units) and 611 test/example source files
compiled or were reused from the verified v0.292.0 build. The example
converged. FPM itself was not installed in the verification environment.
