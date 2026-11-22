# v0.81.0 — Gaussian, Student-t, Clayton, Frank, and Gumbel copulas

This release extends **both v0.80.0 FPM variants** without modifying any
existing statistical algorithm. It introduces the MIT-licensed, self-contained
Fortran-2008 module `src/copula.f90`, implementing core functionality
from Python `statsmodels.distributions.copula` (validated against statsmodels
0.14.6 and independent SciPy reference calculations).

## Algorithms implemented

| Family | Parameters | Density | CDF | Sampling | Kendall-tau fitting | Pseudo-ML fitting |
| --- | --- | --- | --- | --- | --- | --- |
| Gaussian | correlation `rho`, or full SPD correlation `corr` | any `k_dim>=2` | bivariate | any `k_dim>=2` | bivariate | bivariate |
| Student-t | `rho`/`corr`, fixed positive `df` | any `k_dim>=2` | bivariate | any `k_dim>=2` | bivariate | bivariate, **fixed `df`** |
| Clayton | `theta>-1` (including negative), with independence limit at 0 | bivariate | bivariate | bivariate | bivariate | bivariate |
| Frank | any finite `theta`, with independence limit at 0 | bivariate | bivariate | bivariate | bivariate | bivariate |
| Gumbel | `theta>=1` | bivariate | bivariate | bivariate | bivariate | bivariate |

For all families: `%pdf(u)`, `%logpdf(u)`, `%cdf(u)` (bivariate),
`%loglik(data)`, `%rvs(nobs,seed)`, `%conditional_cdf(u2,u1)`,
`%conditional_ppf(q,u1)` (bivariate), `%tau()`, and
`%tail_dependence()` (bivariate, ordered `[lower, upper]`).

A `copula_model` has `status=0` if valid; otherwise its `message` describes
invalid parameters. In particular, full elliptical correlation matrices must
be symmetric, positive definite, and have unit diagonal. `cdf` for `k_dim>2`
returns an IEEE NaN rather than an invented multivariate approximation.

## Parameterization

Let `u` and `v` be values in `(0,1)`.

- Gaussian: `z_i = Phi^{-1}(u_i)`; the density is
  `c(u) = |R|^(-1/2) exp[-(z^T R^-1 z - z^T z)/2]`.
- Student-t: `x_i = T_df^{-1}(u_i)` and `c(u)` equals the joint multivariate
  Student-t density divided by the product of its one-dimensional densities.
  The Cholesky factor of `R` is used for evaluation and simulation. Student-t
  tail dependence is `2*T_(df+1)(-sqrt((df+1)*(1-rho)/(1+rho)))` in both tails.
- Clayton: `C(u,v) = max(u^(-theta)+v^(-theta)-1,0)^(-1/theta)` with the zero
  region handled explicitly for negative `theta`; upper tail dependence is
  zero, lower is `2^(-1/theta)` for positive `theta`.
- Frank: `C(u,v) = -log(1 - A(u)A(v)/A(1))/theta` with
  `A(x)=1-exp(-theta*x)`; both tail-dependence coefficients are zero.
- Gumbel: `C(u,v) = exp(-[(-log u)^theta+(-log v)^theta]^(1/theta))`;
  lower tail dependence is zero and upper is `2-2^(1/theta)`.

The bivariate Gaussian CDF uses a **deterministic Plackett one-dimensional
quadrature**. The bivariate Student-t CDF integrates the analytic conditional
Student-t distribution with 96-point Gauss-Legendre quadrature. Student-t
univariate CDF/quantiles use the regularized incomplete beta function and
bracketed inversion. The normal quantile uses Acklam's approximation with a
Newton correction. This module has **no BLAS, LAPACK, SciFort, or NumPy
runtime dependency**.

Conditional inverse transforms provide sampling of all three Archimedean
families, including negative Clayton and Frank dependence. Gaussian sampling
uses Cholesky-correlated normals; Student-t sampling additionally divides by
an independent chi-square variate generated with a gamma sampler. Supplying
`seed` to `%rvs()` calls Fortran's `random_seed` and **resets the global RNG
state**. No claim of bitwise matching Python's random number generator.

## Public Fortran API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : copula_model, copula_fit_results, &
    gaussian_copula, student_t_copula, clayton_copula, &
    frank_copula, gumbel_copula, copula_fit_tau, copula_fit_mle
implicit none
integer, parameter :: dp=real64
type(copula_model) :: model
type(copula_fit_results) :: fit
real(dp), allocatable :: u(:,:)
real(dp) :: pdf, cdf, lower_and_upper(2)
model=student_t_copula(0.6_dp,5.0_dp)
u=model%rvs(200,seed=42)
pdf=model%pdf([0.2_dp,0.7_dp])
cdf=model%cdf([0.2_dp,0.7_dp])
lower_and_upper=model%tail_dependence()
fit=copula_fit_mle(u,'student_t',df=5.0_dp)
if (fit%status/=0) error stop 'Student-t copula fit failed'
print *, fit%model%rho, fit%loglik, pdf, cdf, lower_and_upper
```

Constructors: `gaussian_copula(rho)` or `gaussian_copula(corr)`, where
`corr` is a full real64 `(k,k)` matrix; likewise for
`student_t_copula(rho,df)` or `student_t_copula(corr,df)`.
`clayton_copula(theta)`, `frank_copula(theta)`, and
`gumbel_copula(theta)` are bivariate.

`copula_fit_tau(data,family,df)` estimates the dependence parameter by
**Kendall tau-b**, correctly handling exact ties. The supported family
strings are `gaussian`, `student_t`, `clayton`, `frank`, and `gumbel` (common
capitalized spellings also work). The `data(n,2)` input can be raw
observations for tau fitting. For pseudo-likelihood fitting the input must
already be marginal **pseudo-observations in `(0,1)`**; obtain these by
ranking/transformation outside this module.

`copula_fit_mle(data,family,df)` minimizes negative log likelihood via a
bounded one-dimensional golden-section search. For Frank and Clayton,
positive and negative ranges are both examined, along with the independence
limit. It returns `copula_fit_results`: `model`, `sample_tau`, `loglik`,
`iterations`, `status`, and `message`. The returned log likelihood is a **sum
across observations** rather than a mean. Student-t `df` is **held fixed**;
this release does not optimize `df` jointly with the correlation.

## Numerical verification

Run independently from either package root:

```bash
bash tools/verify_copula_gfortran.sh
```

This creates a fresh temporary GNU Fortran 2008 build of the new module,
`test/test_copula.f90`, and the public-API example against a minimal export
stub. It does not need preexisting Fortran modules or FPM.

The reference file `test/data/copula_reference.txt` is created by
`tools/generate_copula_reference.py` using **statsmodels 0.14.6 and SciPy**.
Tests cover:

- **31 fixed-parameter bivariate configurations**, four CDF/PDF/conditional
  checks per configuration, Kendall tau and tail coefficients.
- **6 multivariate Gaussian/Student-t configurations** in dimension three
  and four, each checking four multivariate densities.
- **8 independent maximum pseudo-likelihood comparisons**, including
  positive and negative dependence, using SciPy bounded optimization.
- Parameter-domain and SPD validation, negative-Clayton support truncation,
  Kendall tau-b with ties, seeded simulation reproducibility, unit-cube
  boundaries and conditional-CDF/quantile inverses.

Results in this release's GNU Fortran 2008 checked build: all tests passed;
maximum absolute log-density discrepancy was `8e-11`, maximum bivariate
CDF difference was `8.4e-7` (Student-t numerical integration), and maximum
pseudo-log-likelihood discrepancy over eight fits was `9e-14`.

**Compatibility caveats:** statsmodels 0.14.6 has numerical defects in some
Frank-copula calculations at large positive or negative parameter values.
In particular, its Kendall tau for `theta=-12` is wildly incorrect, and
its density suffers cancellation at `theta=18`. The fixtures use accurate
independent Debye-function integration and cancellation-resistant Frank
PDF algebra for these cases; they do **not** reproduce the defects.
Statsmodels' multivariate-t CDF uses randomized numerical integration, so
our Student-t CDF uses an independent deterministic SciPy conditional-density
quadrature reference.

## Current limitations

- Copula CDFs and conditional distributions for elliptical `k_dim>2` are not
  implemented. Multivariate elliptical density and simulation **are**.
- Only bivariate Archimedean copulas are implemented; no multivariate
  Archimedean generator derivatives, vine copulas, or arbitrary marginal
  `CopulaDistribution` wrapper yet.
- Student-t `df` is fixed when fitting, with no standard errors for fitted
  parameters. ML has bounded search intervals and can find a boundary
  solution if the optimum lies outside those intervals.
- The small-probability tails of numerical CDFs and inverse CDFs may need
  specialized algorithms for very extreme `u`, very high dimensions, or
  near-singular correlation matrices.
- No tie-adaptive pseudo-likelihood preprocessing; supply `(0,1)` marginal
  pseudo-observations for ML.

The standalone copula tests and GNU Fortran public-API example are verified.
A complete fresh whole-library `fpm test` is still not verified in this
environment because FPM is unavailable. Earlier modules are unchanged.

## Suggested next independent family

`statsmodels.gam.api.GLMGam` with B-splines and penalized iteratively
reweighted least squares (Gaussian, binomial, and Poisson families) would
introduce generalized additive models without repeating an existing
estimator's infrastructure work.
