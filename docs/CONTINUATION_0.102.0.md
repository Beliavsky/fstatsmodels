# Continuation v0.102.0 — Bayesian Gaussian multiple imputation

Date: 2026-11-16. This release adds the separate
`statsmodels.imputation.bayes_mi.BayesGaussMI` algorithm family to the
original NumPy-backed and SciFort-backed portable Fortran FPM packages.
The new source is `src/bayes_mi.f90`. It is independent Fortran 2008,
using only intrinsic linear algebra and the previously implemented MICE pooling
routines. No additional BLAS, LAPACK, or other external dependencies are required.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : bayes_gauss_mi, bayes_gauss_initialize, &
    bayes_gauss_fit, mice_pooled_results
implicit none
integer, parameter :: dp = real64
real(dp) :: x(150,3)
type(bayes_gauss_mi) :: imp
type(mice_pooled_results) :: pooled
! Fill x with data; represent missing values by IEEE quiet NaNs.
imp = bayes_gauss_initialize(x,seed=20261116)
if (imp%status /= 0) error stop 'Invalid Bayesian imputation input'
pooled = bayes_gauss_fit(imp,response=3,predictors=[1,2], &
    n_burnin=20,n_imputations=12,n_skip=3)
if (pooled%status /= 0) error stop 'Bayesian Gaussian MI failed'
print *, pooled%params, pooled%std_errors, pooled%fraction_missing
```

`bayes_gauss_initialize(x,seed,mean_prior,cov_prior,cov_prior_df)` accepts an
`n`-by-`p` real64 data matrix. Missing entries are IEEE NaNs, while nonmissing
entries must be finite. A completely missing *row* is valid; an entirely
missing column is rejected. The initial mean is the observed mean of each
column, and the initial covariance is the identity. Missing values remain
NaN until the first `update_data` call, matching Python statsmodels.

`mean_prior(p,p)` is the zero-centered Gaussian **mean-prior covariance**;
`cov_prior(p,p)` is the positive-definite inverse-Wishart **scale matrix**.
Both default to identity matrices. The `cov_prior_df` contribution defaults
to 1, as in statsmodels; the conditional inverse-Wishart sampling uses
`df = ceiling(n + cov_prior_df)` and requires `df >= p`. Both prior matrices
must be symmetric positive definite. Input errors are reported using the
state object's `%status` (zero on success) and `%message` fields.

`type(bayes_gauss_mi)` exposes `%data(n,p)`, `%mask(n,p)`, `%mean(p)`,
`%cov(p,p)`, `%mean_prior(p,p)`, `%cov_prior(p,p)`, `%cov_prior_df`, `%sweeps`,
`%status`, and `%message`, along with these type-bound procedures:

- `%conditional(row)` returns the missing-column indices and the conditional
  Gaussian mean and covariance for one observation as
  `bayes_gauss_conditional_results`.
- `%update_data(normal_draws)` samples every missing entry, leaving observed
  cells unchanged.
- `%mean_posterior()` returns the Gaussian posterior mean and covariance,
  given completed data and the current covariance matrix.
- `%update_mean(normal_draws)` samples the population mean conditional on the
  current completed data and covariance.
- `%update_cov(normal_draws)` samples the population covariance from its
  inverse-Wishart posterior conditional on the current mean and data.
- `%update_all(n_iter)` runs the complete Gibbs cycle in statsmodels order:
  **data, mean, covariance**. Default `n_iter=1`; `n_iter=0` is a no-op.
- `%completed()` returns an allocatable copy of the current data matrix.

Normally, update routines draw their own standard normal random numbers
from a deterministic, portable Park–Miller/Box–Muller stream. For numerical
reproducibility tests, each update routine optionally accepts explicit normal
draws: `(n,p)` for `update_data`, `(p)` for `update_mean`, and
`(ceiling(n + cov_prior_df), p)` for `update_cov`. In `update_data`, normals
in observed positions are ignored. These optional arguments permit exact
comparisons against statsmodels without assuming identical RNG streams.

`bayes_gauss_fit(imp,response,predictors,n_burnin,n_imputations,n_skip,add_intercept)`
uses Gibbs burn-in followed by `n_skip+1` updates between completed datasets,
fits OLS to each completed dataset using the v0.101.0 `mice_ols`, and returns
`mice_pooled_results` using `mice_pool` and Rubin's rules. Default values
are 10 burn-in cycles, 10 imputations, 3 skipped cycles, and an OLS intercept.
At least two completed datasets are required to estimate between-imputation
variance. The sampler is advanced **in place**; it can be reused or inspected.

## Numerical algorithms

For observation `i`, partition variables into missing `m` and observed `o`.
With current mean `mu` and covariance `Sigma`, sample

```
x_im | x_io, mu, Sigma ~ N(
   mu_m + Sigma_mo inv(Sigma_oo) (x_io - mu_o),
   Sigma_mm - Sigma_mo inv(Sigma_oo) Sigma_om)
```

Entirely missing rows use `N(mu,Sigma)`. A single observation is never changed
in its observed coordinates. The code uses checked Cholesky factorizations to
form SPD inverses and to sample from Gaussian distributions.

Given completed data `X` and a zero-centered Gaussian mean prior with
covariance `M`, the conditional posterior for the population mean is

```
V_mu = (n inv(Sigma) + inv(M))^{-1}
mu_post = V_mu inv(Sigma) sum_i X_i
mu | Sigma, X ~ N(mu_post, V_mu)
```

With inverse-Wishart prior scale `A0`, the posterior covariance scale is
`A = (X-mu)'(X-mu) + A0`. A Wishart draw
`W ~ Wishart(ceiling(n+df0), inv(A))` is produced from a matrix of independent
standard normals; `Sigma = inv(W)` is the covariance draw. All inversions use
verified positive-definite Cholesky routines, and covariance matrices are
symmetrized after numerical inversion.

## Validation

`tools/generate_bayes_mi_fixtures.py` runs the **actual Python statsmodels
0.14.6 BayesGaussMI** implementation with explicit normal arrays injected
into its three update stages. References include initialized column means,
conditional missing-data moments, sampled completed datasets, Gaussian mean
posterior moments, sampled mean vectors, and inverse-Wishart covariance draws.

The reference set covers **164 independent models** with 1–5 variables,
9–37 observations, default/custom positive-definite priors, no missing cells,
partially missing cells, and entirely missing rows. In both package variants,
the largest normalized absolute discrepancy is around `3.94e-15` under GNU
Fortran 2008 with bounds checking. Additional checks cover full Gibbs sweeps,
seed reproducibility, immutable observed cells, covariance symmetry,
negative-input handling, exact Rubin-pooled OLS repeatability, and a
Monte Carlo inverse-Wishart posterior expectation.

Run in either FPM package root:

```bash
bash tools/verify_bayes_mi_gfortran.sh
```

Regenerate the independent reference data (requires Python statsmodels
0.14.6 and NumPy):

```bash
python tools/generate_bayes_mi_fixtures.py
```

The new verification script compiles the implementation and tests with GNU
Fortran under `-std=f2008 -O2 -fcheck=all`, and uses a small standalone
umbrella to compile the public-API example. It checks that the actual
`src/statsmodels.f90` exports the new names. This does **not** establish a
clean full-library build or a successful full `fpm test` run.

## Limitations

This is a **continuous Gaussian** imputation model. It does not support
categorical/bounded-data conditional distributions, non-Gaussian posterior
models, predictor-specific conditional equations, automatic convergence
diagnostics, or arbitrary statsmodels analysis models. Like
`statsmodels.BayesGaussMI`, it assumes a multivariate normal joint model;
users should consider whether the missing-data mechanism and this joint
model are appropriate. For analysis, `bayes_gauss_fit` currently fits OLS;
users can fit other Fortran estimators on completed datasets and combine their
estimates using the existing `mice_pool` interface. The portable Park–Miller
RNG is reproducible but not intended as a high-quality, cryptographic or
parallel Monte Carlo generator; identical seeds do not reproduce NumPy's RNG.

For highly ill-conditioned covariance matrices, the SPD solver returns a
nonzero status instead of silently continuing. Sampling can be computationally
costly for many observations and variables; missing-pattern covariance
factorizations are not cached. No new external numerical libraries are
required.

**Recommended next distinct algorithm:** temporal disaggregation with
`statsmodels.tsa.interp.denton.dentonm` (Denton proportional/additive methods
for converting low-frequency series to high-frequency indicators), subject
to checking statsmodels' actual exposed options and source code.
