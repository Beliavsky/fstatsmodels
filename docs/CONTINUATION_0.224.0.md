# v0.224.0 — AR(1) generalized estimating equations

## New family

`statsmodels_gee_ar1` implements the grid-based autoregressive working
correlation estimator in `statsmodels.genmod.cov_struct.Autoregressive`.
Unlike the existing `gee_fit`, which supports independence and exchangeable
correlation, this new estimator models correlations that decay with separation
in **observation order within each group**.

`gee_ar1_fit(y,x,groups,family,offset,max_iter,tol)` returns the same public
`gee_results` derived type as `gee_fit`. `x(n,p)` is assumed to contain an
intercept column, if one is desired. It supports Gaussian identity, Bernoulli
logit, and Poisson log regression. The optional `offset(n)` is on the link
scale. Arbitrary integer group labels are allowed, and groups need not be
contiguous in the input: observations are ordered by their appearance within
each group. The implementation corresponds to **`grid=True`**, i.e. equally
spaced observations within each cluster, not the irregular-time
`grid=False` distance estimator in Python. `gee_ar1_pearson_correlation`
is also exposed for direct lag-one moment estimation.

Example:

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : gee_ar1_fit, gee_results
implicit none
type(gee_results) :: fit
real(real64) :: x(100,2), y(100)
integer :: groups(100)
! Supply y, x, and groups first; x(:,1)=1 if an intercept is desired.
fit=gee_ar1_fit(y,x,groups,family='gaussian')
if (fit%status/=0) error stop 'GEE fit failed'
print *, fit%params,fit%bse,fit%dep_params
```

## Algorithms

Each cluster `g` has an AR(1) correlation matrix
`R_g(i,j)=rho**abs(i-j)`. For `n_g > 1`, its inverse is tridiagonal:

- `R^-1(1,1)=R^-1(n_g,n_g)=1/(1-rho**2)`;
- `R^-1(i,i)=(1+rho**2)/(1-rho**2)` in the interior;
- `R^-1(i,i+1)=-rho/(1-rho**2)`.

For a singleton cluster, `R^-1=[1]`. Given standardized mean derivatives
`D_i=x_i*(d mu_i/d eta_i)/sqrt(V(mu_i))` and Pearson residuals
`z_i=(y_i-mu_i)/sqrt(V(mu_i))`, the estimating equations are
`S=sum_g D_g' R_g^-1 z_g` and `B=sum_g D_g' R_g^-1 D_g`. Iteration updates
`beta` by solving `B delta=S`. For association estimation, the Python
grid-based convention is the ratio

`rho = sum_g(mean(z_g(i)*z_g(i+1))) / sum_g(mean(z_g(i)**2))`

where both sums run over clusters with at least two members. Association
is clamped to [-0.98, 0.98] to maintain well-conditioned precision solves.
`cov_naive` is `scale * B^-1`; `cov_robust` is the cluster sandwich covariance
`B^-1 * sum_g(S_g S_g') * B^-1`. Gaussian Pearson dispersion uses `n-p`
degrees of freedom. The fitting routine uses no dense `n_g`-by-`n_g`
correlation matrices.

The returned `gee_results` type exposes `params`, `dep_params`, `cov_naive`,
`cov_robust`, `bse`, `zvalues`, `pvalues`, `fittedvalues`, `scale`, `iterations`,
`converged`, `status`, `message`, and its existing `predict` method.

## Verification and limitations

`tools/generate_gee_ar1_reference.py` generates 60 reproducible Python
statsmodels 0.14.6 reference cases with three families, four simulated
latent correlation settings, five cluster/offset variants, two and three
regressors, some singleton groups, and cluster-interleaved observations.
The Fortran numerical test verifies coefficients, association, scale,
robust and naive covariance matrices, fitted values, predictions, and
input validation. No runtime libraries other than the existing project
are required.

The model currently assumes a common lag-one correlation across groups,
and observation order defines a unit time interval. It does not implement
arbitrarily spaced continuous time, multidimensional GEE time distances,
weighted GEE, or other `cov_struct` families. The historical FPM Windows
build remains unverified.

Source is independently written; the statsmodels BSD-3-Clause notice is
retained. Python reference generation uses the installed statsmodels
library, not a runtime dependency of the Fortran package.

## Commands

```bash
python tools/generate_gee_ar1_reference.py
python tools/verify_gee_ar1_gfortran.py --all --jobs 8
python tools/verify_gee_ar1_regressions.py
fpm build
fpm test --target test_gee_ar1
fpm run --example gee_ar1_example
```
