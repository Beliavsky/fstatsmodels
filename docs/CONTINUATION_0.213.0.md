# v0.213.0 — Elastic-net regularized Gaussian, binomial and Poisson regression

## Added algorithm family

The new `src/elastic_net.f90` adds `elastic_net_fit`, inspired by
`statsmodels.base.elastic_net.fit_elasticnet` and the Python APIs
`OLS.fit_regularized` and `GLM.fit_regularized`. This is an independent
Fortran implementation, not a translation copied from the Python source.

For observations `y_i`, design rows `x_i` (including any user-supplied
intercept), coefficient vector `beta`, and per-coefficient penalties `alpha_j`,
it minimizes:

```
   -loglike(beta) / n
   + sum_j alpha_j * [l1_wt*abs(beta_j) + 0.5*(1-l1_wt)*beta_j**2]
```

The Gaussian family uses a **unit-variance** least-squares likelihood
(`0.5*SSR/n`), matching non-profile-scale `OLS.fit_regularized`.
Binomial uses the logit link for Bernoulli responses, and Poisson uses the
log link for count data. Optional offsets enter the linear predictor;
Poisson exposures add their natural logarithm to it.

The implementation supports **LASSO** (`l1_wt=1`), **ridge** (`l1_wt=0`),
and any elastic-net mixture in between. `alpha_vector` gives each coefficient
its own penalty, e.g. `alpha_vector(1)=0` for an unpenalized intercept.
Only one of `alpha` or `alpha_vector` may be supplied. No intercept is added
implicitly; its presence and penalty are under caller control.

Gaussian models use residual-updated coordinate descent with exact
soft-thresholding. Binomial and Poisson models use proximal IRLS: at each
outer iteration, weighted elastic-net coordinate descent solves the local
quadratic surrogate, with backtracking against the *true* penalized
likelihood. This avoids introducing an external optimizer or BLAS/LAPACK
runtime dependency.

## Public Fortran interface

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : elastic_net_fit, elastic_net_results
integer, parameter :: dp = real64
type(elastic_net_results) :: fit
real(dp) :: x(n,p), y(n), alphas(p)

alphas = 0.05_dp
alphas(1) = 0.0_dp ! If x(:,1) is a constant: leave intercept unpenalized
fit = elastic_net_fit(y, x, 'binomial', alpha_vector=alphas, &
                      l1_wt=0.75_dp, max_iter=300, tol=1.0e-9_dp)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%objective, fit%llf
print *, fit%predict(x)
```

```fortran
fit = elastic_net_fit(counts, predictors, 'poisson', alpha=0.025_dp, &
                      l1_wt=0.5_dp, offset=off, exposure=exposure)
```

Inputs are `y(n)`, `x(n,p)` and a family string (`'gaussian'`,
`'binomial'` or `'poisson'`). Optional `alpha` is scalar (default 0.05);
`alpha_vector(p)` replaces it. `l1_wt` defaults to 1.0. `offset(n)`
and positive `exposure(n)` are optional, the latter for Poisson only.
`start_params(p)`, `max_iter` (default 300), `max_cd_iter` (default 3000),
and `tol` (default 1e-9) control numerical optimization.

Returned `elastic_net_results` fields:

- `params(p)`, `linear_predictor(n)`, `fittedvalues(n)`;
- `objective` (penalized per-observation objective), `llf` (unpenalized
  full log likelihood), `penalty`;
- `iterations`, `inner_sweeps`, `converged`, `status`, `message`, `family`;
- `fit%predict(new_x, offset=..., exposure=...)` returns predicted means,
  using the same coefficient ordering and link.

`status=0` means converged; `1` denotes invalid inputs, `2` nonconvergence,
`3` a numerical or line-search failure. The fit deliberately **does not
return ordinary standard errors**: naive unpenalized covariance formulas
are not generally valid after L1 variable selection.

## Reproducible reference testing

`tools/generate_elastic_net_reference.py` generates
`test/fixtures/elastic_net_reference.dat` using local Python statsmodels
0.14.6 and SciPy. There are **36 deterministic reference datasets**:
12 Gaussian, 12 binomial and 12 Poisson cases, with different penalties,
L1 mixing ratios, offsets, positive exposures, and unpenalized intercepts.
`test/test_elastic_net.f90` compares coefficients, fitted means, out-of-sample
prediction routines evaluated on the fitting design, penalized objectives,
full likelihoods, and coefficient-wise optimality (KKT) conditions.

**Python reference qualifications:** With `L1_wt=0`, older statsmodels
ridge fitting can terminate with small nonzero gradients; the generator
refines these **same fitted likelihoods** with SciPy's BFGS and checks
stationarity. In statsmodels 0.14.6, the interaction of `offset` and
`exposure` in `GLM.fit_regularized` is unreliable. The reference generator
uses the mathematically equivalent `offset+log(exposure)` instead, while
the Fortran tests exercise `offset` and `exposure` separately. These details
are explicit in the generator and do not change the model being estimated.

The focused tests passed **36 cases and 5,640 numerical checks**, maximum
scaled numerical discrepancy **1.08060e-8** (the scaled maximum is over
reference outputs, excluding KKT tolerances). All regularized fits satisfy
coefficient-wise KKT conditions within 3e-6. Invalid penalty values,
misdimensioned inputs, nonpositive exposures and unknown families are
also checked.

```bash
python tools/generate_elastic_net_reference.py
python tools/verify_elastic_net_gfortran.py --all
fpm build
fpm test --target test_elastic_net
fpm run --example elastic_net_example
```

## Limitations and further work

This is Gaussian unit-scale, Bernoulli-binomial and Poisson elastic-net
*point estimation*. It does not include grouped/group LASSO, penalized
standard errors, post-selection refitting, cross-validation, regularization
paths, warm-start paths, high-dimensional sparse matrix structures,
noncanonical links, or other GLM families. The count model is Poisson,
not negative binomial. IRLS may fail when predictors are extremely scaled,
when maximum likelihood does not exist, or when the optimizer does not
converge; failures are reported via `status` rather than masked.

**Next development:** Prefer another distinct missing statsmodels algorithm
family, rather than expanding optimization options for this estimator.
