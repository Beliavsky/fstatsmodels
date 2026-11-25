# v0.214.0 — Zero-inflated generalized-Poisson regression

## Added algorithm family

`src/zero_inflated_generalized_poisson.f90` implements an independent Fortran
version of `statsmodels.discrete.count_model.ZeroInflatedGeneralizedPoisson`.
Both GP-1 and GP-2 count distributions are supported, along with a separate
logit model for structural zero inflation. This extends the previously
implemented zero-inflated Poisson/NB2 and noninflated GP-1/GP-2 estimators;
it adds a distinct likelihood estimator rather than a new option to either.

For counts `y >= 0`, let `pi_i=logistic(z_i gamma)` denote the probability
of a structural zero, and let `mu_i=exp(x_i beta + offset_i + log(exposure_i))`
denote the conditional generalized-Poisson mean. For `p=1` (GP-1) or
`p=2` (GP-2), set `a_i=1+alpha*mu_i**(p-1)` and
`b_i(y)=mu_i+(a_i-1)*y`. The main count probability is

```
 GP(y | mu,alpha,p) = mu*b(y)**(y-1) * exp(-b(y)/a) / (a**y * y!)
 P(Y=0) = pi + (1-pi)*GP(0)
 P(Y=y>0) = (1-pi)*GP(y)
```

The raw dispersion `alpha` is estimated along with both regression equations
and may be positive or negative when all evaluated probabilities are
admissible. The GP component has variance `mu*a**2`; the zero-inflated
mixture has mean `(1-pi)*mu` and variance
`(1-pi)*mu*(a**2+pi*mu)`. This is the same convention as the existing
`generalized_poisson` module and Python statsmodels.

The implementation uses a stable log-sum-exp likelihood for zero outcomes,
analytic score and **analytic observed Hessian** including all
cross-equation derivatives, and safeguarded Newton steps with a BFGS
fallback. Reported nonrobust coefficient covariance is the inverse
observed information, using the bundled SciFort Cholesky and triangular
solvers without an external BLAS/LAPACK or optimization dependency.

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : zigp_results, zero_inflated_generalized_poisson_fit
integer, parameter :: n=100
integer :: y(n)
real(dp) :: x(n,2), z(n,2), offsets(n), exposures(n)
type(zigp_results) :: fit
! ... fill y, x (including a constant), z (including a constant), offsets, exposures ...
fit = zero_inflated_generalized_poisson_fit(y, x, exog_infl=z, p=2, &
        offset=offsets, exposure=exposures)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%llf
print *, fit%predict(x, exog_infl=z, offset=offsets, exposure=exposures)
print *, fit%predict_prob(x, [0,1,2], exog_infl=z, offset=offsets, exposure=exposures)
```

The argument `y(n)` is an integer count vector, `x(n,k)` is the count design,
and optional `exog_infl(n,q)` is the inflation design; without it, a constant
inflation column is used. Set `add_intercept=.true.` to add a leading count
intercept when one is absent. An optional `start_params(q+k+1)` supplies
starting coefficients and dispersion. Optional `max_iter` (default 400) and
`tol` (default 1e-7, the score infinity norm divided by the sample size)
control maximum-likelihood fitting. `p=2` is the default.

`zigp_results` exposes `params=[gamma, beta, alpha]` (raw `alpha`, **not**
`log(alpha)`), `cov_params`, `bse`, `zvalues`, `pvalues`, `llf`, `aic`, `bic`,
`main_mean`, `inflation_prob`, `fittedvalues`, `fitted_variance`, `prob_zero`,
`resid_response`, convergence diagnostics, and metadata. Type-bound routines
`predict`, `predict_main`, `predict_inflation`, `variance`, and `predict_prob`
accept new count design rows, optional inflation design, offsets and
exposures. Each accepts an optional `valid` output flag. The two independent
procedures `zigp_loglike_score` and `zigp_information` evaluate the score and
observed information for an arbitrary parameter vector; `zigp_probabilities`
returns requested probability masses.

`status=0` indicates a converged fit; `1` invalid input or initial likelihood;
`2` optimization failure; `3` non-SPD observed information. Ill-conditioned
models are reported as failures rather than assigned misleading standard errors.

## Numerical verification

`tools/generate_zigp_reference.py` creates
`test/fixtures/zigp_reference.dat` using Python statsmodels 0.14.6, SciPy
optimization and independent finite differences for the observed information.
There are **18 deterministic simulated datasets** (240–280 observations),
covering GP-1 and GP-2, one- and two-column inflation designs, nonconstant
count designs, inserted intercepts, offsets, exposures, positive and negative
fitted dispersion, and optional user-specified starting parameters.

`test/test_zigp.f90` checks trial log likelihoods and analytic scores, analytic
observed information, fitted MLE coefficients, inverse-information standard
errors/covariance, AIC/BIC, main and mixture moments, posterior zero
probabilities and count probability masses at counts 0–6, all compared with
the Python references. It also verifies default constant inflation, single-row
predictions, and invalid count/power/exposure/start-parameter inputs.

The focused test passes **18 cases, 108,879 scalar comparisons**, with
maximum scaled discrepancy **2.405e-7**. The tolerance for the fitted
coefficients/covariance is looser than for likelihoods because independently
optimized MLEs may differ slightly at convergence.

**Python 0.14.6 reference qualification:**
`ZeroInflatedGeneralizedPoisson.predict(which='prob')` raises an exception
when the model stores an exposure array. The fixture generator instead
obtains those exact mixture probabilities from statsmodels' own
`zigenpoisson` distribution and cross-checks the zero probabilities. No
Fortran API limitation is implied by this reference-generation workaround.

```bash
python tools/generate_zigp_reference.py
python tools/verify_zigp_gfortran.py --all
fpm build
fpm test --target test_zigp
fpm run --example zigp_example
```

## Scope and limitations

This release provides logit zero inflation and GP-1/GP-2 maximum-likelihood
point estimation with asymptotic **nonrobust** information-based inference.
Probit inflation, robust/clustered sandwich covariance, penalized
regression, zero-inflated hurdle variants, and marginal-effect inference
are not yet implemented for ZIGP. Strong separation, zero-inflation
nonidentifiability, highly dispersed data, or GP finite-support boundaries
may prevent convergence or give singular information; these are diagnosed
with a nonzero status. For negative dispersion, the valid count support
is finite and large requested values beyond that support return zero mass.

**Next development:** Add a different, missing statsmodels statistical
algorithm family rather than further adjusting this optimizer.
