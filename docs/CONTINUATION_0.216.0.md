# v0.216.0 — Mean-field variational Bayes for mixed generalized linear models

## New algorithm

`src/bayes_mixed_glm_vb.f90` implements the **mean-field variational Bayes**
(`fit_vb`) algorithm from Python statsmodels' `genmod.bayes_mixed_glm`, for
both `BinomialBayesMixedGLM` and `PoissonBayesMixedGLM`.

This is a different inference algorithm from the existing
`src/bayes_mixed_glm.f90` Laplace/MAP estimator. The latter is retained
unchanged. The new implementation uses a factorized Gaussian approximation
for all fixed effects, random effects, and log standard deviations of
random-effect variance classes:

    q(beta, g, u) = product Normal(m_j, s_j**2)

with `eta = X beta + Z u + offset` and the priors:

- `beta_j ~ Normal(0, fe_p**2)`;
- `g_a = log(sigma_a) ~ Normal(0, vcp_p**2)`;
- `u_j | g_ident(j) ~ Normal(0, exp(2*g_ident(j)))`.

The `ident(q)` array assigns zero-based variance-class labels to individual
random-effect columns. Classes must be contiguous starting at zero.

The routine maximizes the evidence lower bound (ELBO) using a safeguarded
BFGS optimizer with analytic gradients in variational means and log
posterior SDs. For Poisson counts, the log-normal moment
`E[exp(eta)] = exp(E[eta] + Var[eta]/2)` is evaluated **analytically**.
For binomial outcomes, logistic-normal expectations use 10-point
Gauss–Legendre quadrature on `[-5, 5]`, matching Python statsmodels 0.14.6.

The independent implementation needs no new external numerical library.
Its dense inverse-Hessian BFGS working matrix has dimension
`2*(n_fixed + n_var_classes + n_random)`, so it is intended for moderate
numbers of random effects rather than very large sparse GLMMs.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : binomial_bayes_mixed_glm_vb_fit, &
    poisson_bayes_mixed_glm_vb_fit, bayes_mixed_glm_vb_results
real(dp) :: y(n), x(n,p), z(n,q)
integer :: ident(q)
type(bayes_mixed_glm_vb_results) :: fit

! Binary response, logit-link mixed regression:
fit = binomial_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=2.0_dp, &
    vcp_p=0.75_dp,tol=1.0e-6_dp)

! Nonnegative integer counts, log-link mixed regression:
fit = poisson_bayes_mixed_glm_vb_fit(y,x,z,ident,fe_p=2.0_dp)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%fe_mean, fit%fe_sd
print *, fit%vcp_mean, fit%vcp_sd
print *, fit%vc_mean, fit%vc_sd
print *, fit%elbo, fit%gradient_norm
print *, fit%predict(x,z)
```

There is also a lower-level `bayes_mixed_glm_vb_fit(y,x,z,ident,family,...)`
with `family` equal to `'binomial'` or `'poisson'`.
`bayes_mixed_glm_vb_elbo(y,x,z,ident,family,mean,sd,...)` evaluates the
objective and optionally returns its gradient with respect to means and
**log** standard deviations. The optional `start_mean` and `start_sd`
arguments support custom initial posterior factors; `offset` is an
observation-level additive linear-predictor offset. Defaults are `fe_p=2`,
`vcp_p=1`, `max_iter=800`, `tol=1e-6`.

The fitted `bayes_mixed_glm_vb_results` contains `params`, `posterior_sd`,
`fe_mean`, `fe_sd`, `vcp_mean`, `vcp_sd`, `vc_mean`, `vc_sd`,
`fitted_mean`, `elbo`, `gradient_norm`, `iterations`, `status`,
`converged`, `family`, and `message`.

The type-bound `predict(xnew,znew,include_random,marginal,offset,valid)`
computes conditional means at new design rows, integrating over the
approximate posterior by default. Use `marginal=.false.` to evaluate the
inverse link at posterior means (without posterior uncertainty), or
`include_random=.false.` to omit random effects. Here `marginal` refers to
averaging over the **variational posterior**, not integrating new
unobserved groups over a population random-effect distribution.

An intercept is **not** inserted automatically: pass it explicitly as a
column of `x` if required. Positive `status=2` indicates optimizer
nonconvergence; `status=1` signals invalid input.

## Numerical validation

Run:

```bash
python tools/generate_bayes_mixed_glm_vb_reference.py
python tools/verify_bayes_mixed_glm_vb_gfortran.py --all
python tools/verify_bayes_mixed_glm_vb_regressions.py
```

The deterministic reference fixtures at
`test/fixtures/bayes_mixed_glm_vb_reference.dat` contain **12 data sets**,
six binomial and six Poisson, with 1 or 2 variance classes, 2 or 3 fixed
regressors, 4–8 random-effect columns, and varied prior SDs.

`test/test_bayes_mixed_glm_vb.f90` checks initial ELBOs and analytic
gradients, all fitted posterior means and SDs, optimized ELBO, optimizer
convergence, predictions, single-row predictions, independent central
finite-difference gradients, and invalid-input handling.

For binomial regression, references use Python statsmodels 0.14.6
`fit_vb` directly. For Poisson regression, the Python reference generator
uses the same statsmodels model/prior but evaluates the Poisson log-normal
expectation **exactly**, then optimizes it with SciPy BFGS. The older
statsmodels `fit_vb` uses truncated quadrature for this expectation,
which gives a measurably different objective even though an analytic
formula is available. This distinction is important when comparing ELBO
values and parameter estimates between the two implementations.

**All 12 reference cases passed**, with a largest absolute fitted
posterior-parameter discrepancy of approximately **1.79e-6**.
The ELBO/gradient pointwise discrepancies were below 2e-13 and independent
central finite-difference checks passed at 1e-5 tolerance.
The standalone example `example/bayes_mixed_glm_vb_example.f90` also
compiles and executes successfully.

## Limitations and suggested next algorithms

- The variational posterior is **diagonal Gaussian**; it cannot represent
  posterior correlations among parameters.
- The random-effect design `Z` is supplied explicitly. Formula expansion,
  sparse matrices, random-effect design construction, and automatic group
  inference are not implemented.
- No binomial trials beyond Bernoulli 0/1, observation weights, or
  multilevel non-Gaussian random-effect priors.
- These are approximate Bayesian posterior standard deviations, not
  frequentist standard errors. They should not be interpreted as such.
- This is moderate-dimensional dense BFGS, not scalable sparse SVI.
- Native Windows FPM execution and the complete historical runtime test
  suite have not been verified.

Prefer the next **distinct missing statsmodels algorithm** rather than
further optimizer tuning or infrastructure for these estimators.
