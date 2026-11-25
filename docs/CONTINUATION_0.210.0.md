# v0.210.0 — GP-1 and GP-2 generalized-Poisson regression

## New algorithm family

`src/generalized_poisson.f90` provides maximum-likelihood estimators for
`statsmodels.discrete.discrete_model.GeneralizedPoisson`. Unlike the earlier
`genpoisson_p` distribution helper, this module **fits regression coefficients
and a dispersion parameter**. It is independent mathematical Fortran code;
no Python statsmodels source was copied and there are no new dependencies.

The public API is:

```fortran
use statsmodels, only : generalized_poisson_fit, generalized_poisson_results
real(real64) :: x(n,k), exposure(n), offset(n)
integer :: y(n)
type(generalized_poisson_results) :: fit
fit = generalized_poisson_fit(y, x, p=2, offset=offset, exposure=exposure)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%llf
print *, fit%predict(x, offset=offset, exposure=exposure)
print *, fit%variance(x, offset=offset, exposure=exposure)
```

An intercept is **not** added by default, matching Python statsmodels. Pass
`add_intercept=.true.` to insert a constant if none exists. The last member
of `params` is the *raw* alpha, not `log(alpha)`; the first k coefficients
multiply the linear predictor.

The model uses `eta_i = X_i beta + offset_i + log(exposure_i)` and
`mu_i=exp(eta_i)`. Both forms of `p` are supported:

- **GP-1** (`p=1`): variance `mu*(1+alpha)**2`.
- **GP-2** (`p=2`): variance `mu*(1+alpha*mu)**2`.

This permits positive dispersion and, where the support remains valid,
negative dispersion (underdispersion). The log probability for observed count
`y>=0` is

```
q = p-1
A = 1 + alpha * mu**q
B = mu + alpha * mu**q * y
logpmf = log(mu) + (y-1)*log(B) - y*log(A) - log_gamma(y+1) - B/A
```

The evaluation rejects invalid `A<=0` or `B<=0` rather than clipping them,
and rejects out-of-range log-means (absolute value above 35), nonfinite
inputs, negative counts, invalid exposures, rank-deficient designs and
unsupported powers. At prediction time, counts outside the finite support
of a negative-alpha model have zero probability. With underdispersion,
near-boundary inference can be sensitive; the test suite checks negative-alpha
likelihood, derivatives and PMF but not negative-alpha fitting.

## Estimation and outputs

`generalized_poisson_fit` uses a log-count OLS initialization, with optional
`start_params`, then damped Newton steps using the **analytic score** and
**analytic observed information**. A ridge shift permits ascent steps when
the trial information is indefinite, with likelihood backtracking. The default
scaled-score convergence criterion is `tol=5e-8`, `max_iter=180`. Both are
user-configurable. A nonzero `status` indicates input, convergence or
information-rank failure.

The result type includes:

- `params`, `bse`, `zvalues`, `pvalues`, `cov_params`;
- `fittedvalues` (conditional count means), `fitted_variance`,
  `resid_response`;
- `llf`, `aic`, `bic`, `gradient_inf_norm`, `iterations`, `converged`;
- `p`, `nobs`, `n_exog`, `df_model`, `df_resid`, `inserted_intercept`,
  `status`, and `message`.

Type-bound prediction methods are `predict`, `variance`, and `predict_prob`.
`predict_prob(xnew,counts)` returns an `nnew x size(counts)` probability
matrix. When the fit inserted an intercept, these methods accept either the
augmented design or the original predictors, including **one-row** designs.
For new data, offset/exposure arrays must be supplied again if needed.

Standalone routines also exported from the `statsmodels` umbrella are:

- `generalized_poisson_loglike_score(y,x,params,llf,score,valid,p,offset,exposure)`;
- `generalized_poisson_information(y,x,params,info,valid,p,offset,exposure)`;
- `generalized_poisson_probabilities(x,params,counts,p,offset,exposure,valid)`.

The last two derivatives are on the raw-alpha scale and use **observed**
negative Hessians; no expected-Fisher or sandwich inference is implied.

## Numerical verification

`tools/generate_generalized_poisson_reference.py` deterministically generates
32 overdispersed **fitted** GP-1/GP-2 datasets, from Python statsmodels 0.14.6,
plus eight additional **underdispersed fixed-parameter** datasets. These cover
varying designs, offsets and exposures, optional intercept insertion, scores,
Hessians, coefficient covariance, likelihood, conditional moments and PMFs.
The Python generator checks representative Hessian entries by finite
differences of the statsmodels score before writing fixtures.

`test/test_generalized_poisson.f90` checks these 40 cases, exercises invalid
inputs and single-row predictions, and verifies exposure/log-offset
interchangeability. It passed **89,437 scalar comparisons** with maximum scaled
difference **2.28508e-8** (most from fitted parameter comparisons). The
underdispersion analytic derivatives agree at much tighter tolerances.

To regenerate and check the data:

```bash
python tools/generate_generalized_poisson_reference.py
python tools/verify_generalized_poisson_gfortran.py
python tools/verify_generalized_poisson_gfortran.py --all
fpm build
fpm test --target test_generalized_poisson
fpm run --example generalized_poisson_example
```

The Python fixture generator requires `numpy`, `scipy`, and `statsmodels`;
the Fortran library and its FPM build do not.

## Next development

Focus on another missing statsmodels algorithm rather than extending the
new generalized-Poisson optimizer infrastructure. One possibility is
`statsmodels.discrete.truncated_model.TruncatedLFGeneralizedPoisson`, reusing
the new GP count likelihood together with a left-truncation correction.
