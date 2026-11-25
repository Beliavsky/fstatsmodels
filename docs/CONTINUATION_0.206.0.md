# v0.206.0 — Left-truncated Poisson regression (`TruncatedLFPoisson`)

This release implements maximum-likelihood **left-truncated Poisson regression**
from Python statsmodels 0.14.6's
`statsmodels.discrete.truncated_model.TruncatedLFPoisson` in independent Fortran.
It complements the existing zero-truncated count distributions and hurdle
models, which do not provide this standalone regression estimator.

## Statistical model

Given integer cutoff `t >= 0`, only observations with `y_i > t` are included.
Let `mu_i = exp(x_i^T beta + offset_i + log(exposure_i))`. Then

```text
log P(Y_i=y_i | Y_i>t) = -mu_i + y_i*log(mu_i) - log(y_i!)
                           - log P(Poisson(mu_i)>t),  y_i>t.

score(beta) = sum_i x_i * (y_i - E[Y_i | Y_i>t])
information(beta) = sum_i x_i*x_i^T * Var[Y_i | Y_i>t]
```

The expected and observed Fisher information coincide because this is a
conditional exponential-family model. Conditional means and variances are
computed from Poisson factorial-tail identities using the bundled SciFort
log-incomplete-gamma implementation. Newton steps and inverse information use
the bundled Cholesky solver, with backtracking line search. The model introduces
**no new runtime dependencies**, and no Python source code was copied.

## Public API

The module `statsmodels_truncated_poisson` is in `src/truncated_poisson.f90`,
and its public symbols are also exported by `use statsmodels`:

```fortran
use statsmodels, only : truncated_poisson_fit, truncated_poisson_results, &
    truncated_poisson_loglike_score, truncated_poisson_information, &
    truncated_poisson_probabilities

type(truncated_poisson_results) :: fit
fit = truncated_poisson_fit(y, X, truncation=1, offset=offset, &
                            exposure=exposure, add_intercept=.true.)
if (fit%status /= 0) error stop 'Truncated Poisson fit failed'
print *, fit%params, fit%bse, fit%zvalues, fit%pvalues
print *, fit%llf, fit%aic, fit%bic
print *, fit%fittedvalues, fit%resid_response
print *, fit%predict(Xnew), fit%variance(Xnew)
print *, fit%predict_main(Xnew)
print *, fit%predict_prob(Xnew, [2,3,4,5])
```

`y(n)` is an integer count vector; `X(n,k)` has observations in rows.
`truncation=0` is zero truncation, and `truncation=t` includes only counts
**strictly greater** than `t`. By default the regression design must include
its own intercept; with `add_intercept=.true.`, a constant is inserted when
necessary, and prediction accepts either original or augmented covariates.
`offset` is an additive log-rate term and `exposure` is a positive multiplier
incorporated as `log(exposure)`. The latter works independently of the
Python statsmodels 0.14.6 exposure implementation. Supply offsets/exposures
again for out-of-sample prediction. `predict_main` returns the **untruncated**
Poisson mean; `predict`, `variance`, and `predict_prob` return the
**conditional-on-truncation** count mean, variance, and probabilities.

`truncated_poisson_loglike_score(y,X,params,llf,score,valid,...)`,
`truncated_poisson_information(X,params,information,valid,...)`, and
`truncated_poisson_probabilities(X,params,counts,...,valid)` also permit
direct evaluation at user-chosen coefficient vectors, with optional
`truncation`, `offset`, and `exposure` arguments. Counts at or below `t`
receive probability zero. The result object reports `iterations`,
`gradient_inf_norm`, `converged`, `nobs`, `df_model`, `df_resid`, and `message`.
Status 0 means converged; nonzero statuses indicate invalid input,
nonconvergence, or singular information.

## Verification

- `tools/generate_truncated_poisson_reference.py` deterministically generates
  48 datasets against Python statsmodels 0.14.6 and SciPy's Poisson survival
  probabilities, using truncation levels 0–3, two to four regressors, offset
  and exposure combinations, and automatic intercept insertion.
- It compares fitted MLE coefficients, standard errors, covariance, mean,
  variance, PMF, likelihood, AIC/BIC, and trial-parameter score. The information
  reference is computed from independent conditional-Poisson moments, and
  additionally checked by finite-differencing Python statsmodels' **score**.
  Python statsmodels 0.14.6 itself uses a finite-difference Hessian, which is
  not accurate enough to serve as the exact information-matrix reference.
- `test/test_truncated_poisson.f90` checks numerical parity, intercept
  insertion, exposure/log-offset equivalence, single-row prediction,
  explicit starting coefficients, and rejection of invalid inputs.
- `example/truncated_poisson_example.f90` demonstrates estimation and
  conditional prediction.
- `tools/verify_truncated_poisson_gfortran.py` compiles and runs the new test
  and example without FPM. Its `--all` flag compiles all library units and all
  test/example sources but does not run the complete legacy suite.

```text
python tools/generate_truncated_poisson_reference.py
python tools/verify_truncated_poisson_gfortran.py --all
fpm build
fpm test --target test_truncated_poisson
fpm run --example truncated_poisson_example
```

## Current limitations

This is an implementation of **Poisson** left-truncated regression, not
`TruncatedLFNegativeBinomialP` or every parameterization in statsmodels.
It requires independent integer counts above the cutoff, a full-rank design,
finite predictors and log offsets, positive exposures, and a nonsingular
information matrix. The cutoff is currently capped at 1000, and log-rate
values are range-checked to prevent overflow/underflow. There are no formula
interfaces, observation weights, robust/clustered covariance estimates,
or automatic marginal effects. Extreme truncation and near-degenerate
likelihoods may fail to converge and return an explicit nonzero status.

**Suggested next implementation:** The truncated negative-binomial family
(`TruncatedLFNegativeBinomialP`) would extend this work to overdispersed count
data; alternatively choose another missing statsmodels algorithm family.
