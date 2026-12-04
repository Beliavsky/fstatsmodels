# v0.374.0 — weighted canonical binomial and Poisson GLMs

## Scope

This release translates upstream GLM functionality, rather than introducing an
independent extension. The installed Python reference is statsmodels 0.14.6.
The prior recommendation for weighted marginal effects is corrected: upstream
`GLMResults.get_margeff` explicitly does not support frequency/variance weights,
including in the reviewed development documentation. Weighted margins are
recorded in `PROPOSED_EXTENSIONS.md` instead.

## API and compatibility

```fortran
fit = glm_binomial(y,x,add_intercept=.true.,freq_weights=freq,var_weights=prec)
fit = glm_binomial(success_failure,x,add_intercept=.true.,freq_weights=freq)
fit = glm_poisson(counts,x,add_intercept=.true.,exposure=expo, &
    offset=offset,freq_weights=freq,var_weights=prec)
fit = glm_poisson(counts/expo,x,add_intercept=.true.,var_weights=expo)
yhat = fit%predict(xnew,offset=offnew,exposure=exponew)
```

`glm_binomial` is now a generic accepting rank-one responses in [0,1] or
rank-two real(dp) arrays with two integer-valued columns (successes, failures).
Each grouped row must have at least one trial. `glm_poisson` accepts nonnegative
integer counts, or nonnegative rates when variance weights are supplied.
Optional new arguments follow the existing arguments; ordinary existing calls
remain valid. Code passing the former specific `glm_binomial` procedure as an
actual argument must instead use a wrapper. `glm_results%df_resid` is now
real(dp) so fractional frequency totals are preserved; callers expecting an
integer component must adapt. Recompile downstream modules. The new
`nobs_effective` records summed frequencies, while `nobs` is physical row count.
Supplied frequency and precision weights are saved, along with binomial trial
counts and response variance at scale one. Exposure is positive and enters as
log(exposure) in the combined offset; new prediction offsets/exposures are
explicit, not inferred from training rows. Marginal-effect aggregation is
still unweighted and is not a weighted-target-population estimator.

## Numerical method

IRLS uses the product of frequency, variance and (for binomial) trial weights
multiplied by the canonical unit variance. Zero-frequency rows are excluded
from the WLS step and likelihood/deviance; predictions and residuals remain
available for every row. Model-based covariance is the inverse weighted
Fisher information. Fixed scale is one. The weighted binomial likelihood
includes the log-gamma binomial coefficient, with trials kept separate from
precision weights; grouped binomial residuals are trials times the difference
between observed and fitted proportions. The Pearson statistic uses the
frequency-weighted precision-adjusted response variance. Poisson rates and
exposure-weighted counts have equivalent coefficient fits and model-based
covariance but may have different likelihood normalizers; analytical weights
can induce a quasi-likelihood interpretation. AIC uses the physical parameter
count; BIC uses the effective observation count. The previous bounded inverse
links and numerical rank/positive effective-df requirements remain. This
release does not add robust covariance, new link functions, or weighted margins.

## Verification

`python tools/generate_glm_weighted_reference.py` creates 80 deterministic
statsmodels reference fits (16 per response representation: Bernoulli, grouped
binomial, binomial proportions, Poisson counts with exposure, and Poisson
rates). All 80 passed, with 43,831 scalar comparisons (including consistency
checks) and maximum scaled error 4.8671e-15, using
`abs(actual-reference)/(1+abs(reference))`. All 60 integer-frequency replication
checks, 16 grouped/proportion equivalence checks and 16 count/rate equivalence
checks passed. Invalid inputs and offset-only models were also tested.

All 252 library source units compiled with GNU Fortran 14.2 and checked runtime
flags. Existing GLM power-family, regularization, robust covariance, margins,
NB2, constrained GLM, score, influence, discrete, zero-inflated and treatment
regressions passed (20 programs). The new example passed. The historical
constrained, score and influence fixtures were regenerated from their existing
scripts and included. The historical QIF fixture was absent, so its regression
was not verified. The discrete test requires `-ffree-line-length-none` due to
pre-existing long lines. FPM, optimized builds and the full historical runtime
suite were not run. The linker emitted an existing executable-stack warning
from conditional.o. Use `python tools/verify_glm_weighted_gfortran.py` for the
reproducible targeted checked build.

## Next upstream gap

Additional binomial/Poisson links or robust covariance and regularization for
weighted canonical GLMs; keep weighted margins as a separately labeled
proposed extension.
