# Continuation v0.377.0 — noncanonical binomial GLM links

This release translates existing upstream statsmodels 0.14.6 functionality,
not a supplementary extension. The two `glm_binomial` overloads accept a
trailing optional `link=` argument: `logit` (default), `probit`, `cloglog`,
`loglog`, `cauchit` (alias `cauchy`). Existing positional calls are unchanged.
The fitted `glm_results%link` records the actual inverse link (`log` for
Poisson). The previous canonical regularized fit APIs remain unchanged.

```fortran
fit = glm_binomial(success_failure, x, add_intercept=.true., &
    link='cloglog', freq_weights=freq, var_weights=prec, &
    cov_type='cluster', groups=firm, groups2=year)
```

Bernoulli vectors, proportions and grouped integer success/failure matrices
are supported, including offsets and frequency/variance weights. Predictions
use the chosen inverse link. The four additional inverse links are Phi(eta),
1-exp(-exp(eta)), exp(-exp(-eta)), and 1/2+atan(eta)/pi. Implementations use
ERFC, stable EXPM1 and reciprocal-argument arctangent for the tails, with
analytic first and second derivatives. The damped Fisher-scoring algorithm
uses working response eta+(y-mu)/mu' and weights
freq*var_weights*n_trials*(mu')**2/[mu*(1-mu)]. Likelihood, AIC, BIC,
weighted deviance, Pearson statistic, fractional effective residual df,
response residuals and fitted variances retain the original conventions.

Nonrobust covariance uses expected information. For robust covariance the
score rows are proportional to n_trials*(y-mu)*mu'/V and the observed
information row weights are

    freq*var_weights*(n_trials*(mu')**2/V
        - n_trials*(y-mu)*(mu''/V-(mu')**2*(1-2*mu)/V**2))

where V=mu*(1-mu). HC0-HC3, Bartlett/uniform HAC, and one-/two-way clustering
reuse the existing score-covariance machinery with the correct noncanonical
bread. As before, HC labels are aliases; HC/HAC use square-root frequency
weights and cluster sums use full frequency weights. Zero-frequency rows
contribute zero rather than triggering the division by zero in upstream
observed information. Negative robust covariance diagonals yield NaN standard
errors, z-statistics and p-values. Observed information must be positive
definite for robust inference.

The solver explicitly rejects initial means or trial steps outside
[1e-12,1-1e-12] for the new links (including zero-frequency rows). It does
not silently clip fitted means to these bounds. Extreme-offset/separated
fits, rank-deficient fits and fits with infeasible initial values may fail;
check status. Cauchit likelihood need not be globally concave, so convergence
is to a local stationary fit, not a guarantee of a global maximum. Predictions
at new designs use the inverse link without the fitted-mean restriction and
may naturally round to 0 or 1. No start_params option is added in this release.
Existing canonical fit numerical restrictions are unchanged.

The inherited `get_margeff` dispatches to the existing probit implementation
when appropriate; the other three new links explicitly return unsupported
status instead of incorrectly using logit margins. The existing offset and
unweighted aggregation restrictions still apply. Constrained fits, score and
influence routines and regularized fits have not been extended to these new
links. Binomial log, log-complement and identity links are still missing.

## Verification

`tools/generate_glm_binomial_links_reference.py` generates 96 deterministic
reference datasets with statsmodels 0.14.6, covering all four links, three
response representations and eight weight modes (including fractional and
zero frequencies). It verifies model-based covariance against expected
information, uses the active-row limit for zero-frequency observed information,
and verifies 720 direct upstream robust GLMResults fits with positive
frequencies. Largest absolute upstream score was 2.242e-12.

`test/test_glm_binomial_links.f90` passed all 96 datasets and 1,056 covariance
configurations, 120 row-replication checks, 32 grouped/proportion equivalence
checks, link alias and invalid input checks. There were 63,680 numerical
comparisons, maximum element-scaled discrepancy 3.52259e-11
(abs(error)/max(1,abs(reference))). Fourteen negative covariance diagonals
were correctly reported as undefined standard errors. All 252 library source
units compiled with GNU Fortran 14.2, -std=f2018, -Werror=implicit-interface,
-O0 -fcheck=all,no-array-temps -fbacktrace. The 25 previous regression programs
and six examples listed in `tools/verify_glm_binomial_links_gfortran.py` passed
with the same compiled object set. The existing executable-stack linker warning
remains. FPM, optimized builds and the full historical runtime suite were not
tested; the historical QIF fixture is still absent from the reduced archive.

## Next upstream gap

Extend `glm_binomial_fit_regularized` to the four new noncanonical links,
including selected-model refits. Also remaining: probability-domain-constrained
binomial log/log-complement/identity links, Poisson identity/square-root links,
and weighted fixed-alpha negative-binomial GLMs. Weighted marginal-effect
aggregation remains a proposed extension, not upstream functionality.
