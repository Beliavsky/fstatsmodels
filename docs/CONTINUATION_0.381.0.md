# Continuation v0.381.0 — probability-domain binomial GLMs

This release translates ordinary `GLM` fitting and covariance for the three
remaining links in the installed statsmodels 0.14.6 binomial family. Both
`glm_binomial` response overloads now accept `link='identity'`, `link='log'`
and `link='logc'` (aliases `log-complement`, `log_complement`). Together with
logit, probit, complementary log-log, log-log and cauchit, these cover all
eight links listed by that family. A trailing optional `start_params` argument
is available on both overloads, preserving existing positional calls and
keyword arguments.

```fortran
fit = glm_binomial(y, x, add_intercept=.true., link='identity', &
    freq_weights=freq, var_weights=precision, cov_type='HC0')
fit = glm_binomial(success_failure, x, add_intercept=.true., &
    link='log', offset=off, cov_type='cluster', groups=firm)
fit = glm_binomial(y, x, add_intercept=.true., link='logc', &
    start_params=initial)
```

## Likelihood, domain and inference

For linear predictor eta, the inverse-link mean and its first two derivatives
are:

| Link | p | dp/deta | d2p/deta2 |
|---|---|---|---|
| identity | eta | 1 | 0 |
| log | exp(eta) | p | p |
| log-complement | -expm1(eta) | -(1-p) | -(1-p) |

The latter two require eta < 0. All three require p between 1e-12 and
1-1e-12 on every training row, including zero-frequency rows. No clipping is
used. Prediction rejects probabilities outside the same numerical domain via
`error stop`. As in earlier releases, Bernoulli and grouped/proportion
responses, offsets, positive variance weights, nonnegative fractional or
integer frequency weights, and the fixed unit binomial dispersion are
supported.

Automatic starting values first try the weighted sample-mean intercept,
then a weighted projection of interior response means, and, if necessary,
recentering using a constant design column when the predictor range permits
it. A supplied start overrides this process and must be feasible. The
projection is not a general feasibility solver, so a feasible problem may
require `start_params`. Damped Fisher scoring solves for the increment
using the working residual `(y-p)/p'` and the information weights
`freq_weights * var_weights * n_trials * p'**2 / (p*(1-p))`. Convergence is
checked on the undamped predictor increment relative to the local distance
to a probability boundary. Backtracking preserves valid probabilities and
the likelihood up to numerical tolerance. This is an interior stationarity
solver, not an inequality-constrained boundary optimizer. Boundary optima can
return nonzero status rather than clipped estimates.

Expected Fisher information is used for the default model-based covariance.
The existing observed-information sandwich implementation now uses the three
new inverse-link derivatives for HC0–HC3 (aliases in upstream GLMs), Bartlett
and uniform HAC, and one- and two-way cluster covariance, with optional
finite-sample corrections. Weighted likelihood, deviance, Pearson statistic,
response residuals, fitted variance and fractional residual degrees of freedom
follow the existing binomial conventions. Robust covariance still requires
positive-definite observed information. Cluster-adjusted Student-t inference,
non-logit/probit binomial marginal effects and regularization for the new
links remain unimplemented. Separate constrained/score/influence interfaces
have not been extended to the new links.

## Reference checks

`tools/generate_glm_binomial_domain_links_reference.py` uses statsmodels 0.14.6
on 72 deterministic datasets: three links, three response representations,
and eight weighting/offset configurations. Reference fits use feasible starts
and have strictly interior probabilities, with a maximum absolute score of
approximately 1.514e-11. All 540 direct upstream robust-fit comparisons passed;
zero-frequency rows use the explicit active-row limit for observed information
and scores (the upstream sandwich calculation can divide by sqrt(0)).

`test/test_glm_binomial_domain_links.f90` verifies 72 datasets, 792 covariance
configurations, 50,696 numerical comparisons, 90 integer-frequency replication
checks, 24 grouped/proportion representation checks, 72 supplied-start checks
and 24 log-complement/log reversed-response equivalence checks. The maximum
scaled discrepancy (absolute error divided by max(1, abs(reference))) was
3.616490440450093e-10. Two negative covariance diagonals in the two-way cluster
reference data correctly produce NaN standard errors. Additional tests cover
intercept-only and offset-only fits, projection without a constant design
column, rejection of infeasible supplied starts and failure to report
convergence at perfectly predicted boundary optima.

## Build verification

A clean GNU Fortran 14.2 build compiled all 252 library source units using
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps -fbacktrace`.
The new test, 29 prior regression programs and ten examples passed. The final
new test including complement-equivalence checks was rerun with those same
compiled library objects. Run
`python tools/verify_glm_binomial_domain_links_gfortran.py` to reproduce the
verification. FPM, optimized builds, Windows and the complete historical
runtime suite were not tested. The existing executable-stack linker warning
and missing historical QIF fixture remain.

## Next upstream gap

Extend weighted Lasso, ridge and elastic-net fitting with selected-model
refitting to the binomial identity, log and log-complement links. Then address
weighted fixed-alpha negative-binomial GLMs and remaining binomial marginal
effects. Weighted marginal-effect aggregation remains a proposed extension,
not missing upstream functionality.
