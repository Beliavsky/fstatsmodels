# Continuation v0.379.0 — Poisson identity and square-root GLMs

This release translates existing statsmodels 0.14.6 functionality. Its Poisson
family lists three supported links: log, identity and square root. `glm_poisson`
now supports all three. Existing positional and keyword calls retain their
meaning, and `link` and `start_params` are trailing optional arguments.

```fortran
fit = glm_poisson(counts, x, add_intercept=.true., &
    link='identity', freq_weights=freq, cov_type='HC0')
fit = glm_poisson(rates, x, add_intercept=.true., &
    link='sqrt', offset=off, var_weights=prec, &
    cov_type='cluster', groups=firm)
```

## Implementation

For identity, the inverse mean link is mu = eta and the unweighted Fisher
working weight is 1/mu. For square root, the positive-branch inverse link is
mu = eta**2 and the working weight is 4. Both use the actual weighted Poisson
likelihood, unit dispersion and the existing effective-frequency residual df.
Damped Fisher scoring solves for increments, and backtracking enforces positive
predictors and a nondecreasing likelihood up to numerical tolerance. The
convergence criterion uses the undamped increment relative to the active-row
predictor, not the small damped increment near a boundary.

A constant-column start is tried first; otherwise the link of a strictly
positive response-based starting mean is projected onto the weighted design.
If that fails and a constant column exists, the intercept may be shifted to
obtain a feasible start. A supplied `start_params` vector (in final design order)
is checked for feasibility. The new links require every training row, including
zero-frequency rows, to have a positive predictor and a mean between exp(-30)
and exp(30). This is a numerical-domain convention matching the existing log
link bounds. The square-root link deliberately uses only the positive branch,
unlike an unconstrained evaluation of the square inverse. Boundary optima,
singular designs and designs with no automatically found feasible start may
return nonzero status. This is not a general constrained optimizer. An invalid
new-design predictor triggers the existing prediction error-stop convention.
Exposure is supported only with the log link, including for predictions and
marginal effects; explicit offsets remain available for all three links.

The model-based covariance uses expected Fisher information. Robust covariance
uses inverse observed information: identity observed weights y/mu**2 and
square-root observed weights 2+2*y/mu, multiplied by frequency and variance
weights. Individual score multipliers are (y-mu)/mu and 2*(y-mu)/sqrt(mu).
HC0 through HC3 are aliases for score White, as in statsmodels 0.14.6. Bartlett
and uniform HAC and one-/two-way cluster covariance use the existing correction
conventions. The zero-frequency limit avoids upstream's division by zero.
Indefinite robust covariances may have negative diagonal entries; corresponding
standard errors and tests are NaN, not silently truncated to zero.

`get_margeff` now dispatches to the existing generalized mean-link machinery
for identity and square root, including analytic delta-method covariance.
Marginal-effect aggregation remains **unweighted** even for weighted fits; it
is not a translation of a weighted upstream `get_margeff`. Holding offsets
fixed in this calculation is an existing Fortran capability beyond upstream
0.14.6, which rejects offset-based margins. The positive-domain flag now also
requires strictly positive square-root predictors. Legacy manually constructed
Poisson result objects with the default logit label retain historical log-link
prediction and marginal-effects behavior.

## Verification

`tools/generate_glm_poisson_links_reference.py` uses statsmodels 0.14.6 to
construct 48 deterministic datasets (two links, counts/rates, twelve designs
and weight/offset configurations per combination). There are 400 direct
upstream robust covariance comparisons. For zero-frequency observations,
observed information is evaluated on active rows and full-size score arrays
retain the omitted rows as exact zeros. The largest absolute upstream score
at the reference estimates is 5.347e-12. Analytic unweighted marginal effects
and their covariance are checked on all datasets, including two direct
unweighted no-offset upstream get_margeff comparisons.

`test/test_glm_poisson_links.f90` passed all 48 reference datasets, 528
covariance configurations, 72 literal integer-frequency replication checks,
48 supplied-start checks and 24 equivalent rate/count representations. It
also tests default weights, positive-start fallback, invalid links/exposure,
negative starts, infeasible designs, boundary optima, offset-only and
intercept-only fits. Five negative robust covariance diagonals correctly
produced NaN standard errors. There were 33,160 numerical comparisons, with
maximum scaled discrepancy 1.3108539809181252e-9 (absolute error divided by
max(1,abs(reference))).

All 252 library source units compiled under GNU Fortran 14.2 with
-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps
-fbacktrace; the GLM implementation was recompiled after fixing legacy
manual-result dispatch. The new test, 27 previous regression programs and
eight examples passed. The reproducible clean build/test driver is
`tools/verify_glm_poisson_links_gfortran.py`. FPM, optimized builds, Windows
and the complete historical runtime suite were not tested. The previous
executable-stack linker warning and missing historical QIF fixture remain.

## Next upstream gap

Implement weighted Lasso, ridge and elastic-net fitting and selected-model
refits for the Poisson identity and square-root links. Existing regularization
still supports only the Poisson log link. Later gaps include binomial identity,
log and log-complement links, weighted negative-binomial GLMs, and noncanonical
score tests, constrained fits and influence diagnostics. Weighted marginal-effect
aggregation remains a proposed extension, not missing upstream functionality.
