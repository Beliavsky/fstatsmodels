# Continuation v0.382.0 — probability-domain binomial elastic net

This release extends the existing `glm_binomial_fit_regularized` vector and
success/failure-matrix overloads to the remaining three binomial links listed
in statsmodels 0.14.6: identity, log, and log-complement. Link identifiers match
`glm_binomial`: `identity`, `log`, `logc` (also `log-complement` and
`log_complement`). The other five binomial links and all three Poisson links
retain their existing interfaces and behavior.

```fortran
fit = glm_binomial_fit_regularized(y, x, add_intercept=.true., &
    link='identity', alpha_vector=[0.0_dp, 0.075_dp, 0.1_dp], &
    l1_wt=0.8_dp, freq_weights=freq, var_weights=precision, refit=.true.)
fit = glm_binomial_fit_regularized(success_failure, x, &
    link='logc', start_params=initial, alpha=0.05_dp)
```

## Estimation and domain conventions

The objective is the negative weighted binomial log likelihood divided by
physical row count, plus the coefficient-specific elastic-net penalty. The
likelihood includes grouped trial counts and both frequency and variance
weights. The existing shared proximal Fisher-scoring solver uses the exact
score, Fisher-information quadratic model, coordinate updates, and objective
backtracking. For the three new links, it rejects any trial point with a
probability outside [1e-12, 1-1e-12] (including zero-frequency rows), rather
than clipping invalid probabilities. The first and second link derivatives
are shared with the unregularized fitter in v0.381.0.

A supplied start must be finite, of the fitted coefficient dimension and
interior. Automatic starts first try zero coefficients if the offset alone
is feasible, then a constant-column weighted sample-mean start, and, if
needed, a weighted projection of interior response means, with recentering
when a constant column and feasible predictor range allow it. This is a
heuristic, not a general linear feasibility solver. Some designs require
explicit feasible `start_params`. Ridge fitting can be underdetermined when
a feasible start exists.

Selected-model refitting retains coefficients with no L1 penalty and fixes
excluded coefficients at zero. Covariance is the inverse expected Fisher
information for the selected parameters, padded with zeros for excluded
coefficients. Inference uses fixed binomial dispersion one; residual df is
sum(frequency weights) minus selected dimension. If refitting fails the
existing result retains the penalized estimates and reports nonzero status.
A zero-dimensional selected model is permitted when its offset is feasible.
As with the unregularized fitter, predictions enforce the probability domain.

The solver seeks interior stationarity (KKT residual for the L1/L2 objective),
not a general inequality-constrained boundary optimum. Near-boundary behavior
is subject to the numerical probability bounds and convergence tolerance;
boundary optima may return nonzero status. Robust covariance for regularized
refits, general linear constraints and non-logit/probit binomial marginal
effects remain separate upstream gaps. Model selection inference is naive
post-selection inference, not adjusted for selection uncertainty.

## Reference and regression checks

`tools/generate_glm_binomial_domain_links_regularized_reference.py` constructs
72 deterministic datasets (three links, three response forms, eight weighting,
penalty and refit configurations). It uses scipy split-variable SLSQP with
linear predictor constraints and polishes interior solutions with the
statsmodels 0.14.6 score. The independent reference checks stationarity and
probability feasibility. All 54 direct Lasso/elastic-net comparisons to
statsmodels agreed. Four of 18 direct ridge comparisons met the coefficient
tolerance; the other 14 had small objective differences, with maximum excess
of 2.8828895e-10. All 45 nonempty selected-model refits were checked against
upstream fits and expected information; the other nine selected models were
empty with feasible offsets. Ridge comparisons use objective values as well
as the independently polished coefficients; upstream stopping criteria differ.

`test/test_glm_binomial_domain_links_regularized.f90` passed all 72 datasets,
135,157 numerical comparisons (maximum scaled error 1.531571595475177e-8,
using absolute error divided by max(1,abs(reference))), 54 integer-frequency
replications (penalty rescaled by physical row-count ratio), 24 grouped vs
proportion representations, 24 log-complement vs reversed-response log-link
checks, and 54 selected-model refits including nine empty models. Additional
tests cover automatic projection without a constant column, underdetermined
ridge with feasible offsets, intercept-only analytic MLE, alias handling,
invalid penalties and starts, and rejection of convergence for the tested
boundary optima. An older unsupported-link test now uses a genuinely
unsupported identifier rather than identity.

A clean GNU Fortran 14.2 build compiled all 252 source units with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps -fbacktrace`.
The new suite, 30 prior regression programs and 11 examples passed. The new
suite was rerun with the additional boundary, initialization and complement
checks using the same clean library objects. Reproduce with
`python tools/verify_glm_binomial_domain_links_regularized_gfortran.py`.
FPM, optimized builds, Windows and the full historical runtime suite were
not tested. The preexisting executable-stack linker warning and omitted QIF
reference fixture remain.

## Next upstream gap

Add weighted fixed-dispersion negative-binomial GLM fitting, including
frequency and variance weights, exposure and model-based covariance. Then
extend robust covariance, regularization and remaining negative-binomial links
as supported upstream. Weighted marginal-effect aggregation remains an
explicitly labeled extension rather than missing upstream functionality.
