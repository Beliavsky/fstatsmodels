# v0.399.0 — discrete-family ordinary GLM dispersion

## Public API

`glm_binomial` (both vector and grouped successes/failures overloads),
`glm_poisson`, `glm_negative_binomial` and its legacy alias
`glm_negative_binomial_log` accept the appended optional arguments
`fixed_scale` and `scale_type`. The latter accepts `"X2"` (or `"x2"`)
for Pearson scale and `"dev"` (also `"DEV"` or `"Dev"`) for deviance
scale. Fixed and estimated scale options are mutually exclusive. Omission
retains the exact previous unit-scale path. The fitted scale must be finite
and strictly positive. All previously translated links, both types of
observation weights, offsets and existing log-link exposure support are retained.

```fortran
fit = glm_poisson(y,x,add_intercept=.true.,scale_type="X2")
nb = glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true., &
    fixed_scale=0.7_dp,cov_type="HC0")
```

`glm_fit_constrained_general` now forwards these options to discrete-family
reduced and unrestricted fits. Covariance is reconstructed in original
coefficient coordinates using the free-parameter dispersion and effective df.
The older canonical constrained interface is unchanged.

## Dispersion conventions

The common dispersion phi does not change the solution of the ordinary GLM
estimating equations. The solver therefore retains its existing unit-scale
iterations and computes the requested scale after convergence. The model-based
coefficient covariance is multiplied by phi; standard errors, z-statistics
and normal p-values are updated accordingly. The sandwich covariance remains
unchanged because the common scale factors in the score and inverse observed
information cancel. This applies to all existing HC, HAC and cluster options.
Frequency weights still enter effective residual degrees of freedom as
`sum(freq_weights) - k`, where k is the number of fitted coefficients.

In statsmodels 0.14.6 the grouped-binomial Pearson scale estimating equation
uses `sum(f*v*(y-mu)**2/(mu*(1-mu)))/df_resid`, where y is the proportion;
the reported Pearson chi-square includes `n_trials` in each summand. The
Fortran implementation intentionally matches this distinction. Deviance scale
uses the full weighted deviance, including grouped-binomial trial counts.
The reported Pearson chi-square and deviance remain unscaled in every family.

Upstream Binomial.loglike_obs ignores phi, while Poisson and NegativeBinomial
loglike_obs divide the unit-scale weighted log likelihood by phi. AIC and
likelihood-based BIC follow those upstream conventions. These are working
likelihood diagnostics for non-unit discrete dispersion, not generally
normalized probability likelihoods. The general constrained fitter flags LR
comparisons as approximate when either model uses estimated dispersion or
when the specified discrete-family scale is not one. As before it does not
report a negative LR statistic from non-nested working-likelihood values.

`glm_results%fitted_variance` is phi times the previous analytic-weight and
trial-adjusted response variance. NB2 preserves its legacy convention of
reporting `phi*(mu+alpha*mu**2)` without division by analytic weights. Its
`resid_pearson` and `resid_deviance` remain unscaled, variance-weighted residuals,
and `zero_probability` remains the unit-scale NB2 distribution's mass at zero.
The fixed NB2 ancillary alpha is distinct from the common GLM dispersion phi.
Existing influence methods receive the fitted phi and covariance.

## Verification

Run `python tools/generate_glm_discrete_scale_reference.py` with NumPy, SciPy
and statsmodels 0.14.6, then `python tools/verify_glm_discrete_scale_gfortran.py`.
The latter builds all library sources and runs the targeted regression suite
without FPM or external BLAS/LAPACK (optionally `--optimized`).

The 162 reference datasets cover eight binomial links, three Poisson links,
and seven NB2 link/exponent configurations (all five supported link classes),
three weight modes (unit, fractional, integer with zero frequencies), and
three dispersion choices. They include grouped counts and binomial
proportions, plus noninteger weighted count-family rates. All 162 ordinary
and 162 transformed constrained references passed. The independent sandwich
reference uses active-row score and Hessian formulas to avoid upstream
zero-weight division by zero, retaining physical row positions in HAC and
cluster corrections. The generator also passed 324 direct upstream HC0,
uniform HAC and two-way-cluster covariance comparisons and 114 direct
upstream constrained-fit comparisons. Upstream's direct constraint path can
lose grouped trial counts; those 48 cases use independent transformed-design
fits with original successes/failures instead.

The Fortran suite passed 53,551 numerical checks with maximum scaled error
`abs(actual-reference)/(1+abs(reference))` of 2.4951e-11, including 54 integer
frequency replication checks, 54 default unit-scale checks, 16 grouped
Pearson-scale distinction checks, nine legacy NB wrapper checks and 132
available working-likelihood comparisons. Additional tests cover Bernoulli
and integer count responses with omitted weights, count log exposure,
NB residual and zero-probability conventions, and invalid scale options.

The clean GNU Fortran 14.2 build compiled all 252 library source units
with runtime checking. All 48 targeted regression programs (including the
new suite) and 28 examples passed. The existing executable-stack linker
warning persists. FPM, optimized builds, Windows and the complete historical
runtime suite were not tested.

## Remaining gaps

Selected-model refit dispersion choices and robust refit covariance remain
separate upstream translation tasks. Fully fixed general constrained models,
constrained-result prediction/influence, cluster-adjusted t inference and
additional GLM score-test variants are still pending. No new statistical
extension is counted as upstream coverage by this release.
