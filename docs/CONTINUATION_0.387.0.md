# v0.387.0 — Gaussian GLM identity, log and inverse links

`glm_gaussian` translates ordinary Gaussian-family GLM fitting and inference
from statsmodels 0.14.6. It returns the existing `glm_power_results` type;
`var_power=0`, `family='gaussian'`, and the default link is identity. Unlike
Gamma and inverse Gaussian, Gaussian responses need not be positive. The
inverse link supports positive, negative and mixed-sign predictors.

```fortran
fit = glm_gaussian(y,x,link='log',add_intercept=.true., &
    freq_weights=freq,var_weights=precision,cov_type='HC0')
fit = glm_gaussian(y,x,link='inverse',add_intercept=.true., &
    fixed_scale=0.42_dp,cov_type='cluster',groups=firm)
margins = fit%get_margeff()
```

All three links accept offsets, real frequency weights (including zeros),
positive variance weights, supplied starting coefficients, and model-based,
HC0–HC3, Bartlett/uniform HAC, and one-/two-way cluster covariance. Exposure
is log-link-only. The default dispersion is the weighted Pearson chi-square
divided by effective residual df = sum(frequency weights) - k. For Gaussian
models the deviance equals Pearson chi-square, so X2 and deviance scale
estimation coincide. `fixed_scale` can instead supply a positive known scale.
The fitted variance is scale / variance weight. Predicted variance for new
observations defaults to scale, or scale / supplied new precision.

## Mathematics and numerical conventions

The fitter solves weighted nonlinear least squares by damped Fisher scoring
with normalized response and design units. For inverse mean h(eta), the
score divided by common precision is (y-h)*h', the expected information
factor is h'**2 and the observed information factor is h'**2-(y-h)*h''.
Robust inference uses the observed information, as upstream GLMResults does;
common dispersion cancels. As with other translated GLMs, HC0–HC3 are aliases
for the same uncorrected score-based estimator in statsmodels 0.14.6. HC/HAC
scores carry square-root frequencies; cluster sums carry full frequencies.
Zero-frequency rows are handled by the active-row limit of the score and
observed Hessian. HAC retains physical row ordering; small-sample correction
uses physical row counts. An indefinite robust covariance is retained, with
NaN for undefined standard errors. Normal inference is used (not adjusted
cluster Student-t inference).

Gaussian log likelihood includes the variance-weight log normalizer. For
identity, `llf` profiles the scale using SSE / effective nobs, even if a fixed
scale is supplied for covariance, consistent with upstream `llf_scaled()`.
Nonlinear-link likelihood uses the fitted or supplied scale. AIC and
likelihood-based BIC count the regression parameters, not dispersion, as in
GLMResults. Full rank, positive residual df and positive representable
likelihood dispersion are required. Perfect-fit degenerate likelihoods are
not supported.

The reciprocal inverse link has a singularity at zero. Fitting remains on the
rowwise sign branch of the initial predictor; automatic initialization chooses
a common sign based on the weighted response mean, and may require a constant
column to shift the predictor. Supply feasible `start_params` for mixed-sign
branches or difficult designs. The nonlinear objective can have local optima;
convergence does not establish a global optimum. Finite numerical ranges and
undamped scoring-step convergence checks prevent artificial boundary
convergence. Prediction allows either sign for the reciprocal link but rejects
zero. Log-link responses can be zero or negative, even though their fitted
means must be positive.

The existing marginal-effects method is enabled for Gaussian results, with
signed inverse mean derivatives for dydx/dyex. Log-mean transformations require
positive means. A new optional standalone `signed_inverse` flag defaults to
false, preserving existing domain checks for other families. Average effects
are unweighted. Fixed-offset differentiation is an existing supplementary
capability beyond upstream; weighted aggregation is still deferred.

## Verification

`tools/generate_glm_gaussian_reference.py` produces 40 deterministic datasets
using statsmodels 0.14.6: identity, log, positive reciprocal, negative reciprocal
and mixed-sign reciprocal (eight datasets per configuration). Each includes
weighted likelihood/dispersion, predictions, covariance and independent
analytical average marginal effects. The reference generator checks 300 direct
upstream robust fits and five direct upstream unweighted marginal-effect fits;
zero-frequency covariance references use the active-row limit. Two-way
cluster covariance and uniform HAC can be indefinite.

- 40 Fortran datasets; 400 robust covariance configurations; 35,330 numerical
  comparisons; maximum scaled discrepancy 2.4555e-11.
- 32 automatic starts, 40 supplied-start checks, 25 frequency replication
  cases, 10 zero-row deletions, 8 exposure/offset equivalences.
- Negative-response log fits, negative/mixed-sign inverse fits, fixed-scale
  cases, marginal-effect covariance, two response-unit scaling checks (1e5),
  default identity and invalid inputs. Eight negative robust variance
  diagonals correctly return NaN standard errors.
- GNU Fortran 14.2 with Fortran 2018, runtime checking and implicit-interface
  errors: all 252 library source units compile; the 35 preceding regression
  programs and 16 preceding examples passed, as did the new test and example.

Reproduce with `python tools/verify_glm_gaussian_gfortran.py`. The reference
fixture is included. FPM, optimized builds, Windows and the complete historical
runtime suite were not tested. Existing executable-stack linker warning and
absent historical QIF reference fixture remain.

## Next upstream work

General Tweedie power links, then weighted Gaussian elastic-net fitting (log
and inverse, identity as baseline) and selected-model refits. Remaining GLM
work includes robust covariance for regularized refits and dictionary-style
marginal-effect evaluation overrides.
