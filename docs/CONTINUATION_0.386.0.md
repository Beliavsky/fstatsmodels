# v0.386.0 — marginal effects for all translated binomial and NB2 GLM links

This release completes `get_margeff` for the eight binomial and five fixed-alpha
negative-binomial link classes translated from statsmodels 0.14.6. The shared
marginal-effects engine now handles complementary log-log, log-log, Cauchy,
log-complement, canonical NB2 and general power links, in addition to the
existing identity, log, logit, probit, reciprocal, inverse-squared and square-root
links. The ordinary fitting routines are unchanged.

## API

```fortran
fit = glm_binomial(y,x,add_intercept=.true.,link='logc')
margins = fit%get_margeff(at='overall',method='dydx',dummy=.true.)

nb = glm_negative_binomial(y,x,alpha=0.6_dp,add_intercept=.true., &
    link='power',link_power=0.5_dp)
margins = nb%get_margeff(at='mean',method='eydx',dummy=.true.)

margins = glm_mean_marginal_effects(beta,x,'negative_binomial', &
    cov_params=cov,inserted_intercept=.true.,nb_alpha=0.6_dp)
```

Existing positional arguments are unchanged. The optional standalone
`nb_alpha` specifies fixed canonical-link alpha (default 1), `link_power`
specifies a nonzero exponent (default 1), and `probability_mean` checks the
identity/log predictor domains for binomial probabilities. The result link
label has expanded from length 6 to 20 to represent the canonical NB2 name.
The existing identity/inverse abbreviations (`ident`, `inv`, `invsq`) are
retained. Covariance is optional. The NB2 result method now also permits
point-only evaluation of non-refitted regularized fits, consistent with the
other GLM result methods. Refitted covariance is conditional on model selection.

## Mathematics and conventions

For eta = x beta + fixed and inverse link h, a continuous regressor j has
marginal effect beta_j h'(eta). For eydx/eyex replace h with log h; for dyex/eyex
multiply by x_j. Its coefficient Jacobian is the same transformation applied
to the derivative h'(eta) e_j + beta_j h''(eta) x. Dummy effects are differences
between 1 and 0, while count effects use the statsmodels central difference
(h(eta at x+1)-h(eta at x-1))/2. For semi-elasticities these are log-mean
differences. The covariance is J Cov(beta) J^T. Standard errors, normal z/p
statistics and confidence intervals are calculated for aggregated results.
`at='all'` returns only per-observation effects. Other modes are overall, mean,
median and zero. Constant regressors are omitted. A full alternate design can
be supplied with `atexog`; upstream dictionary-style column overrides are not
implemented.

For canonical NB2, h(eta)=exp(eta)/(alpha*(1-exp(eta))) and
h'(eta)=h(eta)/(1-exp(eta)). `expm1_safe` improves cancellation near zero.
For the general power link h(eta)=eta**(1/p), the log-mean derivatives are
1/(p*eta) and -1/(p*eta**2). The negative derivative of log-complement is
preserved. Counterfactual predictors as well as original evaluation predictors
are checked for invalid domains. Log-log and complementary log-log use finite
exponential bounds; extreme underflow/overflow and invalid or indefinite
marginal variances can cause evaluation failure. There is no clipping to make
an invalid identity/log/log-complement probability valid.

Offsets are fixed during differentiation and counterfactual contrasts.
Stored offsets apply only when neither `x`, `atexog` nor an explicit fixed
predictor is supplied. This is a supplementary Fortran capability, not upstream
coverage: statsmodels 0.14.6 `GLMResults.get_margeff` rejects offsets. Exposure
is log-link-only and not allowed for binomial models. Average aggregation is
unweighted even if the coefficients came from a weighted fit; weighted margins
remain a proposed extension. No new post-selection inference is claimed.

## Verification

`tools/generate_glm_all_link_margins_reference.py` builds deterministic
reference data using statsmodels 0.14.6 and independent inverse-link formulas
with complex-step differentiation for Jacobians. It compares ordinary and HC0
covariance, no-offset and fixed-offset cases, all five evaluation modes, all
four transformations, dummy/count flags, and alternate evaluation designs.
The 54 datasets comprise all eight binomial links and ten NB2 configurations
(including two canonical alpha values and five power exponents). The simulated
responses are gently perturbed proportions or positive means to keep unsafe
links and their contrasts inside the valid domains.

- 2,052 configurations; 1,188 direct upstream comparisons (unweighted,
  no-offset, original design); 288 alternate designs.
- Direct maximum absolute effect difference 1.78e-15; maximum scaled covariance
  difference 2.61e-9 (upstream discrete Jacobians may be numerical).
- Fortran test: 2,052 standalone and 2,052 fitted-result configurations,
  411,226 total checks (including structural checks). Maximum scaled error
  9.33e-15 for supplied coefficients and 2.13e-8 including fitted coefficients
  and covariance. The fits in this comparison use upstream coefficients as
  starts; the example also exercises automatic starts.
- Invalid-domain and invalid-parameter checks, plus point-only regularized and
  selected-model-refitted margins for binomial and NB2.
- All 252 source units compiled cleanly with GNU Fortran 14.2.0, Fortran 2018,
  implicit-interface errors and runtime checks. All 34 preceding regression
  programs and 15 preceding examples passed. The new example passed.

Reproduce with `python tools/verify_glm_all_link_margins_gfortran.py`.
The reference fixture is included. FPM, Windows, optimized builds and the full
historical runtime suite were not tested. Existing executable-stack linker
warnings and the absent historical QIF reference fixture remain.

## Next upstream work

Gaussian GLMs with log and inverse links (identity baseline), then Tweedie
power links. The installed statsmodels 0.14.6 family definitions list Gaussian
Log/Identity/InversePower and Tweedie Log/Power. Robust covariance of
regularized refits and dictionary-style evaluation overrides remain gaps.
