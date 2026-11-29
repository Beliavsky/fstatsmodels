# v0.259.0: Regularized Gamma, inverse Gaussian and Tweedie GLMs

Added `glm_power_fit_regularized` and `glm_power_regularized_results`, extending
`GLM.fit_regularized` to the existing power-variance log-link families.
The existing ordinary GLM and `elastic_net_fit` interfaces are unchanged.

```fortran
use statsmodels, only: glm_power_fit_regularized, glm_power_regularized_results
type(glm_power_regularized_results) :: fit
fit=glm_power_fit_regularized(y,x,'tweedie',var_power=1.5_dp, &
    alpha=0.05_dp,l1_wt=0.8_dp,add_intercept=.true.,refit=.true.)
if (fit%status/=0) error stop fit%message
print *, fit%params,fit%regularization%penalized_params
print *, fit%regularization%selected,fit%regularization%kkt_inf_norm
```

## Objective and numerical algorithm

With eta = X beta + offset + log(exposure), mu = exp(eta), the
objective is

    D(y,mu)/(2*n*phi) + sum_j alpha_j*(l1_wt*abs(beta_j)
                                    + (1-l1_wt)*beta_j**2/2),

where D is unscaled family deviance, and `scale=phi` is a fixed dispersion
(default 1). At fixed dispersion this differs from the normalized
negative log likelihood only by a constant independent of beta. In
particular, scaling phi and adjusting alpha inversely leaves the
coefficient minimizer unchanged. The upstream GLM elastic-net route uses
unit dispersion for L1_wt>0; its separate ridge route can use a
parameter-dependent scale. The Fortran implementation uses the same
fixed-scale objective for all L1 fractions, including zero. Gamma and
inverse Gaussian return the fixed-scale log density in `llf`; Tweedie
returns NaN for `llf`, AIC and BIC, since the density normalization is
not implemented. The optimizer's `regularization%llf` and
`%penalized_llf` are **relative to the saturated model** at the fixed scale,
not the full log density. `%objective` and `%penalty` refer to the penalized
fit even if the final parameters have been refitted.

The score in linear-predictor coordinates is
(y-mu)*mu**(1-p)/phi. Expected information has weight mu**(2-p)/phi.
Gamma uses p=2, inverse Gaussian p=3, and Tweedie requires 1<p<2.
The existing shared proximal solver uses the positive Fisher curvature,
coordinate descent for the quadratic subproblem, full KKT checks and
backtracking on the actual objective. Zero coefficients are allowed to
re-enter. The Gamma and Tweedie log-link objectives are convex; the
inverse Gaussian log-link objective is not globally convex, so KKT
convergence alone is not a certificate of a global minimum. Use
`start_params` to explore different starting points if appropriate.

The deviance is evaluated relative to the saturated model using
`expm1_safe`; a series near exact fits avoids cancellation. The saturated
Gamma log-density constant uses a Stirling expansion at large shape to
avoid cancellation. The fixed-scale formulation also avoids the need to
evaluate the Tweedie density's normalizing constant.

## Arguments and results

- `family='gamma'`, `'inverse_gaussian'`, or `'tweedie'`;
  `var_power` is required for Tweedie, optional (matching the family) otherwise.
- `alpha` defaults to 0.05, and `l1_wt` defaults to one; specify either
  `alpha` or `alpha_vector`, not both. Supply one vector entry for each
  final design column, including the inserted intercept. Set its entry
  to zero if the intercept should not be penalized. A scalar penalizes
  every coefficient, including the intercept.
- `add_intercept=.true.` uses the existing `add_constant` helper;
  the default assumes that the design already contains all required terms.
  `offset` and strictly positive `exposure` can be used together. Both are
  copied into a combined fixed term, not modified in place. The reference
  generator isolates a statsmodels 0.14.6 offset-mutation issue when
  `fit_regularized` is called with both offset and exposure.
- `start_params` (default zero), `max_iter` (default 500), `max_cd_iter`
  (default 3000) and `tol` (default 1e-9, on normalized KKT residual).
- `refit=.true.` fixes excluded coefficients at zero and removes the
  penalty for selected coefficients, including those with no L1 penalty.
  A failed/singular refit returns status 4 and retains the penalized fit.
  Status 0 indicates success; 1 invalid inputs; 2 iteration limit;
  3 invalid numerical evaluation/line search failure; 4 failed refit.
  `converged` describes the penalized fit, even if refitting fails.
- Results inherit the existing `glm_power_results` prediction and variance
  methods. `scale` is the supplied **fixed** dispersion, not the default
  Pearson estimate of the older ordinary GLM. `params`, `fittedvalues`,
  `fitted_variance`, `resid_response`, `deviance` and `pearson_chi2` refer
  to the returned fit. Prediction accepts offsets and exposure on the new
  rows; when an intercept was inserted pass the original reduced design.
- Without a successful refit, standard errors and covariance are absent,
  `df_resid=-1`, and AIC/BIC are NaN. With refit, covariance is the
  fixed-scale inverse Fisher information of the selected design, embedded
  in the full coefficient space. Dropped coefficients have zero variance
  and undefined z/p values. This is conditional on selection, not
  selection-adjusted inference. AIC and BIC use the fixed-scale log density
  and selected model dimension when available. `pearson_scale` is provided
  separately if `has_pearson_scale` is true (successful refit and positive
  residual degrees of freedom). To obtain a Pearson-scaled covariance,
  multiply the fixed-scale covariance by `pearson_scale/scale`.
- The result's `regularization` component holds the full diagnostics,
  including KKT norm, penalty, objective, selected indices, iterations,
  and penalized coefficients. In pure ridge, every coefficient is eligible
  for refit. All-zero selected models are valid.

Gamma and inverse Gaussian require strictly positive responses. Tweedie
allows zeros with at least one positive response. The numerical envelope
is |log(y)|<=200 for positive responses, |eta|<=40, and fixed dispersion
in [exp(-20), exp(20)]. These bounds are checked, with the eta bound also
matching the existing unpenalized prediction interface. Designs must be
finite, with n>=2 and at least one supplied column. Penalized estimation
can handle more predictors than observations and redundant columns when
regularization identifies the parameters; successful unpenalized refits
require nonsingular selected information. No observation weights,
automatic dispersion/variance-power estimation, other links, sparse
optimization, cross-validated penalties or selection-adjusted inference.
No new external dependency is needed.

## Build and test

```text
fpm build
fpm test --target test_glm_power_regularized
fpm run --example glm_power_regularized_example
python tools/verify_glm_power_regularized_gfortran.py --all --regressions
```

The reference generator is `tools/generate_glm_power_regularized_reference.py`.
It uses independent split-variable optimization plus active-equation
polishing, fixed-scale statsmodels analytical scores, and selected-model
score equations and Fisher covariance. See `docs/BUILD_VERIFICATION_0.259.0.md`.
