# v0.209.0 — Binary-treatment causal effect estimators

The new `statsmodels_treatment_effects` module implements the **point-estimation**
algorithms in `statsmodels.treatment.treatment_effects.TreatmentEffect`, which
was introduced in statsmodels 0.14.0. The Fortran entry point
`teffects_fit` (also `treatment_effects_fit`) supports five methods:

| `method` | Estimator | Additional models |
|---|---|---|
| `ipw` | Normalized inverse-probability weighting (Hájek) | Propensity |
| `ra` | Linear regression adjustment (two treatment-specific OLS models) | Outcome |
| `aipw` | Augmented inverse-probability weighting | Propensity + OLS outcome |
| `aipw_wls` | AIPW with special propensity-dependent WLS outcome regressions | Propensity + WLS outcome |
| `ipw_ra` | Inverse-probability-weighted regression adjustment | Propensity + WLS outcome |

The statistical formulas are implemented independently; no Python code has
been copied. The module introduces no new external dependencies. It reuses
this package's existing `ols`, `wls`, and binomial-logit `glm_binomial`.

## Assumptions and interpretation

`y(n)` is the observed numerical outcome, `treatment(n)` is a 0/1 treatment
indicator, and `x(n,k)` is a design matrix for the outcome model. Include an
intercept column explicitly where appropriate. For methods using a propensity
score, either pass `propensity(n)` or a design `propensity_exog(n,q)` to fit a
logistic propensity model automatically. These are **Pr(T=1|Z)**, never an
exposure or response probability. The logistic design also needs any desired
intercept explicitly. This implementation does not clip propensities and
rejects scores at exactly 0 or 1.

Estimated effects are causal only under consistency, conditional
exchangeability (no unmeasured confounding given the adjustment covariates),
and positivity. A successful computational fit cannot establish those
assumptions; inspect overlap and covariate balance independently.

For the whole sample (`effect_group=-1`, default), the target is average
potential-outcome means `POM0 = E[Y(0)]`, `POM1 = E[Y(1)]`, and `ATE=POM1-POM0`.
For `ra`, `ipw`, and `ipw_ra`, `effect_group=1` targets the treated population
(ATT), and `effect_group=0` the untreated population (ATU). The `ipw` target
uses propensity-score reweighting to match statsmodels 0.14.6, whereas `ra`
and `ipw_ra` evaluate predictions over the corresponding observed subgroup.
The AIPW variants presently support only the full-sample ATE, matching the
Python API.

## Point-estimation formulas

Writing `d_i` for treatment, `e_i` for propensity, `m_g(x_i)` for a separate
outcome regression in group `g`, and `n` for sample size:

- **Normalized IPW:** `POM1 = sum(w_i d_i y_i/e_i) / sum(w_i d_i/e_i)` and
  `POM0 = sum(w_i (1-d_i) y_i/(1-e_i)) / sum(w_i (1-d_i)/(1-e_i))`.
  For ATE, `w_i=1`; for ATT, `w_i=e_i`; for ATU, `w_i=1-e_i`.
- **RA:** fit two groupwise OLS models and average their predictions for the
  requested target population.
- **AIPW:** `POM1=mean(m_1(x) + d*(y-m_1(x))/e)`, and
  `POM0=mean(m_0(x) + (1-d)*(y-m_0(x))/(1-e))`.
- **AIPW-WLS:** the preceding AIPW moments, but fitting group 1 with
  weights `(1-e)/e**2` and group 0 with weights `e/(1-e)**2`.
  These unusual weights reproduce statsmodels 0.14.6 exactly.
- **IPW-RA:** use groupwise WLS weights `1/e` for treated and `1/(1-e)` for
  controls, then average each fitted outcome on target rows. ATT uses treated
  weight 1 and control weight `e/(1-e)`; ATU uses treated weight
  `(1-e)/e` and control weight 1.

## Public Fortran API

```fortran
use statsmodels, only : teffects_fit, treatment_effects_results
real(real64) :: y(n), X(n,k), Z(n,q)
integer :: treatment(n)
type(treatment_effects_results) :: result

! Logistic propensity is fitted internally; X and Z include intercepts.
result = teffects_fit(y, X, treatment, 'aipw', propensity_exog=Z)
if (result%status /= 0) error stop trim(result%message)
print *, result%ate, result%pom0, result%pom1

! Or use externally calculated propensity scores:
result = teffects_fit(y, X, treatment, 'ipw_ra', &
                      propensity=ps, effect_group=1)
```

The `treatment_effects_results` type contains `ate`, `pom0`, `pom1`,
`propensity(:)`, optional fitted `propensity_params(:)`, optional groupwise
`params0(:)`/`params1(:)` and `predicted0(:)`/`predicted1(:)`, `nobs`, `n0`,
`n1`, `effect_group`, `method`, `fitted_propensity`, `status`, and `message`.
`status=0` means successful **point estimation**, not proven causal
identification or valid standard errors.

## Numerical verification

`tools/generate_treatment_effects_reference.py` creates 36 deterministic
regression problems (outcome designs of two to four predictors, different
logit selection models, heterogeneous treatment rates and noise). For each
problem, the fixture contains statsmodels 0.14.6 estimates for all five
methods and permitted target populations (11 combinations), treatment-group
OLS coefficients, the fitted logit propensity coefficients, and predicted
propensity scores. `test/test_treatment_effects.f90` checks all result
scalars and the logistic regression path. It rejects invalid method names,
missing propensity scores, invalid treatment, nonfinite propensity scores,
and unsupported AIPW subgroup targets.

To regenerate the fixture and verify with GNU Fortran:

```bash
python tools/generate_treatment_effects_reference.py
python tools/verify_treatment_effects_gfortran.py
python tools/verify_treatment_effects_gfortran.py --all
fpm build
fpm test --target test_treatment_effects
fpm run --example treatment_effects_example
```

See `docs/BUILD_VERIFICATION_0.209.0.md` for the actual checks performed.

## Limitations and next steps

**Not yet implemented:** statsmodels' nuisance-parameter-adjusted joint GMM
sandwich standard errors, confidence intervals and hypothesis tests. This
release intentionally provides **point estimates only** and does not claim
inferential parity with `TreatmentEffect(...).<method>(return_results=True)`.
There is no probit selection fit in this new API, no cross-fitting, missing-data
handling, overlap-trimming option, user-supplied subgroup weighting, bootstrap,
or nonlinear outcome regression. Groupwise linear designs must have full rank,
and each group must contain more observations than regressors for outcome
regression methods. No automatic propensity score clipping is applied; extreme
scores can make inverse weights unstable.

Future development should favor another unimplemented statsmodels statistical
algorithm family rather than continuing to refine treatment effect inference.
