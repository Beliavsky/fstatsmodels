# v0.362.0: Treatment-effect joint GMM inference

## Upstream translation

This release fills a missing part of `statsmodels.treatment.treatment_effects.TreatmentEffect`
(the 0.14.6 baseline). It is not a supplementary extension.

- [TreatmentEffect documentation](https://www.statsmodels.org/v0.14.6/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.html)
- [TreatmentEffectResults documentation](https://www.statsmodels.org/stable/generated/statsmodels.treatment.treatment_effects.TreatmentEffectResults.html)
- [Treatment effects example notebook](https://www.statsmodels.org/stable/examples/notebooks/generated/treatment_effect.html)

`teffects_fit` and its alias `treatment_effects_fit` now provide HC0 joint
estimating-equation covariance for the five existing estimators: normalized
IPW, RA, AIPW, AIPW-WLS, and IPW-RA. The supported target populations and
point-estimation formulas are unchanged. IPW, RA, and IPW-RA support all,
untreated, and treated; AIPW and AIPW-WLS still support the full population only.

```fortran
use statsmodels, only: teffects_fit, treatment_effects_results
type(treatment_effects_results) :: fit
fit = teffects_fit(y, x, treatment, 'aipw', propensity_exog=z)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%ate, fit%pom0, fit%pom1
if (fit%inference_valid) then
    print *, fit%bse
    print *, fit%pvalues
    print *, fit%conf_int()
end if
```

`cov_params(3,3)`, `bse(3)`, `zvalues(3)` and `pvalues(3)` are in the order
ATE/POM0/POM1. `conf_int(alpha)` returns a `(3,2)` matrix of lower and upper
normal confidence limits; default alpha is 0.05. The covariance is necessarily
singular because ATE = POM1 - POM0. Zero estimated standard errors yield NaN
z-statistics and p-values. Invalid confidence levels or unavailable inference
produce NaN intervals. A successful point estimate remains available if its
inference fails (`inference_valid=.false.`, `inference_message` explains the
failure). Use `inference=.false.` for point estimates only.

## Numerical method

At the point estimate, let m_i be the stacked moment equations and J their
average Jacobian. For a just-identified system the HC0 covariance is
J^{-1} Omega J^{-T}/n, with Omega the mean outer product of centered moments.
The analytic block-triangular solve works with observation-level influence
vectors, rather than inverting Omega or running a second GMM optimization.
It first solves the fitted logistic propensity-score block, then the two
outcome-regression blocks where needed, then the potential-outcome means. The
ATE influence is their difference. Weighted outcome scores include the
analytic derivatives of the regression weights with respect to the logistic
index. The POM equations include the appropriate target population and
weight derivatives. Scaled weighted-design SVD solves avoid squaring design
conditioning when determining the rank. No new dependencies are required.

If supplied probabilities are used (`propensity=p`), their estimation
uncertainty is not included. If internally fitted probabilities are used
(`propensity_exog=z`), the logit score and derivatives are included. RA does
not require a propensity model. For a fitted propensity, all design columns
are supported; unlike older upstream private GMM classes, there is no
hard-coded six-column selection model. No propensity clipping was introduced:
this maintains the existing Fortran point estimates and the associated
unclipped moment equations. Old Python versions use method-specific clipping
in some GMM equations, so results may differ at extreme propensities. The
newer upstream `ps_bounds` clipping option remains a gap. The Fortran solver
also supports singular moment covariance when the Jacobian blocks are full rank.

Inference assumes independent observations, an appropriate identification
strategy (conditional ignorability and overlap), and usual large-sample
regularity. It does not establish causality. Probit, custom selection models,
clustered/HAC inference, full nuisance parameter covariance, and AIPW/ATT/ATU
remain untranslated. This change does not modify any existing identification
assumptions or implement those additional estimators.

## Verification

GNU Fortran 14.2.0, Python statsmodels 0.14.6, NumPy and SciPy. The two affected
library modules (`treatment_effects.f90` and the umbrella `statsmodels.f90`)
were rebuilt against the clean v0.361.0 build. The tests passed with `-O0
-fcheck=all -Werror=implicit-interface` and with the two modules and tests
compiled at `-O3 -march=native`. The unchanged library remainder was reused.
FPM was unavailable. The full historical runtime suite was not rerun.

- 48 independent datasets, 1,056 configurations, 31,691 numerical checks.
- Reference: full joint moment Jacobian computed by complex-step
  differentiation, independent of the Fortran analytic block solve.
- 33 direct upstream GMM result comparisons (six-column selection design,
  propensity scores inside old clipping bounds); max scaled covariance
  discrepancy of the independent reference vs Python GMM: 2.09e-9.
- Maximum scaled Fortran vs independent reference discrepancy: 2.15e-13
  (checked); 1.77e-13 (optimized).
- Existing point-estimation regression: 36 datasets, 4,607 checks, both builds.
- 100,000-observation AIPW and intercept-only RA; zero-response RA; zero-SE
  behavior; disabled inference and invalid confidence level.
- Integrated `treatment_effects_example` passed. An existing executable-stack
  linker warning from `conditional.o` persists.

Regenerate fixtures with `python tools/generate_teffects_gmm_reference.py`
and `python tools/generate_treatment_effects_reference.py`. Run
`python tools/verify_treatment_effects_gfortran.py --build /path/to/clean/build`
(with a new build directory) or use FPM. The older fixture was restored from
the original archive, not regenerated. See `UPSTREAM_TRANSLATION_GAPS.md` for
remaining priorities. Supplementary extensions remain deferred.
