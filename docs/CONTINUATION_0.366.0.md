# Continuation v0.366.0 — upstream treatment-effect diagnostics

## Scope

Translate `TreatmentEffect.overlap_summary` and `TreatmentEffect.balance_table`
from the statsmodels development series (PR #10235). These are upstream
numerical methods, not supplementary statistical extensions. References:

- https://www.statsmodels.org/dev/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.overlap_summary.html
- https://www.statsmodels.org/dev/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.balance_table.html
- https://www.statsmodels.org/devel/release/index.html
- https://github.com/statsmodels/statsmodels/pull/10235

The Fortran implementation is independent; no Python source was copied.

## API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: teffects_fit, treatment_effects_results, &
    te_overlap_results, te_balance_results, overlap_summary, balance_table

type(treatment_effects_results) :: fit
type(te_overlap_results) :: ov
type(te_balance_results) :: bal

fit = teffects_fit(y, x, treatment, 'aipw', propensity_exog=z, &
    ps_bounds=[0.001_dp,0.999_dp])
ov = fit%overlap_summary()
bal = fit%balance_table(effect_group=1)
if (ov%status == 0 .and. bal%status == 0) then
    print *, ov%nobs, ov%median, ov%n_below, ov%n_above
    print *, bal%smd, bal%smd_weighted
end if
! Alternatively, operate on supplied raw probabilities without model fitting.
ov = overlap_summary(treatment, raw_propensity)
bal = balance_table(treatment, raw_propensity, z, effect_group=1)
```

- `te_overlap_results` fields `nobs`, `minimum`, `q25`, `median`, `q75`,
  `maximum`, `n_below`, and `n_above` have two elements, controls first and
  treated observations second. Quantiles use the linear interpolation rule
  (NumPy default); counts are strictly outside the specified bounds. At
  least one observation per group is needed. Raw probabilities in [0,1]
  are accepted even if balance calculation would require clipping.
- `te_balance_results` fields `mean_control`, `mean_treated`,
  `mean_control_weighted`, `mean_treated_weighted`, `smd`, and `smd_weighted`
  have one element per column of `exog`, in input order. Both result types
  include `status` (zero means success), `message`, and `ps_bounds`.
- `effect_group=-1` selects ATE (default), `0` selects ATU/ATC, and `1`
  selects ATT/ATET. The diagnostic target is independent of the original
  fitted target, as in upstream. For ATE the control/treated weights are
  `1/(1-p)` and `1/p`; ATT uses `p/(1-p)` and `1`; ATU uses `1` and
  `(1-p)/p`. Normalize weights separately in each group.
- Balance requires at least two observations per group and finite numeric
  covariates. Standardized differences use treated minus control means over
  the square root of the average of the two unweighted sample variances
  (ddof=1). This denominator remains fixed after weighting and for all
  targets. Columns constant in both groups (even with different constants)
  yield NaN SMDs. Binary covariates use the same sample-variance convention.
- Standalone routines default to bounds `[0.001_dp,0.999_dp]`; `[0,1]`
  explicitly disables clipping. Balance requires strictly interior effective
  probabilities. Fitted-result methods instead use exactly the stored
  fit's original bounds and effective scores, including the legacy unclipped
  default. Result methods never refit or trim the sample.
- Fitted-result balance defaults to the saved selection-model regressors;
  supply `exog` explicitly for supplied propensity scores or to examine
  additional covariates. Regression adjustment (RA) still ignores propensity
  arguments in the existing estimator; standalone diagnostics can be used
  on external propensity scores, but RA result methods reject the dummy
  0.5 score vector. Unlike Python, these routines do not return labelled
  DataFrames or accept string target aliases.

## Computation

Overlap reuses the existing merge-sort quantile engine, requiring O(n log n)
work and O(n) temporary storage. Balance uses log-normalized weights,
reference-centered means, power-of-two column scaling, and scaled norms for
sample standard deviations. Its work is O(n k) for k covariates and n
observations with O(n+k) temporary and output storage (apart from the input).
Fitted logistic models retain a copy of the original selection design for
subsequent default balance calls. No new external Fortran dependencies.

These are descriptive diagnostics, not proof of overlap, identification,
or absence of confounding. No observations are dropped. Formal trimming,
plotting, and probit selection fitting are not implemented in this release.

## Verification

Regenerate independent references using
`python tools/generate_teffects_diagnostics_reference.py` (NumPy and mpmath).
Run `python tools/verify_treatment_effects_gfortran.py --build <fresh directory>`.
The driver now propagates dependency-object modification times to rebuild
modules that depend on a changed result type. The older driver could leave
an inconsistent umbrella module when recompiling a changed derived type.

GNU Fortran 14.2: clean runtime-checked compilation of 251 library source
units; the final treatment-effect and umbrella units rebuilt after the
result-type layout was finalized. The 96 reference datasets and 288 balance
configurations passed 15,368 numerical/count checks, plus separate invalid
input, fitted-result integration and 100,000-observation tests. References
use NumPy 2.3.5 quantiles and mpmath 1.3.0 at 90-digit precision for moments.
Maximum scaled error: 2.3869795029440866e-15. The same tests passed with
both changed modules and the test program rebuilt at -O3 -march=native,
reusing the unchanged checked library objects. The three previous suites
(treatment effects, joint GMM, target/clipping) passed in both builds:
36 + 48 + 36 datasets and 4,607 + 31,691 + 62,942 checks. Integrated example
passed in both builds. The example's nonconstant covariate SMD decreased
from 0.4435617370 to 0.0230822925 for the ATT target.

The development Python methods were verified against their published
formulas, not executed directly. FPM was unavailable and the complete
historical runtime suite was not rerun. Existing unrelated executable-stack
linker warnings remain.

## Next development

Add probit selection models to `teffects_fit`, with the appropriate probit
likelihood score/information and derivative of the propensity under joint
GMM inference, then continue the multivariate least-squares and GLM audits.
Supplementary extensions remain deferred.
