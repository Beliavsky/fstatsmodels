# Continuation v0.367.0 — upstream Probit selection for treatment effects

## Scope and API

The upstream TreatmentEffect class supports Probit and Logit selection models;
see the [statsmodels treatment-effect notebook](https://www.statsmodels.org/stable/examples/notebooks/generated/treatment_effect.html)
and [TreatmentEffect API](https://www.statsmodels.org/stable/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.html).
This is an upstream translation, not a supplementary extension.

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: teffects_fit, treatment_effects_results

type(treatment_effects_results) :: fit
fit = teffects_fit(y, x, treatment, 'aipw', propensity_exog=z, &
    selection_model='probit', ps_bounds=[0.001_dp,0.999_dp])
if (fit%status==0 .and. fit%inference_valid) then
    print *, fit%propensity_params, fit%ate, fit%bse, fit%conf_int()
end if
```

The optional `selection_model` argument comes last, and accepts `logit` (the
unchanged default) or `probit`, case-insensitively. The result field records
`logit`, `probit`, `supplied` for known scores, or an empty string for RA.
The caller supplies any desired intercept in the design. All five methods
and target groups -1 (ATE), 0 (ATU), 1 (ATT) are supported. RA does not need a
selection fit; supplied propensities are treated as known regardless of the
link option. Optional clipping retains its existing behavior, including the
point-only result at a nondifferentiable boundary. Overlap and balance methods
remain available for fitted Probit models. The `treatment_effects_fit` alias
also accepts the new option.

## Numerical implementation

The existing `probit_fit` maximum-likelihood solver is called on a scaled
selection design. Coefficients are restored to original units. A short
Newton polish using the observed inverse information at the initial solution
accepts only finite steps decreasing the infinity norm of the score.
The Probit probability is Phi(eta), with eta = Z gamma. For s = 2T - 1,
the selection score per observation is s*r(s*eta)*Z, where r is the inverse
Mills ratio phi/Phi. The negative derivative with respect to eta is
r(s*eta)*(s*eta+r(s*eta)); existing stable log-CDF derivatives evaluate both
quantities. The observed, not expected, information is used in the joint
sandwich. The existing weighted SVD solves the selection block, then the
outcome regression and potential-outcome mean influence equations. This
avoids requiring an invertible stacked moment covariance matrix.
The previous weight derivatives are in log-odds units; multiply by
phi(eta)/(p*(1-p)) for Probit and by the indicator that the raw score is
inside the clipping bounds. The selection score and information are never
clipped. No change to the existing Logit or known-score formulas.
No new external Fortran dependencies. Independent code; no Python source copied.

## Verification

`python tools/generate_teffects_probit_reference.py` generates 30 deterministic
reference datasets and 900 estimator/target/clipping configurations using
Python statsmodels 0.14.6 Probit MLE and the full stacked moments, with
complex-step Jacobians and direct matrix solves. Tests also cover selection
columns rescaled by factors between 1e-60 and 1e60, rank-deficient inputs,
case-insensitive options, point-only fits, supplied scores, diagnostics,
clipping boundaries and 100,000-observation intercept-only selection.
Nine IPW cases were checked directly against Python TreatmentEffect GMM
(maximum direct scaled error 3.35e-9). Other methods use the independent
stacked moment reference: direct Python GMM checks on exploratory small
models encountered singular moment covariances, an outcome/selection shape
mismatch for AIPW-related code, or an RA discrepancy. No direct parity claim
is made for those methods. RA itself is unchanged by selection link.

Run `python tools/verify_treatment_effects_gfortran.py --build <fresh directory>`.
GNU Fortran 14.2 compiled all 251 library source units in a clean checked
build, then rebuilt the changed and dependent modules after the Newton polish.
The new suite passed 27,907 numerical checks; maximum scaled error 4.970632e-14
(checked) and 5.343429e-14 (optimized). Maximum raw probability discrepancy
3.053113e-16. All four previous treatment-effect suites passed in both builds
(36+48+36+96 datasets, 4,607+31,691+62,942+15,368 checks). Optimized build
recompiled the treatment-effect and umbrella modules and tests at
`-O3 -march=native`, reusing other checked objects. Integrated Probit example
passed in both builds, with ATE 2.002979 and standard error 0.029470.
FPM unavailable; entire historical test suite not rerun. Existing unrelated
executable-stack linker warnings remain.

## Limitations and next development

The selection design must be full rank, and the ordinary Probit MLE must be
finite and converge. Penalized selection, explicit separation diagnostics,
cluster-robust treatment-effect inference, and other selection links are not
implemented. Independent observations and the usual treatment-effect
identification assumptions are required. Next: fitted-result multivariate
hypothesis tests, then non-log-link Gamma and inverse Gaussian estimation.
Supplementary extensions remain deferred.
