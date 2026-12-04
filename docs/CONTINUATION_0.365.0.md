# Continuation v0.365.0 — upstream treatment-effect target groups and clipping

## Scope and provenance

Numerical translation of the statsmodels development series treatment-effect
APIs. PR #10233 adds `effect_group` to both AIPW estimators; the current
`TreatmentEffect` constructor also accepts `ps_bounds`. See:

- https://github.com/statsmodels/statsmodels/pull/10233
- https://www.statsmodels.org/devel/release/index.html
- https://github.com/statsmodels/statsmodels/blob/main/statsmodels/treatment/treatment_effects.py

This is upstream functionality, not an independent supplementary extension.
No Python source was copied. The existing SVD-based estimating-equation
implementation from v0.362.0 was extended directly.

## Fortran API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: teffects_fit, treatment_effects_results
type(treatment_effects_results) :: fit
fit = teffects_fit(y, x, treatment, 'aipw_wls', propensity_exog=z, &
    effect_group=1, ps_bounds=[0.001_dp, 0.999_dp])
```

- `effect_group=-1`: average treatment effect in the full sample (default).
- `effect_group=0`: average effect on untreated observations (ATU/ATC).
- `effect_group=1`: average effect on treated observations (ATT/ATET).
- All five estimators (`ipw`, `ra`, `aipw`, `aipw_wls`, `ipw_ra`) support all
  three populations and HC0 joint estimating-equation inference.
- `ps_bounds` is an optional two-element real vector with 0 < lower < upper < 1.
  With no bounds, strictly interior scores are required, preserving existing
  behavior. Pass `[0.001_dp,0.999_dp]` to reproduce the new Python default.
  With bounds, raw scores in [0,1] are allowed; out-of-range or nonfinite raw
  scores are rejected. RA does not use propensity scores.
- `propensity_raw`, `propensity` (effective score), `n_clipped_lower`,
  `n_clipped_upper`, `ps_bounds` report the clipping diagnostics. The raw score
  vector is allocated only for propensity-dependent methods. Counts use strict
  inequalities; points already exactly at a bound are not counted as clipped.
- The existing `inference=.false.` point-only option remains available.

## Estimating equations

Let t indicate treatment, p denote the (optionally clipped) score, and f0/f1
be the fitted potential-outcome predictions. For ATT the untreated potential
mean is sum(t*f0 + (1-t)*p/(1-p)*(y-f0))/sum(t); the factual treated mean is
sum(t*y)/sum(t). For ATU, exchange the treatment labels and the propensity
complement. The full sample formula uses the usual inverse-propensity
augmentation. The group denominator is the realized group size, not the sum
of inverse weights. AIPW-WLS uses the same outcome weights as upstream for
all three targets, p/(1-p)^2 for controls and (1-p)/p^2 for treated.

The HC0 sandwich includes estimation of outcome regression and selection
coefficients, without a separate iterative GMM optimization. Clipping changes
all downstream weights consistently, but the selection score and information
are calculated from the original logistic likelihood. The derivative of a
clipped prediction with respect to its logit index vanishes strictly outside
the bounds. Exactly on a fitted clipping boundary, ordinary differentiable
inference is suppressed with a diagnostic; point estimates remain available.
Known supplied propensities are treated as fixed even at clipping boundaries.
The factual group mean influence function reduces to the ordinary group mean
influence function. Identification requires appropriate conditional
ignorability and overlap; clipping is not a remedy for absent overlap.

## Verification

`python tools/generate_teffects_targets_reference.py` regenerates the new
reference fixture using independently solved full stacked estimating equations,
complex-step Jacobians, NumPy weighted least squares and Python Logit fits.
`python tools/verify_treatment_effects_gfortran.py` builds and runs the three
reference suites and the example (use a fresh --build directory for a clean
build). The development Python APIs were not executed directly: the available
statsmodels version was 0.14.6 (SciPy 1.17.0, NumPy 2.3.5).

Actual checks with GNU Fortran 14.2: rebuilt the treatment-effect and umbrella
modules at -O0 -fcheck=all and -O3 -march=native using unchanged library
objects. Both builds passed 36 new independent datasets, 2,160 configurations
(all estimators, populations, known/fitted scores, clipping on/off), 62,942
numerical checks, including 68 dataset/mode combinations with active clipping,
endpoint and invalid bounds checks, exact factual mean and variance identities,
a fitted nondifferentiable boundary, and 100,000 observations. Maximum scaled
discrepancy 8.51e-13 across the two builds. Earlier joint-GMM suite (48 datasets,
1,056 configurations, 31,691 checks) and original treatment-effect suite
(36 datasets, 4,607 checks) passed in both builds. Integrated example passed.
FPM unavailable. The entire historical runtime suite was not rerun. Existing
unrelated executable-stack linker warning remains.

## Remaining upstream gaps

Probit selection and upstream overlap/balance diagnostic methods are not yet
translated. Full nonlinear outcome models, clustered or dependent-observation
inference, and corrections for data-dependent choice of clipping thresholds
remain unsupported. Next: upstream `overlap_summary` and `balance_table`
then Probit selection; subsequently audit fitted-result multivariate
hypothesis tests. Keep supplementary extensions deferred.
