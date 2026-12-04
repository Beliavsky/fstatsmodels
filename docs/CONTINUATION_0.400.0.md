# v0.400.0 — dispersion and robust covariance for selected-model GLM refits

## Public API

The following interfaces accept new appended optional inference arguments:

- `glm_binomial_fit_regularized` (both vector and grouped overloads)
- `glm_poisson_fit_regularized`
- `glm_negative_binomial_fit_regularized`
- `glm_power_fit_regularized` (Gaussian, Gamma, inverse Gaussian and Tweedie)
- `glm_gaussian_fit_regularized`
- `glm_tweedie_fit_regularized`

Use `refit=.true.` and either `refit_scale` (positive finite fixed dispersion)
or `refit_scale_type="X2"` / `"dev"` (Pearson / deviance dispersion).
These options are mutually exclusive. The pre-existing Gaussian `refit_scale`
argument retains its position. The ordinary-GLM covariance options are now
also available: `cov_type="nonrobust"`, `"HC0"`–`"HC3"`, `"HAC"` or
`"cluster"`; `hac_lags`, `kernel`, `groups`, `groups2`, and `use_correction`
apply to the corresponding covariance types. New inference options require a
selected-model refit. Scale-estimating Gaussian ridge remains a penalized-only
mode and does not support refits.

```fortran
fit = glm_poisson_fit_regularized(y,x,add_intercept=.true., &
    alpha_vector=[0.0_dp,0.02_dp,10.0_dp],l1_wt=0.8_dp, &
    freq_weights=freq,var_weights=precision,refit=.true., &
    refit_scale_type="dev",cov_type="cluster",groups=groups)
```

All existing weight, family/link, offset, log-exposure, starting parameter
and penalty options are retained. If the new scale options are omitted,
discrete-family refits continue to use unit scale; positive-response family
refits retain the fixed penalty dispersion; Gaussian refits continue to
estimate Pearson dispersion (unless the existing `refit_scale` is supplied).
The default covariance remains nonrobust. The fitted dispersion, covariance,
standard errors, Wald statistics, likelihood, AIC and likelihood BIC are
updated consistently. The nested `regularization%cov_params` matches the outer
covariance; `regularization%objective`, KKT residual, penalty and penalized
parameters continue to describe the original penalized optimization. The
nested optimization likelihood fields retain their original objective
conventions rather than being overwritten by the reported refit likelihood.

## Numerical conventions

The existing solver refits the selected coefficients without a penalty and
returns a covariance in full coordinates. Let S denote the selected indices,
m their count, and F the sum of frequency weights. Inference uses the reduced
n-by-m design with effective residual df = F-m. Changing the refit dispersion
or covariance does not change either fitted coefficient vector. Model-based
covariance is rescaled from the fitting dispersion to the requested refit
scale. Robust covariance uses the existing ordinary-GLM observed-information
sandwich implementation in the reduced coordinates. Common scale cancels.
HC0–HC3 are the same score-based White estimator, as in statsmodels 0.14.6.
HAC preserves physical row order and uses sqrt-frequency score factors;
cluster sums use full frequencies. Corrections depend on the physical row
count and selected coefficient count, not the original number of columns.
The covariance is embedded in the full design with exact zero rows and columns
for excluded coefficients, zero excluded standard errors and NaN excluded
Wald tests. Negative covariance diagonals from indefinite HAC or two-way
cluster covariance have NaN standard errors and Wald tests.

The ordinary-GLM likelihood conventions from v0.399.0 are preserved:
- Grouped-binomial Pearson dispersion omits trial counts from its numerator;
  the reported Pearson chi-square and deviance include trial counts.
- Binomial log likelihood ignores common scale. Poisson and fixed-alpha NB2
  divide their unit-scale working likelihood by the selected dispersion.
- Gaussian identity uses the concentrated likelihood; other Gaussian links
  use the selected dispersion. Gamma, inverse Gaussian and Tweedie use their
  respective scale-dependent likelihoods, with the existing Tweedie limits.
- NB2 ancillary alpha and zero probability retain their unit-scale distribution
  interpretation. The NB2 fitted variance preserves its existing convention.

The selected-model refit API combines upstream GLM inference methods with
elastic-net refitting. Upstream `fit_regularized(refit=True)` invokes a reduced
ordinary model's default `fit()`; it does not expose the covariance/scale
options of that reduced fit. The new Fortran wrapper is therefore a convenience
interface over upstream algorithms, not additional distinct algorithm coverage.
Inference is conditional on the selected columns and does not adjust for
selection bias. Empty selected models support nonrobust scale diagnostics;
robust refits require 1 <= m < n. Invalid scale or covariance arguments return
nonzero status, and existing information-matrix and link-domain restrictions
continue to apply. Cluster-adjusted Student-t inference is not included.

## Verification

Reproduce with:

```sh
python tools/generate_glm_refit_inference_reference.py
python tools/verify_glm_refit_inference_gfortran.py
```

The Python generator fits ordinary reduced designs in statsmodels 0.14.6.
It separately assembles sandwich matrices using scores and observed Hessians,
including the zero-frequency limit where upstream direct Hessians can be
undefined. Tweedie likelihood references are independent log-domain
Poisson–Gamma mixture sums. The 102 datasets cover 34 family/link
configurations, all seven families, all named links and representative
positive/negative general power exponents. Each link configuration has three
scale/weight cases (fixed and unit weights, Pearson and fractional weights,
deviance and integer/zero frequencies). The Fortran driver verifies 612
covariance configurations, 102 HC3 alias checks, 34 integer-frequency
replication checks, 113542 numerical comparisons and seven negative covariance
diagonal cases, as well as invalid options, empty models and Gaussian wrapper
forwarding. Maximum scaled discrepancy: 2.73575e-8. Python generator verified
340 direct upstream robust covariance comparisons. Penalty diagnostics and
excluded-coordinate inference are checked separately.

GNU Fortran 14.2 with runtime checks; no external BLAS or LAPACK. The targeted
verification script compiles 252 source units and includes the new test plus
48 earlier regression programs and 29 examples. FPM, Windows, optimized
builds and the full historical suite are not tested. The pre-existing
executable-stack linker warning and omitted historical QIF fixture remain.
