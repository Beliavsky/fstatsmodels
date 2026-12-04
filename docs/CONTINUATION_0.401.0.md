# v0.401.0 — fully fixed generalized GLM coefficient restrictions

## Public interface

The existing `glm_fit_constrained_general` now accepts full-column-rank
restrictions `R beta = q`. No public argument positions have changed.
All seven supported families and their existing named and power links are
covered. The usual frequency and analytic variance weights, binomial trial
counts, offsets, log-link exposure, fixed dispersion, and Pearson/deviance
dispersion options are retained.

```fortran
r = 0.0_dp
r(1,1) = 1.0_dp
r(2,2) = 1.0_dp
q = [0.6_dp, 0.1_dp]
fit = glm_fit_constrained_general(y,x,r,q,'gamma','log',fixed_scale=0.1_dp)
```

Here `x` has two columns, including the intercept. Both coefficients are
specified, not estimated. The generalized constraint solver still checks
rank, consistency, and scaled equality residuals. Redundant consistent
restrictions are allowed. A zero-column reduced design uses the fixed linear
predictor directly. The continuous-family and fixed-alpha NB2 ordinary GLM
cores now also support offset-only models with zero design columns, as the
binomial and Poisson cores already did. No dummy regressors or artificial
covariance estimates are introduced.

## Numerical conventions

- `df_free=0`, `iterations=0`, `constraint_rank=size(params)`, and
  `df_resid=sum(freq_weights)` (or `nobs` without frequency weights).
- `null_basis` has shape `(k,0)` and `free_params` is empty. Every coordinate
  is flagged as fixed. The reconstructed coefficient covariance and standard
  errors are exactly zero; z statistics and p-values are NaN.
- Mean, deviance, Pearson chi-square, dispersion, and likelihood use the
  existing family equations. AIC and likelihood BIC both equal `-2*llf`
  because no coefficients are estimated. As before, the dispersion parameter
  is not counted separately in the GLM information criteria.
- The existing Gaussian identity concentrated-likelihood convention and
  grouped-binomial Pearson dispersion convention are preserved. Tweedie
  exact likelihood and extended quasi-likelihood follow the established
  variance-power and response-domain limits. The fully fixed Tweedie model
  also accepts an all-zero response for variance powers below 2, with a
  positive mean, including negative power links (not interior-power EQL,
  which requires positive active responses). A fixed NB2 model can
  likewise evaluate all-zero responses without trying to estimate an
  intercept at a boundary.
- Optional likelihood comparisons fit the unrestricted model and use the
  rank of the restrictions as the chi-square degrees of freedom. Approximate
  or unavailable LR inference is flagged as in earlier releases. The
  pre-existing `glm_score_test_from_eta` accepts the empty nuisance design.
- Robust covariance is not estimated for fully fixed generalized models:
  there are no random coefficient estimates to standardize. Supply the
  default/nonrobust covariance and omit HAC/cluster options. The older
  binomial/Poisson offset-only ordinary-model covariance behavior is retained.
  Invalid link domains, weights, or nonpositive scale estimates still return
  a failure status; degenerate Gaussian perfect-fit likelihoods remain
  unsupported.

The installed statsmodels 0.14.6 `fit_constrained` fails on zero-column
reduced designs (zero-size reduction error). This release completes a
boundary case of the translated fitter using existing upstream likelihood,
scale, and score equations, not a distinct upstream algorithm. See
`IMPLEMENTED_EXTENSIONS.md`.

## Verification

Reproduce with:

```sh
python tools/generate_glm_fully_constrained_reference.py
python tools/verify_glm_fully_constrained_gfortran.py
```

The Python generator uses statsmodels 0.14.6 GLM family diagnostics and
score/information equations evaluated directly at specified coefficients,
with residual degrees of freedom adjusted to the zero-free-parameter model.
It uses an independent compound-Poisson Gamma mixture sum for the interior
exact Tweedie likelihood, and separate unrestricted statsmodels fits for LR
comparisons. The 136 datasets span 34 family/link configurations and four
scale/weight cases. Tests cover redundant/rescaled full-rank restrictions,
inserted intercepts, fractional and zero frequencies, grouped trials,
expected-information score tests, and signed Gaussian inverse predictors.
All 136 datasets, 136 expected-information score comparisons, 113 available
LR comparisons, 68 integer-frequency replication checks, 34 zero-frequency
deletion checks and 24 exposure/offset equivalence checks passed, with three
interior-power EQL cases. The 19,799 numerical comparisons have a maximum
scaled discrepancy of 2.69756e-11.

The clean verification compiled all 252 library source units and passed all
50 regression programs and 30 examples.

The reduced archive retains the earlier omitted fixtures and existing QIF
limitation. The targeted verification uses GNU Fortran 14.2 with runtime
checks, without external BLAS/LAPACK. FPM, Windows, optimized builds and the
full historical suite are not tested.
