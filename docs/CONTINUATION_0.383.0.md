# v0.383.0 — Weighted fixed-alpha negative-binomial GLM and robust inference

## Upstream scope

The v0.217.0 log-linked NB2 GLM already supported positive integer frequency
weights, positive variance weights, offset and exposure. This release closes
its remaining observation-weight gaps and adds score-based covariance as in
statsmodels 0.14.6 `GLM` / `GLMResults` with `families.NegativeBinomial(alpha=...)`.
It does not estimate the ancillary parameter alpha. GLM scale remains one.
The discrete negative-binomial MLE interfaces are unchanged.

```fortran
fit = glm_negative_binomial_log(y, x, alpha=0.8_dp, &
    add_intercept=.true., exposure=expo, &
    freq_weights=freq, var_weights=precision, &
    cov_type='cluster', groups=firm, groups2=year)
fit = glm_negative_binomial_log(y, x, alpha=0.8_dp, &
    cov_type='HAC', hac_lags=4, kernel='bartlett')
```

## Weighted fitting and diagnostics

- Frequency weights may be finite nonnegative real numbers; variance weights
  must be finite and strictly positive. The existing shared GLM weight
  validator is used. There must be more positive-frequency rows than fitted
  coefficients and positive effective residual df, with a full-rank active
  design. The weights and alpha are subject to numerical magnitude guards.
- Zero-frequency rows are omitted from the WLS solves and weighted objective,
  but remain in the fitted-value and residual vectors, with valid finite
  design/response/offset data and supported predictors required on every row.
- Nonnegative real responses are accepted, matching the upstream family.
  The resulting weighted gamma-extended likelihood is a GLM objective, not a
  continuous probability density. Zero-count probabilities and NB2 variances
  refer to the underlying count distribution at the fitted mean.
- `nobs` still counts physical rows; `nobs_effective` is sum(frequency weights).
  **`df_resid` changes from integer to `real(dp)`** to preserve fractional df.
  Users with integer-format output or integer-only interfaces for this field
  must adapt those uses. Existing fitter arguments retain their positions.
- Added `freq_weights`, `var_weights`, `resid_pearson` and `resid_deviance`
  components. Response residuals are unweighted; Pearson/deviance residuals
  include variance weights but not frequencies. Total Pearson chi-square and
  deviance include both observation weights. AIC/BIC use the number of fitted
  coefficients, not an estimated alpha, with effective n for BIC.
- Optional `start_params` accepts a finite coefficient vector of the fitted
  dimension. Damped Fisher scoring uses the undamped direction as part of
  convergence testing. The supported log predictor range is [-40,40]. All-zero
  positive-frequency responses are still rejected.
- The likelihood uses stable `log1p` and existing SciFort log-gamma-ratio
  helpers, including cancellation avoidance at small alpha. An alpha=1e-20
  test checks convergence to the Poisson fit and likelihood diagnostics.

## Robust covariance

Supported covariance options: `nonrobust`, `HC0`–`HC3`, `HAC` (Bartlett or
uniform kernel), and `cluster` (one or two integer group vectors). `hac_lags`,
`kernel`, `groups`, `groups2` and `use_correction` have the same conventions as
the other weighted GLM fitters. The result also reports `cov_type`, `hac_lags`
and `n_clusters`. Nonrobust covariance uses inverse expected information.
For robust inference the log link is noncanonical: the observed information
per row is `freq*var*mu*(1+alpha*y)/(1+alpha*mu)**2`, and the unweighted
score multiplier is `(y-mu)/(1+alpha*mu)`. The sandwich uses the observed
information inverse, with square-root frequencies for HC/HAC scores and full
frequencies for clustered scores. The shared clustered-meat routine provides
one- and two-way estimates and small-sample corrections.

Statsmodels 0.14.6 dispatches all four GLM HC names to the same uncorrected
score covariance. For zero frequencies its observed-Hessian and HC/HAC score
calculations can divide by zero. The Fortran implementation uses the active-row
limit, with zero scores at the excluded physical rows. HAC retains the original
row ordering; cluster and HAC corrections use physical row count (and original
cluster labels), as in the preceding GLM translations. Robust Wald inference
uses normal reference probabilities, not cluster-adjusted Student t. Negative
covariance diagonals yield NaN standard errors/z statistics/p values rather
than being silently floored. Invalid covariance inputs return status 3.

## Verification

`tools/generate_glm_nb_weighted_reference.py` generates 64 deterministic
statsmodels 0.14.6 reference datasets, across eight dispersion settings,
integer/noninteger responses, and eight weighting configurations. It uses
upstream sandwich routines on the active-row limit for excluded observations
and checks 480 direct upstream robust fits where all frequencies are positive.

`test/test_glm_nb_weighted.f90` passed 64 model-based fits, 640 robust covariance
configurations, 64 supplied-start/combined-offset checks, 40 integer-frequency
replication cases (nonrobust, HC0 and uncorrected two-way clustering), and 16
zero-row deletion checks. It also checked 22 negative covariance diagonals,
invalid inputs and the small-alpha Poisson limit. There were 51,849 numerical
comparisons, with maximum absolute error divided by max(1,abs(reference)) of
4.1593395394556865e-12. The original 48 NB2 references passed as well.

A clean GNU Fortran 14.2 build compiled all 252 source units using
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps -fbacktrace`.
All 31 prior regression programs and 13 examples (including both NB2 examples)
passed. The new test and two NB2 examples were linked/run with the same clean
objects. Reproduce using `python tools/verify_glm_nb_weighted_gfortran.py`.
FPM, optimized builds, Windows and the complete historical runtime suite were
not tested. The existing executable-stack linker warning and missing QIF
fixture remain.

## Next upstream gap

Extend fixed-alpha negative-binomial GLMs beyond log to the other family links
supported by statsmodels, followed by elastic-net regularization. Estimated
GLM scale and cluster-adjusted t inference remain separate gaps. Weighted
marginal-effect aggregation remains a proposed extension, not an upstream
translation requirement.
