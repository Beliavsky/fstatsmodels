# Continuation v0.392.0 — Tweedie EQL and wider variance powers

## Upstream translation

This release targets the installed statsmodels 0.14.6 `Tweedie.loglike_obs`
implementation and GLM power-variance estimation. Appended optional keywords
preserve existing positional calls. `glm_power_results%eql` records the
requested criterion (default false).

- `tweedie_loglike_obs(y,mu,var_power,scale,var_weight,eql)` and
  `tweedie_loglike(y,mu,var_power,scale,freq_weights,var_weights,eql)`.
- `glm_tweedie` and `glm_tweedie_log` accept `eql` and `fixed_scale`.
- `glm_tweedie_fit_regularized` and `glm_power_fit_regularized` (Tweedie
  family) accept `eql`. The regularized scale argument remains fixed for
  penalized and selected-model refits.
- Ordinary and regularized positive-mean Tweedie models accept finite
  variance powers in [0,4], including noninteger values outside (1,2).
  All existing named and general nonzero power-link choices remain supported.
  This is a conservative numerical range, not the full unrestricted upstream
  power-variance API. The response is nonnegative for p<2 and strictly
  positive for p>=2. Positive means are required throughout, even at p=0.
  Use the dedicated Gaussian GLM for signed identity responses and means.

For 1<p<2 the extended quasi-likelihood observation contribution is

    -0.5*log(2*pi*scale*y**p/var_weight) - var_weight*D(y,mu)/(2*scale),

where D is the unit deviance. As in statsmodels, p=1 and p=2 delegate to the
Poisson and Gamma likelihoods even when `eql` is requested. Poisson analytic
weights and scale multiply the ordinary Poisson log likelihood by
`var_weight/scale`; fractional response values follow upstream's gamma-function
continuation. Gamma shape is `var_weight/scale`. The existing exact
compound-Poisson likelihood is the default at interior powers. EQL changes
the likelihood criterion but not the mean quasi-score or fixed-scale penalized
objective. EQL-based AIC/BIC use the approximate criterion, not a normalized
probability density, and should not be conflated with exact likelihood criteria.

For positive-frequency zero responses at interior powers the continuous
EQL expression is singular; the Fortran API returns NaN instead of upstream's
nonfinite positive infinity. Fits can still return successful mean estimates.
Zero-frequency observations are skipped by the likelihood aggregator. EQL
outside [1,2] is rejected. Outside this interval normalized likelihoods are
unavailable in upstream Tweedie; ordinary and regularized quasi-deviance
estimation remains available here, with NaN likelihood/AIC/BIC. The
regularized quasi-deviance objective is the same mean score continuation;
upstream's normalized-likelihood optimizer cannot be compared there directly.

Fixed-scale ordinary fitting uses the specified positive scale for covariance
and likelihood; Pearson chi-square and deviance are still reported unscaled.
Default scale remains Pearson chi-square divided by effective residual df.
The non-log solver uses the undamped scoring step for convergence, with a
stable log-ratio deviance expansion near y=mu. The same general deviance
supports the wider variance-power range and both endpoint limits. The
previously added compound-Poisson series has its existing work and numerical
limits. The existing predictor and link-exponent guards remain in force.

## Verification

`tools/generate_glm_tweedie_eql_reference.py` uses installed statsmodels
0.14.6 for 140 direct likelihood reference cases, 40 weighted ordinary GLM
fits and HC0 covariance matrices, and selected-model fixed-scale refits.
The cases cover ten variance powers (0, 0.5, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 4)
and four links (log, identity, inverse, general power -0.5); half use fixed
ordinary dispersion. Noninteger frequencies, analytic weights, offsets and
zero observations where allowed are included. Independent SLSQP and selected
score-equation solutions provide 40 regularized references with Lasso, ridge
and elastic net. The largest KKT residual is 4.3e-15. Fifteen comparable
upstream Lasso/elastic-net fits agree within 2e-5 after rescaling penalties
for upstream's fixed unit scale. The reference file contains ordinary and
robust covariance, selected-model covariance and likelihood diagnostics.

Run `python tools/verify_glm_tweedie_eql_gfortran.py` for a clean GNU Fortran
build and the targeted GLM regression suite. Historical fixtures omitted from
the reduced archive (including QIF) remain omitted. The older regression
assertions that rejected powers 0.8 or 1 have been updated to genuinely
unsupported powers; zero-response Gamma tests remain unchanged.

Final clean-build results with GNU Fortran 14.2.0 (`-std=f2018`,
`-Werror=implicit-interface`, `-O0`, `-fcheck=all,no-array-temps`):

- 140 standalone observations: maximum scaled error 2.0673e-15.
- 40 ordinary and 40 regularized cases; 4,792 finite scalar comparisons
  (including standalone checks), maximum scaled error 9.1870e-9.
- 40 direct HC0 comparisons, 20 fixed-scale ordinary cases, 30 selected-model
  refits, and two fixed-scale constant-response stress cases passed.
- All 252 library source units, 41 regression programs (40 previous) and
  21 examples (20 previous) passed the clean build/run.
- FPM, optimized builds, Windows and the full historical runtime suite were
  not tested. The pre-existing executable-stack linker warning remains.

## Next

Complete weighted `GLM.estimate_tweedie_power`, wider-range iterative
power estimation and deviance-based scale. Generalized influence support,
scale-estimating ridge and robust selected-model covariance remain gaps.
