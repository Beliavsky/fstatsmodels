# fstatsmodels

## Translation scope and supplementary extensions

This project primarily translates numerical algorithms from Python statsmodels.
It also contains independent statistical extensions, explicitly labeled below
and catalogued in [implemented extensions](docs/IMPLEMENTED_EXTENSIONS.md).
Mixed releases may contain both translated algorithms and additional features.
Extensions do not count toward upstream coverage. See
[proposed extensions](docs/PROPOSED_EXTENSIONS.md) for deferred algorithms and
[upstream translation gaps](docs/UPSTREAM_TRANSLATION_GAPS.md) for the current
priority. The numerical baseline for the existing port is statsmodels 0.14.6,
with selected newer upstream methods translated as documented.

**New in v0.420.0 (additional GEE links):**
`gee_fit` and `gee_weighted_fit` support Gaussian log and inverse links
and binomial probit and complementary log-log links for independence and
exchangeable working correlation. Optional `start_params` accepts original
coefficient coordinates. Robust/naive/bias-reduced covariance, prediction,
unweighted QIC and score tests, and equality-constrained fits are supported.
Mixed-sign inverse fits require a feasible supplied start. Existing defaults
are unchanged. See [continuation notes](docs/CONTINUATION_0.420.0.md).

**New in v0.419.0 (irregular-time AR(1) GEE):**
`gee_ar1_fit(..., time=time)` now estimates nonnegative AR(1) association
using the nongrid pairwise weighted nonlinear least-squares algorithm for all
seven standard families. By default the working correlation uses actual time
distances; `statsmodels_compat=.true.` reproduces the row-index covariance
convention of statsmodels 0.14.6. Grid estimation without `time` is unchanged.
Robust, naive and bias-reduced covariance, unweighted score tests and QIC,
precision-weight fits, and constrained fits (`ar1_time=time`) are supported.
See [continuation notes](docs/CONTINUATION_0.419.0.md).

**New in v0.418.0 (extended unstructured GEE):**
`gee_unstructured_fit` now supports Gamma, inverse Gaussian, fixed-alpha NB2
and compound-Poisson Tweedie log-link models, including incomplete schedules
and nonconsecutive integer occasion labels. All seven standard families now
support all six ordinary GEE working correlations at their translated links.
Robust/naive/bias-reduced covariance, prediction, unweighted QIC and score tests,
and linear constraints are supported. See
[continuation notes](docs/CONTINUATION_0.418.0.md).

**New in v0.417.0 (extended stationary GEE):**
`gee_stationary_fit` now supports Gamma, inverse Gaussian, fixed-alpha NB2 and
compound-Poisson Tweedie log-link models in both grid and integer-time-distance
modes. All seven families support the existing lag-correlation estimator,
robust/naive/bias-reduced covariance, prediction, unweighted QIC and score tests,
and linear constraints. See [continuation notes](docs/CONTINUATION_0.417.0.md).

**New in v0.416.0 (extended nested GEE):**
`gee_nested_fit` now supports Gamma, inverse Gaussian, fixed-alpha NB2 and
compound-Poisson Tweedie log-link models. All seven standard families support
nested working correlation, robust/naive/bias-reduced covariance, prediction,
unweighted QIC and score tests, and linear constraints. The existing nested
precision-weight convention and residual-variance floor are retained. See
[continuation notes](docs/CONTINUATION_0.416.0.md).

**New in v0.415.0 (extended autoregressive GEE):**
`gee_ar1_fit` now supports Gamma, inverse Gaussian, fixed-alpha negative
binomial and compound-Poisson Tweedie log-link models. All seven families
support grid AR(1), robust/naive/bias-reduced covariance, prediction, unweighted
QIC and score tests, and linear constraints. The existing precision-weight
convention is retained; `alpha` and `var_power` are optional. See
[continuation notes](docs/CONTINUATION_0.415.0.md).

**New in v0.414.0 (negative binomial and Tweedie GEE):**
The ordinary GEE fitters now cover all seven standard GLM families at their
translated links. Use `family="negative_binomial", alpha=0.5_dp` for fixed-alpha
NB2, or `family="tweedie", var_power=1.5_dp` for compound-Poisson Tweedie GEE.
Both use log links and independence/exchangeable correlation, with robust,
naive and bias-reduced covariance, offsets, prediction, unweighted score tests,
linear constraints and QIC. NB2 uses unit dispersion; Tweedie estimates Pearson
dispersion. Existing weighted GEE conventions are supported. See
[continuation notes](docs/CONTINUATION_0.414.0.md).

**New in v0.413.0 (Gamma and inverse Gaussian GEE):**
The ordinary GEE fitters accept `family="gamma"` and `family="inverse_gaussian"`
with log links, independence or exchangeable correlation, Pearson dispersion,
robust/naive/bias-reduced covariance, offsets and prediction. The new families
also support unweighted score tests, linear-constrained fits and QIC; existing
weighted estimating-equation options are extended to both families. See
[continuation notes](docs/CONTINUATION_0.413.0.md).

**New in v0.412.0 (GLM covariance scaling and panel covariance for selected refits):**
All seven ordinary families and generalized constrained GLMs accept the
upstream robust `scaling_factor` multiplier. Regularized selected-model
refits also accept panel HAC, Driscoll–Kraay covariance and scaling factors,
without changing the penalty solution. The refit integration is a convenience
extension. See [continuation notes](docs/CONTINUATION_0.412.0.md).

**New in v0.411.0 (panel HAC and Driscoll–Kraay GLM covariance):**
All seven ordinary GLM families and generalized constrained fits support
`cov_type="hac-panel"` and `cov_type="hac-groupsum"`, using the shared
score-based sandwich kernels, Bartlett or uniform weights, three small-sample
correction conventions, and independent reference degrees of freedom. See
[continuation notes](docs/CONTINUATION_0.411.0.md).

**New in v0.410.0 (constrained GLM prediction aggregation):**
Generalized constrained results expose `get_prediction_statistic` for the
conditional mean, linear predictor and unscaled variance, with individual,
average and weighted-average delta-method inference. Jacobians are in free
coefficient coordinates. Fully fixed models have zero parameter uncertainty.
The existing `get_prediction` interface is unchanged. See
[continuation notes](docs/CONTINUATION_0.410.0.md).

**New in v0.409.0 (Student-t selected-model GLM refit inference):**
All seven regularized GLM families accept `use_t` and `df_correction`
with `refit=.true.`. Coefficient tests, confidence intervals, linear
contrasts, joint F tests, term tests and prediction inference inherit the
selected model's reference degrees of freedom. The penalty and covariance
are unchanged. This combines already translated upstream inference with
selected-model refitting (a convenience extension, not a new distinct
upstream algorithm). See [continuation notes](docs/CONTINUATION_0.409.0.md).

**New in v0.408.0 (GLM term-wise Wald inference):**
`wald_test_terms` builds named joint tests of explicit groups of coefficients,
with singleton skipping, substring combinations, extra constraints and
fitted F/chi-square reference distributions. See
[continuation notes](docs/CONTINUATION_0.408.0.md).

**New in v0.407.0 (GLM linear contrast inference):**
All seven ordinary GLM families and generalized constrained fits support
`t_test`, `wald_test` and `f_test` methods, including nonzero null targets,
redundant restrictions, fractional and cluster-adjusted reference df, and
contrast confidence intervals. See
[continuation notes](docs/CONTINUATION_0.407.0.md).

**New in v0.406.0 (GLM Student-t inference):**
All seven ordinary GLM families and generalized constrained fits accept
`use_t` and `df_correction`. `conf_int` returns coefficient intervals;
`get_prediction` supports upstream prediction reference distributions and
an explicit consistent Student-t option. See
[continuation notes](docs/CONTINUATION_0.406.0.md).

**New in v0.405.0 (ordinary GLM prediction inference):**
All seven ordinary GLM families expose `get_prediction`, with linear,
conditional-mean and unscaled-variance predictions, analytic delta-method
standard errors and confidence intervals, and weighted or unweighted
aggregation. See [continuation notes](docs/CONTINUATION_0.405.0.md).

**New in v0.404.0 (GLM score-test methods and separate hypotheses):**
Ordinary and generalized constrained GLM results expose `score_test`,
with joint tests and original-coordinate nonrobust separate scores for
all translated families and links. The methods reuse the fitted predictor,
weights and dispersion, and support expected or observed information.
See [continuation notes](docs/CONTINUATION_0.404.0.md).

**New in v0.403.0 (constrained GLM influence):**
Generalized constrained GLM results now provide `get_influence`, with
expected/observed leverage, studentized Pearson residuals, Cook's distance,
one-step deletion coefficients, DFBETAS and prediction changes. Diagnostics
are evaluated in the free coefficient space; reconstructed deletion estimates
satisfy the restrictions. Fixed predictors and fully fixed models have explicit
undefined-standardization conventions. See
[continuation notes](docs/CONTINUATION_0.403.0.md).

**New in v0.402.0 (constrained GLM prediction and marginal effects):**
Generalized constrained GLM results now provide `predict`, `get_prediction`
and `get_margeff`. Linear and conditional-mean predictions, delta and
endpoint confidence intervals, and marginal effects use the fitted covariance
in the free coefficient coordinates, including fully fixed and robust fits.
All translated families and links are supported. Invalid endpoint intervals
are flagged without discarding valid mean estimates. See
[continuation notes](docs/CONTINUATION_0.402.0.md).

**New in v0.401.0 (fully constrained GLMs):**
`glm_fit_constrained_general` accepts full-rank equality restrictions across
all seven translated GLM families and links. The model has zero free
coefficients and uses the supplied predictor directly; scale, deviance,
likelihood, information criteria, and optional likelihood comparisons are
available. Covariance is zero and individual Wald tests are undefined.
The extension reuses upstream GLM diagnostic equations; statsmodels 0.14.6
cannot fit a zero-column design through `fit_constrained`. See
[continuation notes](docs/CONTINUATION_0.401.0.md).

**New in v0.400.0 (selected-model GLM inference):**
All seven GLM families support optional fixed, Pearson or deviance dispersion
and HC0–HC3, HAC or clustered covariance following elastic-net selected-model
refitting. Use `refit=.true.`, `refit_scale` or `refit_scale_type`, and
`cov_type` with the usual covariance arguments. Penalty estimation is unchanged;
only the unpenalized selected model receives these options. See
[continuation notes](docs/CONTINUATION_0.400.0.md).

**New in v0.399.0 (discrete-family GLM dispersion):**
`glm_binomial`, `glm_poisson`, `glm_negative_binomial` and its log alias
accept `fixed_scale` or `scale_type="X2"`/`"dev"` for all translated links,
including generalized constrained fits. Unit scale remains the default.
Model covariance scales with dispersion; robust covariance is invariant.
Grouped-binomial Pearson scale and discrete-family working likelihoods follow
statsmodels 0.14.6 conventions. See [continuation notes](docs/CONTINUATION_0.399.0.md).

**New in v0.398.0 (Gaussian GLM ridge with estimated dispersion):**
`glm_gaussian_fit_regularized` and `glm_power_fit_regularized(family='gaussian')`
accept `estimate_scale=.true.` with `l1_wt=0.0_dp`, for identity, log and
signed inverse links, including both observation weight types, offsets and
log exposure. The solver minimizes the objective consistent with upstream's
Pearson-scaled ridge score; its reported Gaussian likelihood is evaluated at
the resulting Pearson scale. This avoids the objective/gradient inconsistency
in statsmodels 0.14.6's default ridge optimizer. Fixed-scale behavior remains
the default for compatibility. See [continuation notes](docs/CONTINUATION_0.398.0.md).

**New in v0.397.0 (continuous-family GLM dispersion):**
`glm_gamma`, `glm_inverse_gaussian`, and their legacy log-link wrappers
accept `fixed_scale` or `scale_type="dev"`/`"X2"`. Gaussian accepts the
same scale-type options (deviance and Pearson chi-square coincide).
The generalized constrained GLM fitter forwards these options for all
four continuous/power-variance families. Weighted likelihood, covariance,
and fitted variance use the selected scale; robust score covariance remains
scale-invariant. See [continuation notes](docs/CONTINUATION_0.397.0.md).

**New in v0.396.0 (general equality-constrained GLMs):**
`glm_fit_constrained_general` fits all translated ordinary GLM family/link
combinations under linear restrictions `R beta = q` with at least one free
coefficient. Uses a rank-revealing orthonormal null-space basis, offsets,
frequency/variance weights, grouped binomial trials, and model-based or
robust covariance transformed back to full coefficient coordinates.
Includes fixed-coordinate inference, effective residual df, likelihood
criteria, and optional unrestricted likelihood comparisons (approximate
when the dispersion is estimated by non-ML methods). The old canonical
interface is unchanged. See [continuation notes](docs/CONTINUATION_0.396.0.md).

**New in v0.395.0 (generalized GLM score tests):**
`glm_score_test_general` fits a null GLM and jointly tests omitted regressors
for all translated ordinary families and links. `glm_score_test_from_eta`
accepts a restricted linear predictor and a nuisance design, including a
null-space design for nonzero linear restrictions. Both support weighted
expected or observed information, grouped binomial trials, and HC0 with
optional statsmodels-compatible centering (the default for the new APIs).
Identifiable test directions are rank-revealed after nuisance projection.
Previous canonical score-test APIs are unchanged. See
[continuation notes](docs/CONTINUATION_0.395.0.md).

**New in v0.394.0 (generalized GLM influence):** `glm_influence` now
supports all translated ordinary GLM families and links, including fixed-alpha
NB2, general power links, frequency and variance weights and grouped binomial
trials. Each of the three ordinary GLM result types provides `get_influence`
with expected or observed information. Includes leverage, studentized Pearson
residuals, Cook's distance, DFBETAS and one-step parameter/prediction changes.
Zero-frequency rows have zero leverage and deletion changes; weighted
influence follows the upstream approximation, not literal weighted-row
refitting. See [continuation notes](docs/CONTINUATION_0.394.0.md).

**New in v0.393.0 (weighted Tweedie power and deviance dispersion):**
`estimate_tweedie_power` now accepts frequency and variance weights and
real-valued effective residual degrees of freedom, while retaining the
integer overload. It solves the weighted upstream Pearson equation using
centered log moments. `glm_tweedie` and `glm_tweedie_log` accept
`scale_type='dev'` for deviance divided by effective residual df, or
`scale_type='X2'` for the previous Pearson default. The existing alternating
`glm_tweedie_fit_power` convenience wrapper now propagates weights and scale
choice and accepts brackets in [0,4] (positive responses required if the
bracket reaches 2). See [continuation notes](docs/CONTINUATION_0.393.0.md).

**New in v0.392.0 (upstream Tweedie EQL and endpoint likelihoods):**
`tweedie_loglike_obs` and `tweedie_loglike` accept `eql=.true.` for the
extended quasi-likelihood on positive responses with `1 < var_power < 2`.
At powers 1 and 2 both modes use upstream's Poisson and Gamma likelihoods.
Ordinary and fixed-scale regularized Tweedie fits now accept `0 <= var_power
<= 4`, keeping positive fitted means; zeros are permitted only below power
2. Ordinary fits accept `fixed_scale` as well as default Pearson dispersion.
Outside `[1,2]`, mean estimation remains available but `llf`, AIC and BIC
are NaN, as the upstream normalized likelihood is unavailable. Positive
frequency zero responses are incompatible with finite interior-power EQL;
use exact compound-Poisson likelihood for those data. See
[continuation notes](docs/CONTINUATION_0.392.0.md).

**New in v0.391.0 (upstream Tweedie exact likelihood):**
`tweedie_loglike_obs` evaluates the compound-Poisson log mass at zero and
log density at positive responses for `1 < var_power < 2`; `tweedie_loglike`
aggregates frequency-weighted observations, with analytic weights dividing
scale. A centered, log-domain Wright series with adaptive tail truncation
avoids overflow of the ordinary Wright function. Ordinary and refitted
Tweedie GLMs now return likelihood-based `llf`, `aic`, and `bic_llf`, without
changing their fitting objective or covariance. Penalized-only fits return
`llf` but leave AIC/BIC undefined. See
[continuation notes](docs/CONTINUATION_0.391.0.md) for numerical limits.

**New in v0.390.0 (upstream Tweedie GLM elastic net):**
`glm_tweedie_fit_regularized` and `glm_power_fit_regularized` with
`family='tweedie'` support log, identity, square-root, inverse, inverse-squared
and general nonzero power links, weighted fixed-dispersion Lasso, ridge and
elastic net, KKT diagnostics, selected-model refits and marginal effects.
Exact density normalization was added in v0.391.0. See
[continuation notes](docs/CONTINUATION_0.390.0.md).

**New in v0.389.0 (upstream Gaussian GLM elastic net):**
`glm_gaussian_fit_regularized` supports identity, log and signed inverse
links, scalar and coefficient-specific Lasso/ridge/elastic-net penalties,
frequency and variance weights, offsets, log exposure, KKT diagnostics,
predictions and selected-model refits with estimated or known dispersion.
Penalty dispersion is fixed by default (one); v0.398.0 adds the upstream
Pearson-scaled ridge score option. See [continuation notes](docs/CONTINUATION_0.389.0.md).

**New in v0.388.0 (upstream Tweedie GLM power links):**
`glm_tweedie` supports compound-Poisson variance powers `1 < var_power < 2`,
log (default), identity, square-root, inverse, inverse-squared and general
nonzero power links. Non-log fits use positive-domain Fisher scoring with
frequency and variance weights, offsets, supplied or automatic starts,
Pearson dispersion, stable deviance, prediction, robust covariance and
marginal effects. Non-log regularization was added in v0.390.0 and exact
density normalization in v0.391.0. See [continuation notes](docs/CONTINUATION_0.388.0.md).

**New in v0.387.0 (upstream Gaussian GLMs):**
`glm_gaussian` supports identity (default), log and inverse links, frequency
and variance weights, offsets, log-link exposure, estimated or fixed scale,
weighted likelihood and score-based robust covariance (HC0–HC3, HAC and
one-/two-way cluster). Inverse means can be negative; mixed-sign inverse
fits require feasible supplied starts. The existing prediction, variance
and marginal-effects methods are supported. See
[continuation notes](docs/CONTINUATION_0.387.0.md).

**New in v0.386.0 (upstream GLM marginal effects):**
`get_margeff` now handles all eight binomial and all five fixed-alpha NB2
link classes supported by the translated fitters, with `dydx`, `eydx`,
`dyex`, `eyex`, dummy/count contrasts, all five evaluation modes, analytic
Jacobians and delta-method covariance. `glm_mean_marginal_effects` accepts
`nb_alpha`, `link_power` and `probability_mean` for standalone evaluation.
Offsets are held fixed (a Fortran extension beyond upstream); average effects
are unweighted. Penalized results without a refit return point estimates only.
See [continuation notes](docs/CONTINUATION_0.386.0.md).

**New in v0.385.0 (upstream fixed-alpha NB2 GLM elastic net):**
`glm_negative_binomial_fit_regularized` supports Lasso, ridge and elastic-net
fitting for all five negative-binomial GLM link classes, including positive
and negative power exponents, real frequency and variance weights, offsets,
log-link exposure and selected-model refits. `alpha` is the fixed NB2
variance parameter; `penalty_alpha` or `alpha_vector` specifies shrinkage.
Results include KKT diagnostics, likelihood, predictions and model-based
refit covariance. See [continuation notes](docs/CONTINUATION_0.385.0.md).

**New in v0.384.0 (upstream fixed-alpha negative-binomial GLM links):**
`glm_negative_binomial` is a family-name alias for the existing
`glm_negative_binomial_log` fitter. The optional `link` argument now accepts
`"identity"`, `"cloglog"`, `"negative_binomial"` (canonical, same alpha as the
family) and `"power"` (nonzero `link_power`), in addition to the default `"log"`.
All support weighted fitting, predictions, expected-information covariance and
HC0–HC3, HAC and one-/two-way cluster covariance. Non-log fits enforce their
interior domains, and exposure remains log-only. See
[continuation notes](docs/CONTINUATION_0.384.0.md).

**New in v0.383.0 (upstream weighted NB2 GLM and robust covariance):**
`glm_negative_binomial_log` now accepts fractional and zero frequency weights,
nonnegative real responses and supplied starting coefficients. It reports
real-valued effective residual df, weighted residual diagnostics, and HC0–HC3,
HAC and one-/two-way cluster covariance using observed information. Alpha
remains fixed; scale is one. See
[continuation notes](docs/CONTINUATION_0.383.0.md).

**New in v0.382.0 (upstream probability-domain binomial GLM regularization):**
`glm_binomial_fit_regularized` now supports `link="identity"`, `"log"` and
`"logc"` (including the log-complement aliases). All eight binomial-family
links listed in statsmodels 0.14.6 support weighted Lasso, ridge and elastic
net with scalar or coefficient-specific penalties and selected-model refits.
The three new links enforce interior probabilities and support automatic or
supplied feasible starting coefficients. See
[continuation notes](docs/CONTINUATION_0.382.0.md).

**New in v0.381.0 (upstream probability-constrained binomial GLM links):**
`glm_binomial` accepts `link="identity"`, `"log"` and `"logc"` (also
`"log-complement"` and `"log_complement"` for the latter). All eight binomial
links listed in statsmodels 0.14.6 now support ordinary weighted fitting,
grouped trials, offsets and model-based/robust covariance. New links require
interior fitted probabilities; both response overloads accept `start_params`.
See [continuation notes](docs/CONTINUATION_0.381.0.md).

**New in v0.380.0 (upstream noncanonical Poisson GLM regularization):**
`glm_poisson_fit_regularized` accepts `link="identity"` and `"sqrt"`, as well
as the default log link. Weighted Lasso/ridge/elastic-net fitting uses a
positive predictor domain, automatic or supplied feasible starts, and
selected-model refits with Fisher-information covariance. See
[continuation notes](docs/CONTINUATION_0.380.0.md).

**New in v0.379.0 (upstream noncanonical Poisson GLM links):**
`glm_poisson` accepts `link="identity"` and `"sqrt"` in addition to the default
log link. Frequency/variance weights, offsets, feasible starts, predictions,
likelihood diagnostics, ordinary marginal effects and model-based/robust
covariance are available. Non-log fits enforce a strictly positive linear
predictor and reject exposure. See [continuation notes](docs/CONTINUATION_0.379.0.md).

**New in v0.378.0 (upstream noncanonical binomial GLM regularization):**
`glm_binomial_fit_regularized` now accepts all five supported binomial links,
including probit, complementary log-log, log-log and cauchit. Lasso, ridge,
elastic net, weighted/grouped responses, KKT diagnostics and selected-model
Fisher-information covariance are available. See
[continuation notes](docs/CONTINUATION_0.378.0.md).

**New in v0.377.0 (upstream noncanonical binomial GLM links):**
`glm_binomial` accepts `link="probit"`, `"cloglog"`, `"loglog"`, and `"cauchit"`
(alias `"cauchy"`), in addition to the default logit. Weighted fitting,
grouped trials, offsets, predictions, expected-information and observed-
information sandwich covariance are supported. See
[continuation notes](docs/CONTINUATION_0.377.0.md).

**New in v0.376.0 (upstream weighted canonical GLM regularization):**
`glm_binomial_fit_regularized` and `glm_poisson_fit_regularized` support
Lasso, ridge and elastic net, frequency/variance weights, grouped trials,
exposure, coefficient-specific penalties, KKT diagnostics and selected-model
refits. See [continuation notes](docs/CONTINUATION_0.376.0.md).

**New in v0.375.0 (upstream robust canonical GLM inference):**
`glm_binomial` and `glm_poisson` accept `cov_type="HC0"` through `"HC3"`,
Bartlett or uniform HAC, and one- or two-way cluster covariance, with frequency
and variance weights, grouped binomial trials and Poisson exposure. GLM HC
labels are aliases for score-based White covariance in statsmodels 0.14.6.
See [continuation notes](docs/CONTINUATION_0.375.0.md).

**New in v0.374.0 (upstream weighted canonical GLMs):**
`glm_binomial` and `glm_poisson` accept frequency and variance weights,
including fractional and zero frequencies. Binomial supports proportions
and two-column success/failure responses; Poisson supports log-link exposure
and variance-weighted rates. Effective residual df, likelihood, deviance,
Pearson statistics and nonrobust inference follow statsmodels conventions.
See [continuation notes](docs/CONTINUATION_0.374.0.md).

**New in v0.373.0 (upstream weighted GLM regularization):**
`glm_power_fit_regularized` accepts `freq_weights` and `var_weights` for all
supported Gamma, inverse Gaussian and Tweedie links, with weighted
L1/ridge/elastic-net fits, KKT diagnostics and selected-model fixed-scale
refits. The penalty uses physical row count, while effective residual df
uses summed frequencies. See [continuation notes](docs/CONTINUATION_0.373.0.md).

**New in v0.372.0 (upstream robust GLM inference):** Gamma and inverse
Gaussian (all supported links) and log-link Tweedie now accept `cov_type`
for score-based HC0–HC3 (identical in upstream GLMResults 0.14.6), HAC
(Bartlett/uniform), and one- or two-way cluster covariance. Observed-information
sandwich inference supports frequency and variance weights, including zero
frequencies, and leaves the point fit unchanged. See
[continuation notes](docs/CONTINUATION_0.372.0.md).

**New in v0.371.0 (upstream weighted GLMs):** Gamma and inverse Gaussian
across all supported links, plus log-link Tweedie, accept `freq_weights`
and `var_weights`. Weighted IRLS, Pearson scale, likelihood (Gamma/IG),
expected-information covariance and weighted fitted variances preserve the
frequency/precision distinction. `glm_power_results%df_resid` is now real(dp)
for fractional frequencies; `nobs_effective` is the sum of frequencies.
See [continuation notes](docs/CONTINUATION_0.371.0.md).

**New in v0.370.0 (upstream positive-response GLM regularization):**
`glm_power_fit_regularized` adds `link="inverse"`, `"identity"`, and (inverse
Gaussian only) `"inverse_squared"` with the existing L1/ridge/elastic-net
criterion, feasible starts, positive-domain backtracking, coefficient
selection, fixed-scale refits and fitted-result margins. Log remains the
backward-compatible default. See [continuation notes](docs/CONTINUATION_0.370.0.md).

**New in v0.369.0 (upstream Gamma and inverse Gaussian links):**
`glm_gamma` supports inverse (default), identity and log links;
`glm_inverse_gaussian` supports inverse squared (default), inverse, identity
and log. Positive-domain, response/design-scaled Fisher scoring supports
optional starting coefficients and offsets, Pearson dispersion, expected
information covariance, prediction and fitted marginal effects. Existing
log-link APIs are preserved. See [continuation notes](docs/CONTINUATION_0.369.0.md).

**New in v0.368.0 (upstream multivariate LS hypothesis tests):**
`fit%mv_test(L,M,C)` tests general affine multivariate hypotheses using saved
least-squares statistics; `fit%mv_test()` tests each design column, with an
optional `skip_intercept_test`. Wilks, Pillai, Hotelling–Lawley, and Roy
statistics use a scaled Cholesky/SVD calculation. The standalone
`manova_from_fit` accepts sufficient statistics from external least-squares
fits. See [continuation notes](docs/CONTINUATION_0.368.0.md).

**New in v0.367.0 (upstream Probit treatment selection):**
`teffects_fit(..., propensity_exog=z, selection_model="probit")` fits a binary
Probit selection model and uses its observed likelihood information and
propensity derivatives for joint HC0 inference. All five treatment-effect
estimators and all three target groups are supported. Logit remains the
default; known probabilities remain supported. See
[continuation notes](docs/CONTINUATION_0.367.0.md).

**New in v0.366.0 (upstream treatment-effect diagnostics):**
`overlap_summary` reports raw propensity quantiles and clipping counts by
population; `balance_table` reports unweighted and normalized IPW-weighted
covariate means and fixed-scale standardized differences for ATE, ATT, and
ATU. Both standalone routines and fitted-result methods are available.
See [continuation notes](docs/CONTINUATION_0.366.0.md).

**New in v0.365.0 (upstream treatment-effect translation):**
AIPW and AIPW-WLS now support `effect_group=1` (treated) and `effect_group=0`
(untreated), including joint GMM inference. `teffects_fit(..., ps_bounds=...)`
optionally clips propensity scores consistently in estimates and downstream
moment equations. Raw scores and clipping counts are available in the result;
selection-model inference uses the original unclipped likelihood. Omitted bounds
preserve the legacy unclipped default; `[0.001_dp, 0.999_dp]` explicitly selects
the current Python default. See [continuation notes](docs/CONTINUATION_0.365.0.md).

**New in v0.364.0 (upstream binomial confidence interval translation):**
`proportion_confint(..., method="binom_test")` now supports two-sided exact
probability-ordered confidence intervals. Explicit breakpoint inversion
returns the conservative enclosing interval of the accepted set, which may
be wider than the upstream first-root solution for disconnected sets.
`binom_test` now locates the opposite probability tail by binary search
instead of enumerating outcomes. See [continuation notes](docs/CONTINUATION_0.364.0.md).

**New in v0.363.0 (upstream GLM marginal-effects translation):**
Gamma, inverse-Gaussian and Tweedie log-link fits now implement `get_margeff`,
including stored training designs and offsets, discrete predictor contrasts,
elasticities and delta-method covariance. `glm_mean_marginal_effects` also
accepts externally fitted coefficients for identity, reciprocal, inverse-squared,
square-root, log, logit and probit links. Penalized fits without a refit return
point estimates only. See [continuation notes](docs/CONTINUATION_0.363.0.md).

**New in v0.362.0 (upstream translation):**
`teffects_fit` now provides HC0 joint-GMM standard errors, covariance, z-tests
and confidence intervals for all five previously implemented treatment-effect
estimators and their supported target populations. The analytic influence
function accounts for fitted logistic selection and outcome regression
uncertainty; supplied propensity scores are treated as known. See
[continuation notes](docs/CONTINUATION_0.362.0.md).

**New in v0.361.0 (upstream translations):**
`cov_nearest(...,min_diag=...)` repairs matrices with zero or negative variances
by flooring the diagonal before correlation projection. `multivariate_ls_fit`
provides standalone multivariate least squares with a shared scaled SVD,
coefficient and residual covariances, t/F/Wald tests, confidence intervals,
prediction, leverage and Mahalanobis residual distances. See
[continuation notes](docs/CONTINUATION_0.361.0.md).

**New in v0.360.0 (upstream translation, statsmodels development series):**
`innovations` now estimates general nonseasonal ARMA models using the long-MA
innovations recursion and Toeplitz AR recovery. Optional `ar_order` and `m`
arguments preserve legacy pure-MA calls; `armax_gls_fit` supports the new ARMA
estimator in feasible GLS. See [continuation notes](docs/CONTINUATION_0.360.0.md).

**New in v0.359.0 (upstream translation, statsmodels development series):**
`vif`, `vif_ridge` and `collinear_index` implement vectorized multicollinearity
and ridge diagnostics, covariance/correlation input, and sequential removal
of redundant columns. A single symmetric eigendecomposition is reused for
all requested ridge penalties. See [continuation notes](docs/CONTINUATION_0.359.0.md).

**New in v0.358.0 (upstream translation, statsmodels development series):**
`confint_proportions_paired` implements Newcombe and Wald paired risk-difference
confidence intervals, including stable calculations for nearly concordant
pairs. `hpfilter(...,one_sided=.true.)` provides causal HP trend-cycle
estimates using exact diffuse initialization and a two-state linear-time
Kalman recursion. See [continuation notes](docs/CONTINUATION_0.358.0.md).

**New in v0.357.0 (upstream translation, statsmodels 0.15.1 development):**
`dunnett_t3` and `pairwise_dunnett_t3` provide unequal-variance pairwise mean
comparisons with simultaneous intervals and adjusted p-values. Four new
studentized maximum-modulus distribution routines use direct adaptive tail
integration and stable quantile inversion. Also corrects the character-group
Games–Howell dispatch.
See [continuation notes](docs/CONTINUATION_0.357.0.md).

**New in v0.356.0 (upstream translation, newer statsmodels development series):**
`krippendorff_alpha` computes nominal, ordinal, interval and ratio inter-rater
agreement, including NaN missing ratings and arbitrary numbers of raters.
The exact nominal, ordinal and interval algorithms avoid dense coincidence
matrices; ratio uses linear-memory pairwise summation.
See [continuation notes](docs/CONTINUATION_0.356.0.md).

**New in v0.355.0 (upstream translation, statsmodels 0.15):**
`proportion_confint` and `confint_poisson` support one-sided confidence bounds
with the upstream `alternative` convention. Direct beta-tail inversion improves
extreme-tail accuracy; optimized Poisson E-test grid calculations are stabilized.
See [continuation notes](docs/CONTINUATION_0.355.0.md).

**New in v0.354.0 (upstream translation, statsmodels 0.15):**
`hurdle_fit_regularized` implements L1-penalized hurdle likelihoods with Poisson,
NB1 and NB2 zero and main components, scalar or parameter-specific penalties,
raw-parameter KKT diagnostics and selected-coefficient observed information.
See [continuation notes](docs/CONTINUATION_0.354.0.md).

**New in v0.353.0 (upstream translation, statsmodels 0.15+):**
`rlm_det_smm` implements deterministic robust MM regression, using an S-estimate
or supplied starting values, continuous efficiency tuning, fixed-scale and
adaptive-scale refinement with fallback, and H1 inference. See
[continuation notes](docs/CONTINUATION_0.353.0.md).

**New in v0.352.0 (upstream translation, statsmodels 0.15+):**
`rlm_det_s` implements deterministic robust S regression, with covariance-based
starting subsets, optional additional starts, rank-revealing weighted least
squares, accurately solved S-scale and H1 inference. See
[continuation notes](docs/CONTINUATION_0.352.0.md).

**New in v0.351.0 (upstream translation, statsmodels 0.15+):**
`cov_det_mm` implements deterministic robust MM location and covariance,
with DetS initialization, continuous normal-model location-efficiency tuning,
fixed-scale shape refinement and robust observation weights. See
[continuation notes](docs/CONTINUATION_0.351.0.md).

**New in v0.350.0 (upstream translation, statsmodels 0.15+):**
`cov_det_s` implements deterministic robust S location and scatter, with
Tukey biweight tuning, 22 multivariate starting candidates, determinant-one
shape normalization and accurate solution of the S-scale constraint. See
[continuation notes](docs/CONTINUATION_0.350.0.md).

**New in v0.349.0 (upstream translation, statsmodels 0.15+):**
`cov_det_mcd` implements deterministic minimum covariance determinant location
and scatter estimation with 22 multivariate starting candidates, C-steps,
log-determinant selection and optional chi-square reweighting. See
[continuation notes](docs/CONTINUATION_0.349.0.md).

**New in v0.348.0 (upstream translation, statsmodels 0.15.0):**
`ols`, `wls` and `cov_cluster` support CRV3 and mean-centered cluster-jackknife
covariances, finite-cluster covariance correction and cluster-based inference
with optional Student t tests. Rank loss after cluster deletion is reported
explicitly. See [continuation notes](docs/CONTINUATION_0.348.0.md).

**New in v0.347.0 (upstream translation, statsmodels 0.15.0):**
`local_projections_fit` estimates Jordà local-projection impulse responses with
a common regression sample, multiple shocks, exogenous controls, Newey–West
standard errors, pointwise confidence intervals and cumulative effects. See
[continuation notes](docs/CONTINUATION_0.347.0.md).

**New in v0.346.0 (upstream translation):** `nonequivalence_poisson_2indep`,
`samplesize_confint_proportion`, `chisquare_effectsize`, and standalone `ztest`,
`zconfint`, `ztost` with configurable `ddof`. See
[continuation notes](docs/CONTINUATION_0.346.0.md).

**New in v0.345.0 (upstream translation):** `confint_noncentrality`,
`confint_effectsize_oneway`, `convert_effectsize_fsqu`, Wellek effect-size
conversions and `simulate_power_equivalence_oneway` fill gaps in
`statsmodels.stats.oneway`. See [continuation notes](docs/CONTINUATION_0.345.0.md).

**Extension in v0.344.0:** `spectral_independence_test` provides Gaussian-integrated
characteristic-function tests of pairwise serial dependence with exact kernels,
random Fourier frequency pairs and whole-row permutation inference under IID.
See `docs/CONTINUATION_0.344.0.md` for assumptions and resource limits.

**Extension in v0.343.0:** `multivariate_spectral_test` extends generalized spectral
testing to multivariate series using exact streaming Gaussian kernels or
random Fourier projections, with synchronized wild-bootstrap inference.
See `docs/CONTINUATION_0.343.0.md` for assumptions and resource limits.

**Extension in v0.342.0:** `mddm_select_lag` selects diagnostic lag orders and matrix
norms using cumulative MDDM tests, synchronized bootstrap draws and pooled-rank
simultaneous p-values. See `docs/CONTINUATION_0.342.0.md` for assumptions.

**Extension in v0.341.0:** `var_mddm_test` and `mddm_refit_test` provide fixed-design
wild-bootstrap MDDM specification tests with model refitting, rank-revealing
least squares and an optional user-defined conditional-mean model callback.
See `docs/CONTINUATION_0.341.0.md` for assumptions and limitations.

**Extension in v0.340.0:** `lagged_mddm_test` provides lag-specific, weighted
pairwise and joint-lag martingale difference diagnostics for multivariate
time-series residuals, with optional fixed-design known-mean bootstrap.
Model-refitting inference for estimated parameters is available in v0.341.0. See `docs/CONTINUATION_0.340.0.md`.

**Extension in v0.339.0:** `linmdd_test` provides residual-based conditional-mean
independence tests after linear control adjustment, rank-revealing QR,
predictor-only permutation and fixed-design refitted wild-bootstrap inference.
See `docs/CONTINUATION_0.339.0.md` for assumptions and limitations.

**Extension in v0.338.0:** `mddm_test` provides multivariate conditional-mean
independence tests using trace, Frobenius and spectral statistics with a
fixed-design wild bootstrap, scalar-predictor sorting and scaled outputs.
See `docs/CONTINUATION_0.338.0.md`.

**Extension in v0.337.0:** `vecvmddm_fit`, `lagged_vecvmddm_fit`, `cuc_fit` and
`cuc_joint_diagonalize` provide vectorized volatility MDD matrices, covariance
whitening, conditionally uncorrelated component estimation and analytic
orthogonal joint diagonalization. See `docs/CONTINUATION_0.337.0.md`.

**Extension in v0.336.0:** `lagged_vmddm_fit` provides cumulative and joint-lag
volatility MDD matrices for principal volatility component analysis,
full-series scores and complementary directions, and numerical, fixed or
(regularized) eigenvalue-ratio component selection.
See `docs/CONTINUATION_0.336.0.md`.

**Extension in v0.335.0:** `vmddm_fit` estimates volatility martingale difference
divergence matrices, including conditional covariance dependence, response
eigenspaces, known-zero-mean or sample-centered responses, and an exact
sorted algorithm for scalar conditioning. See `docs/CONTINUATION_0.335.0.md`.

**Extension in v0.334.0:** `partial_mdd_statistics` and `partial_mdd_test` provide
signed U-centered partial martingale difference divergence and correlation,
multivariate control variables, stable projected distance calculations and
seeded permutation inference. See `docs/CONTINUATION_0.334.0.md` for the
exchangeability requirement and other limitations.

**Extension in v0.333.0:** `mddm_select_rank` and `lagged_mddm_rank_fit` provide
adjacent eigenvalue-ratio selection, relative-ridge regularization, and
circular block-bootstrap rank stability and optional modal-rank selection.
See `docs/CONTINUATION_0.333.0.md` for defaults and limitations.

**Extension in v0.332.0:** `lagged_mddm_fit` provides cumulative pairwise and joint-lag
MDD matrices for principal conditional-mean component analysis, including
full-series scores and complementary loadings. See `docs/CONTINUATION_0.332.0.md`.

**Extension in v0.331.0:** `mddm_fit`, `mdd_statistics_fast` and `mdd_screen`
provide multivariate response divergence matrices, eigenspace dimension
reduction, exact O(n log n) scalar MDD/MDC and marginal variable screening.
See `docs/CONTINUATION_0.331.0.md`.

**Extension in v0.330.0:** `mdd_statistics` and `mdd_test` provide martingale
difference divergence and correlation, biased and U-centered estimators,
multivariate predictors, and wild-bootstrap or permutation inference. See
`docs/CONTINUATION_0.330.0.md`.

**Extension in v0.329.0:** `dominguez_lobato_test` provides integrated conditional-mean
Cramer–von Mises and Kolmogorov–Smirnov statistics, joint-lag conditioning,
three wild-bootstrap distributions and fast sorted/Fenwick-tree computations.
See `docs/CONTINUATION_0.329.0.md`.

**Extension in v0.328.0:** `automatic_portmanteau_test` and `generalized_spectral_test`
provide adaptive robust serial-correlation testing and nonlinear conditional-mean
diagnostics with an efficient fixed-design wild bootstrap. See
`docs/CONTINUATION_0.328.0.md`.

**Extension in v0.327.0:** `wright_variance_ratio_test` and `automatic_variance_ratio_test`
provide rank/sign tests with exact or simulated joint inference, Andrews automatic
bandwidth selection, FFT acceleration, and wild-bootstrap AVR inference. See
`docs/CONTINUATION_0.327.0.md`.

**Extension in v0.326.0:** `chow_denning_test` tests variance ratios jointly across
multiple horizons, with conservative asymptotic probabilities, three wild
bootstrap multiplier distributions, and max-statistic adjusted p-values. See
`docs/CONTINUATION_0.326.0.md`.

**Extension in v0.325.0:** `bai_perron_fit` estimates globally optimal pure structural
changes in linear regression, with minimum segment lengths, incremental QR,
fixed break counts, complete break paths, and AIC/BIC selection. See
`docs/CONTINUATION_0.325.0.md`.

**Extension in v0.324.0:** `lo_rs_test`, `rescaled_range`, `rs_limit_cdf`, `rs_limit_sf`,
`variance_ratio_test` and `detrended_fluctuation_analysis` provide long-memory
diagnostics, heteroskedasticity-robust random-walk tests and linear or quadratic
DFA. See `docs/CONTINUATION_0.324.0.md`.

**New in v0.323.0:** `fractional_difference`, `fractional_integrate`, `arfima_filter`,
`arfima_simulate`, `arfima_forecast`, `arfima_acovf`, `arfima_spectrum`, `gph_fit`,
`local_whittle_fit` and `arfima_whittle_fit` provide fractional filtering, conditional
forecasts and long-memory estimation. See `docs/CONTINUATION_0.323.0.md`.

**Extension in v0.322.0:** `friedman_test`, `iman_davenport`, `kendall_w`,
`quade_test`, `skillings_mack` and `blocked_rank_posthoc` provide rank-based
complete and incomplete-block inference and adjusted paired comparisons.
See `docs/CONTINUATION_0.322.0.md`.

**New in v0.321.0:** `kruskal_wallis`, `dunn_test`, `conover_test` and
`nemenyi_test` provide tie-corrected pooled-rank inference, pairwise
comparisons, multiple-testing adjustments and compact group labels.
See `docs/CONTINUATION_0.321.0.md`.

**New in v0.320.0:** `additive_model_fit` and `gam_backfit_fit` provide
weighted natural-spline backfitting, Gaussian, binomial and Poisson local
scoring, centered components, step-halving, partial residuals, predictions
and marginal effects. See `docs/CONTINUATION_0.320.0.md`.

**New in v0.319.0:** `smoothing_spline_fit` provides natural cubic smoothing
splines with weighted observations, duplicate-knot pooling, banded linear-time
fitting and trace calculations, target effective degrees of freedom, GCV,
derivative evaluation and pointwise confidence intervals. See
`docs/CONTINUATION_0.319.0.md`.

**New in v0.318.0:** `poly_smoother_fit`, `kernel_smoother_fit`,
`local_polynomial_predict` and `local_polynomial_cv` provide weighted global
and local polynomial smoothing, stable Chebyshev bases, custom kernels,
pointwise confidence intervals and bandwidth selection. See
`docs/CONTINUATION_0.318.0.md`.

**Extension in v0.317.0:** `mixed_logit_fit`, `mixed_logit_evaluate`,
`mixed_logit_predict` and `mixed_logit_draws` provide continuous random-coefficient
logit with normal and signed lognormal coefficients, correlated latent-normal
preferences, shared panel draws, analytic scores and posterior-weighted
prediction. See `docs/CONTINUATION_0.317.0.md`.

**Extension in v0.316.0:** `latent_class_logit_fit`, `latent_class_logit_evaluate`,
`latent_class_logit_predict` and `latent_class_logit_select` provide finite-mixture
alternative-specific logit with shared panel latent classes, weighted EM steps,
posterior membership, optional ridge regularization and AIC/BIC selection. See
`docs/CONTINUATION_0.316.0.md`.

**New in v0.315.0:** `nested_logit_fit`, `nested_logit_evaluate` and
`nested_logit_predict` provide two-level discrete-choice nested logit,
constrained inclusive-value parameters, analytic scores, availability
masks, observed-information covariance and utility marginal effects. See
`docs/CONTINUATION_0.315.0.md`.

**New in v0.314.0:** `homogeneous_subsets`, `stepdown`, `range_stepdown`,
`set_partition`, `set_remove_subs` and `compact_group_labels` implement
cached subset-based multiple comparisons, Tukey and Newman–Keuls range
tests, overlapping group labels and partition utilities. See
`docs/CONTINUATION_0.314.0.md`.

**New in v0.313.0:** `total_runs_prob`, `runs_prob`, `success_runs_prob`,
`longest_run_probability` and `runstest_exact` provide exact conditional
and Bernoulli runs distributions, stable log-tail probabilities and
finite-sample Wald–Wolfowitz tests. See `docs/CONTINUATION_0.313.0.md`.

**New in v0.312.0:** `multicontrast_pvalues` and `simultaneous_contrasts`
provide maximum-t adjusted p-values and simultaneous confidence intervals
for arbitrary linear contrasts, including rank-deficient contrast
covariance matrices. See `docs/CONTINUATION_0.312.0.md`.

**New in v0.311.0:** `contrast_allpairs`, `contrast_all_one`, `dummy_1d`,
`dummy_product`, `dummy_nested`, `factorial_contrasts` and `two_way_fit`
provide categorical design matrices, reparameterizations, conditional and
marginal effects and factorial interaction tests. See
`docs/CONTINUATION_0.311.0.md`.

**New in v0.310.0:** `empiricalcdf`, `plotting_positions`, `quantiles`,
`scoreatpercentile`, `percentileofscore`, `edf_normal_inverse_transformed`
and `histdist` provide empirical plotting positions, interpolated quantiles,
normal scores and continuous histogram distributions. See
`docs/CONTINUATION_0.310.0.md`.

**New in v0.309.0:** `arma_fft_spectrum`, `arma_frequency_response`,
`arma_fft_acovf`, `arma_fft_filter` and `arma_fft_simulate` provide ARMA
frequency responses, normalized spectra, adaptive FFT autocovariances,
and causal or periodic filtering. See `docs/CONTINUATION_0.309.0.md`.

**New in v0.308.0:** `varma_filter`, `varma_simulate`, `varma_forecast`,
`varma_irf` and `varma_forecast_cov` provide conditional vector ARMA
recursions with supplied histories and matrix lag-polynomial operations.
See `docs/CONTINUATION_0.308.0.md`.

**New in v0.307.0:** `movmean`, `movmoment`, `movvar` and `movorder`
provide incremental moving means, moments, stable variances and order
statistics, with lagged, centered and leading windows and column-wise
processing. See `docs/CONTINUATION_0.307.0.md`.

**Extension in v0.306.0:** `gaussian_mixture_fit` and `gaussian_mixture_select`
provide multivariate Gaussian mixture EM, four covariance structures, seeded
multistart initialization, AIC/BIC model selection, posterior probabilities,
classification and simulation. See `docs/CONTINUATION_0.306.0.md`.

**Extension in v0.305.0:** `mvnormal_fit`, `mvt_fit` and `mv_elliptical_fit`
provide weighted multivariate Gaussian maximum likelihood, Student-t EM/ECME
location and shape estimation, optional degrees-of-freedom estimation, diagonal
shape regularization and convergence histories. See `docs/CONTINUATION_0.305.0.md`.

**New in v0.304.0:** `mvnormal`, `mvt` and `mv_elliptical_distribution`
provide multivariate normal and Student-t densities, probability integration,
conditional and marginal distributions, affine transformations, whitening,
moments and simulation. See `docs/CONTINUATION_0.304.0.md`.

**New in v0.303.0:** `test_regcoef`, `test_regcoef_c` and `test_regcoef_d`
provide continuous and categorical kernel-regression significance tests,
joint hypotheses, automatic bandwidth selection, wild and residual bootstrap,
and optional studentization. See `docs/CONTINUATION_0.303.0.md`.

**New in v0.302.0:** `test_fform` and `fform_statistic` provide mixed-kernel
functional-form specification tests, automatic bandwidth selection, refitted
Mammen wild bootstrap and user-defined null-model callbacks. See
`docs/CONTINUATION_0.302.0.md`.

**New in v0.301.0:** `semilinear_fit` and `single_index_fit` provide
partially linear Robinson regression and identified single-index regression,
Gaussian kernel smoothing, automatic bandwidth selection, prediction and
marginal effects. See `docs/CONTINUATION_0.301.0.md`.

**New in v0.300.0:** `continuous_gof`, `continuous_gof_uniform`, `asquare` and
`gof_bootstrap` provide eight continuous-null goodness-of-fit statistics,
exact one-sided KS probabilities, asymptotic and Monte Carlo calibration,
stable log-tail callbacks and refitted parametric bootstrap inference.
See `docs/CONTINUATION_0.300.0.md`.

**New in v0.299.0:** `parametric_mixture_distribution` and
`clipped_continuous_distribution` provide finite and discretely mixed continuous
distributions, stable log probabilities, quantiles and simulation, explicit
mixture truncation diagnostics, and separate clipped point masses and densities.
See `docs/CONTINUATION_0.299.0.md`.

**New in v0.298.0:** `prob_mv_grid`, `prob_quantize_cdf` and
`prob_bv_rectangle` compute multivariate cell probabilities from cached CDF
evaluations or direct rectangle callbacks, with nonuniform edges and
cancellation diagnostics. See `docs/CONTINUATION_0.298.0.md`.

**New in v0.297.0:** `mutualinfo_kde`, `mutualinfo_kde_2sample`, and
`mutualinfo_binned` estimate nonlinear dependence and distributional divergence.
`gaussian_kde_fit` provides full-covariance Gaussian kernel densities with stable
log evaluation, Scott/Silverman bandwidths, and leave-one-out likelihood tuning.
See `docs/CONTINUATION_0.297.0.md`.

**New in v0.296.0:** `order_statistic_distribution` provides maxima, minima
and arbitrary intermediate order statistics of independent, identically
distributed continuous observations, with stable log probabilities, quantile
inversion and random variates. See `docs/CONTINUATION_0.296.0.md`.

**New in v0.295.0:** `genpareto_fit` and `pot_fit` provide generalized Pareto
distribution likelihood estimation, stable tail probabilities and quantiles,
mean-excess and threshold-stability diagnostics, return levels, value at risk
and expected shortfall. Reversed-shape-sign compatibility wrappers are
provided. See `docs/CONTINUATION_0.295.0.md`.

**New in v0.294.0:** `kou_jump_model` provides asymmetric double-exponential
jump-diffusion transition densities and log-tail probabilities, exact
simulation, characteristic functions and cumulants. `kou_jump_fit` provides
bounded conditional maximum likelihood with fixed/free parameters. See
`docs/CONTINUATION_0.294.0.md`.

**New in v0.293.0:** `cir_model` and `cir_fit` provide exact square-root
process transitions and conditional maximum likelihood. `heston_model`
provides characteristic functions and positivity-preserving approximate joint
log-price/variance simulation; `cir_subordinated_brownian` supplies stochastic
clock simulation. See `docs/CONTINUATION_0.293.0.md`.

**New in v0.292.0:** `levy_model` and `levy_fit` provide variance-gamma,
inverse Gaussian and normal inverse Gaussian Lévy processes with stable
transition log densities, exact stochastic-clock simulation, characteristic
functions, cumulants and conditional maximum likelihood on irregular grids.
See `docs/CONTINUATION_0.292.0.md`.

**New in v0.291.0:** `compound_poisson_simulate` supports arbitrary jump
laws and irregular time grids, with analytic cumulants and characteristic
functions. `merton_jump_model` provides normal-jump transition densities,
log-tail probabilities, exact simulation and price moments; `merton_jump_fit`
provides bounded conditional maximum likelihood with fixed/free parameters.
See `docs/CONTINUATION_0.291.0.md`.

**New in v0.290.0:** `diffusion_model` provides exact transitions, moments,
conditional densities and simulation for arithmetic and geometric Brownian
motion, Ornstein–Uhlenbeck and Schwartz commodity prices. `diffusion_fit`
provides conditional maximum likelihood on irregular grids, alongside
Brownian bridges and callback-based Euler–Maruyama simulation. See
`docs/CONTINUATION_0.290.0.md`.

**New in v0.289.0:** `shannonentropy`, `renyientropy`, `tsallisentropy`,
`condentropy`, `mutualinfo`, and generalized divergences provide discrete
information-theoretic statistics with stable near-limit and rare-event
calculations. `discretize` and `empirical_joint` construct empirical joint
distributions, including optional observation weights. See
`docs/CONTINUATION_0.289.0.md`.

**New in v0.288.0:** `short_panel_gls_fit` and `short_panel_gls2_fit`
provide iterative short-panel feasible GLS with an unrestricted common
within-entity covariance. Balanced residual-moment estimation and unbalanced
Gaussian EM updates, covariance shrinkage/ridge, clustered inference,
and convergence/pair-coverage diagnostics are supported. See
`docs/CONTINUATION_0.288.0.md`.

**New in v0.287.0:** `panel_ar1_fit` estimates panel regression with common
AR(1) errors using stationary Prais–Winsten or conditional Cochrane–Orcutt
whitening, profile likelihood or residual-sum-of-squares estimation,
irregular time gaps, entity fixed effects and cluster-robust covariance.
See `docs/CONTINUATION_0.287.0.md`.

**New in v0.286.0:** `panel_fit` provides pooled OLS, between regression,
one- and two-way fixed effects, and one-way random-effects GLS for
balanced or unbalanced panels. Includes absorbed-column diagnostics,
variance components, HC and one-/two-way clustered covariance, and
`repanel_cov` for additive random-intercept covariance matrices. See
`docs/CONTINUATION_0.286.0.md`.

**New in v0.285.0:** `mvstdnormcdf`, `mvstdtprob`, and `mvnormcdf`
compute multivariate normal and Student-t rectangle probabilities using
conditional-normal randomized quasi-Monte Carlo integration, with exact
reductions, numerical error estimates, evaluation budgets and convergence
status. `multivariate_t_rvs` samples a specified positive-definite shape.
See `docs/CONTINUATION_0.285.0.md`.

**New in v0.284.0:** `skewnorm_*` and `acskewt_*` provide Azzalini
skew-normal and Azzalini–Capitanio skew-t densities, stable log-tail
probabilities, quantiles, analytic moments and random sampling. See
`docs/CONTINUATION_0.284.0.md`.

**New in v0.283.0:** `transformed_distribution` implements monotone and
two-branch transformations of continuous random variables, with automatic
support, density, CDF, survival, log-tail and quantile evaluation. Supports
custom transformations and base distribution callbacks, including adapters
for distribution fitting. See `docs/CONTINUATION_0.283.0.md`.

**New in v0.282.0:** `fitbinned` and `fitbinnedgmm` estimate continuous
distribution parameters from histogram counts, using multinomial MLE,
identity, covariance-optimal two-step or upstream-compatible GMM, with
log-tail probabilities, conditional ranges, covariance and goodness-of-fit.
See `docs/CONTINUATION_0.282.0.md`.

**New in v0.281.0:** `mps_fit` implements maximum product-of-spacings
distribution fitting using arbitrary CDFs or stable log-tail callbacks,
optional analytic derivatives, grouped tied spacings, inverse-Hessian
inference and an approximate Moran goodness-of-fit test. See
`docs/CONTINUATION_0.281.0.md`.

**New in v0.280.0:** `density_orthopoly_fit` implements orthogonal-series
probability density estimation with Fourier, Legendre, Chebyshev and Hermite
bases, finite support transformations, optional clipping and normalization,
and truncated evaluation. `density_orthopoly_select` selects expansion order
by least-squares leave-one-out cross-validation. See
`docs/CONTINUATION_0.280.0.md`.

**New in v0.279.0:** `kernel_ridge_fit` implements kernel ridge regression
with RBF, linear, polynomial, Laplacian, Matérn and custom kernels, optional
unpenalized intercept, prediction, exact leave-one-out residuals and GCV.
`kernel_ridge_select` jointly selects kernel scale and ridge penalty by
LOOCV or GCV. See `docs/CONTINUATION_0.279.0.md`.

**New in v0.278.0:** `oneway_ls_fit` fits separate, pooled and joint group
regressions with arbitrary integer labels, coefficient equality F/Wald tests,
Chow and likelihood-ratio tests, group-specific feasible WLS, HC0–HC3
covariance and residual variance homogeneity tests. See
`docs/CONTINUATION_0.278.0.md`.

**New in v0.277.0:** `theil_gls_fit` implements Theil–Goldberger GLS with
stochastic linear restrictions, dense/diagonal/scalar covariance matrices,
sampling and data-prior inference, effective degrees of freedom and prior
compatibility tests. `theil_gls_select_pen_weight` selects a nonnegative
penalty by AIC, AICc-style, BIC, CV or GCV. See `docs/CONTINUATION_0.277.0.md`.

**New in v0.276.0:** `dist_quantiles_gmm_fit` estimates continuous distribution
parameters by matching CDF values at empirical quantiles, following
`DistQuantilesGMM`. Includes optimal Brownian-bridge covariance weighting,
identity/custom weights, optional analytic CDF derivatives, sandwich inference
and a chi-square goodness-of-fit test. See `docs/CONTINUATION_0.276.0.md`.

**New in v0.275.0:** `gmm_fit`, `gmm_cue_fit` and `gmm_cue_criterion`
implement general observation-level moment-condition GMM with user callbacks,
one-step, two-step, iterated and continuously updated estimation, optional
analytic Jacobians and HC0, HC1, HAC and cluster-robust covariance. See
`docs/CONTINUATION_0.275.0.md`.

**New in v0.274.0:** One-way cluster-robust 2SLS, linear and nonlinear
one-step, two-step, iterated and continuously updated IV/GMM via
`weight_method='cluster'` (or `cov_type='cluster'` for 2SLS), `groups=...`
and optional CR1 finite-sample correction. Includes clustered CUE criterion
and total derivatives. See `docs/CONTINUATION_0.274.0.md`.

**New in v0.273.0:** `linear_ivgmm_cue_fit` and `ivgmm_cue_fit` continuously
update the GMM weighting matrix during optimization, with HC0, HC1, Bartlett
HAC and iid moment covariance, analytic linear criterion derivatives and
nonlinear prediction callbacks. See `docs/CONTINUATION_0.273.0.md`.

**New in v0.272.0:** `estimate_tweedie_power` solves the Pearson variance-power
estimating equation with stable log-scale moments; `glm_tweedie_fit_power`
alternates Tweedie log-link GLM fitting with power estimation.
See `docs/CONTINUATION_0.272.0.md`.

**New in v0.271.0:** `gee_ar1_fit`, `gee_nested_fit`, `gee_unstructured_fit` and
`gee_stationary_fit` accept precision weights, with weighted dependence moments
and all three covariance estimators. All six ordinary GEE structures now
support observation weights. See `docs/CONTINUATION_0.271.0.md`.

**New in v0.270.0:** `gee_fit(weights=...)` and `gee_weighted_fit` implement
weighted independence and exchangeable GEE, with precision and right-weighted
estimating equations, weighted pair moments and sandwich inference.
See `docs/CONTINUATION_0.270.0.md`.

**New in v0.269.0:** `gee_fit_constrained` implements affine linear coefficient
restrictions for all six ordinary GEE working correlation structures, with
transformed covariance matrices, robust score tests and free-parameter QICu.
See `docs/CONTINUATION_0.269.0.md`.

**New in v0.268.0:** `ordinal_gee_global_odds_fit` and
`nominal_gee_global_odds_fit` add estimated or fixed global odds-ratio working
covariance, symmetric pooled association moments, positive-definite shrinkage,
and cluster-sandwich inference. See `docs/CONTINUATION_0.268.0.md`.

**New in v0.267.0:** `gee_compare_score_test` (alias `gee_score_test`) tests
added predictors and reduced-design linear restrictions using the fitted null
GEE only, for all six ordinary correlation structures and the three canonical
families. See `docs/CONTINUATION_0.267.0.md`.

**New in v0.266.0:** `fit%qic(y,x,scale=...)` and `gee_qic` evaluate GEE
quasi-likelihood, QIC and QICu using exact saturated-model-normalized expressions,
with optional statsmodels quadrature, two trace conventions and all ordinary GEE
covariance types. See `docs/CONTINUATION_0.266.0.md` and
`docs/BUILD_VERIFICATION_0.266.0.md`.

**New in v0.265.0:** `cov_type="bias_reduced"` adds Mancl–DeRouen GEE covariance
for all six ordinary working correlation structures, using coefficient-space
leverage correction and singular-deletion diagnostics. See
`docs/CONTINUATION_0.265.0.md` and `docs/BUILD_VERIFICATION_0.265.0.md`.

**New in v0.264.0:** `gee_stationary_fit` estimates Gaussian, Bernoulli-logit
and Poisson-log GEE with lag-specific working correlations, regular or irregular
measurement schedules, banded Cholesky solves, positive-definite shrinkage and
cluster-sandwich inference. See `docs/CONTINUATION_0.264.0.md` and
`docs/BUILD_VERIFICATION_0.264.0.md`.

**New in v0.263.0:** `gee_unstructured_fit` estimates Gaussian, Bernoulli-logit
and Poisson-log GEE with pairwise moment working correlation, incomplete
measurement schedules, positive-definite shrinkage and cluster-sandwich
inference. See `docs/CONTINUATION_0.263.0.md` and
`docs/BUILD_VERIFICATION_0.263.0.md`.

**New in v0.262.0:** `gee_nested_fit` estimates Gaussian, Bernoulli-logit and
Poisson-log GEE with hierarchical working correlation, moment variance
components, positive-definite covariance safeguards and top-level cluster
sandwich inference without dense pair/correlation matrices. See
`docs/CONTINUATION_0.262.0.md` and `docs/BUILD_VERIFICATION_0.262.0.md`.

**New in v0.261.0:** `quantreg_fit_regularized` extends quantile regression
with LASSO, ridge and elastic-net penalties, exact check-loss optimization,
ADMM primal-dual gap checks, high-dimensional designs and optional
selected-model quantile refitting. See `docs/CONTINUATION_0.261.0.md` and
`docs/BUILD_VERIFICATION_0.261.0.md`.

**New in v0.260.0:** `sqrt_lasso_fit` implements the square-root LASSO
objective from `OLS.fit_regularized(method="sqrt_lasso")`, with coefficient-specific
penalties, ADMM optimization, primal-dual gap diagnostics and selected-model OLS
refitting without a conic-solver dependency. See `docs/CONTINUATION_0.260.0.md`
and `docs/BUILD_VERIFICATION_0.260.0.md`.

**New in v0.259.0:** `glm_power_fit_regularized` supports fixed-dispersion Gamma,
inverse Gaussian and Tweedie log-link GLMs with LASSO, ridge, elastic net,
full KKT checks and optional selected-model refits. See
`docs/CONTINUATION_0.259.0.md` and `docs/BUILD_VERIFICATION_0.259.0.md`.

**New in v0.258.0:** Ordinary Poisson, NB1 and NB2 regression `get_margeff`
methods and `count_mean_marginal_effects` provide continuous derivatives,
discrete contrasts, elasticities, offsets/exposure and analytic delta-method
inference. See `docs/CONTINUATION_0.258.0.md` and
`docs/BUILD_VERIFICATION_0.258.0.md`.

**New in v0.257.0:** `glm_score_test`, `glm_score_test_constrained` and
`glm_score_test_from_null` provide omitted-predictor and equality-restriction
score tests for Bernoulli-logit and Poisson-log GLMs, including HC0 covariance,
rank-aware nuisance projection and offsets. See
`docs/CONTINUATION_0.257.0.md` and `docs/BUILD_VERIFICATION_0.257.0.md`.

**New in v0.256.0:** `glm_fit_constrained` estimates Bernoulli-logit and
Poisson-log models subject to `R*beta=q`, with null-space covariance,
likelihood-ratio inference, redundant and fully fixed restrictions, and offsets.
See `docs/CONTINUATION_0.256.0.md` and `docs/BUILD_VERIFICATION_0.256.0.md`.

**New in v0.255.0:** `probit_fit_regularized` supports LASSO, ridge and elastic-net
penalties, full KKT optimality checks, and selected-model refits. Ordinary probit
now uses stable log-CDF derivatives and analytical observed information. See
`docs/CONTINUATION_0.255.0.md` and `docs/BUILD_VERIFICATION_0.255.0.md`.

**New in v0.254.0:** Ordered logit and probit `get_margeff` methods and
`ordered_marginal_effects` provide category-specific probability effects,
discrete contrasts, elasticities and analytic delta-method inference including
threshold uncertainty. See `docs/CONTINUATION_0.254.0.md` and
`docs/BUILD_VERIFICATION_0.254.0.md`.

**New in v0.253.0:** Binary logit and probit `get_margeff` methods and
`binary_marginal_effects` provide continuous and discrete probability effects,
elasticities, representative and custom evaluation designs, and analytic
delta-method inference. See `docs/CONTINUATION_0.253.0.md` and
`docs/BUILD_VERIFICATION_0.253.0.md`.

**New in v0.252.0:** `mnlogit_results%get_margeff` and `mnlogit_marginal_effects`
compute multinomial average, representative and observation-specific effects,
elasticities, discrete changes, and analytical delta-method inference.
See `docs/CONTINUATION_0.252.0.md` and `docs/BUILD_VERIFICATION_0.252.0.md`.

**New in v0.251.0:** `mnlogit_fit_regularized` fits unconditional multinomial
logistic regression with LASSO, ridge or elastic-net penalties, including
coefficient-specific penalty weights, full KKT checks, and optional selected-model
refitting. See `docs/CONTINUATION_0.251.0.md` and
`docs/BUILD_VERIFICATION_0.251.0.md`.

**New in v0.250.0:** ZIP, ZINB1/2 and ZIGP1/2 now support `inflation="probit"`
with analytical likelihood scores and observed information, stable tail predictions,
and link-aware marginal effects. Logit remains the default. ZIGP also gains
HC0/HC1 covariance and mean marginal effects. See `docs/CONTINUATION_0.250.0.md`
and `docs/BUILD_VERIFICATION_0.250.0.md`.

**New in v0.249.0:** `conditional_logit_fit_regularized`,
`conditional_poisson_fit_regularized`, and `conditional_mnlogit_fit_regularized`
add LASSO, ridge, and elastic-net penalties with analytical likelihood
derivatives, full KKT checks, and optional unpenalized selected-model refits.
See `docs/CONTINUATION_0.249.0.md` and `docs/BUILD_VERIFICATION_0.249.0.md`.

**New in v0.248.0:** `hurdle_negative_binomial_p_fit` supports independently selected
Poisson/NB1/NB2 count and zero components, analytical observed information,
robust covariance, predictions and diagnostics. An estimated NB1 gate rejects
an intercept-containing zero design because its dispersion is unidentified.
See `docs/CONTINUATION_0.248.0.md` and `docs/BUILD_VERIFICATION_0.248.0.md`.

**New in v0.247.0:** `zero_inflated_negative_binomial_p_fit` implements ZINB1
and ZINB2 with logit inflation, analytical likelihood derivatives, Newton refinement,
robust covariance and distribution predictions. The existing ZINB2 interface remains
compatible. See `docs/CONTINUATION_0.247.0.md` and `docs/BUILD_VERIFICATION_0.247.0.md`.

**New in v0.246.0:** `negative_binomial_p_fit` implements ordinary NB1 and NB2
maximum-likelihood regression with estimated dispersion, offsets/exposures,
analytical likelihood derivatives, observed-information inference and predicted
count probabilities. See `docs/CONTINUATION_0.246.0.md` and
`docs/BUILD_VERIFICATION_0.246.0.md`.

**New in v0.245.0:** `kernel_covariance` estimates cross-location covariance
of centered multivariate processes using independent groups of observations.
It supports automatic or explicit bandwidths, additive and product
Gaussian kernels, log-space weights and efficient grouped summation. See
`docs/CONTINUATION_0.245.0.md` and `docs/BUILD_VERIFICATION_0.245.0.md`.

**New in v0.244.0:** `proportions_chisquare`, `proportions_chisquare_allpairs`
and `proportions_chisquare_pairscontrol` implement omnibus and pairwise
Pearson tests for independent binomial samples, with specified null
proportions, eleven multiple-testing adjustments, directional control
comparisons and explicit handling of degenerate tables. See
`docs/CONTINUATION_0.244.0.md` and `docs/BUILD_VERIFICATION_0.244.0.md`.

**New in v0.243.0:** `binom_test_reject_interval`, `binom_tost_reject_interval`,
`power_binom_tost` and `power_ztost_prop` provide exact equal-tail and
equivalence rejection regions and normal/binomial equivalence-test power.
The implementation returns zero power for empty regions and evaluates
small binomial tails directly using bundled SciFort. See
`docs/CONTINUATION_0.243.0.md` and `docs/BUILD_VERIFICATION_0.243.0.md`.

**New in v0.242.0:** `test_chisquare_prob` and
`test_poisson_dispersion_generic` implement count probability goodness-of-fit
and variance-function diagnostics with probability-bin aggregation,
score adjustment, rank-aware inference and HC0–HC3 covariance. See
`docs/CONTINUATION_0.242.0.md` and `docs/BUILD_VERIFICATION_0.242.0.md`.

**New in v0.241.0:** `test_poisson_dispersion`, `test_poisson_zeros`,
`test_poisson_zeroinflation_broek`, and `test_poisson_zeroinflation_jh`
implement seven dispersion tests and regression-adjusted zero-modification
diagnostics with HC3 inference and rank-revealing weighted QR. All **96
reference datasets and 3,909 scalar comparisons** passed. See
`docs/CONTINUATION_0.241.0.md` and `docs/BUILD_VERIFICATION_0.241.0.md`.

**New in v0.240.0:** `confint_quantile_poisson` and `tolerance_int_poisson`
construct confidence limits for Poisson quantiles and statistical tolerance
intervals for future counts with arbitrary exposure, eleven rate-CI methods,
and numerically stable integer tail inversion. All **850 reference cases
and 3,423 validation checks** passed. See
`docs/CONTINUATION_0.240.0.md` and `docs/BUILD_VERIFICATION_0.240.0.md`.

**New in v0.239.0:** `el_origin_fit`, `el_origin_test`, and `el_origin_ci`
implement empirical likelihood regression through the origin, with
stochastic/fixed-regressor moments, joint slope tests, multistart
profiling and automatic interval bracketing. All **94 reference cases
and 7,553 numerical and validation checks** passed. See
`docs/CONTINUATION_0.239.0.md` and `docs/BUILD_VERIFICATION_0.239.0.md`.

**New in v0.238.0:** `el_aft_fit`, `el_aft_test` and `el_aft_ci` implement
empirical likelihood accelerated failure-time regression with KM weighted
least squares, constrained EM, profile coefficient inference and explicit
terminal-censoring policy. All **64 likelihood-ratio cases, 4 confidence
interval cases and 8,118 scalar comparisons** passed. See
`docs/CONTINUATION_0.238.0.md` and `docs/BUILD_VERIFICATION_0.238.0.md`.

**New in v0.237.0:** `el_anova` implements empirical likelihood one-way
ANOVA for independent groups with an estimated or specified common mean.
The convex profile solver returns group likelihood-ratio contributions and
optimal observation probabilities. All **88 reference cases and 6,748
scalar comparisons** passed. See `docs/CONTINUATION_0.237.0.md` and
`docs/BUILD_VERIFICATION_0.237.0.md`.

**New in v0.236.0:** `el_mean_ci`, `el_variance_ci`, `el_skew_ci`,
`el_kurt_ci` and `el_correlation_ci` project the empirical likelihood
probability region onto the desired statistic, with automatic significance
cutoffs, feasible endpoint probabilities and multistart optimization. All
**81 reference cases and 6,479 scalar comparisons** passed. See
`docs/CONTINUATION_0.236.0.md` and `docs/BUILD_VERIFICATION_0.236.0.md`.

**New in v0.235.0:** `el_skew_test`, `el_kurt_test`, and
`el_joint_skew_kurt_test` implement profile empirical likelihood for
standardized third and excess fourth central moments. The solver profiles
mean and positive variance, uses multistart nuisance optimization, and
checks the constrained probability masses. All **96 reference cases and
4,979 scalar comparisons** passed; 94 cases also match statsmodels after
affine scaling. See `docs/CONTINUATION_0.235.0.md` and
`docs/BUILD_VERIFICATION_0.235.0.md`.

**New in v0.234.0:** `survfunc_results` now supports `quantile`,
`quantile_ci` (five transformations), and 95% Hall–Wellner `simultaneous_cb`
(log and arcsine transformations), with delayed entry, strict quantile
thresholds and explicit undefined or unbounded intervals. All **56 datasets
and 26,368 scalar comparisons** passed, including 54 datasets checked against
statsmodels. See `docs/CONTINUATION_0.234.0.md` and
`docs/BUILD_VERIFICATION_0.234.0.md`.

**New in v0.233.0:** `phreg_diagnostics` provides Cox martingale,
Schoenfeld and score residuals, hazard-weighted covariate averages and
cluster-robust covariance; `phreg_fit(groups=...)` provides CR0 inference.
The default handles Efron ties exactly in the score, delayed-entry exposure,
and noninformative subjects; optional legacy residual conventions enable
comparison with statsmodels. All **48 cases and 67,425 scalar comparisons**
passed, including 32 direct statsmodels cases. See
`docs/CONTINUATION_0.233.0.md` and `docs/BUILD_VERIFICATION_0.233.0.md`.

**New in v0.232.0:** `survdiff` now implements weighted and stratified
multi-group survival comparisons (log-rank, Gehan–Breslow, Tarone–Ware and
Fleming–Harrington), with delayed entry, two-exponent FH weights, a sorted
risk-set sweep and full null score covariance. All **96 reference cases and
3,187 scalar comparisons** passed, including 44 direct statsmodels checks.
See `docs/CONTINUATION_0.232.0.md` and `docs/BUILD_VERIFICATION_0.232.0.md`.

**New in v0.231.0:** `phreg_fit_regularized` implements LASSO, ridge and
elastic-net Cox proportional hazards regression with scalar/vector penalty
weights, Breslow/Efron ties, delayed entry, strata, offsets, full KKT
convergence checks, variable selection and optional unpenalized refit.
All **48 datasets and 10,018 numerical comparisons** passed, including 24
direct statsmodels and 24 independently optimized references. See
`docs/CONTINUATION_0.231.0.md` and `docs/BUILD_VERIFICATION_0.231.0.md`.

**New in v0.230.0:** `kernel_cumincidence_right` estimates competing-risk
cumulative incidence and event-free survival under dependent censoring,
following `CumIncidenceRight(exog=...)`. It supports documented all-cause
Cox score reduction, the upstream first-cause score convention, direct
covariates/scores, weighted marginal averaging, and grouped ties with
probability conservation. All **72 datasets and 74,170 comparisons**
passed, including 36 Python statsmodels and 36 independent references.
See `docs/CONTINUATION_0.230.0.md` and `docs/BUILD_VERIFICATION_0.230.0.md`.

**New in v0.229.0:** `kernel_survfunc_right` estimates marginal survival under
covariate-dependent right censoring, following `SurvfuncRight(exog=...)`
in statsmodels. It fits two Cox risk-score models, computes local Gaussian
kernel-weighted survival curves, and averages them over subjects. Supports
frequency weights, grouped tied times and supplied risk scores. The new
module passed **48 datasets and 13,358 numerical comparisons**, including
36 Python statsmodels references and 12 independent tied-time checks.
See `docs/CONTINUATION_0.229.0.md` and `docs/BUILD_VERIFICATION_0.229.0.md`.


**New in v0.228.0:** `mle_influence` translates the general score-based
one-step diagnostics in `statsmodels.stats.outliers_influence.MLEInfluence`,
using observation-level scores and an observed information matrix. It
provides approximate deleted-observation coefficient changes, DFBETAS,
Cook's distance, generalized leverage, studentized and score residuals,
and fitted-mean influence. The Fortran numerical test passed **48 datasets
and 61,696 comparisons** against Python statsmodels 0.14.6, including
Logit, Probit, Poisson and binomial GLM models. See
`docs/CONTINUATION_0.228.0.md` and `docs/BUILD_VERIFICATION_0.228.0.md`.


**New in v0.227.0:** `armax_gls_fit` implements iterative feasible GLS for
regression with stationary ARMA errors (`statsmodels.tsa.arima.estimators.gls`).
It alternates ARMA estimation and GLS using the full stationary Toeplitz
covariance, with five ARMA estimator choices, coefficient histories,
innovation variances and out-of-sample regression-mean prediction. Its
58 deterministic statsmodels 0.14.6 reference systems passed 6,661 scalar
comparisons before the final build. See `docs/CONTINUATION_0.227.0.md`.

**New in v0.226.0:** `feasible_gls_fit` implements heteroskedasticity-modelled
feasible GLS from `statsmodels.regression.feasible_gls.GLSHet`. It estimates
observation variances through a separate auxiliary regression and iterates
weighted least squares. Supports identity/log links, initial observation
weights, one-step or multi-step FGLS, prediction and parameter histories.
The 48 deterministic Python statsmodels reference cases pass 12,080 numerical
comparisons. See `docs/CONTINUATION_0.226.0.md` and
`docs/BUILD_VERIFICATION_0.226.0.md`.

**New in v0.225.0:** `sem2sls_fit` translates the simultaneous-equations
**two-stage least-squares** algorithm in `statsmodels.sandbox.sysreg.Sem2SLS`.
Each equation can have its own active regressors and designated endogenous
columns, with a common instrument matrix. It reports projected first stages,
structural fitted values, residuals, equation coefficients, and carefully
separated second-stage and conventional IV covariance estimates. The 48
reproducible Python statsmodels reference systems pass 94,932 numerical
comparisons. See `docs/CONTINUATION_0.225.0.md` and
`docs/BUILD_VERIFICATION_0.225.0.md`.

**New in v0.224.0:** `gee_ar1_fit` estimates Gaussian, binomial-logit, and
Poisson-log generalized estimating equations using a **grid-based AR(1)
working correlation**. It computes autoregressive dependence from Pearson
residuals, uses an O(n) tridiagonal precision matrix within each cluster, and
reports robust sandwich as well as model-based covariance, fitted means, and
predictions. The 60 deterministic Python statsmodels 0.14.6 reference datasets
include negative association, offsets, and interleaved clusters. See
`docs/CONTINUATION_0.224.0.md` and `docs/BUILD_VERIFICATION_0.224.0.md`.


**New in v0.223.0:** Bivariate extreme-value copulas: Tawn's asymmetric
logistic, Huesler-Reiss, and Tawn's asymmetric mixed models. The independent
Fortran module supplies Pickands dependence functions and their analytic
first/second derivatives, CDF/PDF/log-PDF, conditional distributions,
upper-tail dependence, and pseudo-maximum-likelihood estimation for
asymmetric logistic and Huesler-Reiss models. It passes 72 deterministic
reference-model cases (30,035 numerical comparisons) and six pseudo-MLE
cases. See `docs/CONTINUATION_0.223.0.md` and
`docs/BUILD_VERIFICATION_0.223.0.md`.

**New in v0.222.0:** `glm_influence` implements GLM case-deletion
diagnostics for Gaussian, binomial-logit, Poisson-log, Gamma-log,
inverse-Gaussian-log, and Tweedie-log models. Includes leverage, studentized
residuals, Cook distance, parameter changes, DFBETAS, and scaled mean
prediction changes. It passes 72 Python statsmodels 0.14.6 reference
datasets. See `docs/CONTINUATION_0.222.0.md` and
`docs/BUILD_VERIFICATION_0.222.0.md`.

**New in v0.221.0:** Standalone robust scale estimation from
`statsmodels.robust.scale`: `robust_mad`, `robust_iqr`, `qn_scale`,
`huber_proposal2` (joint location and scale) and `huber_scale_fit`
(residual scale for IRLS). The 80 deterministic reference datasets
match statsmodels 0.14.6, including fixed-location Huber fits and
variable tuning constants. See `docs/CONTINUATION_0.221.0.md` and
`docs/BUILD_VERIFICATION_0.221.0.md`.

**New in v0.220.0:** `censored_kernel_fit` implements Kaplan-Meier
reweighted local-linear and local-constant kernel regression for censored
responses, with Gaussian-product kernels, one or more continuous regressors,
local slopes, leave-one-out CV, and automatic cross-validated bandwidths.
The multidimensional local-linear model matches `KernelCensoredReg` in
statsmodels 0.14.6 across 48 reference datasets. The legacy Python class
has a one-predictor shape issue; the Fortran interface supports one-dimensional
inputs. See `docs/CONTINUATION_0.220.0.md` and
`docs/BUILD_VERIFICATION_0.220.0.md`.

**New in v0.219.0:** `durbin_levinson_ar_fit` adds AR coefficient and
innovation-variance estimates for every order from zero to p; the associated
`yule_walker_ar_fit` exposes standalone moment-based AR(p) estimation.
Both support adjusted/unadjusted autocovariances, optional demeaning,
intermediate coefficients and forecasts. The new methods pass 160
statsmodels reference cases. See `docs/CONTINUATION_0.219.0.md` and
`docs/BUILD_VERIFICATION_0.219.0.md`.

**New in v0.218.0:** `burg_ar_fit` and `burg_ar` add Burg's AR(p)
parameter estimation, converting the already supported Burg partial
autocorrelations into autoregressive coefficients. Includes innovation
variance, mean treatment, fitted values, conditional forecasts, and numerical
reference tests against statsmodels 0.14.6. See
`docs/CONTINUATION_0.218.0.md` and `docs/BUILD_VERIFICATION_0.218.0.md`.

**New in v0.217.0:** `glm_negative_binomial_log` adds a fixed-alpha NB2
negative-binomial generalized linear model, with log link, offsets, exposures,
frequency/analytic weights, Fisher-scoring/IRLS, coefficient inference,
likelihood, deviance and mean/zero-count predictions. This differs from
maximum-likelihood discrete NB regression that estimates alpha. See
`docs/CONTINUATION_0.217.0.md` and `docs/BUILD_VERIFICATION_0.217.0.md`.

**New in v0.216.0:** Mean-field variational Bayes (`fit_vb`) for
binomial and Poisson Bayesian generalized linear mixed models, with fixed
and random effects, multiple log-variance classes, posterior means and SDs,
ELBO optimization, analytic gradients, and posterior predictions. See
`docs/CONTINUATION_0.216.0.md` and `docs/BUILD_VERIFICATION_0.216.0.md`.

**New in v0.215.0:** `glm_gamma_log`, `glm_inverse_gaussian_log` and
`glm_tweedie_log` add three power-variance GLM families with log links,
IRLS estimation, Pearson dispersion, standard errors, offsets/exposures,
and mean/variance predictions. `glm_tweedie_log` fits quasi-likelihood
models with `1 < var_power < 2` and exact-zero responses. See
`docs/CONTINUATION_0.215.0.md` and `docs/BUILD_VERIFICATION_0.215.0.md`.


**New in v0.214.0:** `zero_inflated_generalized_poisson_fit`
implements maximum-likelihood ZIGP-1/ZIGP-2 regression with logit zero
inflation, analytic score and information, offsets, exposures, standard errors
and count probability predictions. See `docs/CONTINUATION_0.214.0.md`
and `docs/BUILD_VERIFICATION_0.214.0.md`.

**New in v0.213.0:** `elastic_net_fit` translates the
`statsmodels.base.elastic_net.fit_elasticnet` penalized likelihood for
Gaussian, binomial and Poisson regression, including per-coefficient penalties,
LASSO/ridge mixtures, offsets and exposures. See
`docs/CONTINUATION_0.213.0.md` for examples and verification.

**fstatsmodels** implements selected statistical and econometric methods from
Python [statsmodels](https://www.statsmodels.org/) in Fortran. It provides
array-based routines for estimation, inference, diagnostics and forecasting.
This is an independent project with partial coverage of statsmodels; it is not
endorsed by the statsmodels authors. Code was written by ChatGPT with
Extra High thinking effort.

The library uses portable Fortran numerical routines, including bundled
[SciFort](https://github.com/Beliavsky/scifort) components. It requires no
external BLAS or LAPACK libraries and does not call Python at runtime.

## Earlier algorithm addition (v0.212.0)

`statsmodels_nonlinear_ls` introduces **callback-driven nonlinear
least-squares regression**, translating the optimization method in
`statsmodels.miscmodels.nonlinls.NonlinearLS`. It supports optional analytic
Jacobians or five-point finite differences, precision-weighted fitting,
Levenberg–Marquardt optimization, parameter standard errors and predictions.

```fortran
use statsmodels, only : nonlinear_ls_fit, nonlinear_ls_results
type(nonlinear_ls_results) :: fit
! prediction is a user-supplied procedure: prediction(X,theta,fitted)
fit = nonlinear_ls_fit(y, X, prediction, [1.0_dp, 0.5_dp, 0.0_dp])
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse
```

The 48 numerical reference cases pass 9,432 scalar comparisons against
SciPy; unweighted parameter estimates are also checked against the legacy
statsmodels nonlinear least-squares optimizer. See
[v0.212.0 continuation notes](docs/CONTINUATION_0.212.0.md) and
[build verification](docs/BUILD_VERIFICATION_0.212.0.md).

## Previous algorithm addition (v0.211.0)

`statsmodels_truncated_generalized_poisson` translates **left-truncated
GP-1/GP-2 regression** (`statsmodels.discrete.truncated_model.TruncatedLFGeneralizedPoisson`).
It fits log-mean coefficients and the raw generalized-Poisson dispersion by
maximum likelihood conditional on a count exceeding an integer truncation
threshold. It also provides analytic scores, observed Hessians, standard
errors, offsets/exposures, conditional means, variances and count probabilities.

```fortran
use statsmodels, only : truncated_generalized_poisson_fit, &
    truncated_generalized_poisson_results
type(truncated_generalized_poisson_results) :: fit
! y(n)>truncation, X(n,k) includes an intercept if wanted.
fit = truncated_generalized_poisson_fit(y, X, p=2, truncation=0)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%predict(X)
```

In statsmodels 0.14.6 the truncated GP-2 gradient is incorrect; verification
therefore uses the statsmodels log likelihood and independent derivatives,
including finite-difference cross-checks. This was fixed in statsmodels 0.15.1.
See [v0.211.0 continuation notes](docs/CONTINUATION_0.211.0.md) and
[build verification](docs/BUILD_VERIFICATION_0.211.0.md).

## Earlier algorithm addition (v0.210.0)

`statsmodels_generalized_poisson` adds **GP-1 and GP-2 generalized-Poisson
regression** (`statsmodels.discrete.discrete_model.GeneralizedPoisson`),
with jointly estimated log-mean coefficients and dispersion, analytic score
and observed information, maximum-likelihood standard errors, offsets,
exposures, and mean/variance/count-PMF prediction. Both overdispersed and
admissible underdispersed likelihoods are supported.

```fortran
use statsmodels, only : generalized_poisson_fit, generalized_poisson_results
type(generalized_poisson_results) :: fit
! y(n) is nonnegative integer; X(n,k) includes an intercept if desired.
fit = generalized_poisson_fit(y, X, p=2)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse
```

See [v0.210.0 continuation notes](docs/CONTINUATION_0.210.0.md) for the
likelihood, public API, limits, tests, and reproduction commands.

## Previous algorithm addition (v0.209.0)

`statsmodels_treatment_effects` translates five **binary-treatment causal
point estimators** from `statsmodels.treatment.treatment_effects`:
normalized inverse-probability weighting (IPW), regression adjustment (RA),
augmented IPW (AIPW), AIPW with weighted outcome regressions, and IPW-weighted
regression adjustment. Use provided propensity scores or fit a binomial-logit
propensity model with the existing Fortran GLM implementation. Since v0.365.0,
all five methods support ATE, ATT, or ATU, with optional `ps_bounds` clipping.

```fortran
use statsmodels, only : teffects_fit, treatment_effects_results
type(treatment_effects_results) :: fit
! y(n), X(n,k), binary treatment(n), Z(n,q) include intercepts as needed
fit = teffects_fit(y, X, treatment, 'aipw', propensity_exog=Z)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%ate, fit%pom0, fit%pom1
```

Since v0.362.0 the result includes joint-GMM HC0 inference (`inference_valid`,
`cov_params`, `bse`, `zvalues`, `pvalues` and `conf_int()`) for the supported
methods and groups. Supply `inference=.false.` for point estimates only.
The inference does not establish that causal identification assumptions hold.
See [v0.362.0 continuation notes](docs/CONTINUATION_0.362.0.md) and
[v0.209.0 continuation notes](docs/CONTINUATION_0.209.0.md) for estimator
formulas, API, verification, and limitations.

## Previous algorithm addition (v0.208.0)

`statsmodels_sur` implements **seemingly unrelated regression (SUR)**,
corresponding to `statsmodels.sandbox.sysreg.SUR`. It jointly estimates
multiple linear regression equations with correlated errors, even when the
equations have different regressors. Known-covariance GLS, two-step feasible
GLS, and iterated feasible GLS are supported with coefficient covariance,
likelihood and prediction.

```fortran
use statsmodels, only : sur_fit, sur_results
type(sur_results) :: fit
! y(n,m), X(n,kmax,m); active design counts for the m equations
fit = sur_fit(y, X, [2,3], iterative=.true.)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%sigma
print *, fit%predict(Xnew)
```

See [v0.208.0 continuation notes](docs/CONTINUATION_0.208.0.md) for the
input layout, derivation, numerical reference tests and limitations.

## Previous algorithm addition (v0.207.0)


`statsmodels_truncated_negbin` implements the regression model
`statsmodels.discrete.truncated_model.TruncatedLFNegativeBinomialP` for
**overdispersed integer counts observed above a truncation cutoff**.
It supports both NB-1 (`p=1`) and NB-2 (`p=2`), jointly estimates regression
coefficients and positive dispersion, and reports observed-information MLE
uncertainty. It includes optional offsets/exposures, intercept insertion,
conditional means, variances and count probabilities. No new external
library or runtime dependency is required.

```fortran
use statsmodels, only : truncated_negbin_fit, truncated_negbin_results
type(truncated_negbin_results) :: fit
! Integer y(:), real(dp) X(:,:), y(i) > truncation.
fit = truncated_negbin_fit(y, X, p=2, truncation=1, &
                           exposure=exposure, add_intercept=.true.)
if (fit%status /= 0) error stop 'Truncated NB-P estimation failed'
print *, fit%params, fit%bse, fit%alpha, fit%llf
print *, fit%predict(Xnew)
```

See [v0.207.0 continuation notes](docs/CONTINUATION_0.207.0.md) for
parameterization, verification, API details and limitations.

## Previous algorithm addition (v0.206.0)

`statsmodels_truncated_poisson` implements
`statsmodels.discrete.truncated_model.TruncatedLFPoisson`: log-link Poisson
regression for count outcomes observed only above an integer truncation
threshold. The independently implemented likelihood supports optional offsets,
positive exposures, an automatic intercept, analytic score and information,
maximum-likelihood estimation, coefficient inference, and conditional
mean/variance/probability prediction.

```fortran
use statsmodels, only : truncated_poisson_fit, truncated_poisson_results
type(truncated_poisson_results) :: fit
! y(n) is integer and each y(i) is greater than truncation.
fit = truncated_poisson_fit(y, X, truncation=1, exposure=exposure, &
                            add_intercept=.true.)
if (fit%status /= 0) error stop 'Truncated Poisson fit failed'
print *, fit%params, fit%bse, fit%llf, fit%aic
print *, fit%predict(Xnew)
```

See [v0.206.0 continuation notes](docs/CONTINUATION_0.206.0.md) for
model equations, the full API, reference tests, and current limitations.

## Most recent algorithm addition (v0.205.0)

`statsmodels_mnlogit` implements the unconditional multinomial logistic
regression model `statsmodels.discrete.discrete_model.MNLogit` with an unordered
categorical response. The model uses stable softmax probabilities, a damped
Newton maximum-likelihood optimizer, analytic score/Fisher information,
coefficient inference, and out-of-sample category probabilities.
It complements the existing **conditional** multinomial logit and nominal GEE
estimators; it is not a replacement for either one.

The response labels must be integers `0, 1, ..., J-1`, with every category
represented; category 0 is the reference. Model coefficients have shape
`(nregressors, J-1)`, matching statsmodels conventions. For example:

```fortran
use statsmodels, only : mnlogit_fit, mnlogit_results
type(mnlogit_results) :: fit
! y(n) holds integer outcome labels; X(n,k) contains numeric regressors
fit = mnlogit_fit(y, X, add_intercept=.true.)
if (fit%status /= 0) error stop 'Multinomial MLE failed'
print *, fit%params, fit%bse, fit%llf, fit%aic
print *, fit%predict(Xnew)
```

See [v0.205.0 continuation notes](docs/CONTINUATION_0.205.0.md) for the
public API, comparison fixtures, numerical limitations, and verification.

## Build and run

Install a Fortran 2008 compiler (GNU Fortran has been used for verification),
a C compiler for the test helper, and the Fortran Package Manager (`fpm`).
Ensure they are available on your PATH.

From CMD on Windows, or a terminal on other systems:

```text
git clone https://github.com/Beliavsky/fstatsmodels.git
cd fstatsmodels
fpm build
fpm test
fpm run --example demo
```

Run these commands from the repository root so tests can find their reference
data. The bundled numerical dependencies are included in the repository.
Python is needed only if you choose to regenerate reference data or run Python
comparison scripts.

The tests include a [Windows GNU runtime helper](test/windows_locale.c) that
keeps locale strings valid during fixture input, preventing intermittent
crashes with a static GNU Fortran runtime. It is linked into the tests by fpm.

## Example: ordinary least squares

```fortran
program example_ols
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(5,1), y(5)
    type(regression_results) :: fit

    x(:,1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
    y = [3.1_dp, 5.0_dp, 7.3_dp, 8.9_dp, 11.2_dp]
    fit = ols(y, x, add_intercept=.true., cov_type='HC3')
    if (fit%status /= 0) then
        print *, fit%message
        error stop 'OLS failed'
    end if
    print *, 'intercept, slope:', fit%params
    print *, 'HC3 standard errors:', fit%bse
    print *, 'p-values:', fit%pvalues
    print *, 'R-squared:', fit%rsquared
end program example_ols
```

Observations occupy rows of `x`, and predictors occupy columns. OLS does not
add an intercept by default; use `add_intercept=.true.` or supply a constant
column yourself. The [demo](example/demo.f90) also shows autocorrelation and
autoregressive forecasting.

## New in 0.202.0: full-covariance generalized least squares

The `statsmodels` umbrella module now exports `gls_fit`, `gls`, and `gls_results`.
Unlike weighted least squares, GLS accepts a **full symmetric positive definite
observation covariance matrix**, including off-diagonal covariances. Variances
can also be passed as a diagonal vector or scalar; omitting the covariance
uses the identity matrix. Standard errors, t/F inference, and the concentrated
Gaussian log likelihood follow Python statsmodels 0.14.6.

```fortran
use statsmodels, only : gls_fit, gls_results
type(gls_results) :: fit
! y(n), x(n,k), sigma(n,n) with n>k
fit = gls_fit(y, x, sigma, add_intercept=.true.)
if (fit%status /= 0) error stop 'GLS fit failed'
print *, fit%params, fit%bse, fit%llf
```

The implementation is dependency-free beyond the existing bundled numerical
modules and was checked against 220 Python statsmodels reference cases.
Run `fpm test --target test_gls` and `fpm run --example gls_example`.
See [v0.202.0 notes](docs/CONTINUATION_0.202.0.md) for details.

## New in 0.201.0: sparse Gaussian-process algorithms

The `statsmodels` module exports `gp_projected_fit` and `gp_projected_results`.
The DTC (`method='dtc'`) and FITC (`method='fitc'`) approximate Gaussian
processes use a small set of inducing points to avoid a dense `n x n` training
covariance. The new module supports multiple input dimensions, value/derivative
observations, nonuniform positive diagonal measurement-noise variances, normalized
log marginal likelihoods and posterior full covariance matrices. These are
**supplementary GP algorithms**, not direct methods of Python statsmodels.

Run `fpm run --example gp_projected_example`. For a complete explanation,
mathematical formulas, limitations and numerical tests, see
[`docs/CONTINUATION_0.201.0.md`](docs/CONTINUATION_0.201.0.md). The DTC
implementation adapts the projected-process approach from `ots22/gpf`
(Apache-2.0), and FITC extends it; required notices are retained.

## Available methods

Coverage includes the following areas. Individual routines implement selected
options, rather than every feature of their Python counterparts.

| Area | Selected methods |
| --- | --- |
| Regression | OLS/WLS, robust and quantile regression, GLMs, discrete and count models, instrumental variables and GMM |
| Grouped and longitudinal data | Mixed models, GEE, conditional regression, survival and competing risks |
| Time series | ARMA/ARIMA/SARIMAX, VAR/VECM, exponential smoothing, Theta, state-space models, seasonal decomposition and filters |
| Statistical inference | Hypothesis tests, robust covariance, bootstrap inference, multiple testing, power and sample-size calculations |
| Multivariate analysis | PCA, factor analysis and rotation, MANOVA, canonical correlation and dimension reduction |
| Nonparametric and distribution methods | LOWESS, kernel regression and density estimation, empirical distributions, copulas and censored-data imputation |

Browse the [examples](example/) for runnable usage and the [source](src/) for
public interfaces and argument conventions. For example:

```text
fpm run --example diagnostics_glm
fpm run --example theta_forecast
fpm run --example correlation_factor_approximation
```

## Use in another fpm project

The repository is named `fstatsmodels`; the package name in
[fpm.toml](fpm.toml) remains `statsmodels-fortran`. Add this dependency to your
project's `fpm.toml`:

```toml
[dependencies]
statsmodels-fortran = { git = "https://github.com/Beliavsky/fstatsmodels.git", branch = "main" }
```

For a local checkout, replace the Git dependency with a relative path:

```toml
[dependencies]
statsmodels-fortran = { path = "../fstatsmodels" }
```

Import the umbrella module with `use statsmodels`, or import a specific module
such as `statsmodels_regression`. Source filenames omit the package prefix:
[`src/theta.f90`](src/theta.f90) declares `module statsmodels_theta`.
[`src/statsmodels.f90`](src/statsmodels.f90) is the umbrella module.

## Tests and development notes

The [test suite](test/) includes numerical reference fixtures generated with
Python statsmodels and SciPy, as well as validation and regression checks.
The [tools directory](tools/) contains additional comparison and verification
scripts; their Python dependencies depend on the script being run.

The library uses numeric arrays rather than Python's DataFrame, formula or
plotting interfaces. Supported options, missing-data behavior, error handling
and convergence diagnostics vary by routine; consult its source and examples.

The previous README is preserved in [historical development notes](DEVELOPMENT_HISTORY.md).
Its numbered labels refer to local development archive snapshots, not published
releases. Those archives are not required to use this repository.

## License and attribution

The project is MIT-licensed; see [LICENSE](LICENSE). Bundled components and
adapted algorithms or numerical tables retain their own attribution and license
notices. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[licenses](licenses/) for details.

## New in v0.200.0: grouped ProcessMLE and exact Gaussian processes

The statsmodels-like `ProcessMLE` model is available through
`process_mle_fit`, `process_mle_loglike`, `process_mle_score`, and
`process_gaussian_covariance`. It jointly fits linear mean parameters and
covariate-dependent, log-linked scale/smoothness and optional measurement-noise
parameters with nonstationary Gaussian within-group covariance. Independent
groups can be presented in arbitrary observation order. The analytic score,
BFGS estimation, and observed-information standard errors are included.

Also provided is `gp_exact_fit` / `gp_exact_results%predict`, a fixed-parameter
exact Gaussian-process utility with a squared-exponential kernel,
multidimensional coordinates, optional derivative observations, arbitrary
symmetric positive-semidefinite observation-noise covariance, posterior mean,
and joint latent and noisy predictive covariances. This utility implements a
model beyond Python statsmodels' `ProcessMLE` and does not substitute for its
nonstationary grouped model. Its kernel and coordinate-derivative formulas
were adapted from the Apache-2.0-licensed [gpf](https://github.com/ots22/gpf),
with attribution and license retained; see `THIRD_PARTY_NOTICES.md`. The
[fortgp](https://github.com/lazy-fortran/fortgp) project informed the API,
without copying its source or adding its dependencies.

Use `fpm run --example process_gp_example` for a small runnable demonstration.
For independent reference verification with GNU Fortran (without fpm), run:

```text
python tools/verify_process_regression_gfortran.py
```

Detailed coverage, numerical tests, and limitations are in
`docs/CONTINUATION_0.200.0.md`.

The main project is MIT-licensed, except where identified third-party source
components retain their own licenses. In particular, the adapted RBF covariance
algorithms in `src/gp_exact.f90` retain Apache-2.0 attribution and license.
