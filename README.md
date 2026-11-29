# fstatsmodels

**New in v0.323.0:** `fractional_difference`, `fractional_integrate`, `arfima_filter`,
`arfima_simulate`, `arfima_forecast`, `arfima_acovf`, `arfima_spectrum`, `gph_fit`,
`local_whittle_fit` and `arfima_whittle_fit` provide fractional filtering, conditional
forecasts and long-memory estimation. See `docs/CONTINUATION_0.323.0.md`.

**New in v0.322.0:** `friedman_test`, `iman_davenport`, `kendall_w`,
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

**New in v0.317.0:** `mixed_logit_fit`, `mixed_logit_evaluate`,
`mixed_logit_predict` and `mixed_logit_draws` provide continuous random-coefficient
logit with normal and signed lognormal coefficients, correlated latent-normal
preferences, shared panel draws, analytic scores and posterior-weighted
prediction. See `docs/CONTINUATION_0.317.0.md`.

**New in v0.316.0:** `latent_class_logit_fit`, `latent_class_logit_evaluate`,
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

**New in v0.306.0:** `gaussian_mixture_fit` and `gaussian_mixture_select`
provide multivariate Gaussian mixture EM, four covariance structures, seeded
multistart initialization, AIC/BIC model selection, posterior probabilities,
classification and simulation. See `docs/CONTINUATION_0.306.0.md`.

**New in v0.305.0:** `mvnormal_fit`, `mvt_fit` and `mv_elliptical_fit`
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
propensity model with the existing Fortran GLM implementation. Where supported,
request ATE, ATT, or ATU.

```fortran
use statsmodels, only : teffects_fit, treatment_effects_results
type(treatment_effects_results) :: fit
! y(n), X(n,k), binary treatment(n), Z(n,q) include intercepts as needed
fit = teffects_fit(y, X, treatment, 'aipw', propensity_exog=Z)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%ate, fit%pom0, fit%pom1
```

The current translation returns **point estimates only**; it does not yet
implement statsmodels' joint-GMM inference or demonstrate that causal
identification assumptions hold. See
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
