# Implemented extensions to Python statsmodels

These Fortran features are useful in their own right, but **are not credited as
translations of upstream statsmodels algorithms**. Classification is against
Python statsmodels 0.14.6, the numerical baseline used in this repository.
A new implementation of an existing upstream algorithm (even with a different
API or corrected arithmetic) is not automatically an extension. In a mixed
release, only capabilities actually present upstream count toward coverage.
The current Python release should be checked separately when updating the audit.

## Actual-time AR(1) GEE covariance (v0.419.0)

The nongrid association estimator translates upstream functionality, but the
actual-time working covariance follows the documented mathematical model rather
than the row-index covariance returned by statsmodels 0.14.6. The corrected
tridiagonal scalar-time precision implementation and precision-weighted mean
estimation are not counted as additional upstream algorithms. The optional
`statsmodels_compat=.true.` selects upstream's index-covariance convention.
See [v0.419.0](CONTINUATION_0.419.0.md).

## Panel covariance for selected-model refits (v0.412.0)

Panel HAC, group-sum HAC and robust covariance scaling now also work in the
selected-model refit interface. The ordinary GLM scaling option translates
upstream functionality, but integrating these covariance options into
`fit_regularized(refit=.true.)` is a convenience extension. Inference is
conditional on the selected model. See [v0.412.0](CONTINUATION_0.412.0.md).

## Generalized constrained prediction aggregation (v0.410.0)

The `get_prediction_statistic` method integrates the existing GLM prediction
engine into the generalized constrained results. It supports full-rank fixed
models, linear aggregation (ignored by upstream 0.14.6), and the previously
documented consistent Student-t option. Values are computed at the original
predictor and delta-method uncertainty in free coefficient coordinates.
This integration is not credited as a distinct new numerical algorithm.
See [v0.410.0](CONTINUATION_0.410.0.md).

## Selected-model Student-t inference (v0.409.0)

The selected-model refit interface of v0.400.0 now exposes `use_t` and
`df_correction`. It uses the ordinary reduced-model reference distribution
and previously translated GLM inference algorithms. This is a convenience
extension of `fit_regularized`, which does not expose these options upstream
in 0.14.6. Inference is conditional on the selected model and is not adjusted
for model selection. See [v0.409.0](CONTINUATION_0.409.0.md).

## Consistent Student-t prediction reference (v0.406.0)

Student-t Wald inference and cluster-adjusted reference degrees of freedom
translate upstream algorithms. The optional `statsmodels_compat=.false.`
prediction mode uses the fitted coefficient reference distribution for
all prediction statistics, including aggregated means and variance functions.
Upstream 0.14.6 uses residual degrees of freedom for individual mean/linear
prediction intervals and normal inference for generic delta-method results.
The consistent option is a convenience extension, not new upstream coverage.
See [v0.406.0](CONTINUATION_0.406.0.md).

## Linear predictor aggregation convenience (v0.405.0)

The new ordinary GLM conditional-mean, linear and unscaled-variance prediction
inference and nonlinear prediction aggregation translate existing upstream
algorithms. Applying the aggregation keywords to linear predictors is a
convenience extension: statsmodels 0.14.6 ignores these keywords for
`which="linear"`. This is not distinct upstream algorithm coverage.
See [v0.405.0](CONTINUATION_0.405.0.md).

## Generalized restricted-result score-test convenience (v0.404.0)

The ordinary and constrained fitted-result score tests and original-coordinate
nonrobust separate-score statistics translate upstream algorithms. Combining
linear restrictions with extra regressors through the generalized constrained
result is a convenience extension because upstream 0.14.6 rejects extra
regressors on constrained results. Fully fixed model handling reuses the
previously identified boundary-case extension. Neither is distinct upstream
algorithm coverage. See [v0.404.0](CONTINUATION_0.404.0.md).

## Constrained-result influence integration (v0.403.0)

The generalized restricted result uses the already translated GLMInfluence
formulas in its reduced design and maps the coefficient changes back into
original coordinates. This is a constrained-result convenience interface.
The standard error for response changes uses the actual fitted predictor
(including the fixed restriction contribution), unlike the upstream 0.14.6
implicit offset-free prediction divisor. Fixed predictors and fully fixed
models have zero deletion changes and explicitly undefined standardized
quantities where the divisor is zero. No additional distinct upstream algorithm
coverage is claimed. See [v0.403.0](CONTINUATION_0.403.0.md).

## Constrained-result fixed-offset and fully fixed inference (v0.402.0)

The generalized constrained prediction and marginal-effect methods reuse
upstream GLM prediction and delta-method calculations. Fixed-offset
marginal effects and inference with zero free coefficients extend the
previously identified supplementary offset and fully fixed-model support.
The new methods do not count these boundary-case/convenience extensions as
separate upstream algorithms. See [v0.402.0](CONTINUATION_0.402.0.md).

## Fully fixed generalized GLM restrictions (v0.401.0)

A full-rank equality restriction leaves a zero-column reduced design.
Statsmodels 0.14.6 `GLM.fit_constrained` raises a zero-size reduction error
in this case. The Fortran extension evaluates the fixed predictor with the
already translated GLM family diagnostics, dispersion and joint score tests.
This is a boundary-case completion, not a new distinct upstream statistical
algorithm. See [v0.401.0](CONTINUATION_0.401.0.md).

## Selected-model GLM inference convenience interface (v0.400.0)

The fixed/estimated dispersion and sandwich covariance estimators are ordinary
upstream GLM inference calculations applied to the selected reduced design.
Statsmodels 0.14.6 `fit_regularized(refit=True)` internally calls the reduced
model's `fit()` without exposing these scale and covariance options. The
Fortran combined interface is a convenience wrapper, not a distinct upstream
algorithm or a correction for selection bias. See [v0.400.0](CONTINUATION_0.400.0.md).

## Alternating Tweedie power estimation (v0.393.0)

The weighted Pearson root and deviance-scale estimate are translations of
`GLM.estimate_tweedie_power` and `GLM.fit(scale='dev')`. The existing
`glm_tweedie_fit_power` convenience wrapper alternates GLM fitting and
Pearson roots; statsmodels does not provide that alternating driver as a
separate public method. Its expanded weighted and wider-range support is
not additional upstream algorithm coverage.

## GLM marginal-effects scope (v0.386.0)

The numerical marginal-effect formulas and delta-method inference for binomial
and NB2 GLMs are upstream translation. Holding nonzero offsets fixed in those
calculations is a supplementary capability: statsmodels 0.14.6 explicitly
rejects GLM margins with offsets. See [v0.386.0](CONTINUATION_0.386.0.md).
Observation-weighted marginal-effect aggregation is not implemented.

## Recent extensions (complete inventory for v0.324.0–v0.344.0)

| Snapshot | Independent extension | Main public routines |
|---|---|---|
| [0.324.0](CONTINUATION_0.324.0.md) | Long-memory diagnostics and individual variance ratios | `rescaled_range`, `lo_rs_test`, `rs_limit_cdf`, `rs_limit_sf`, `variance_ratio_test`, `detrended_fluctuation_analysis` |
| [0.325.0](CONTINUATION_0.325.0.md) | Bai–Perron structural breaks | `bai_perron_fit` |
| [0.326.0](CONTINUATION_0.326.0.md) | Chow–Denning and wild-bootstrap variance ratios | `chow_denning_test`, `maximum_modulus_sf` |
| [0.327.0](CONTINUATION_0.327.0.md) | Wright and Choi variance ratios | `wright_variance_ratio_test`, `automatic_variance_ratio_test`, `quadratic_spectral_kernel` |
| [0.328.0](CONTINUATION_0.328.0.md) | Automatic portmanteau and generalized spectral tests | `automatic_portmanteau_test`, `generalized_spectral_test` |
| [0.329.0](CONTINUATION_0.329.0.md) | Integrated conditional-mean tests | `dominguez_lobato_test` |
| [0.330.0](CONTINUATION_0.330.0.md) | Martingale difference divergence and correlation | `mdd_statistics`, `mdd_test` |
| [0.331.0](CONTINUATION_0.331.0.md) | MDD matrices, fast scalar MDD and screening | `mddm_fit`, `mdd_statistics_fast`, `mdd_screen` |
| [0.332.0](CONTINUATION_0.332.0.md) | Lagged and joint-lag MDD matrices | `lagged_mddm_fit` |
| [0.333.0](CONTINUATION_0.333.0.md) | MDD statistical rank selection | `mddm_select_rank`, `lagged_mddm_rank_fit` |
| [0.334.0](CONTINUATION_0.334.0.md) | Partial MDD and MDC | `partial_mdd_statistics`, `partial_mdd_test` |
| [0.335.0](CONTINUATION_0.335.0.md) | Volatility MDD matrix | `vmddm_fit` |
| [0.336.0](CONTINUATION_0.336.0.md) | Principal volatility component analysis | `lagged_vmddm_fit` |
| [0.337.0](CONTINUATION_0.337.0.md) | Vectorized VMDDM and CUC | `vecvmddm_fit`, `lagged_vecvmddm_fit`, `cuc_fit`, `cuc_joint_diagonalize` |
| [0.338.0](CONTINUATION_0.338.0.md) | Multivariate conditional-mean tests | `mddm_test` |
| [0.339.0](CONTINUATION_0.339.0.md) | Linear-control conditional-mean tests | `linmdd_test` |
| [0.340.0](CONTINUATION_0.340.0.md) | Multivariate time-series MDD diagnostics | `lagged_mddm_test` |
| [0.341.0](CONTINUATION_0.341.0.md) | Model-refitted bootstrap MDD tests | `var_mddm_test`, `mddm_refit_test` |
| [0.342.0](CONTINUATION_0.342.0.md) | Simultaneous diagnostic lag selection | `mddm_select_lag` |
| [0.343.0](CONTINUATION_0.343.0.md) | Multivariate generalized spectral test | `multivariate_spectral_test` |
| [0.344.0](CONTINUATION_0.344.0.md) | Spectral pairwise serial independence | `spectral_independence_test` |

See the linked notes for references, numerical methods, inferential assumptions
and limitations. These are supplementary econometric algorithms, not claims
of exact replication of every cited paper.

## Earlier extensions and mixed releases (selected, not exhaustive)

| Snapshot | Non-upstream additions or scope distinction |
|---|---|
| [0.200.0](CONTINUATION_0.200.0.md) | Exact fixed-parameter Gaussian-process regression; the grouped ProcessMLE implementation is upstream coverage. |
| [0.201.0](CONTINUATION_0.201.0.md) | Sparse GP regression (DTC and FITC). |
| [0.254.0](CONTINUATION_0.254.0.md) | Marginal effects for ordered models, absent from the 0.14.6 OrderedResults API. |
| [0.261.0](CONTINUATION_0.261.0.md) | Elastic-net regularized quantile regression. |
| [0.279.0](CONTINUATION_0.279.0.md) | Extra kernel ridge options beyond the sandbox model. |
| [0.286.0](CONTINUATION_0.286.0.md)–[0.288.0](CONTINUATION_0.288.0.md) | General unbalanced panel features and regularized short-panel covariance beyond the incomplete sandbox implementations. |
| [0.290.0](CONTINUATION_0.290.0.md)–[0.295.0](CONTINUATION_0.295.0.md) | Diffusion, jump and Lévy models: additional exact transitions, densities, moments or fitting capabilities not implemented by the motivating sandbox classes. |
| [0.305.0](CONTINUATION_0.305.0.md) | Multivariate Gaussian and Student-t maximum likelihood fitting. |
| [0.306.0](CONTINUATION_0.306.0.md) | Multivariate Gaussian mixture EM. |
| [0.308.0](CONTINUATION_0.308.0.md)–[0.309.0](CONTINUATION_0.309.0.md) | Additional vector ARMA forecasting and spectral/filtering options beyond the translated sandbox routines. |
| [0.315.0](CONTINUATION_0.315.0.md) | Numerical nested-logit likelihood and estimator; the motivating sandbox class is symbolic, not a fitted model. |
| [0.316.0](CONTINUATION_0.316.0.md) | Finite-mixture/panel latent-class logit. |
| [0.317.0](CONTINUATION_0.317.0.md) | Continuous random-coefficient mixed logit. |
| [0.318.0](CONTINUATION_0.318.0.md) | Local polynomial smoothing, CV and inference beyond upstream sandbox smoothers. |
| [0.319.0](CONTINUATION_0.319.0.md) | Working natural cubic smoothing splines inspired by non-executable sandbox designs. |
| [0.321.0](CONTINUATION_0.321.0.md) | Dunn, Conover and Nemenyi post-hoc algorithms alongside the corrected Kruskal–Wallis method. |
| [0.322.0](CONTINUATION_0.322.0.md) | Blocked-design rank tests and post-hoc comparisons. |
| [0.323.0](CONTINUATION_0.323.0.md) | ARFIMA estimation/simulation/forecasting (GPH and Whittle); the existing upstream fractional lag-polynomial routines remain translations. |

This is a starting inventory for older releases, not a comprehensive API-by-API
coverage audit. Earlier continuation documents identify additional enhancements.
Do not classify entire mixed releases as either translated or untranslated.
See [proposed extensions](PROPOSED_EXTENSIONS.md) for future work and the
[core translation gaps](UPSTREAM_TRANSLATION_GAPS.md) for the current priority.
