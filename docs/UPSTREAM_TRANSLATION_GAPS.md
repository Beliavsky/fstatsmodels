# Upstream translation gaps — updated audit at v0.420.0

Baseline: installed statsmodels 0.14.6; stable 0.15.0 (2026-08-27) and
development 0.16.0 release documentation reviewed in v0.347.0. This is a targeted
inventory, not an exhaustive
coverage percentage. The source contains most high-level public algorithm families,
but matching names cannot establish implementation completeness. Formula/dataframe,
plotting, and serialization interfaces are not numerical translation priorities.

## Completed in v0.420.0

- Gaussian log and inverse and Bernoulli probit and complementary log-log
  GEE links for independence and exchangeable working correlation. Optional
  starting coefficients, weighted estimation, robust/naive/bias-reduced
  covariance, prediction, unweighted QIC/score tests and constrained fits.
  See `CONTINUATION_0.420.0.md`.
- Next: extend these links to AR(1), nested, stationary and unstructured GEE;
  then add remaining binomial and other-family noncanonical links. General
  family/link SCAD, custom dispersion, exposure, multidimensional distances,
  weighted QIC, score tests and constrained estimation remain pending.

## Completed in v0.419.0

- Nongrid scalar-time AR(1) association estimation for all seven ordinary GEE
  families, using the upstream weighted pairwise least-squares estimating
  algorithm. An explicit compatibility option uses the row-index covariance
  of statsmodels 0.14.6; the default uses the documented actual-time covariance.
  All three covariance choices, constrained fitting and unweighted QIC/score
  tests are supported. See `CONTINUATION_0.419.0.md`.
- The actual-time precision correction and existing precision-weight fitting
  convention are documented separately from upstream algorithm coverage.
- Remaining gaps: multidimensional time/custom distance callbacks, additional
  GEE links, general-family SCAD GEE, custom dispersion, exposure, weighted
  constrained estimation and weighted QIC/score tests.

## Completed in v0.418.0

- Unstructured working correlation for Gamma, inverse Gaussian, fixed-alpha
  NB2 and compound-Poisson Tweedie log-link GEE. All seven standard families
  now support independence, exchangeable, grid AR(1), nested, stationary and
  unstructured working correlations at their currently translated links.
  Robust, naive and bias-reduced covariance, prediction, unweighted QIC and
  score tests, and constrained fits. See `CONTINUATION_0.418.0.md`.
- The existing supplementary precision-weight association moments and
  correlation projection safeguards are retained, not counted as additional
  distinct upstream algorithms.
- Next substantive gap: upstream's distance-based nongrid AR(1) working
  correlation; then additional link functions and general-family SCAD GEE.
  Custom dispersion, exposure and weighted QIC/score tests remain pending.

## Completed in v0.417.0

- Stationary working correlation for Gamma, inverse Gaussian, fixed-alpha NB2
  and compound-Poisson Tweedie log-link GEE. Grid and integer-time-distance
  modes, all three covariance choices, prediction, unweighted QIC and score
  tests, and constrained fits. See `CONTINUATION_0.417.0.md`.
- Extends the existing supplementary precision-weight and positive-definite
  projection conventions, not additional distinct upstream algorithms.
- Next: unstructured working correlation for these four families, then remaining
  links, non-grid AR(1), general-family SCAD GEE, custom dispersion and exposure.

## Completed in v0.416.0

- Nested working correlation for Gamma, inverse Gaussian, fixed-alpha NB2 and
  compound-Poisson Tweedie log-link GEE. All seven standard families now
  support independence, exchangeable, grid AR(1) and nested correlation.
  Shared working moments, all three covariance choices, unweighted QIC and
  score tests, prediction and constrained fits. See `CONTINUATION_0.416.0.md`.
- Extends the existing supplementary precision-weight convention without
  counting it as a distinct upstream algorithm. Local-to-parent labels and
  the positive independent-variance floor retain the existing nested solver
  safeguards.
- Next: extend stationary and unstructured working correlations to these
  four families, then implement remaining links and general-family SCAD GEE.
  Non-grid AR(1), weighted QIC/score tests, custom dispersion and exposure
  remain pending.

## Completed in v0.415.0

- Grid AR(1) working correlation for Gamma, inverse Gaussian, fixed-alpha NB2
  and compound-Poisson Tweedie log-link GEE. Shared family calculations, all
  three covariance types, unweighted score tests and QIC, and constrained
  fits. All seven standard families now support grid AR(1). See
  `CONTINUATION_0.415.0.md`.
- Extended the existing precision-weight AR(1) convention, not a distinct
  upstream algorithm. Non-grid distance-based AR(1) remains untranslated.
- Next: extend nested, stationary and unstructured working correlation to
  the four additional families, then address remaining links and general-family
  SCAD GEE. Weighted QIC/score tests, custom dispersion and exposure remain pending.

## Completed in v0.414.0

- Fixed-alpha negative-binomial (NB2) and compound-Poisson Tweedie log-link GEE
  for independence and exchangeable working correlations. Unit NB2 dispersion
  and estimated Tweedie Pearson dispersion; robust, naive, bias-reduced
  covariance; prediction, unweighted score tests, constraints and QIC.
  See `CONTINUATION_0.414.0.md`.
- All seven standard GLM families now have basic GEE coverage. Extended the
  existing precision/right-weight conventions without counting them as new
  upstream algorithms.
- Next substantive gaps: generalize the existing AR(1), nested, stationary
  and unstructured working correlations to the four additional families;
  then support remaining family links and general-family SCAD GEE. Weighted
  QIC and score tests, additional Tweedie variance powers, exposure and
  custom dispersion/association degrees of freedom remain pending.

## Completed in v0.413.0

- Gamma and inverse Gaussian log-link ordinary GEE with independence and
  exchangeable association, Pearson dispersion, model-based and robust
  covariance, Mancl–DeRouen bias correction, prediction, QIC, unweighted score
  testing, and linear equality constraints. See `CONTINUATION_0.413.0.md`.
- Extended the previously documented precision-weight and right-weight
  conventions to the new families. This integration is not a new independent
  upstream algorithm; weighted association does not replicate the problematic
  upstream row-weighted Exchangeable update.
- Next substantive gaps: fixed-alpha negative binomial and Tweedie log-link
  GEE, then remaining supported links and structured working correlations
  (AR(1), stationary, nested, unstructured), and general-family SCAD GEE.
  Weighted QIC and score tests, exposure and custom dispersion/association
  degrees of freedom remain pending.

## Completed in v0.412.0

- Upstream robust covariance `scaling_factor` for all seven ordinary GLM
  families and generalized constrained fits. Panel and group-sum HAC plus
  scaling factors for selected-model refits are a convenience extension,
  using previously translated numerical methods. See `CONTINUATION_0.412.0.md`.
- Next substantive algorithm gap: ordinary GEE additional families and links.
  `src/gee.f90` restricts its existing ordinary family implementations to
  Gaussian-identity, binomial-logit and Poisson-log. The installed upstream
  0.14.6 GEE fits Gamma, inverse Gaussian, fixed-alpha negative binomial and
  Tweedie. Prioritize these algorithms, starting with Gamma/inverse Gaussian
  log links and independence/exchangeable working correlation; audit broader
  links and covariance structures separately. Legacy canonical constrained
  inference integration remains a lower priority.

## Completed in v0.411.0

- Panel HAC and group-sum HAC (Driscoll–Kraay) for all seven ordinary
  GLM families and translated links, including generalized constrained fits.
  The shared score kernels use observed information, square-root frequency
  weighting, Bartlett/uniform kernels, none/HAC/cluster corrections and
  upstream independent reference df conventions. See `CONTINUATION_0.411.0.md`.
- Remaining: robust panel covariance integration into selected-model refits;
  additional upstream GLM covariance/inference options, including covariance
  scaling factors and legacy canonical constrained inference. Continue to
  prioritize actual upstream numerical gaps over convenience extensions.

## Completed in v0.410.0

- Generalized constrained prediction statistics and aggregation, using
  the existing mean, linear predictor and unscaled variance algorithms
  in the free parameter space; supports fully fixed models and Student-t
  reference inference. The specialized legacy prediction interface is unchanged.
  This completes the constrained-result integration of existing algorithms,
  not additional distinct algorithm coverage. See `CONTINUATION_0.410.0.md`.
- Next: remaining upstream GLM covariance variants (panel HAC and
  group-sum/Driscoll–Kraay HAC), followed by legacy canonical constrained
  Student-t support. Prioritize actual upstream numerical gaps.

## Completed in v0.409.0

- Student-t selected-model refit inference for all seven GLM families:
  coefficient tests, intervals, predictions, linear contrasts and term tests,
  with independent cluster df and sandwich scaling corrections. This completes
  the selected-refit convenience interface of v0.400.0, without adding distinct
  upstream algorithm coverage. See `CONTINUATION_0.409.0.md`.
- Remaining: generalized constrained prediction aggregation, Student-t for
  the legacy canonical constrained API, and additional upstream GLM covariance
  options. Prioritize untranslated upstream algorithms over convenience extensions.

## Completed in v0.408.0

- `wald_test_terms` for ordinary and generalized constrained GLMs: explicit
  term labels, singleton skipping, substring combinations, named additional
  restrictions and reference-distribution inheritance. Nonzero extra targets
  are a convenience extension. See `CONTINUATION_0.408.0.md`.
- Remaining: Student-t selected-model refits and generalized constrained
  prediction aggregation. Formula parsing remains outside the numeric scope.

## Completed in v0.407.0

- Ordinary and generalized constrained GLM linear-contrast `t_test`,
  `wald_test` and `f_test` methods; normal/Student-t contrast inference,
  nonzero targets, individual confidence intervals, joint chi-square/F
  inference, fractional and cluster-adjusted reference df, and consistent
  redundant restrictions. Constrained covariance is evaluated in the free
  coordinates. See `CONTINUATION_0.407.0.md`.
- Remaining: automatic `wald_test_terms` construction for explicit groups of
  regressors, Student-t selected-model refits, and generalized constrained
  prediction aggregation. Formula parsing remains outside the numeric scope.

## Completed in v0.406.0

- Student-t Wald coefficient p-values and confidence intervals across all
  ordinary and generalized constrained GLM families and translated links.
  `use_t` and cluster `df_correction` are independent of sandwich scaling.
  Prediction inference matches upstream reference-distribution conventions;
  using the fitted coefficient reference distribution for all predictions
  is an explicit convenience option. See `CONTINUATION_0.406.0.md`.
- Remaining: Student-t inference for regularized selected-model refits and
  the legacy canonical constrained API, generalized constrained-result
  prediction aggregation, joint linear Wald tests with F inference and
  individual future-outcome prediction intervals.

## Completed in v0.405.0

- Ordinary GLM prediction inference and aggregation across all seven families
  and translated links: conditional mean, linear predictor and unscaled family
  variance, analytic delta-method Jacobians, robust covariance propagation,
  sorted inverse-link endpoints, and unnormalized aggregation weights.
  Linear-predictor averaging is a supplementary convenience because upstream
  ignores its averaging keywords. See `CONTINUATION_0.405.0.md`.
- Remaining: small-sample Student-t inference, cluster-adjusted inference,
  and generalized constrained-result prediction aggregation. Individual
  future-outcome prediction intervals are not provided by this release.

## Completed in v0.404.0

- Nonrobust original-coordinate separate-score statistics and normal tails,
  and `score_test` methods for ordinary and generalized constrained GLMs,
  covering all translated families/links, fitted scale and observation
  weights, and expected/observed information. Existing joint nonrobust and
  HC0 tests are retained. Fully fixed and restriction-plus-added-regressor
  methods are convenience extensions, not separate upstream algorithms.
  See `CONTINUATION_0.404.0.md`.
- Remaining: ordinary prediction inference and prediction aggregation;
  small-sample Student-t inference. Upstream tuple-form extra score/Hessian
  inputs are not yet exposed. The baseline does not implement robust
  separate scores or cluster/HAC score covariance.

## Completed in v0.403.0

- Generalized constrained-result influence diagnostics in null-space
  coordinates, with full-coordinate deletion estimates, leverage, Cook's
  distance, residual standardization and DFBETAS. The reduced GLM diagnostics
  reuse upstream influence algorithms; constrained-result integration,
  fixed-predictor conventions and fitted-offset standardization are convenience
  extensions, not distinct upstream coverage. See `CONTINUATION_0.403.0.md`.
- Remaining: additional score-test variants and fitted-result score methods,
  prediction aggregation, and small-sample Student-t inference.

## Completed in v0.402.0

- Generalized constrained-result prediction, linear/conditional-mean normal
  inference, delta and endpoint intervals, and marginal effects across all
  seven families and links. Covariance is propagated in the free coordinates.
  Offset-aware marginal effects and fully fixed prediction extend existing
  supplementary capabilities, not separate upstream algorithms.
  See `CONTINUATION_0.402.0.md`.
- Remaining: constrained-result influence diagnostics, additional score-test
  variants and fitted-result score methods, prediction aggregation, and
  small-sample Student-t inference.

## Completed in v0.401.0

- Fully fixed general-family constrained models: evaluate the predictor with
  zero free coefficients, count all effective observations as residual df,
  return zero coefficient covariance and undefined individual Wald tests,
  and support joint score and likelihood comparisons. This is completion of
  a boundary case of the existing translated algorithm, not separate upstream
  coverage (statsmodels 0.14.6 rejects the empty reduced design).
  See `CONTINUATION_0.401.0.md`.
- Remaining: constrained-result prediction, marginal effects and influence
  methods; fitted-result and additional score-test variants; small-sample
  Student-t inference.

## Completed in v0.400.0

- Selected-model refit dispersion and sandwich covariance across the seven
  GLM families and all existing links. Fixed, Pearson and deviance scale,
  HC0–HC3, Bartlett/uniform HAC and one-/two-way clustering operate on the
  retained design, with covariance embedded in the original coordinates.
  Uses translated ordinary reduced-model inference; the combined convenience
  interface is not a new upstream statistical algorithm. Existing defaults
  and penalized objective are preserved. See `CONTINUATION_0.400.0.md`.
- Remaining: fully fixed general-family constrained models, constrained-result
  methods, additional score-test variants and small-sample t inference.

## Completed in v0.399.0

- Ordinary binomial, Poisson and fixed-alpha NB2 fixed/Pearson/deviance
  dispersion options for all translated links, both weight types, grouped
  trial counts and fractional effective residual df. General constrained
  fits forward dispersion choices, and robust covariance remains invariant
  to common scale. The grouped-binomial Pearson scale numerator and each
  family's working likelihood follow the upstream 0.14.6 conventions.
  See `CONTINUATION_0.399.0.md`.
- Remaining: dispersion options and robust covariance for selected-model
  refits, fully fixed general constrained models, constrained-result
  methods, and additional score-test variants.

## Completed in v0.398.0

- Scale-estimating Gaussian GLM ridge for identity, log and inverse links,
  with both weight types, rank-aware fractional effective residual df,
  offsets, log exposure, scalar or vector ridge penalties and local
  stationarity diagnostics. An explicit opt-in solves the Pearson-scaled
  score equation used by statsmodels 0.14.6 with a consistent line-search
  objective, rather than reproducing its mismatched BFGS objective and
  gradient. The actual upstream likelihood is reported at the final scale.
  See `CONTINUATION_0.398.0.md` for the precise numerical distinction.
- Remaining: fixed and estimated-scale options for ordinary Poisson,
  binomial and NB2 GLMs, dispersion options for selected-model refits,
  robust selected-model covariance, fully fixed general constrained models,
  and additional score-test variants.

## Completed in v0.397.0

- Ordinary Gamma and inverse Gaussian GLM fixed-scale and deviance-scale
  estimation for every translated link, including the legacy log wrappers;
  explicit Pearson/deviance selection for Gaussian (identical statistics).
  General constrained Gaussian, Gamma, inverse Gaussian and Tweedie fits
  forward fixed-scale and estimated-scale choices to the free-parameter fit
  and optional unrestricted comparison. See `CONTINUATION_0.397.0.md`.
- Remaining: scale-estimating Gaussian ridge, scale options for ordinary
  Poisson/binomial/NB2 fits and deviance-scale selected-model refits,
  robust selected-model covariance, fully fixed general-family models,
  additional score-test variants and constrained-result methods.

## Completed in v0.396.0

- General linear equality-constrained ordinary GLMs across all translated
  family/link combinations, with nonzero restrictions, rank-revealing
  null-space transformation, weighted estimation, grouped trials, expected
  or robust coefficient covariance reconstruction, free-parameter df and
  likelihood comparisons. The original canonical API is unchanged. See
  `CONTINUATION_0.396.0.md`.
- Remaining: fully fixed general-family models (the legacy canonical API
  already supports them), fitted-result score-test and prediction methods
  for the new result type, general constrained influence diagnostics,
  separate-score hypotheses, robust selected-model covariance, and remaining
  scale-estimation conventions.

## Completed in v0.395.0

- Joint general GLM score tests for added predictors, with expected or observed
  information, frequency/analytic weights, grouped binomial trials, and
  centered statsmodels-compatible or uncentered HC0. All translated ordinary
  families and links supported. The lower-level API accepts a supplied
  restricted predictor and nuisance null-space design; nonzero restrictions
  were directly checked against upstream. Rank-revealing projection handles
  redundant added columns. See `CONTINUATION_0.395.0.md`.
- Remaining: automatic general linear-constrained fit/result reconstruction
  and inference for noncanonical/power-family GLMs (the existing canonical
  wrapper is unchanged); separate-score hypotheses, fitted-result score-test
  methods, additional dispersion conventions and robust selected-model covariance.

## Completed in v0.394.0

- Generalized ordinary GLM influence diagnostics: all translated family/link
  combinations, weighted expected/observed curvature and Pearson residuals,
  grouped binomial trials, effective residual df, fitted-result methods, and
  optional robust covariance for standardization. Negative observed curvature,
  rank-deficient designs and undefined prediction standard errors are rejected.
  Zero-frequency observed curvature uses its continuous-weight limit. See
  `CONTINUATION_0.394.0.md`.
- Remaining GLM gaps: deviance-based dispersion options for other families,
  scale-estimating Gaussian ridge, robust selected-model covariance,
  general GLM score tests and linear constraints for noncanonical/power-family
  fits, and pseudoinverse influence for rank-deficient designs. Exact weighted
  row deletion is distinct from upstream one-step GLMInfluence.

## Completed in v0.393.0

- Weighted upstream `GLM.estimate_tweedie_power`, retaining integer df
  compatibility while supporting real effective df; log-domain residual
  moments with the combined frequency/variance weight score convention.
- Tweedie `GLM.fit(scale='dev')` for all translated ordinary links, including
  weighted covariance, fitted variance and likelihood diagnostics; Pearson
  remains the default. Weighted and wider-range alternating power estimation
  extends the existing Fortran convenience wrapper, not a distinct upstream
  algorithm. See `CONTINUATION_0.393.0.md`.
- Remaining gaps: general GLM influence for noncanonical and power-family
  fits, scale-estimating Gaussian ridge, deviance dispersion options for
  other GLM families and robust selected-model covariance.

## Completed in v0.392.0

- Tweedie `eql=True` and exact Poisson/Gamma endpoint likelihoods,
  frequency/analytic weights, positive-mean ordinary and regularized GLMs
  for `0 <= var_power <= 4`, ordinary fixed dispersion and selected-model
  fixed-scale refits. Interior EQL requires positive active responses.
  See `CONTINUATION_0.392.0.md`.
- Remaining Tweedie gaps: unrestricted variance-power/domain support,
  deviance-based dispersion, weighted variance-power estimation and
  generalized influence support. Normalized likelihoods outside [1,2]
  are also absent upstream 0.14.6. Do not count those as untranslated
  upstream density algorithms. Scale-estimating Gaussian ridge and robust
  selected-model covariance remain separate gaps.

## Completed in v0.391.0

- Exact compound-Poisson Tweedie family `loglike_obs` for `1 < var_power < 2`,
  weighted aggregate log likelihood, and likelihood-based AIC/BIC for
  ordinary and selected-model refitted GLMs. Centered log-domain Wright
  series with adaptive tail bounds and explicit numerical/work limits.
  See `CONTINUATION_0.391.0.md`.
- Next: extended quasi-likelihood (`eql=True`), additional Tweedie variance
  powers (including exact Poisson and Gamma endpoints), fixed-scale ordinary
  Tweedie GLM fitting and upstream dispersion conventions. Robust
  selected-model covariance and scale-estimating ridge remain gaps.

## Completed in v0.390.0

- Compound-Poisson Tweedie GLM Lasso, fixed-scale ridge and elastic net
  for log, named non-log and general power links. Weighted estimation,
  KKT diagnostics, fixed-scale selected-model refit covariance and marginal
  effects are available. See `CONTINUATION_0.390.0.md`.
- Next: exact compound-Poisson Tweedie likelihood normalization (Wright
  Bessel series), then extended quasi-likelihood, additional variance-power
  ranges and scale conventions. Robust selected-model covariance remains a gap.

## Completed in v0.389.0

- Gaussian GLM fixed-scale Lasso, ridge and elastic net with identity, log
  and signed inverse links, frequency and variance weights, KKT diagnostics,
  predictions and selected-model refits with estimated or fixed dispersion.
  See `CONTINUATION_0.389.0.md`. The default scale-estimating upstream
  Gaussian ridge path and robust selected-model covariance remain gaps.
- Next: non-log Tweedie regularization, then exact compound-Poisson Tweedie
  likelihood normalization and further variance-power and scale conventions.

## Completed in v0.388.0

- Ordinary compound-Poisson Tweedie GLMs (`1 < var_power < 2`) now support
  named and general positive/negative power links, weighted positive-domain
  Fisher scoring, stable deviance, Pearson dispersion, predictions, robust
  covariance and marginal effects. See `CONTINUATION_0.388.0.md`.
- Next: weighted Gaussian regularization and selected-model refits, then
  non-log Tweedie regularization. Exact Tweedie density normalization
  (the installed upstream 0.14.6 uses the Wright Bessel function for
  `1 < var_power < 2` when available), EQL, additional variance-power domains
  and fixed-scale Tweedie inference remain gaps. Observation-weighted margin
  aggregation remains a proposed extension, not an upstream translation.

## Completed in v0.387.0

- Gaussian GLM identity, log and inverse links, weighted Fisher scoring,
  estimated/fixed dispersion, log-link exposure, signed inverse predictors,
  likelihood diagnostics, robust covariance and marginal effects. See
  `CONTINUATION_0.387.0.md`.
- Next: general Tweedie power links, then weighted Gaussian regularization.
  Robust selected-model covariance and dictionary-style marginal-effect
  evaluation overrides remain gaps.

## Completed in v0.386.0

- All eight translated binomial links and all five fixed-alpha NB2 GLM link
  classes support `get_margeff`, including four transformations, dummy and
  count changes, five evaluation modes, and analytical delta-method inference.
  The new standalone links include general positive/negative power exponents.
  Fixed offsets are supported as an extension, not credited as upstream;
  observation-weighted aggregation remains deferred. See `CONTINUATION_0.386.0.md`.
- Next: Gaussian GLM log and inverse links (with identity as baseline), then
  general Tweedie power links; audit their weighted estimation and dispersion.
  Dictionary-style evaluation overrides and robust regularized refit covariance
  remain gaps.

## Completed in v0.385.0

- Weighted fixed-alpha NB2 GLM elastic net for log, identity, complementary
  log-log, canonical and general power links. Scalar and coefficient-specific
  penalties, KKT checks, predictions and model-based selected-model refits.
  See `CONTINUATION_0.385.0.md`.
- Next: complete noncanonical binomial and NB2 GLM marginal effects and their
  delta-method covariance, for unweighted models as upstream supports. Weighted
  marginal effects remain an extension; robust regularized refit covariance
  and the separately configurable NB2 canonical link alpha remain gaps.

## Completed in v0.384.0

- Fixed-alpha NB2 GLM identity, complementary log-log, canonical and power
  links; weighted IRLS with domain-preserving backtracking, model-based and
  observed-information robust covariance, and predictions. All five link
  classes listed for the NegativeBinomial family in statsmodels 0.14.6 are
  represented, subject to numerical bounds and the shared canonical alpha.
  See `CONTINUATION_0.384.0.md`.
- Next: weighted NB2 GLM elastic-net fitting and selected-model refits.
  Non-log NB2 marginal effects remain a translation gap; weighted marginal
  effect aggregation remains a proposed extension.

## Completed in v0.383.0

- Fixed-alpha log-linked NB2 GLM fractional and zero frequency weights,
  noninteger responses, effective df, supplied starts, weighted residuals
  and HC0–HC3, HAC and one-/two-way clustered covariance using observed
  information. The old positive-integer weighting support has been extended,
  rather than counted as entirely new. See `CONTINUATION_0.383.0.md`.
- Next: remaining negative-binomial family links and elastic-net fitting.
  Weighted marginal-effect aggregation remains a proposed extension.

## Completed in v0.382.0

- `GLM.fit_regularized` for weighted binomial identity, log and log-complement
  links, including scalar/vector L1/L2 penalties, grouped trials, offsets,
  feasible starts, selected-model refits and expected-information covariance.
  All eight binomial-family links listed in statsmodels 0.14.6 now support
  ordinary and regularized fitting, subject to the documented domain limits.
- Next: weighted fixed-alpha negative-binomial GLMs. Non-logit/probit
  binomial marginal effects and robust covariance for regularized refits
  also remain gaps. Weighted marginal-effect aggregation is an extension.

## Completed in v0.381.0

- Weighted binomial identity, log and log-complement GLMs with interior
  probability constraints, automatic/supplied starts, predictions, expected
  information and observed-information robust covariance. The eight links
  listed in the installed statsmodels 0.14.6 binomial family now support
  ordinary fitting, subject to numerical and domain limitations.
- Next: regularization for these three links, then weighted fixed-alpha
  negative-binomial GLMs. Marginal effects beyond binomial logit/probit
  remain an upstream gap; weighted marginal effects remain an extension.

## Completed in v0.380.0

- `GLM.fit_regularized` for weighted Poisson identity and square-root links,
  positive-domain fitting, scalar and vector penalties, selected-model refits
  and Fisher-information covariance. This completes the three Poisson links
  listed in statsmodels 0.14.6 for ordinary and regularized GLM fitting, subject
  to the solver/domain limits in `CONTINUATION_0.380.0.md`.
- Next: probability-domain-constrained binomial links (identity, log,
  log-complement), then regularization for those links and remaining weighted
  fixed-alpha negative-binomial GLM gaps.

## Completed in v0.379.0

- `GLM` with Poisson identity and square-root links, weighted positive-domain
  IRLS, supplied/automatic feasible starts, predictions, nonrobust and robust
  covariance, and ordinary marginal effects. Together with the log link, these
  cover the three links listed by the installed statsmodels 0.14.6 Poisson family.
  See `CONTINUATION_0.379.0.md` for domain, initialization and inference limits.
- Next: Lasso/ridge/elastic-net fits for the Poisson identity and square-root
  links, then remaining probability-domain-constrained binomial links and
  weighted fixed-alpha negative-binomial GLMs.

## Completed in v0.378.0

- `GLM.fit_regularized` for weighted binomial probit, complementary log-log,
  log-log and cauchit links, with grouped trials, coefficient-specific L1/L2
  penalties, selected-model refits and model-based covariance. See
  `CONTINUATION_0.378.0.md` for solver and numerical-domain limitations.
- Next: remaining binomial links (log, log-complement, identity), Poisson
  identity/square-root links, and weighted fixed-alpha negative-binomial GLMs.

## Completed in v0.377.0

- Weighted binomial GLMs with probit, complementary log-log, log-log and
  cauchit links, offsets, grouped trials, predictions, nonrobust and robust
  covariance. Existing logit API retained; probit margins dispatch correctly.
  See `CONTINUATION_0.377.0.md` for numerical limitations and inference details.
- Next: regularized fits for the new links, probability-domain-constrained
  binomial links, additional Poisson links and weighted negative-binomial GLMs.

## Completed in v0.376.0

- `GLM.fit_regularized` for weighted binomial-logit and Poisson-log, including
  all five existing response representations, scalar/vector penalties, L1,
  ridge, elastic net, KKT diagnostics and selected-model refits. See
  `CONTINUATION_0.376.0.md` for the documented solver/API differences.
- Next: additional binomial and Poisson links and other-family weights,
  including fixed-alpha negative-binomial GLMs.

## Completed in v0.375.0

- `GLMResults` score-based robust covariance for binomial-logit and
  Poisson-log, with HC0–HC3, Bartlett/uniform HAC, and one-/two-way clustering.
  All five supported response representations, grouped trials, exposure,
  frequency and variance weights are supported. See `CONTINUATION_0.375.0.md`.
- Next: canonical GLM weighted elastic-net regularization and selected-model
  refits, followed by additional binomial/Poisson links and GLM families.

## Completed in v0.374.0

- `GLM` with binomial-logit and Poisson-log links: frequency and variance
  weights, grouped binomial two-column responses and proportions, Poisson
  exposure and variance-weighted rates, weighted model-based inference,
  residuals and likelihood diagnostics. See `CONTINUATION_0.374.0.md`.
- Corrected classification: observation-weighted `GLMResults.get_margeff`
  aggregation is not supported in upstream 0.14.6 or the reviewed 0.15.1
  development documentation. It belongs in `PROPOSED_EXTENSIONS.md`, not
  the translation backlog. See https://www.statsmodels.org/dev/generated/statsmodels.genmod.generalized_linear_model.GLMResults.get_margeff.html .
- Next: additional binomial/Poisson links, weighted robust covariance and
  regularization for these families, and additional GLM family coverage.

## Completed in v0.373.0

- `GLM.fit_regularized` weighted fixed-scale likelihood/deviance, score and
  Fisher curvature for all eight supported Gamma, inverse Gaussian and
  Tweedie link combinations; L1/ridge/elastic-net, frequency and precision
  weights, weighted feasible starts, selected-model covariance, effective
  df and Pearson dispersion diagnostics. See `CONTINUATION_0.373.0.md`.
- Next GLM gaps: weighted marginal-effect aggregation, weights in other
  families, additional links and covariance methods, `l1_slsqp`, and exact
  Tweedie density normalization. Fixed-scale refit inference is the existing
  Fortran convention, not upstream's estimated-scale result wrapper.

## Completed in v0.372.0

- `GLMResults` observed-information score sandwich covariance for all supported
  Gamma, inverse Gaussian and Tweedie family/link combinations, with HC0–HC3
  (upstream aliases), Bartlett/uniform HAC, one- and two-way clusters,
  frequency/variance weights, zero-frequency limits and normal inference.
  See `CONTINUATION_0.372.0.md`.
- Next GLM gaps: weighted regularization, weighted marginal-effect aggregation,
  weights in other families, additional links and covariance methods.

## Completed in v0.371.0

- `GLM` frequency and variance weights for Gamma (all three links), inverse
  Gaussian (all four links) and log-link Tweedie, including weighted IRLS,
  Pearson dispersion, expected-information covariance, likelihood for Gamma
  and inverse Gaussian, AIC/BIC, and precision-adjusted prediction variance.
  Supports fractional frequencies and zero-frequency rows. See
  `CONTINUATION_0.371.0.md`.
- Remaining GLM gaps: robust covariance for power families, weighted
  regularization and margins, frequency/variance weights for other families,
  additional family/link combinations, and `l1_slsqp`.

## Completed in v0.370.0

- `GLM.fit_regularized` for Gamma inverse/identity and inverse Gaussian
  inverse-squared/inverse/identity links, preserving log-link support.
  Fixed dispersion, scalar/vector L1 and ridge penalties, feasible starts,
  positive-domain optimization, KKT diagnostics, selected-model refits,
  prediction and margins. See `CONTINUATION_0.370.0.md`.
- Remaining GLM gaps include frequency and variance weights, broader
  family/link combinations, robust covariance and the newer `l1_slsqp`
  alternative solver.

## Completed in v0.369.0

- Gamma: inverse and identity links, in addition to the existing log link.
  Inverse Gaussian: inverse squared, inverse and identity links, in addition
  to log. `glm_gamma` and `glm_inverse_gaussian` provide the canonical default
  links, scaled positive-domain IRLS, expected-information inference, and
  link-aware prediction and marginal effects. See `CONTINUATION_0.369.0.md`.
- At v0.369.0 regularized fitting was still log-link only; this gap was
  filled for Gamma and inverse Gaussian in v0.370.0.

## Completed in v0.368.0

- `MultivariateLSResults.mv_test`: explicit numeric affine restrictions and
  default per-column hypotheses, optional intercept exclusion, all four MANOVA
  statistics and F approximations from saved fit statistics. See
  `CONTINUATION_0.368.0.md`.

## Completed in v0.367.0

- `TreatmentEffect` with a Probit selection model: MLE, all five estimators
  and all three target populations, observed-information joint HC0 inference,
  clipping, and diagnostics. See `CONTINUATION_0.367.0.md`.

## Completed in v0.366.0

- `TreatmentEffect.overlap_summary` and `balance_table` (dev PR #10235):
  raw-score distribution and clipping counts by group, fixed-scale SMDs,
  normalized weighted means for ATE/ATT/ATU, and standalone or fitted-result
  interfaces. See `CONTINUATION_0.366.0.md`.

## Completed in v0.365.0

- `TreatmentEffect.aipw` and `aipw_wls` now support treated and untreated
  target populations, in point estimates and joint GMM inference. Optional
  `ps_bounds` clipping applied consistently to all propensity-dependent
  methods, with raw selection likelihood retained for inference. Fortran
  preserves the unclipped default for backward compatibility.
- Sources: https://github.com/statsmodels/statsmodels/pull/10233 and
  https://www.statsmodels.org/devel/release/index.html .

## Completed in v0.361.0

- `statsmodels.stats.correlation_tools.cov_nearest(min_diag=...)`: variance
  floor, both correlation projection methods, count of raised variances,
  and exact restored output diagonal.
- `statsmodels.multivariate.multivariate_ols.MultivariateLS`: standalone
  full-rank regression, cross-response covariance, t/normal inference,
  prediction, confidence intervals, residual distances, leverage and flattened
  coefficient t/F/Wald tests. Separate MANOVA hypothesis testing already exists;
  a reusable fitted-result `mv_test` and expanded prediction inference are gaps.

## Historical partial translations identified in v0.361.0 (completed in v0.362–0.365)

1. **TreatmentEffect joint GMM inference (high).** `src/treatment_effects.f90`
   estimates IPW, RA, AIPW, AIPW-WLS and IPW-RA point estimates, but explicitly
   omits standard errors. Implement stacked moment equations, Jacobian and HC0
   sandwich covariance accounting for estimated selection and outcome models.
   The existing AIPW/AIPW-WLS methods also reject control/treated targets;
   newer upstream AIPW supports them. Compare each method with the Python
   TreatmentEffect API; do not infer parity solely from method names.
   Sources: https://www.statsmodels.org/dev/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.html
   and https://www.statsmodels.org/dev/generated/statsmodels.treatment.treatment_effects.TreatmentEffect.aipw.html .
2. **General GLM marginal effects (high).** `src/glm.f90` already handles
   binomial-logit and Poisson-log; `src/glm_negative_binomial.f90` handles fixed
   NB2 dispersion. `src/glm_power.f90` has Gamma, inverse Gaussian and Tweedie
   log-link fits but no `get_margeff` method. Reuse the count-mean log-link
   differentiation machinery and audit inference for these families. Other
   links and family coverage require a separate comparison. Upstream docs:
   https://www.statsmodels.org/stable/generated/statsmodels.genmod.generalized_linear_model.GLMResults.get_margeff.html .
3. Two-sided exact binomial-test inversion (previously identified).

## Completed in v0.359.0

- `statsmodels.stats.multicollinearity.vif`, `vif_ridge`, `collinear_index`:
  one correlation eigendecomposition for all ridge penalties, rank-deficient
  and constant-column handling, moment inputs, and sequential uncentered
  column selection. See continuation notes for numerical differences and
  Fortran indexing/status conventions.

## Completed in v0.358.0

- `statsmodels.stats.proportion.confint_proportions_paired`: Newcombe method 10
  (corrected phi) and Wald method 1; integer, int64 and real tables; stable
  normalized counts and near-concordance calculations.
- `statsmodels.tsa.filters.hp_filter.hpfilter` with `one_sided=True`:
  exact diffuse Kalman initialization, causal endpoint estimates, and linear
  time with constant state storage. The ordinary two-sided path is unchanged.

## Completed in v0.357.0

- `statsmodels.sandbox.stats.multicomp.MultiComparison.dunnett_t3` (added in
  upstream 0.15.1): Welch t pair comparisons, unrounded degrees of freedom,
  common-denominator studentized maximum-modulus CDF/SF and quantile inversion,
  simultaneous intervals and undefined-pair handling. Plotting omitted.

## Completed in v0.345.0

- `statsmodels.stats.oneway.confint_noncentrality`, `confint_effectsize_oneway`,
  `convert_effectsize_fsqu`, `f2_to_wellek`, `fstat_to_wellek`, `wellek_to_f2`,
  and `simulate_power_equivalence_oneway`.

## Completed in v0.346.0

- `statsmodels.stats.rates.nonequivalence_poisson_2indep` (ratio and difference).
- `statsmodels.stats.proportion.samplesize_confint_proportion` (normal method).
- `statsmodels.stats.gof.chisquare_effectsize` (with optional bias correction).
- `statsmodels.stats.weightstats.ztest`, `zconfint`, `ztost` (including real-valued
  `ddof`, pooled/unequal variance where upstream supports it, and columnwise inputs).

These close the four targeted follow-up items from v0.345.0; see the continuation
notes for Fortran interface differences and numerical limitations.

## Completed in v0.347.0

- `statsmodels.tsa.vector_ar.local_proj.LocalProjections` (stable 0.15.0):
  common-sample estimation, multiple shocks, lagged/exogenous controls, all trend
  settings, uncorrected HAC standard errors, pointwise intervals and cumulative
  effects. Numerical translation; plotting and named dataframe interfaces omitted.

## Completed in v0.348.0

- `statsmodels.stats.sandwich_covariance.cov_cluster` with `crv_type="cluster-crv3"`
  and `"cluster-jk"`; OLS/WLS fitting and inference with optional finite-cluster
  correction and G-1 inference degrees of freedom. Two-way CRV3 is rejected,
  as upstream. Existing CRV1-only paths are unchanged.

## Completed in v0.354.0

- `statsmodels.discrete.truncated_model.HurdleCountModel.fit_regularized`: core
  L1 likelihood for Poisson/NB1/NB2 component combinations, scalar and per-parameter
  penalties, KKT checks, reduced observed information, predictions. Positive
  interior dispersion and full-rank existing designs required; high-dimensional
  rank-deficient problems, alternate upstream trim modes and selection-adjusted
  inference remain untranslated.

## Completed in v0.353.0

- `statsmodels.robust.resistant_linear_model.RLMDetSMM`: deterministic S
  initialization or supplied start, efficiency-tuned Tukey M refinement,
  fixed-scale and adaptive-scale branches, H1 covariance. Custom norms and
  H2/H3 are omitted for this estimator.

## Completed in v0.352.0

- `statsmodels.robust.resistant_linear_model.RLMDetS`: deterministic S regression,
  selected start columns, response-inclusive and extra starts, accurately
  solved robust scale, and H1 covariance. Custom norms and H2/H3 remain omitted.

## Completed in v0.351.0

- `statsmodels.robust.covariance.CovDetMM`: DetS initialization, numerical
  normal location-efficiency tuning and fixed-scale MM estimation. Tukey
  biweight and custom cutoff supported; custom norm callbacks are omitted.

## Completed in v0.350.0

- `statsmodels.robust.covariance.CovDetS`: deterministic S covariance with Tukey
  biweight, breakdown-point calibration and accurate scale root solving.
  Custom callbacks remain untranslated.

## Completed in v0.349.0

- `statsmodels.robust.covariance.CovDetMCD`: deterministic starts, C-step
  estimation, log-determinant selection, consistency correction, and reweighting.
  See continuation notes for numerical and interface differences; custom
  standardization callbacks are not translated.

## Completed in v0.355.0

- One-sided alternatives for `proportion_confint` and `confint_poisson`,
  including exact one-sided binomial-test inversion and stable beta-tail
  quantiles. Two-sided `binom_test` inversion was subsequently implemented in v0.364.0.

## Completed in v0.356.0

- `statsmodels.stats.inter_rater.krippendorff_alpha`: nominal, ordinal, interval
  and ratio measurement levels, missing ratings, exclusion of singleton subjects,
  degenerate NaN results, and exact linear-memory algorithms. The development
  documentation consulted labels the addition 0.16.0 / 0.15.1.

## Audit of later upstream releases

Sources: [stable 0.15.0 release notes](https://www.statsmodels.org/stable/release/)
and [development 0.16.0 release notes](https://www.statsmodels.org/devel/release/index.html).
Entries below were checked against the v0.346.0 source tree. The 0.16 entries
are development targets, not a claim that 0.16 is the installed or stable version.
Presence of a related routine does not prove full parity.

### Confirmed gaps: priority numerical translations

| Upstream feature | Current Fortran status | Priority |
|---|---|---|
| 0.15 LocalProjections | Implemented in v0.347.0 | Completed |
| 0.15 CRV3 cluster-jackknife covariance for OLS/WLS | Implemented in v0.348.0 | Completed |
| 0.15 CovDetMCD | Core numerical algorithm implemented in v0.349.0 | Completed core |
| 0.15 CovDetS | Core numerical algorithm implemented in v0.350.0 | Completed core |
| 0.15 CovDetMM | Core numerical algorithm implemented in v0.351.0 | Completed core |
| 0.15 RLMDetS | Core numerical algorithm implemented in v0.352.0 | Completed core |
| 0.15 RLMDetSMM | Core numerical algorithm implemented in v0.353.0 | Completed core |
| 0.15 HurdleCountModel.fit_regularized | Core numerical algorithm implemented in v0.354.0 | Completed core |
| 0.15 one-sided proportion and Poisson intervals | Implemented in v0.355.0 | Completed |
| 0.15 cov_nearest min_diag option | Implemented in v0.361.0 | Completed |
| dev Krippendorff alpha (0.15.1/0.16) | Implemented in v0.356.0 | Completed |
| 0.15.1/dev Dunnett T3 unequal-variance comparisons | Implemented in v0.357.0 | Completed |
| dev 0.16 paired-proportion difference interval | Implemented in v0.358.0 | Completed |
| dev 0.16 one-sided HP filter | Implemented in v0.358.0 | Completed |
| dev 0.16 vectorized VIF, ridge VIF, collinearity indices | Implemented in v0.359.0 | Completed |
| dev 0.16 innovations for ARMA | General ARMA and feasible GLS implemented in v0.360.0 | Completed core |

### Already present or partially present: check before duplicating

- Stable 0.15 release highlights for Leybourne–McCabe, partial cross-correlation,
  Games–Howell, rank sample size, Hamilton filter, block jackknife, ordered trend
  tests, Diebold–Mariano, Pesaran–Timmermann and Grenander local FDR have existing
  named Fortran counterparts. They require behavioral audits rather than new
  duplicate modules. Unequal-variance z-tests were addressed in v0.346.0.
- MultivariateLS: core standalone regression and coefficient inference added
  in v0.361.0. Core numeric fitted-result multivariate hypothesis tests added
  in v0.368.0; formula term grouping and singular transformed-error handling
  remain untranslated.
- GLM L1: existing elastic-net and power-family regularization implementations
  cover the translated binomial, Poisson, positive-response and fixed-alpha
  NB2 GLM links as of v0.385.0; other family/link combinations and upstream
  L1 solver details remain to be audited.
- GLM marginal effects: core log-link Gamma, inverse Gaussian and Tweedie result
  methods and seven-link standalone evaluation implemented in v0.363.0.
  Gamma and inverse Gaussian non-log links were added in v0.369.0.
  Poisson non-log links were added in v0.379.0; remaining translated binomial
  and fixed-alpha NB2 links were added in v0.386.0. Gaussian links were added in
  v0.387.0 and compound-Poisson Tweedie power links in v0.388.0. Other
  family/link combinations and upstream dictionary-style evaluation overrides
  remain gaps.
- Dev 0.16 `compare_vuong` already exists in `nonnested.f90`; do not duplicate.
- Dev 0.16 treatment effect target groups: `teffects_fit` already accepts target
  groups. v0.362.0 implements joint GMM covariance and normal inference for
  the five existing estimators. v0.365.0 implements AIPW and AIPW-WLS target
  groups and optional propensity clipping. The newer `overlap_summary` and
  `balance_table` methods were added in v0.366.0. Probit selection
  and its joint GMM inference were added in v0.367.0.
- X-13 ARIMA requires an external program; wrapper integration remains a
  separate decision, rather than a missing self-contained numerical algorithm.

This audit is selective, not a comprehensive API-by-API comparison or a coverage
percentage. Two-sided exact binomial-test confidence-interval inversion was
completed in v0.364.0 (conservative interval hull). Treatment-effect target
groups and clipping were completed in v0.365.0. Overlap and balance diagnostics
were completed in v0.366.0. Probit selection and its joint GMM inference
were completed in v0.367.0. Numeric fitted-result multivariate hypotheses
were completed in v0.368.0. Gamma and inverse Gaussian non-log-link GLM
estimation and inference were completed in v0.369.0; the corresponding
regularized fits were added in v0.370.0. Frequency and variance weights for positive-response GLMs were added in
v0.371.0. Score-based robust covariance for positive-response GLMs was added in
v0.372.0. Weighted regularization was added in v0.373.0. Weighted canonical
binomial/Poisson GLMs were added in v0.374.0, robust covariance in v0.375.0,
and canonical weighted regularization in v0.376.0. Four additional binomial
links were added in v0.377.0 and their weighted regularization in v0.378.0.
Poisson identity and square-root links were added in v0.379.0 and their
weighted regularized fits in v0.380.0.
Binomial identity, log and log-complement ordinary fits were added in v0.381.0.
Their regularized fits were added in v0.382.0.
Weighted fixed-alpha NB2 log-link GLMs and robust covariance were extended in
v0.383.0, remaining NB2 link classes in v0.384.0, and their weighted elastic-net
fits in v0.385.0. Marginal effects for the remaining translated binomial and NB2
links were added in v0.386.0. Gaussian identity/log/inverse ordinary fits were
added in v0.387.0. General compound-Poisson Tweedie power links were added in
v0.388.0, Gaussian regularization in v0.389.0 and non-log Tweedie regularization
in v0.390.0. Exact Tweedie density normalization was added in v0.391.0.
Extended quasi-likelihood and additional Tweedie variance powers were added
in v0.392.0. Weighted Tweedie power estimation and deviance dispersion were
added in v0.393.0. Generalized ordinary GLM influence diagnostics were added
in v0.394.0. General joint GLM score tests were added in v0.395.0 and
general constrained estimation/covariance reconstruction in v0.396.0.
Continuous-family ordinary and constrained dispersion selection was added
in v0.397.0. The Pearson-scaled Gaussian ridge score was translated in
v0.398.0. Ordinary discrete-family dispersion selection was added in v0.399.0.
Selected-model dispersion and covariance were completed in v0.400.0.
Fully fixed general-family constrained models were added in v0.401.0.
Generalized constrained-result prediction and marginal effects were added
in v0.402.0. Constrained-result influence was added in v0.403.0.
Separate-score hypotheses and ordinary/generalized constrained fitted-result
score-test methods were added in v0.404.0.
Ordinary GLM prediction inference and aggregation were added in v0.405.0.
Student-t coefficient and prediction inference for ordinary and generalized
constrained GLMs was added in v0.406.0.
GLM Wald linear-contrast and joint F inference were added in v0.407.0.
Term-wise Wald tests for explicit coefficient groups were added in v0.408.0.
Selected-refit Student-t inference was completed in v0.409.0.
Generalized constrained prediction aggregation was completed in v0.410.0.
Panel HAC and group-sum HAC covariance for ordinary and generalized constrained GLMs were completed in v0.411.0.
Next: remaining upstream numerical and inference options; selected-model panel HAC integration is a convenience extension.
Keep [supplementary extensions](PROPOSED_EXTENSIONS.md) deferred until remaining
upstream numerical translations have been addressed.
