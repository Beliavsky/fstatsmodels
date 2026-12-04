# Historical development notes

- v0.420.0: Gaussian log/inverse and Bernoulli probit/cloglog GEE for independence and exchangeable correlation; optional starting coefficients, shared GLM link calculations, domain-preserving steps, weighted fits, three covariance choices, prediction, QIC, score tests and constrained fits. See `docs/CONTINUATION_0.420.0.md`.

- v0.419.0: nongrid AR(1) GEE for all seven families; distance-based pairwise WNLS association, corrected bracket search, actual-time tridiagonal precision with explicit upstream index-covariance compatibility, existing precision weights, covariance, QIC, score tests and constrained fits. See `docs/CONTINUATION_0.419.0.md`.

- v0.418.0: unstructured GEE for Gamma, inverse Gaussian, fixed-alpha NB2 and Tweedie log-link families; incomplete schedules, sparse-pair safeguards, existing precision weights and correlation projection, three covariance types, score tests, QIC and constrained fits. All 42 ordinary family–correlation combinations now supported at the translated links. See `docs/CONTINUATION_0.418.0.md`.

- v0.417.0: stationary GEE for Gamma, inverse Gaussian, fixed-alpha NB2 and Tweedie log-link families; grid and integer-time-distance modes, existing correlation projection and precision weights, three covariance types, score tests, QIC and constrained fits. See `docs/CONTINUATION_0.417.0.md`.

- v0.416.0: nested GEE for Gamma, inverse Gaussian, fixed-alpha NB2 and Tweedie log-link families; shared working moments, hierarchical precision, three covariance types, existing precision weights, score tests, QIC and constrained fits. See `docs/CONTINUATION_0.416.0.md`.

- v0.415.0: grid AR(1) GEE for Gamma, inverse Gaussian, fixed-alpha NB2 and Tweedie log-link families; shared working moments and initialization, all three covariance types, precision weights, score tests, QIC and constrained fits. See `docs/CONTINUATION_0.415.0.md`.

- v0.414.0: fixed-alpha NB2 and compound-Poisson Tweedie log-link GEE, completing basic independence/exchangeable GEE coverage of all seven GLM families; weighted fits, robust/naive/bias-reduced covariance, prediction, QIC, score testing and equality constraints. See `docs/CONTINUATION_0.414.0.md`.

- v0.413.0: Gamma and inverse Gaussian log-link GEE with independence/exchangeable association, Pearson scale, sandwich and bias-reduced covariance, prediction, QIC, score tests and linear constraints; extension of existing precision/right-weight conventions. See `docs/CONTINUATION_0.413.0.md`.

- v0.412.0: upstream GLM robust covariance scaling factors for ordinary and generalized constrained models; panel HAC/group-sum HAC and scaling integration for all selected-model refit interfaces (convenience extension). See `docs/CONTINUATION_0.412.0.md`.

- v0.411.0: panel HAC and group-sum (Driscoll–Kraay) covariance for ordinary and generalized constrained GLMs, with shared OLS score kernels, analytic/frequency weights, independent correction options and upstream reference degrees of freedom. See `docs/CONTINUATION_0.411.0.md`.

- v0.410.0: Generalized constrained GLM prediction statistics and aggregation in free coefficient coordinates, including variance predictions, fully fixed models and optional Student-t inference. Reuses the upstream prediction algorithm; no additional distinct algorithm coverage. See `docs/CONTINUATION_0.410.0.md`.
- v0.409.0: Student-t and cluster-adjusted inference for selected-model GLM refits, including inherited coefficient, contrast, term and prediction methods. Reuses existing inference algorithms; the combined interface is a convenience extension. See `docs/CONTINUATION_0.409.0.md`.

- v0.408.0: grouped GLM Wald tests, substring combinations, singleton skipping, named extra restrictions and free-space constrained inference. See `docs/CONTINUATION_0.408.0.md`.

- v0.407.0: linear GLM coefficient contrasts, individual normal/Student-t tests and confidence intervals, joint chi-square and F tests, rank-aware redundant restrictions and projected constrained-model covariance. See `docs/CONTINUATION_0.407.0.md`.

- v0.406.0: Student-t Wald coefficient inference and confidence intervals for all ordinary GLM families and generalized constrained fits, independent cluster reference degrees-of-freedom adjustment, prediction reference distributions, and optional consistent Student-t prediction aggregation. See `docs/CONTINUATION_0.406.0.md`.

- v0.405.0: ordinary GLM prediction inference across all seven families and links, analytic delta-method covariance for conditional means, linear predictors and unscaled variance functions, endpoint intervals, prediction aggregation, and shared constrained inverse-link checks. See `docs/CONTINUATION_0.405.0.md`.

- v0.404.0: ordinary and generalized constrained GLM score-test methods; nonrobust componentwise separate scores, expected/observed information, existing joint and HC0 tests, shared independent score core, and fixed-model and restriction-plus-extra interoperability. See `docs/CONTINUATION_0.404.0.md`.

- v0.403.0: generalized constrained GLM influence across all translated families and links, with free-coordinate leverage and one-step deletion, full-coordinate DFBETAS, fitted-offset prediction standardization and fixed-predictor/fully fixed diagnostics. See `docs/CONTINUATION_0.403.0.md`.

- v0.402.0: generalized constrained GLM prediction, linear and delta-method mean standard errors, sorted endpoint and delta confidence intervals, and marginal effects with free-coordinate covariance across all translated families and links, including fully fixed models. See `docs/CONTINUATION_0.402.0.md`.

- v0.401.0: fully fixed coefficient vectors in general equality-constrained GLMs; zero-free-parameter likelihood and scale evaluation, score-test interoperability, and likelihood comparisons across all translated families and links. This completes the constrained fitter edge case (upstream 0.14.6 does not support zero-column fits). See `docs/CONTINUATION_0.401.0.md`.

- v0.400.0: fixed, Pearson and deviance dispersion and robust covariance for selected-model GLM refits across all seven families, with reduced-coordinate sandwich corrections, full-coordinate inference, and unchanged penalty diagnostics. See `docs/CONTINUATION_0.400.0.md`.

- v0.399.0: ordinary binomial, Poisson and fixed-alpha NB2 fixed/Pearson/deviance GLM dispersion, grouped-binomial scale and upstream likelihood conventions, scale-invariant sandwich covariance, and general constrained-fit forwarding. See `docs/CONTINUATION_0.399.0.md`.

- v0.398.0: optional Pearson-scale Gaussian GLM ridge with weighted rank-aware residual df, all three links, a score-consistent objective, and upstream score/scale/likelihood verification. See `docs/CONTINUATION_0.398.0.md`.
- v0.397.0: fixed, Pearson and deviance dispersion options for Gamma and inverse Gaussian GLMs, Gaussian scale-type aliases, and all continuous-family constrained-fit scale forwarding. See `docs/CONTINUATION_0.397.0.md`.

- v0.396.0: general weighted linear equality-constrained GLM fitting across all translated family/link combinations, robust covariance reconstruction, effective degrees of freedom, rank-revealing restrictions, and optional likelihood comparisons. See `docs/CONTINUATION_0.396.0.md`.

- v0.395.0: general weighted GLM joint score tests for all ordinary translated family/link combinations, expected or observed information, centered/uncentered HC0, grouped binomial trials, supplied restricted predictors and automatic null fitting. See `docs/CONTINUATION_0.395.0.md`.
- v0.394.0: generalized GLMInfluence for all ordinary translated family/link combinations, frequency and analytic weights, grouped binomial trials, fractional effective df, and fitted-result methods. See `docs/CONTINUATION_0.394.0.md`.

- v0.393.0: upstream weighted Tweedie Pearson power estimation with fractional effective df, ordinary deviance-based dispersion for all translated Tweedie links, and wider weighted alternating power estimation via the existing convenience wrapper. See `docs/CONTINUATION_0.393.0.md`.

- v0.392.0: upstream Tweedie extended quasi-likelihood, Poisson/Gamma endpoint likelihoods, wider positive-mean power-variance estimation on [0,4], fixed-scale ordinary fitting, and regularization/refit support. See `docs/CONTINUATION_0.392.0.md`.

- v0.391.0: exact compound-Poisson Tweedie likelihood via a centered, adaptive Wright series, mixed mass/density and observation weights, likelihood-based AIC/BIC for ordinary and selected-model refits. See `docs/CONTINUATION_0.391.0.md`.

- v0.390.0: weighted compound-Poisson Tweedie GLM elastic net for named and general power links, fixed-scale selected-model refits, predictions and delta-method marginal effects. Added `glm_tweedie_fit_regularized`; exact density normalization remains a gap. See `docs/CONTINUATION_0.390.0.md`.
- v0.389.0: weighted Gaussian GLM elastic net with identity, log and signed inverse links, fixed penalty scale, KKT diagnostics, predictions, selected-model refits with estimated or fixed dispersion. Upstream scale-estimating ridge remains a gap. See `docs/CONTINUATION_0.389.0.md`.

- v0.388.0: upstream general compound-Poisson Tweedie power links, weighted positive-domain Fisher scoring, stable zero-response deviance, Pearson dispersion, prediction, robust covariance and marginal effects. See `docs/CONTINUATION_0.388.0.md`.

- v0.387.0: upstream weighted Gaussian GLMs with identity, log and inverse links, estimated or fixed scale, signed inverse means, prediction, marginal effects and observed-information robust covariance. See `docs/CONTINUATION_0.387.0.md`.

- v0.386.0: upstream marginal effects for all translated binomial and fixed-alpha NB2 GLM links, analytic delta-method inference, alternate evaluation designs and domain checks. Fixed offsets for binomial/non-log NB2 margins are a Fortran extension. See `docs/CONTINUATION_0.386.0.md`.

- v0.385.0: upstream weighted fixed-alpha NB2 GLM elastic-net fits for all five link classes, separate dispersion and penalty parameters, domain-preserving optimization, KKT diagnostics and selected-model refits. See `docs/CONTINUATION_0.385.0.md`.

- v0.384.0: upstream fixed-alpha NB2 identity, complementary log-log, canonical and power links, weighted Fisher scoring, domain checks, predictions and observed-information robust covariance. See `docs/CONTINUATION_0.384.0.md`.

- v0.383.0: upstream fractional/zero-frequency fixed-alpha NB2 log GLMs, noninteger responses, stable likelihood, supplied starts, weighted diagnostics and observed-information robust covariance. See `docs/CONTINUATION_0.383.0.md`.

- v0.382.0: upstream weighted binomial identity, log and log-complement elastic-net fits, feasible starts, probability-domain likelihood, KKT diagnostics and selected-model refits. See `docs/CONTINUATION_0.382.0.md`.

- v0.381.0: upstream weighted identity, log and log-complement binomial GLMs, interior-probability fitting, feasible starts, predictions and observed-information robust covariance. See `docs/CONTINUATION_0.381.0.md`.

- v0.380.0: upstream weighted Poisson identity and square-root elastic-net fits, feasible starts, positive-domain likelihood, KKT diagnostics and selected-model refits. See `docs/CONTINUATION_0.380.0.md`.

- v0.379.0: upstream identity and square-root Poisson GLMs, positive-domain weighted Fisher scoring, supplied starts, predictions, marginal effects and observed-information robust covariance. See `docs/CONTINUATION_0.379.0.md`.

- v0.378.0: upstream weighted noncanonical binomial elastic-net fitting, exact scores, damped Fisher scoring, selected-model refits and inference. Corrected the direct upstream penalty rescaling in the canonical reference generator. See `docs/CONTINUATION_0.378.0.md`.

- v0.377.0: upstream weighted probit, complementary log-log, log-log and cauchit binomial GLMs, predictions, expected-information and observed-information robust covariance. See `docs/CONTINUATION_0.377.0.md`.

- v0.376.0: upstream weighted canonical binomial and Poisson GLM elastic-net fits, scalar/vector penalties, selected refits and inference. See `docs/CONTINUATION_0.376.0.md`.

- v0.375.0: upstream robust covariance for weighted canonical binomial and Poisson GLMs, HC0–HC3, HAC and one-/two-way clusters, grouped trials and exposure. See `docs/CONTINUATION_0.375.0.md`.

- v0.374.0: upstream weighted canonical binomial and Poisson GLMs, grouped binomial successes/failures, exposure and precision-weighted rates, effective df and weighted diagnostics. Weighted marginal effects were reclassified as a proposed extension. See `docs/CONTINUATION_0.374.0.md`.

- v0.373.0: upstream weighted positive-response GLM elastic-net fitting across all eight supported family/link combinations, including selected-model fixed-scale refits and fractional effective residual df. See `docs/CONTINUATION_0.373.0.md`.

- v0.372.0: upstream score-based observed-information robust covariance for weighted Gamma, inverse Gaussian and Tweedie GLMs; HC0–HC3, HAC and one-/two-way cluster inference. See `docs/CONTINUATION_0.372.0.md`.

- v0.371.0: upstream frequency and variance weights for all Gamma and inverse Gaussian links and log-link Tweedie; effective residual df, weighted likelihood and expected-information inference. See `docs/CONTINUATION_0.371.0.md`.

- v0.370.0: upstream fixed-dispersion Gamma and inverse Gaussian GLM regularization across all supported links, including positive-domain backtracking, selection, refits and margins. See `docs/CONTINUATION_0.370.0.md`.

- v0.369.0: upstream Gamma and inverse Gaussian identity and reciprocal-power GLMs, with positive-domain scaled Fisher scoring, inference, predictions and margins. See `docs/CONTINUATION_0.369.0.md`.

- v0.368.0: upstream fitted-result multivariate affine hypotheses and default per-column tests, using equilibrated contrast covariance and direct H/E roots. See `docs/CONTINUATION_0.368.0.md`.

- v0.367.0: upstream Probit treatment-selection MLE and joint GMM inference for all treatment-effect methods and target populations, with scaled designs and propensity clipping. See `docs/CONTINUATION_0.367.0.md`.

- v0.366.0: upstream treatment-effect overlap summaries and covariate balance diagnostics for all target populations; stable weighted means, fixed-scale SMDs, and fitted-result interfaces. See `docs/CONTINUATION_0.366.0.md`.

- v0.365.0: upstream AIPW/AIPW-WLS treated and control target means, joint HC0 inference and consistent optional propensity-score clipping. See `docs/CONTINUATION_0.365.0.md`.

- v0.364.0: upstream two-sided exact binomial confidence intervals, explicit probability-ordering breakpoint inversion and faster two-sided binomial tests. See `docs/CONTINUATION_0.364.0.md`.

- v0.363.0: upstream GLM marginal effects for Gamma, inverse Gaussian and Tweedie; standalone seven-link mean marginal effects, analytical delta-method inference and conditional selected-model refit support. See `docs/CONTINUATION_0.363.0.md`.

- v0.362.0: upstream treatment-effect joint GMM HC0 inference for five estimators and their supported target groups, using analytic block influence equations. See `docs/CONTINUATION_0.362.0.md`.

- v0.361.0: upstream covariance diagonal flooring and standalone MultivariateLS regression and inference. See `docs/CONTINUATION_0.361.0.md`.

- v0.360.0: upstream general ARMA innovations estimation and feasible GLS integration (PR #11229), with legacy pure-MA compatibility. See `docs/CONTINUATION_0.360.0.md`.

- v0.359.0: upstream vectorized VIF, ridge VIF and sequential collinearity diagnostics. See `docs/CONTINUATION_0.359.0.md`.

- v0.358.0: upstream paired-proportion Newcombe/Wald intervals and one-sided HP filter. See `docs/CONTINUATION_0.358.0.md`.

- v0.357.0: upstream Dunnett T3, studentized maximum-modulus distribution and quantiles; character-label Games–Howell dispatch fix. See `docs/CONTINUATION_0.357.0.md`.

- v0.356.0: upstream Krippendorff alpha, four measurement scales, missing ratings, and exact linear-memory computation. See `docs/CONTINUATION_0.356.0.md`.

- v0.355.0: upstream one-sided binomial proportion and Poisson rate intervals, stable direct beta-tail inversion, and Poisson E-test discriminant correction. See `docs/CONTINUATION_0.355.0.md`.

- v0.354.0: upstream regularized hurdle count models (L1 likelihood, Poisson/NB1/NB2 components, parameter-specific penalties and selected-coefficient covariance). See `docs/CONTINUATION_0.354.0.md`.

- v0.353.0: upstream deterministic robust MM regression (RLMDetSMM), efficiency tuning, fixed and adaptive-scale M refinement with H1 inference. See `docs/CONTINUATION_0.353.0.md`.

- v0.352.0: upstream deterministic robust S regression (RLMDetS), robust scale refinement and H1 inference. See `docs/CONTINUATION_0.352.0.md`.

- v0.351.0: upstream deterministic robust MM covariance (CovDetMM), numerical location-efficiency tuning and fixed-scale refinement. See `docs/CONTINUATION_0.351.0.md`.

- v0.350.0: upstream deterministic robust S covariance (CovDetS), corrected breakdown-point tuning and safeguarded scale root solving. See `docs/CONTINUATION_0.350.0.md`.
- v0.349.0: upstream deterministic minimum covariance determinant (CovDetMCD), all 22 multivariate start families, raw and reweighted estimates. See `docs/CONTINUATION_0.349.0.md`.

- v0.348.0: stable statsmodels 0.15.0 CRV3 and cluster-jackknife covariance and inference for OLS/WLS. See `docs/CONTINUATION_0.348.0.md`.

- v0.347.0: stable statsmodels 0.15.0 LocalProjections numerical translation; expanded 0.15/0.16 gap audit. See `docs/CONTINUATION_0.347.0.md`.

- v0.346.0: six upstream inference routines from rates, proportion, gof and weightstats. See `docs/CONTINUATION_0.346.0.md`.

- v0.345.0: upstream one-way ANOVA inference and power simulation; explicit extension inventory and deferred roadmap. See `docs/CONTINUATION_0.345.0.md`.

These notes preserve the previous README as a record of development. The
numbered labels identify local ZIP archive snapshots used during development;
they are not published GitHub releases or downloads. You do not need those
archives to build or use this repository. References to numbered files under
docs/ and 	ools/ use the same historical naming scheme; some supporting
files mentioned here have not been published in this repository.

Build instructions, verification results, limitations and plans below describe
the snapshots in which they were written and may be superseded. For current
setup and usage, see the [README](README.md).

---

## v0.344.0: Generalized spectral serial independence tests

Added `spectral_independence_test` with exact Gaussian kernel integration,
random Fourier frequency pairs and synchronized whole-row permutation tests.
See `docs/CONTINUATION_0.344.0.md`.

## v0.343.0: Multivariate generalized spectral tests

Added `multivariate_spectral_test` with streaming exact kernels, random Fourier
projection integration and a common fixed-design wild bootstrap.
See `docs/CONTINUATION_0.343.0.md`.

## v0.342.0: Simultaneous diagnostic lag selection

Added `mddm_select_lag` and `mddm_lag_selection` for automatic cumulative
MDDM lag and norm selection with pooled-rank global and adjusted bootstrap
p-values. See `docs/CONTINUATION_0.342.0.md`.

## v0.341.0: Model-refitted time-series MDDM bootstrap

Added `var_mddm_test` and `mddm_refit_test` with fixed-design wild-bootstrap
refitting, reusable rank-revealing QR projection and a user-defined mean
model callback. See `docs/CONTINUATION_0.341.0.md`.

## v0.340.0: Multivariate time-series martingale difference diagnostics

Added `lagged_mddm_test` with lag-specific and aggregate MDD matrix norm
statistics, residual alignment, and optional known-mean multiplier
bootstrap. See `docs/CONTINUATION_0.340.0.md`.

## v0.339.0: Linear-control conditional-mean independence tests

Added `linmdd_test` with rank-aware affine control regression, a residual
MDD V-statistic, predictor permutations and refitted wild-bootstrap inference.
See `docs/CONTINUATION_0.339.0.md`.

## v0.338.0: Multivariate conditional-mean independence tests

Added `mddm_test` with three MDD matrix norm statistics and shared
multiplier-bootstrap inference for independent observation pairs. See
`docs/CONTINUATION_0.338.0.md`.

## v0.337.0: Vectorized VMDDM and conditionally uncorrelated components

Added `vecvmddm_fit`, `lagged_vecvmddm_fit`, `cuc_fit` and
`cuc_joint_diagonalize`, with scaled matrix estimation, covariance whitening,
analytic plane rotations, component reconstruction and objective diagnostics.
See `docs/CONTINUATION_0.337.0.md`.

## v0.336.0: Cumulative volatility MDD matrices and PVCA

Added `lagged_vmddm_fit` for pairwise cumulative and joint-lag VMDDM,
volatility eigenspaces, full-series projections, numerical or ratio-based
component selection, and scaled lag contributions. See
`docs/CONTINUATION_0.336.0.md`.

## v0.335.0: Volatility martingale difference divergence matrices

Added `vmddm_fit` for scalar and multivariate conditional second-moment
matrix dependence, with response eigenspaces, scaled matrix calculations,
and efficient sorted scalar conditioning. See `docs/CONTINUATION_0.335.0.md`.

## v0.334.0: Partial martingale difference dependence

Added `partial_mdd_statistics` and `partial_mdd_test` for multivariate
U-centered projection estimators and permutation tests, with signed
estimates, degeneracy diagnostics and numerical stabilization. See
`docs/CONTINUATION_0.334.0.md`.

## v0.333.0: Automatic MDDM rank selection

Added `mddm_select_rank` and `lagged_mddm_rank_fit` with adjacent ratios,
relative ridge regularization and circular block-bootstrap stability
and modal selection. See `docs/CONTINUATION_0.333.0.md`.

## v0.332.0: Cumulative lagged MDD matrices

Added `lagged_mddm_fit` with pairwise and joint-lag estimators and full-series
principal conditional-mean components. See `docs/CONTINUATION_0.332.0.md`.

## v0.331.0: MDD matrices and fast variable screening

Added `mddm_fit`, `mdd_statistics_fast` and `mdd_screen` with sorted-gap
MDD/MDC estimation, portable eigendecomposition and response dimension
reduction. See `docs/CONTINUATION_0.331.0.md`.

## v0.330.0: Martingale difference divergence

Added `mdd_statistics` and `mdd_test` with biased and signed U-centered
estimators, multivariate predictors, local-RNG multiplier and permutation
inference, and two-pass distance computations. See
`docs/CONTINUATION_0.330.0.md`.

## v0.329.0: Integrated conditional-mean tests

Added Dominguez–Lobato-style Cramer–von Mises and Kolmogorov–Smirnov tests
with joint lag vectors, fixed-design wild bootstrap, sorted cumulative sums,
Fenwick trees and precomputed lower-orthant membership lists. See
`docs/CONTINUATION_0.329.0.md`.

## v0.328.0: Automatic portmanteau and generalized spectral tests

Added Escanciano–Lobato automatic Q and Escanciano–Velasco generalized spectral
tests with adaptive lag selection, heteroskedasticity-robust inference and
fixed-design wild bootstrap. See `docs/CONTINUATION_0.328.0.md`.

## v0.327.0: Rank/sign and automatic variance-ratio tests

Added Wright R1, R2, S1 and conditional-permutation S2 tests, exact or
simulated joint inference, and Choi-style automatic variance ratios with
Andrews bandwidth selection, FFT autocovariances and wild bootstrap.
See `docs/CONTINUATION_0.327.0.md`.

## v0.326.0: Joint variance-ratio tests

Added Chow–Denning maximum-modulus tests with heteroskedasticity-robust or
homoskedastic variance estimates, wild bootstrap, and adjusted p-values.
See `docs/CONTINUATION_0.326.0.md`.

## v0.325.0: Multiple structural-break regression

Added Bai–Perron-style globally optimal pure structural-change partitions using
incremental QR and dynamic programming, with AIC/BIC and regime coefficients.
See `docs/CONTINUATION_0.325.0.md`.

## v0.324.0: Long-memory diagnostics and variance ratio

Added classical and modified rescaled-range diagnostics, Brownian-bridge range
tails, overlapping Lo–MacKinlay variance ratios, heteroskedasticity-robust
inference and detrended fluctuation analysis.
See `docs/CONTINUATION_0.324.0.md`.

## v0.323.0: Fractional integration and ARFIMA

Added FFT-based fractional differencing/integration, zero-prehistory ARFIMA
simulation and forecasting, exact ARFIMA(0,d,0) covariances, spectral densities,
GPH, local Whittle and conditional parametric Whittle estimation.
See `docs/CONTINUATION_0.323.0.md`.

## v0.322.0: Nonparametric blocked-design tests

Added tie-corrected Friedman, Iman–Davenport, Kendall concordance, Quade,
Skillings–Mack with disconnected-block covariance handling, and exact paired
sign tests and adjusted rank comparisons. See `docs/CONTINUATION_0.322.0.md`.

## v0.321.0: Rank-based multiple comparisons

Added tie-corrected Kruskal–Wallis, Dunn, Conover and Nemenyi tests,
efficient pooled ranking, adjusted p-values, stable normal-range tail
probabilities and compact group labels. See `docs/CONTINUATION_0.321.0.md`.

## v0.320.0: Additive regression and local-scoring GAM

Added `additive_model_fit` and `gam_backfit_fit` using weighted smoothing
splines, fixed component penalties, centered components, Gaussian, binomial
and Poisson families, damped local scoring, predictions and partial residuals.
See `docs/CONTINUATION_0.320.0.md`.

## v0.319.0: Natural cubic smoothing splines

Added `smoothing_spline_fit`, a weighted natural cubic spline with
pentadiagonal Cholesky, selected-inverse trace calculations, GCV or target
effective degrees of freedom, interpolation and linear extrapolation,
and pointwise variance. See `docs/CONTINUATION_0.319.0.md`.

## v0.318.0: Polynomial and kernel smoothers

Added weighted global and local polynomial regression, Chebyshev/SVD
solvers, custom kernels, pointwise inference and leave-one-out bandwidth
selection. See `docs/CONTINUATION_0.318.0.md`.

## v0.317.0: Continuous random-coefficient mixed logit

Added simulated maximum likelihood, correlated normal and signed lognormal
coefficients, common Halton draws, shared individual random coefficients,
analytic scores and posterior predictions. See `docs/CONTINUATION_0.317.0.md`.

## v0.316.0: Finite-mixture and panel latent-class logit

Added EM fitting of class-specific alternative utilities, shared individual
class membership, availability masks, seeded multistart selection, posterior
probabilities and AIC/BIC. See `docs/CONTINUATION_0.316.0.md`.

## v0.315.0: Two-level nested logit

Added a complete two-level random-utility-consistent nested logit estimator,
with constrained inclusive-value parameters, stable likelihood, analytic
scores, conditional covariance and utility derivatives. See
`docs/CONTINUATION_0.315.0.md`.

## v0.314.0: Subset-based multiple comparisons

Added cached ordered-interval and all-subsets step-down traversal,
Tukey and Newman–Keuls range comparisons, partition utilities and
compact nonrejection group labels. See `docs/CONTINUATION_0.314.0.md`.

## v0.313.0: Exact runs distributions and tests

Added conditional total runs, maximal Bernoulli success-run counts, longest-run
probabilities and exact one- and two-sided Wald–Wolfowitz tests, using positive
log-domain recurrences. See `docs/CONTINUATION_0.313.0.md`.

## v0.312.0: Simultaneous maximum-t inference

Added normal and common-scale Student-t simultaneous tests, adjusted
p-values and confidence intervals for arbitrary linear contrasts.
Singular correlation matrices are handled by rank-revealing factorization.
See `docs/CONTINUATION_0.312.0.md`.

## v0.311.0: Categorical contrasts and factorial designs

Added all-pairs and reference contrasts, crossed and nested indicator matrices,
group means, full-rank design transforms, and complete two-factor regression
with marginal and interaction inference. See `docs/CONTINUATION_0.311.0.md`.

## v0.310.0: Empirical plotting positions and histogram distributions

Added named and custom plotting-position formulas, weighted ranks,
interpolated quantiles and percentile ranks, normal scores and histogram
probability distributions with automatic binning. See
`docs/CONTINUATION_0.310.0.md`.

## v0.309.0: ARMA frequency-domain algorithms

Added radix-2 spectral analysis, adaptive inverse-FFT theoretical autocovariances,
and causal or circular ARMA filtering and simulation. See
`docs/CONTINUATION_0.309.0.md`.

## v0.308.0: Conditional vector ARMA recursions

Added direct VAR/VARMA filters, simulation from supplied innovations,
conditional forecasts and covariances, impulse responses, legacy coefficient
ordering and matrix polynomial algebra. See `docs/CONTINUATION_0.308.0.md`.

## v0.307.0: Moving statistics

Added incremental moving means, raw moments, stable variances and order
statistics with endpoint replication, arbitrary positive window sizes,
and column-wise processing. See `docs/CONTINUATION_0.307.0.md`.

## v0.306.0: Finite multivariate Gaussian mixtures

Added EM with full, diagonal, tied and spherical covariances, seeded multiple
starts, AIC/BIC component-count selection, prediction and simulation.
See `docs/CONTINUATION_0.306.0.md`.

## v0.305.0: Multivariate elliptical maximum likelihood fitting

Added weighted Gaussian MLE, Student-t EM/ECME, constrained degrees-of-freedom
estimation, diagonal shape regularization and latent precision diagnostics.
See `docs/CONTINUATION_0.305.0.md`.

## v0.304.0: Multivariate elliptical distributions

Added a unified multivariate normal and Student-t interface, conditional and
marginal laws, affine transformations, stable density evaluation and moments.
See `docs/CONTINUATION_0.304.0.md`.

## v0.303.0: Kernel regression significance tests

Added continuous derivatives, categorical contrasts, joint hypotheses, cached
fixed-design smoothers and bootstrap calibration.
See `docs/CONTINUATION_0.303.0.md`.

## v0.302.0: Kernel functional-form specification tests

Added mixed product-kernel residual statistics, bandwidth selection, null-model
callbacks and refitted Mammen wild bootstrap. See `docs/CONTINUATION_0.302.0.md`.

## v0.301.0: Semiparametric regression

Added partially linear and single-index regression, profiled leave-one-out
selection, identified index directions, prediction and marginal effects.
See `docs/CONTINUATION_0.301.0.md`.

## v0.300.0: Continuous-distribution goodness-of-fit tests

Added EDF goodness-of-fit statistics for specified continuous null laws, exact
one-sided KS probabilities, asymptotic and uniform Monte Carlo calibration,
vector/matrix Anderson–Darling statistics, and refitted parametric bootstrap.
See `docs/CONTINUATION_0.300.0.md`.

## v0.299.0: Mixture and clipped distributions

Added finite continuous mixtures, discrete-mixing PMF callbacks with retained-mass
checks, and clipped distributions with separate density and point-mass methods.
See `docs/CONTINUATION_0.299.0.md`.

## v0.298.0: Multivariate probability grids

Added arbitrary-dimensional grids and bivariate wrappers with cached CDF
differences, direct rectangle callbacks and numerical diagnostics. See
`docs/CONTINUATION_0.298.0.md`.

## v0.297.0: Continuous dependence and divergence measures

Added full-covariance Gaussian KDE, paired mutual information, two-sample
KL divergence, and histogram mutual information with bandwidth and bin
selection. See `docs/CONTINUATION_0.297.0.md`.

## v0.296.0: Order-statistic distributions

Generalized the statsmodels sandbox maximum distribution to arbitrary ranks,
with stable beta-transformed log tails and densities, quantile inversion and
random variate generation. See `docs/CONTINUATION_0.296.0.md`.

## v0.295.0: Generalized Pareto and peaks-over-threshold modeling

Added stable GPD probability functions, quantiles, likelihood fitting and
conditional tail-risk diagnostics with conventional and legacy shape signs.
See `docs/CONTINUATION_0.295.0.md`.

## v0.294.0: Kou double-exponential jump diffusion

Added asymmetric jump simulation, signed-Erlang/normal transition probabilities,
log tails, analytic moments, and bounded conditional likelihood estimation.
See `docs/CONTINUATION_0.294.0.md`.

## v0.293.0: CIR and Heston stochastic volatility

Added noncentral chi-square probabilities, exact CIR transitions and maximum
likelihood, Heston characteristic functions and positive variance simulation,
and integrated CIR stochastic clocks. See `docs/CONTINUATION_0.293.0.md`.

## v0.292.0: Stochastic-clock Lévy processes

Added variance-gamma, inverse Gaussian and normal inverse Gaussian
transition densities, characteristic functions, exact simulation and
conditional maximum likelihood. See `docs/CONTINUATION_0.292.0.md`.

## v0.291.0: Compound Poisson and Merton jump-diffusion models

Added exact compound Poisson simulation with user-defined jump laws,
Merton transition distributions and bounded conditional likelihood fitting.
See `docs/CONTINUATION_0.291.0.md`.

## v0.290.0: Continuous-time diffusion models

Added exact transitions, simulation and conditional likelihood fitting for
Brownian, Ornstein-Uhlenbeck and Schwartz processes, Brownian bridges and
Euler-Maruyama. See `docs/CONTINUATION_0.290.0.md`.

## v0.284.0: Azzalini skew distributions

Added `skewnorm_*` and `acskewt_*` with density, probability, quantile,
analytic moment and random generation interfaces. See
`docs/CONTINUATION_0.284.0.md`.

## v0.283.0: Transformed continuous distributions

Added `transformed_distribution` for monotone and two-branch transformations,
analytic density and stable log-tail evaluation, and quantile inversion.
See `docs/CONTINUATION_0.283.0.md`.

## v0.278.0: Grouped regression and coefficient equality

Added `oneway_ls_fit` with common and group-specific residual variances,
coefficient equality and structural-break tests, robust covariance, and
upstream legacy weighting compatibility. See `docs/CONTINUATION_0.278.0.md`.

## v0.277.0: Theil stochastic-restriction GLS

Added generalized least squares with uncertain linear coefficient restrictions,
spectral shrinkage, two covariance conventions, prior compatibility tests and
penalty selection. See `docs/CONTINUATION_0.277.0.md`.

## v0.276.0: Distribution-quantile GMM

Added continuous distribution fitting through empirical CDF quantile matching,
analytic optimal weights, optional user-defined CDF Jacobians, sandwich covariance,
and goodness-of-fit inference. See `docs/CONTINUATION_0.276.0.md`.

## v0.272.0: Tweedie variance-power estimation

Added the Pearson estimating equation with log-scaled moments, root and
identification diagnostics, and iterative Tweedie regression refitting.
See `docs/CONTINUATION_0.272.0.md`.

## v0.271.0: Weighted structured GEE

Extended precision weighting to AR(1), nested, unstructured and stationary GEE,
with weighted residual-pair moments and structured correlation solvers.
See `docs/CONTINUATION_0.271.0.md`.

## v0.270.0: Observation-weighted GEE

Added weighted independence and exchangeable GEE, weighted association
moments, two weighting conventions and cluster-sandwich inference.
See `docs/CONTINUATION_0.270.0.md`.

## v0.269.0: Equality-constrained GEE

Added affine restrictions, covariance transformation and robust restriction
score tests for the six ordinary GEE structures.
See `docs/CONTINUATION_0.269.0.md`.

## v0.268.0: Global odds-ratio categorical GEE

Added fixed and estimated global odds ratios for binary, ordinal and nominal
responses, symmetric pooling, and a working covariance shrinkage safeguard.
See `docs/CONTINUATION_0.268.0.md`.

## v0.267.0: GEE score tests

Added robust tests of additional mean-model predictors using only the fitted
null GEE, for all six ordinary working correlation structures.
See `docs/CONTINUATION_0.267.0.md`.

## v0.266.0: GEE QIC and QICu

Added exact quasi-likelihood information criteria, optional statsmodels
quadrature and independence-information trace. See `docs/CONTINUATION_0.266.0.md`.

## v0.263.0: Unstructured GEE

Added unrestricted working correlation with incomplete measurement schedules,
pairwise residual moments, positive-definite shrinkage and cluster sandwich
inference. See `docs/CONTINUATION_0.263.0.md`.

## v0.262.0: Nested GEE

Added hierarchical working correlations with moment variance-component
estimates and efficient group summaries. See `docs/CONTINUATION_0.262.0.md`.

## v0.261.0: Regularized quantile regression

Added an ADMM exact pinball-loss solver with LASSO, ridge and elastic-net
penalties, dual certificates and selected-model quantile refits.
See `docs/CONTINUATION_0.261.0.md`.

## v0.260.0: Square-root LASSO

Added an ADMM conic splitting estimator with primal-dual certificates,
weighted penalties and selected-model least squares. The three existing
quantile regression bandwidth selectors and five kernels were already implemented.
See `docs/CONTINUATION_0.260.0.md`.

## v0.259.0: Regularized power-variance GLMs

Added Gamma, inverse Gaussian and Tweedie elastic-net fitting with fixed
dispersion, proximal Fisher scoring, KKT checks and selected-model refits.
See `docs/CONTINUATION_0.259.0.md`.

## v0.258.0: Ordinary count regression marginal effects

Added log-mean effects, continuous and discrete contrasts, elasticities,
fixed offsets/exposures, and analytical covariance for Poisson and NB1/NB2.
See `docs/CONTINUATION_0.258.0.md`.

## v0.257.0: Canonical GLM score tests

Added omitted-predictor, equality-restriction and external-null score tests,
with weighted nuisance projection, HC0 and statsmodels compatibility modes.
See `docs/CONTINUATION_0.257.0.md`.

## v0.256.0: Equality-constrained canonical GLMs

Added `glm_fit_constrained`, null-space covariance, likelihood-ratio tests,
and offsets for Bernoulli-logit and Poisson-log GLMs.
See `docs/CONTINUATION_0.256.0.md`.

## v0.255.0: Elastic-net regularized probit regression

Added `probit_fit_regularized`, `probit_loglike_score_info`, and selected-model
inference, with stable normal-tail scores and analytical observed information.
See `docs/CONTINUATION_0.255.0.md`.

## v0.254.0: Ordered logit and probit marginal effects

Added `ordered_results%get_margeff` and `ordered_marginal_effects`, with
analytical category-probability derivatives and threshold-aware covariance.
See `docs/CONTINUATION_0.254.0.md`.

## v0.253.0: Binary logit and probit marginal effects

Added `glm_results%get_margeff`, `discrete_results%get_margeff`, and
`binary_marginal_effects` with stable tails and analytic Jacobians. See
`docs/CONTINUATION_0.253.0.md`.

## v0.252.0: Multinomial marginal effects

Added probability effects and delta-method inference for multinomial logit.
See `docs/CONTINUATION_0.252.0.md`.

## v0.251.0: Elastic-net unconditional multinomial regression

Added `mnlogit_fit_regularized`, reusing the analytic softmax likelihood and
shared proximal Newton solver. Supports scalar and per-coefficient penalties,
rank-deficient designs, and selected-model covariance. See
`docs/CONTINUATION_0.251.0.md`.

## v0.250.0: Probit inflation for count regression

Added probit inflation to ZIP, ZINB-P and ZIGP-P, analytical gate derivatives,
link-aware predictions and bootstrap simulation, and HC0/HC1 and marginal effects
for ZIGP. See `docs/CONTINUATION_0.250.0.md`.

## v0.249.0: Elastic-net conditional regression

Added shared proximal Newton regularized fitting for conditional logistic,
Poisson and multinomial logistic regression, with scalar and coefficient-specific
penalties, full KKT checks and optional selected-model refits. See
`docs/CONTINUATION_0.249.0.md`.

## v0.248.0: Generalized hurdle count regression

Added independent NB1/NB2 variance powers, analytical information, stable
NB-P likelihoods, identification checks for NB1 censored gates, and corresponding
probability, marginal-effect and bootstrap updates. See
`docs/CONTINUATION_0.248.0.md`.

## v0.247.0: Generalized zero-inflated negative binomial regression

Added ZINB1 to the existing logit-inflated count model and exposed
`zero_inflated_negative_binomial_p_fit` and an analytical likelihood-score-information
utility. See `docs/CONTINUATION_0.247.0.md`.

---

## v0.246.0: Generalized negative binomial regression

Added `negative_binomial_p_fit` and raw-parameter likelihood, score,
observed information and prediction utilities for ordinary NB1 and NB2.
See `docs/CONTINUATION_0.246.0.md`.

## v0.245.0: Kernel-smoothed covariance estimation

Added `kernel_covariance` with grouped pair-sum factorization, automatic
bandwidth selection, additive and product Gaussian kernels and log-space
weight diagnostics. See `docs/CONTINUATION_0.245.0.md`.

## v0.244.0: Omnibus and pairwise proportion chi-square tests

Added `proportions_chisquare`, `proportions_chisquare_allpairs` and
`proportions_chisquare_pairscontrol` with specified nulls, directional
control comparisons and multiple-testing correction. See
`docs/CONTINUATION_0.244.0.md`.

## v0.243.0: Binomial rejection regions and equivalence power

See `docs/CONTINUATION_0.243.0.md`.

## v0.242.0: Count specification tests

Added count probability OPG goodness-of-fit and generalized variance tests
with score adjustment, complementary bins and robust covariance. See
`docs/CONTINUATION_0.242.0.md`.

## v0.241.0: Poisson diagnostics

Added Dean and Cameron–Trivedi dispersion tests and regression-adjusted
zero-modification tests. See `docs/CONTINUATION_0.241.0.md`.

## v0.240.0: Poisson quantile and tolerance intervals

Added `confint_quantile_poisson` and `tolerance_int_poisson` with exact
central or approximate rate intervals, one- and two-sided count limits,
and stable gamma tail evaluation. See `docs/CONTINUATION_0.240.0.md`
and `docs/BUILD_VERIFICATION_0.240.0.md`.

## v0.239.0: Empirical likelihood origin regression

Added `el_origin_fit`, `el_origin_test`, and `el_origin_ci`, retaining the
intercept estimating equation with its coefficient fixed at zero.
Supports stochastic and fixed-regressor moments, joint slope tests,
multistart profile optimization and automatic confidence-interval
bracketing. See `docs/CONTINUATION_0.239.0.md` and
`docs/BUILD_VERIFICATION_0.239.0.md`.

## v0.238.0: Empirical likelihood accelerated failure-time regression

Added `el_aft_fit`, `el_aft_test`, and `el_aft_ci` with Kaplan–Meier weighted
regression, constrained censored-likelihood EM, multistart nuisance
profiling, and bracketed coefficient confidence intervals. See
`docs/CONTINUATION_0.238.0.md` and `docs/BUILD_VERIFICATION_0.238.0.md`.

## v0.237.0: Empirical likelihood one-way ANOVA

Added `el_anova`, an independent-groups empirical likelihood common-mean
profile and fixed-mean test with a bracketed convex solver and group-specific
probability constraints. See `docs/CONTINUATION_0.237.0.md` and
`docs/BUILD_VERIFICATION_0.237.0.md`.

## v0.236.0: Empirical likelihood confidence intervals

Added likelihood-region projection intervals for means, variances, skewness,
excess kurtosis and Pearson correlations. The linear subproblem uses reciprocal
probability weights, and nonlinear endpoints use feasible multistart conditional
gradient optimization. See `docs/CONTINUATION_0.236.0.md` and
`docs/BUILD_VERIFICATION_0.236.0.md`.

## v0.235.0: Empirical likelihood shape tests

Added profile EL tests of skewness, excess kurtosis and their joint null.
The existing dual solver is reused, with a two-dimensional positive-variance
profile, deterministic multistart optimization and probability/moment checks.
All 96 independent primal reference cases and 4,979 scalar comparisons passed;
94 cases also match statsmodels after rescaling. See
`docs/CONTINUATION_0.235.0.md` and `docs/BUILD_VERIFICATION_0.235.0.md`.

## v0.234.0: Kaplan–Meier survival inference

Added type-bound `quantile`, `quantile_ci`, and `simultaneous_cb` methods
with all five upstream quantile-CI transformations and both 95% Hall–Wellner
transformations, using the existing product-limit fit. All 56 datasets and
26,368 scalar comparisons passed, including 54 upstream-checked datasets.
See `docs/CONTINUATION_0.234.0.md` and `docs/BUILD_VERIFICATION_0.234.0.md`.

## v0.233.0: Cox residual diagnostics and cluster covariance

Added `phreg_diagnostics` at arbitrary Cox coefficients, with martingale,
Schoenfeld and score residuals, exact Efron score decomposition, risk-set
means, informative-row masks, cluster scores and CR0 covariance. Extended
`phreg_fit` with optional cluster labels; retained naive covariance and
unchanged MLE. Optional legacy residual conventions support comparison
with statsmodels, without reproducing invalid risk-set handling. All 48
cases and 67,425 scalar comparisons passed, including 32 direct upstream
comparisons. See `docs/CONTINUATION_0.233.0.md` and
`docs/BUILD_VERIFICATION_0.233.0.md`.

## v0.232.0: Weighted and stratified survival tests

Extended `survdiff` with k-sample log-rank, Gehan–Breslow, Tarone–Ware and
Fleming–Harrington weights, stratification, delayed entry and a sorted
risk-set sweep. All 96 reference cases and 3,187 scalar comparisons passed.
See `docs/CONTINUATION_0.232.0.md`.

## v0.231.0: Elastic-net regularized Cox regression

Added `phreg_fit_regularized` and `phreg_regularized_results` to the duration
module, with proximal Newton, soft thresholding, full KKT convergence tests,
LASSO/ridge/mixed penalties, coefficient-specific weights and optional
unpenalized refitting. The 48 reference datasets passed 10,018 comparisons.
See `docs/CONTINUATION_0.231.0.md`.

## v0.230.0: Kernel-adjusted competing risks

Extended `statsmodels_kernel_survival` with marginal competing-risk
cumulative incidence using local grouped Aalen–Johansen curves, optional
Cox score reduction or direct scores, and marginal averaging. Both the
documented and actual upstream score conventions are available. The
72 reference cases passed 74,170 comparisons. See
`docs/CONTINUATION_0.230.0.md`.

## v0.229.0: Marginal survival with covariate-dependent censoring

Added `statsmodels_kernel_survival`, combining two Cox fits with
subject-specific kernel-weighted Kaplan–Meier curves and marginal
averaging. Optional averaging weights stay attached to subjects, and
simultaneous events use a common risk set. Forty-eight reference cases
pass 13,358 comparisons. See `docs/CONTINUATION_0.229.0.md`.

## v0.228.0: Maximum-likelihood one-step influence

Added `statsmodels_mle_influence`, implementing generic score/Hessian
one-step deletion diagnostics for likelihood models. Unlike the earlier
GLM-specific implementation, it accepts arbitrary observation scores,
information, covariance and optional response derivatives. Forty-eight
Python statsmodels reference scenarios pass 61,696 comparisons, including
Leverage, Cook's distance, DFBETAS and predicted-mean influence.
See `docs/CONTINUATION_0.228.0.md`.

## v0.227.0: ARMAX regression with iterative feasible GLS

Added `statsmodels_armax_gls`, a stationary, nonseasonal ARMAX estimator
based on alternating regression and ARMA-error estimation. It supports
Yule-Walker and Burg AR estimators, MA innovations, Hannan-Rissanen ARMA,
and exact Gaussian innovations MLE. The GLS step is calculated by full
Toeplitz covariance whitening, equivalent to statsmodels' innovations
whitening for stationary models, but less scalable for very large samples.
Reference data includes one-, two- and three-step iterations, intermediate
parameters, fitted values, residuals, and parameter covariances. See
`docs/CONTINUATION_0.227.0.md`.

## v0.226.0: Heteroskedastic feasible GLS

Added `statsmodels_feasible_gls`: iterated weighted least squares with a
separate variance regression, an identity or log variance link, and optional
starting weights. Unlike GLS with a supplied covariance, this method learns
the observation-level heteroskedasticity. Forty-eight reference scenarios
reproduce Python statsmodels GLSHet estimates and histories. Strictly positive
fitted variances are required; invalid predictions cause an explicit failure.
See `docs/CONTINUATION_0.226.0.md`.

## v0.225.0: Simultaneous-equations 2SLS

Adds `statsmodels_sem2sls` with equation-specific instrumented covariate
columns, a common first-stage instrument matrix, and separate second-stage OLS
fits. A 48-case Python `statsmodels.sandbox.sysreg.Sem2SLS` reference suite
covers variable equation sizes, correlated structural disturbances, singular-
instrument validation, and differences between projected and structural
residuals. Conventional IV covariance is only reported when the untouched
regressors lie in the instrument space. See `docs/CONTINUATION_0.225.0.md`.

## v0.224.0: Autoregressive working correlation for GEE

Adds `statsmodels_gee_ar1` with cluster-specific AR(1) precision, grid-based
lag-one Pearson correlation moment updates, robust cluster sandwich and naive
covariance inference. It implements Gaussian identity, binomial logit, and
Poisson log links with offsets and public `gee_results` prediction. The
Python statsmodels 0.14.6 reference suite contains 60 distinct datasets,
including interleaved/unequal-sized groups and negative working correlation.
See `docs/CONTINUATION_0.224.0.md`.

## v0.223.0: Bivariate extreme-value copula families

Adds `statsmodels_extreme_value_copula` for the asymmetric logistic
(Tawn), Huesler-Reiss, and asymmetric mixed Pickands functions.
The implementation includes analytical densities, derivatives, conditional
CDFs, upper-tail dependence, and bivariate pseudo-MLE for two families.
Numerical checks pass 72 independent Python reference cases, 30,035
pointwise comparisons, and six optimized pseudo-MLE fits. Numerical
cancellation in the Huesler-Reiss tail was eliminated through exact
conditional-density identities. See `docs/CONTINUATION_0.223.0.md`.

## v0.222.0: GLM influence diagnostics

Implements `statsmodels_glm_influence` with case-deletion coefficient
changes, standardized residuals, generalized leverage and Cook distance
for six canonical and noncanonical GLM family/link pairs. Verification:
72 reference datasets and 100,296 comparisons against Python statsmodels
0.14.6. No external runtime dependency; uses existing SciFort helpers.

## v0.221.0: Standalone robust scale estimators

Adds normalized MAD and interquartile scale, Qn using pairwise absolute
differences, Huber's Proposal 2 joint location/scale and Huber's separate
residual-scale iteration. All 80 Python statsmodels 0.14.6 reference cases
passed (641 scalar comparisons). See `docs/CONTINUATION_0.221.0.md`.

## v0.220.0: Kaplan-Meier weighted nonparametric regression

Adds independent local-linear and local-constant censored kernel regression
with Gaussian continuous kernels, leave-one-out CV, automatic bandwidth
selection and analytic local slopes. The local-linear case passes 48 Python
statsmodels 0.14.6 reference datasets and 4,763 scalar comparisons. See
`docs/CONTINUATION_0.220.0.md`.

## v0.219.0: Durbin–Levinson and Yule–Walker AR estimation

Adds `statsmodels_ar_moment_estimators`, a direct sample-autocovariance
recursion for every AR order, with adjusted covariance and mean options,
innovations variance paths, fitted values and forecasts. A standalone
Yule–Walker interface reuses the identical moment equations. All 160
statsmodels 0.14.6 reference cases pass (35,971 comparisons). See
`docs/CONTINUATION_0.219.0.md`.

## v0.218.0: Burg autoregressive estimator

Adds `statsmodels_burg_ar`, converting the existing Burg PACF calculations
into AR(p) coefficients and innovation variance via the step-up recursion.
Includes fitted values, conditional forecasts, zero-order semantics,
96 Python statsmodels reference cases, and 19,500 scalar comparisons. See
`docs/CONTINUATION_0.218.0.md`.

## v0.217.0: Fixed-dispersion NB2 generalized linear models

Adds `statsmodels_glm_negative_binomial`, an independent Fortran
implementation of the fixed-alpha negative-binomial GLM with a log link.
It includes weighted IRLS, optional offsets/exposures, likelihood and
inference, and zero-count probability predictions. The new test passes 48
reference cases with 12,517 scalar numerical comparisons. See
`docs/CONTINUATION_0.217.0.md`.

## v0.216.0: Mean-field variational Bayesian mixed models

Adds `statsmodels_bayes_mixed_glm_vb`, providing independent Gaussian
variational posterior approximations for the binomial and Poisson models in
`statsmodels.genmod.bayes_mixed_glm`. It estimates fixed coefficients, random
effect realizations, and shared log-standard-deviation classes with a BFGS
optimizer and analytic ELBO gradients. The 12 numerical reference datasets
passed with maximum fitted-parameter differences of 1.79e-6. See
`docs/CONTINUATION_0.216.0.md`.

## v0.215.0: Three power-variance generalized linear models

Added Gamma and inverse-Gaussian log-link likelihood GLMs and a
compound-Poisson-range Tweedie log-link quasi-GLM, all with Fisher scoring,
Pearson dispersion and information-based inference, offsets, exposures,
nonnegative-data validation and model-based variance predictions. The 54
Python statsmodels 0.14.6 reference cases passed 25,266 numerical comparisons.
See `docs/CONTINUATION_0.215.0.md`.

## v0.214.0: Zero-inflated generalized-Poisson regression

Introduces the GP-1/GP-2 zero-inflated regression estimator with analytic
mixture likelihood derivatives, Hessian-based inference, logit inflation,
offsets, exposures and count probability prediction. The 18 simulated
reference datasets pass 108,879 numerical checks against statsmodels and
independent SciPy differentiation. See `docs/CONTINUATION_0.214.0.md`.

## v0.213.0: Elastic-net regression

Adds Gaussian, binomial, and Poisson LASSO/ridge/elastic-net fitting with
per-coefficient penalties. See `docs/CONTINUATION_0.213.0.md`.

## v0.212.0: Nonlinear least-squares regression

Adds callback-driven `statsmodels_nonlinear_ls` for unconstrained nonlinear
regression, with analytical or numerical Jacobians, optional precision
weights, LM optimization, covariance and coefficient inference. All 48
numerical datasets and 9,432 comparisons pass against independent SciPy
references, including statsmodels-optimizer parameter cross-checks. See
`docs/CONTINUATION_0.212.0.md`.

## v0.211.0: Left-truncated generalized-Poisson regression

Implements independent GP-1/GP-2 `TruncatedLFGeneralizedPoisson` regression
with conditional maximum likelihood for `Y>t`, negative or positive admissible
raw dispersion, analytic score/information, conditional moments and PMF
predictions. The 24 deterministic suites include underdispersed cases and
73,743 numerical comparisons. See `docs/CONTINUATION_0.211.0.md`.

## v0.210.0: Generalized-Poisson regression

Adds GP-1 and GP-2 likelihood regression with dispersion, exact observed
information and count prediction. See `docs/CONTINUATION_0.210.0.md`.

## v0.209.0: Treatment effect estimation

Adds `statsmodels_treatment_effects` covering five binary treatment-effect
point estimators (IPW, RA, AIPW, AIPW-WLS, and IPW-RA), full/treated/control
targets as supported, and optionally fitted logistic propensity scores.
The design reuses OLS, WLS and binomial GLM, with no new external dependency.
See `docs/CONTINUATION_0.209.0.md`. Joint-GMM standard errors are deferred.

## v0.208.0: Seemingly unrelated regression (SUR)

Adds independent multivariate GLS estimation for systems of multiple
regression equations with correlated disturbances, supporting known SPD
covariance, two-step and iterated feasible GLS, heterogeneous equation
regressors, joint coefficient covariance and likelihood, and prediction.
42 numerical reference systems pass 12,889 comparisons against NumPy
normal equations, including stacked statsmodels.GLS cross-checks. See
`docs/CONTINUATION_0.208.0.md`.

## v0.207.0: Left-truncated negative-binomial P regression

Adds `statsmodels_truncated_negbin` for Python statsmodels
`TruncatedLFNegativeBinomialP`, including NB-1 and NB-2, maximum-likelihood
regression with positive fitted dispersion, score/information inference,
offsets and exposures, and count predictions conditioned on Y exceeding the
truncation cutoff. Independent reference tests cover 36 datasets and 99,387
comparisons. See `docs/CONTINUATION_0.207.0.md`.

## v0.206.0: Left-truncated Poisson regression

Adds `statsmodels_truncated_poisson`, corresponding to Python statsmodels
`TruncatedLFPoisson`, with Poisson log-tail likelihood, analytic gradient and
information, maximum-likelihood inference, offsets and exposures, and
conditional count predictions. Numerical reference fixtures cover 48 models,
including several positive left-truncation thresholds. See
`docs/CONTINUATION_0.206.0.md`.

## v0.205.0: Unconditional multinomial logistic regression

Adds `statsmodels_mnlogit` with an independent implementation of Python
`MNLogit`, including stable softmax probabilities, Newton MLE, covariance
inference and direct score/information evaluation. 60 Python reference data
sets pass. See `docs/CONTINUATION_0.205.0.md`.

## v0.203.0: Beta regression with mean and precision predictors

Adds `statsmodels_betareg`, translating the `statsmodels.othermod.betareg.BetaModel`
model with logit/log links, analytically differentiated beta likelihood,
maximum-likelihood optimization, observed-information inference, and prediction.
80 Python reference datasets and 50,742 comparisons pass; complete Fortran
compilation checks pass. See `docs/CONTINUATION_0.203.0.md`.

## v0.197.0: Innovations-based ARMA/ARIMA maximum likelihood

## v0.199.0 — Regression on Order Statistics (ROS)

This release adds `impute_ros`, `impute_ros_values`, and `cohn_numbers` for
left-censored observations (for example, measurements below detection limits).
The new `statsmodels_ros` module is exported by `use statsmodels`. It includes
Python statsmodels 0.14.6 comparison fixtures for 420 datasets.
See `docs/CONTINUATION_0.199.0.md` for conventions and limitations.


**v0.198.0:** Non-MLE innovations estimation for successive moving-average orders (`innovations`).

New `innovations_mle.f90` implements `innovations_mle` and
`arma_innovations_exact`, using exact Gaussian innovations and
reflection-coefficient-constrained ARMA optimization. Supports nonseasonal
ARMA(p,q) and optional first/second differencing. The included 96
fixed-parameter and 45 fitted-model reference cases pass, as do earlier
innovations, Hannan–Rissanen, ARIMA and regression tests. See
`docs/CONTINUATION_0.197.0.md` and
`docs/BUILD_VERIFICATION_0.197.0.md`.

## v0.195.0: Durbin--Koopman Gaussian simulation smoothing

New `simulation_smoother` / `simulation_smoother_results` interfaces draw
conditional latent states and disturbances with time-varying state-space
matrices, missing data and correlated measurement errors. Includes
reproducible standard-normal inputs, 260 numerical reference systems, and
`example/simulation_smoother_example.f90`. See
`docs/CONTINUATION_0.195.0.md` for details and run
`python tools/verify_simulation_smoother_gfortran.py --all` to verify.

## Version 0.194.0: Time-varying news and Kalman-smoother decomposition

Added `statsmodels_news_timevarying` with `statespace_news_from_time_varying_system`
and `statespace_news_kalman`: time-varying observation/transition/noise matrices,
Kalman/RTS smoothing for efficient forecast updates and historical revisions,
plus exact dense conditioning for correlated measurement errors. See
`docs/CONTINUATION_0.194.0.md` and `tools/verify_news_timevarying_gfortran.py`.

## Version 0.193.0: Fixed-parameter state-space news decomposition

Added `statsmodels_news`: forecast revisions due to new observations and
revisions of historical data, including detailed news weights and
`DynamicFactorMQ` integration. Both variants passed 156 reference datasets
and the retained state-space regression tests. See
`docs/CONTINUATION_0.193.0.md` and `tools/verify_news_gfortran.py`.

## Version 0.190.0: Extended numeric descriptive statistics

The new `statsmodels_descriptivestats` module implements numeric
`Description` / `describe` summaries, including quantiles, confidence
intervals, moments, mode and Jarque–Bera tests. Both versions passed 180
statsmodels reference tables (14,477 assertions), and 401/401 example/test
source files compiled. See `docs/CONTINUATION_0.190.0.md`.

## Version 0.188.0: DiscretizedCount from continuous CDFs

Added `statsmodels.distributions.discrete.DiscretizedCount` as the new
`statsmodels_discretized_count` module. Supports exponential, gamma, Weibull,
lognormal and arbitrary callback-based continuous distributions, returning
count PMFs, log-PMFs, CDFs, SFs, integer quantiles and simulated counts.
The new test fixture covers 400 datasets (300 statsmodels + 100 SciPy
lognormal cases) with 20,089 checks per package variant. See
`docs/CONTINUATION_0.188.0.md` and
`tools/verify_discretized_count_gfortran.py`.

## Version 0.187.0: Edgeworth-expanded normal distributions

Adds `statsmodels.distributions.edgeworth`: `expanded_normal` PDF/CDF/survival
approximations using 2–6 cumulants, and `cumulant_from_moments` through order 40.
Both variants passed 700 Edgeworth and 700 cumulant reference datasets,
70,712 numerical/validation checks each, and all retained regression suites.
See `docs/CONTINUATION_0.187.0.md` and
`tools/verify_edgeworth_gfortran.py`. Edgeworth approximations can be
negative or non-monotone in their tails and are not clipped.

## Version 0.186.0: Bernstein-polynomial distributions

Added univariate and bivariate Bernstein distributions on [0,1] and [0,1]²
with constructors from observations or CDF grids, PDF/CDF evaluation, and
bivariate marginals. Both variants passed 740 Python statsmodels reference
datasets and 53,214 numerical/validation checks. See
`docs/CONTINUATION_0.186.0.md` and
`tools/verify_bernstein_gfortran.py`.

## Version 0.185.0: Asymmetric kernel density and CDF estimation

Added `statsmodels.nonparametric.kernels_asymmetric` methods for ten kernel
families, including beta/gamma boundary corrections, probability and density
estimation, and optional raw mixture weights. All 22 functions are exported
through `statsmodels` and `statsmodels_asymmetric_kernels`.

Verification: `python tools/verify_asymmetric_kernels_gfortran.py --all`.
Details: `docs/CONTINUATION_0.185.0.md`.

## Version 0.184.0: Empirical distributions and monotone inversion

Implemented `statsmodels.distributions.empirical_distribution` functions:
`StepFunction`, `ECDF`, `ECDFDiscrete` (with frequency weights), and
`monotone_fn_inverter`. Both the portable and BLAS/LAPACK versions passed
660 Python statsmodels 0.14.6 reference datasets and 17,731 checks
(maximum absolute difference 2.22e-16). See
`docs/CONTINUATION_0.184.0.md`, `test/test_empirical_distribution.f90`,
`example/empirical_distribution_example.f90`, and
`tools/verify_empirical_distribution_gfortran.py`.

## Version 0.182.0: Poisson and negative-binomial rate-ratio equivalence power

`power_equivalence_poisson_2indep` and `power_equivalence_neginb_2indep`
return structured `rate_equivalence_power_results` with power, tail
probabilities, and null/alternative standard errors. For an executable
example and reproducible Python statsmodels reference tests, see
`example/rate_equivalence_example.f90`, `test/test_rate_equivalence.f90`,
`tools/verify_rate_equivalence_gfortran.py`, and
`docs/CONTINUATION_0.182.0.md`.

## Version 0.181.0: Two-sample power and sample-size planning

Added 5 new algorithms from `statsmodels.stats.proportion` and
`statsmodels.stats.rates` for two-proportion power and approximate sample
size; Poisson rate-ratio and rate-difference power; and negative-binomial
rate-ratio power with alternative, score and constrained reference variances.
Both the portable and BLAS/LAPACK variants match 1,201 independent Python
statsmodels 0.14.6 reference cases across 5,185 numerical comparisons
(maximum scaled discrepancy 2.2128e-15). See
`docs/CONTINUATION_0.181.0.md`, `test/test_power_planning.f90`, and
`tools/verify_power_planning_gfortran.py`.

## Version 0.179.0: Nonparametric kernel regression

Adds fixed-bandwidth Gaussian/mixed categorical `KernelReg` estimation,
local-constant and local-linear regression, off-sample predictions, marginal
effects, in-sample R² and leave-one-out CV-LS. Comparisons against 210 Python
statsmodels 0.14.6 references and 70 CV cases passed 6,808 checks in both
variants. This release also restores the source and verification files for
the delta-method module imported by the published v0.178.0 umbrella module. See `docs/CONTINUATION_0.179.0.md` and
`tools/verify_kernel_regression_gfortran.py`.

## Version 0.177.0: Oaxaca-Blinder decomposition

Implemented `statsmodels.stats.oaxaca.OaxacaBlinder` point estimates as
`oaxaca_two_fold` (pooled, nuemark, cotton, reimers and self-submitted
reference-coefficient choices) and `oaxaca_three_fold` (endowments,
coefficients and interaction components). Both are available from
`statsmodels_oaxaca` and the umbrella `statsmodels` module. The new
256-dataset reference fixture covers 1,536 Python statsmodels 0.14.6
decompositions and passed 38,541 numerical/validation checks in each
FPM variant. See `docs/CONTINUATION_0.177.0.md`,
`tools/verify_oaxaca_gfortran.py`, and `example/oaxaca_example.f90`.

## Version 0.176.0: Panel HAC and Driscoll–Kraay sandwich covariance

Added `cov_nw_panel` (within-individual Newey-West HAC for balanced/unbalanced
panels) and `cov_nw_groupsum` (Driscoll–Kraay covariance using score sums by
time), extending `statsmodels_sandwich_covariance` and umbrella `statsmodels`.
Bartlett/uniform kernels and none/HAC/cluster finite-sample adjustments are
supported. 216 Python statsmodels 0.14.6 reference datasets, 37,980 assertions,
new examples, and retained regression/ANOVA/diagnostic suites passed in both
package variants. See `docs/CONTINUATION_0.176.0.md` and
`tools/verify_panel_sandwich_gfortran.py`.

## Version 0.175.0: Moment and cumulant transformations

Added the `statsmodels.stats.moment_helpers` family: nine raw/central/cumulant
and mean/variance/skewness/kurtosis conversions, each for rank-1 and column-wise
rank-2 arguments, plus `cov2corr`, `corr2cov`, and `se_cov`. The routines are
public in `statsmodels_moment_helpers` and umbrella `statsmodels`; 448
Python statsmodels reference cases, 26,126 assertions, retained test suites,
and 369 example/test sources passed in both package variants.
See `docs/CONTINUATION_0.175.0.md`, `test/test_moment_helpers.f90`,
`example/moment_helpers_example.f90`, and
`tools/verify_moment_helpers_gfortran.py`.

## Version 0.174.0: Standalone cluster-robust, HAC and White sandwich covariance

Implemented `statsmodels.stats.sandwich_covariance.cov_cluster`,
`cov_cluster_2groups`, `cov_hac` and `cov_white_simple` for unweighted OLS.
Supports arbitrary integer cluster IDs, one- and two-way CRV1 estimation,
finite-cluster corrections, Newey–West Bartlett and uniform kernels, and
structured covariance results with input validation. Both FPM package variants
match 128 Python statsmodels 0.14.6 reference datasets (12,415 checks) and
pass retained regression, ANOVA, recursive OLS, diagnostic, goodness-of-fit,
proportion and Poisson-rate suites. See `docs/CONTINUATION_0.174.0.md` and
`tools/verify_sandwich_covariance_gfortran.py`.

## Version 0.173.0: Discrete goodness-of-fit and power-divergence tests

Added `statsmodels.stats.gof.powerdiscrepancy`, `gof_binning_discrete`, and
`gof_chisquare_discrete` as dependency-free Fortran 2008 algorithms, exported
through the new `statsmodels_gof_discrete` module and umbrella `statsmodels`.
The power-divergence family includes Pearson, likelihood-ratio, Freeman–Tukey,
modified likelihood-ratio, Cressie–Read and Neyman statistics, supports scalar
and matrix counts, probabilities or expected counts, and degrees-of-freedom
corrections. The discrete test accepts a distribution CDF callback and returns
empirical and theoretical bin frequencies, chi-square statistic and p-value.
Reference fixtures cover 504 vector, 150 matrix, and 156 discrete cases from
Python statsmodels 0.14.6. See `docs/CONTINUATION_0.173.0.md` and
`tools/verify_gof_discrete_gfortran.py`.

## Version 0.172.0: Simultaneous multinomial proportion confidence intervals

Added `multinomial_proportions_confint` with Goodman and Sison–Glaz simultaneous
confidence intervals for multinomial cell proportions. Available from both
`statsmodels_proportion` and umbrella `statsmodels`; includes 473 independent
Python statsmodels reference datasets (10,518 assertions), a standalone
example, invalid-input tests, and a strict GNU Fortran build verifier.
See `docs/CONTINUATION_0.172.0.md`, `test/test_multinomial_proportions.f90`,
`example/multinomial_proportions_example.f90`, and
`tools/verify_multinomial_proportions_gfortran.py`.

## Version 0.171.0: Recursive OLS residuals and CUSUM

Added `statsmodels.stats.diagnostic.recursive_olsresiduals` with incremental
Sherman–Morrison estimates, prediction errors, standardized residuals, CUSUM
and CUSUM confidence bands. Both fitted-OLS and direct-data interfaces are
exported from `statsmodels`, `statsmodels_stability` and
`statsmodels_diagnostic`. Both variants pass 240 independent Python statsmodels
reference datasets (186,200 checks), retained stability, specification,
diagnostics, ANOVA, regression, and Poisson-rate tests. See
`docs/CONTINUATION_0.171.0.md`, `example/recursive_ols_example.f90`,
`test/test_recursive_olsresiduals.f90` and
`tools/verify_recursive_ols_gfortran.py`.

## Version 0.170.0: Nested OLS model-comparison ANOVA

Extended `statsmodels.stats.anova.anova_lm` to compare ordered nested OLS
models. Call `anova_lm(models)` (generic overload, where `models` is an array
of `regression_results`), or `anova_lm_compare(models)`. The return value is
`anova_lm_compare_results` with residual degrees of freedom, SSR, differences
in df and SSR, F-statistics, p-values and a common variance estimate. The
routine checks common observations and nested design column spaces instead of
silently producing invalid tests for incomparable models. The single-model
Type I/II/III interface is unchanged. Both FPM variants pass 144 independent
Python statsmodels reference tables (2,891 numerical/validation checks).
See `docs/CONTINUATION_0.170.0.md`, `example/anova_lm_compare_example.f90`,
`test/test_anova_compare.f90` and `tools/verify_anova_compare_gfortran.py`.

## Version 0.169.0: General linear-model ANOVA (Types I, II, III)

Added `statsmodels.stats.anova.anova_lm` as `anova_lm` / `anova_lm_results`,
with Type I sequential, Type II marginal, and Type III conditional ANOVA
of explicitly encoded, full-rank linear models. Supports multicolumn terms,
categorical and continuous interactions, unbalanced designs, and HC0-HC3
covariance for Types II/III. Both variants pass 612 independent statsmodels
reference ANOVA tables (12,841 checks), strict library compilation and
retained ANOVA/regression suites. See `docs/CONTINUATION_0.169.0.md` and
`example/anova_lm_example.f90`.

## Version 0.168.0: Balanced repeated-measures ANOVA

New `statsmodels.stats.anova.AnovaRM` implementation, exported as `anova_rm`
and `anova_rm_results` through `statsmodels` and `statsmodels_anovarm`.
Supports up to six within-subject factors, all main/interaction effects,
F-statistics, p-values, degrees of freedom, and optional mean aggregation
of replicates. Both variants pass 102 Python statsmodels reference datasets
(1,370 checks; max scaled error 1.94e-13), strict full-library compilation
and 20 retained suites. See `docs/CONTINUATION_0.168.0.md` and
`example/anovarm_example.f90`.

## Version 0.167.0: Selected lag matrices and add_lag

Added `statsmodels.tsa.tsatools.add_lag` with Boolean/integer insertion,
negative/zero-based column indexing and optional dropping of the original
variable. `lagmat` and `lagmat_result` now support explicitly selected lag
arrays, including unsorted sparse lists, following statsmodels 0.15.1. Both
vector and matrix inputs are supported. The new 2,280-case fixture suite and
1,305,417 checks pass in both FPM variants, along with the existing tsatools
and 20 retained regression suites. See `docs/CONTINUATION_0.167.0.md` and
`example/tsatools_extension_example.f90`.

## Version 0.166.0: Time-series lag matrices and trends

Added `statsmodels.tsa.tsatools.lagmat`, `lagmat2ds`, `add_trend`, and
`detrend` for real vectors and matrices. Public interfaces are exported
through `statsmodels_tsatools`, `statsmodels_tsa`, and `statsmodels`.
The new suite passes 1,650 Python reference cases and 315,933 checks,
plus 20 retained regression suites in both variants.
See `docs/CONTINUATION_0.166.0.md` and `example/tsatools_example.f90`.

## Version 0.165.0: Frequency-domain convolution and inverse filtering

`statsmodels.tsa.filters.filtertools.fftconvolve3` and `fftconvolveinv` are
now available through `statsmodels` and `statsmodels_tsa`, supporting real
and complex vectors/matrices and full/same/valid output modes. The new
FFT suite passes 1,500 reference cases and 109,828 checks, in addition to
20 retained suites. See `docs/CONTINUATION_0.165.0.md` for details.

## Version 0.164.0: Time-series linear filtering

Added `statsmodels.tsa.filters.filtertools.recursive_filter`,
`convolution_filter`, and `miso_lfilter`, including matrix input support,
optional initial histories, NaN-aligned boundaries, and status-code APIs.
Both variants pass 2,230 new reference cases (227,264 checks), the umbrella
example, and 20 retained suites. See `docs/CONTINUATION_0.164.0.md` for
interface details and limitations.

## Version 0.163.0: ARMA polynomial deconvolution and approximation

Added `statsmodels.tsa.arima_process.deconvolve` and `ar2arma` with
polynomial division/remainders and nonlinear least-squares ARMA approximations.
The functions are exported through `statsmodels_arma_process`, `statsmodels_tsa`,
and `statsmodels`, with direct array and structured diagnostic interfaces.
See `docs/CONTINUATION_0.163.0.md` for usage, tests and limitations.

## Version 0.162.0: Fractional-integration and seasonal lag polynomials

Added `lpol_fima`, `lpol_fiar`, `lpol_sdiff`, and the sparse conversions
`lpol2index` / `index2lpol`. The fractional-integration coefficients follow
the corrected statsmodels 0.15.1 binomial recurrence, supporting d=0 and
negative exponents as well as positive d. Result types report diagnostic
status, and all dense/sparse conversions use zero-based lag indices.
Exported through `statsmodels_lag_polynomials`, `statsmodels_arma_process`,
`statsmodels_tsa`, and `statsmodels`. See `docs/CONTINUATION_0.162.0.md`,
`tools/verify_lag_polynomials_gfortran.py`, and
`example/lag_polynomials_example.f90`.

## Version 0.161.0: ARMA sample generation and spectral density

Added `arma_generate_sample` for reproducible one- and two-dimensional ARMA
simulation, and `arma_periodogram` for theoretical frequency-response spectra,
with result/status interfaces. Exports are available from `statsmodels_arma_process`,
`statsmodels_tsa`, and `statsmodels`. Reference fixtures compare 1,640 cases
against Python statsmodels 0.14.6. See `docs/CONTINUATION_0.161.0.md` and
`example/arma_simulation_example.f90`.

## Version 0.160.0: ARMA theoretical PACF and polynomial representations

Added theoretical `arma_pacf`, `arma_impulse_response`, `arma2ma`, and `arma2ar`
plus result-style interfaces with status and metadata. The algorithms are available
from `statsmodels_arma_process`, `statsmodels_tsa`, and umbrella `statsmodels`.
See `docs/CONTINUATION_0.160.0.md` and `example/arma_expansions_example.f90`.

## Version 0.159.0: Theoretical ARMA autocovariances and autocorrelations

The `statsmodels_arma_process` module adds `arma_acovf` and `arma_acf`, with stationarity checks, status-returning array interfaces and diagnostic result types. Both are accessible via `statsmodels_tsa` and `statsmodels`. See `docs/CONTINUATION_0.159.0.md` and `example/arma_process_example.f90`.

## Version 0.158.0: Bivariate Granger-causality tests

The new `grangercausalitytests` implements SSR-F, SSR-chi-square, Gaussian LR, and parameter-F tests for one or multiple lag orders. See `docs/CONTINUATION_0.158.0.md`.

> **v0.158.0:** Added `statsmodels.tsa.stattools.coint` (Engle–Granger two-step cointegration) with four deterministic specifications, residual ADF lag selection, and MacKinnon p-values/critical values. See `docs/CONTINUATION_0.158.0.md` and `example/coint_example.f90`.

> **v0.156.0:** Added `statsmodels.tsa.stattools.arma_order_select_ic`, searching ARMA(p,q) exact Gaussian MLE fits and reporting AIC, BIC, HQIC grids with selected orders and per-cell fitting diagnostics. See `docs/CONTINUATION_0.156.0.md` and `example/arma_order_example.f90`.

> **v0.155.0:** Added `statsmodels.tsa.stattools.innovations_algo` and `innovations_filter`, with autocovariance-based innovation coefficients, prediction variances, early-convergence tolerance, and 1,320 numerical reference cases. Preserves the v0.154.0 Levinson-Durbin API. See `docs/CONTINUATION_0.155.0.md` and `example/innovations_example.f90`.

> **v0.154.0:** Added `statsmodels.tsa.stattools.levinson_durbin`, returning complete AR coefficient history, reflection coefficients, and innovation variances for a time series or autocovariance sequence. See `docs/CONTINUATION_0.154.0.md` and `example/levinson_durbin_example.f90`.

> **v0.153.0:** Added `statsmodels.tsa.stattools.pacf_ols` with efficient lag-specific or common-sample OLS, optional adjustment, direct array and status/result interfaces, and 940 direct Python statsmodels regression comparisons. See `docs/CONTINUATION_0.153.0.md` and `example/pacf_ols_example.f90`.

> **v0.152.0:** Added `pacf_burg` and `pacf_burg_result` for Burg partial autocorrelations and order-specific innovation variances. Reproduces the statsmodels algorithm, exposes explicit diagnostics and is available through `statsmodels_tsa` and `statsmodels`. See `docs/CONTINUATION_0.152.0.md` and `example/pacf_burg_example.f90`.

> **v0.151.0:** Added `statsmodels.tsa.stattools.ccovf` and `ccf` with real FFT and direct calculations, unequal-length sample support, bias-adjusted denominators, confidence intervals and status/result APIs. Both FPM variants pass 1,244 reference cases (509,178 checks), strict full builds, and earlier regressions. See `docs/CONTINUATION_0.151.0.md` and `example/crosscorr_example.f90`.

> **v0.150.0:** Added `statsmodels.tsa.stattools.pccf`, the bivariate partial cross-correlation function, with unadjusted/adjusted multivariate Yule–Walker, OLS, confidence intervals, and result/status APIs. Both FPM variants pass 809 NumPy/SciPy reference datasets (15,177 checks), strict builds, and retained regressions. See `docs/CONTINUATION_0.150.0.md` and `example/pccf_example.f90`.

> **v0.149.0:** Added Leybourne–McCabe stationarity testing with two-stage OLS or Gaussian ARIMA MLE, automatic PACF lag selection, and original critical-value interpolation. See `docs/CONTINUATION_0.149.0.md`.

> **v0.148.0 update:** Added `statsmodels.tsa.stattools.breakvar_heteroskedasticity_test` for one- and multiple-series residual variance-break diagnostics with corrected missing-data degrees of freedom. See `docs/CONTINUATION_0.148.0.md`.

## v0.145.0 — Raw-series serial-correlation LM test

`acorr_lm` implements statsmodels' lagged-residual auxiliary OLS test with
automatic or seasonal lag selection, optional degrees-of-freedom adjustment,
nonrobust and HC0–HC3/HAC covariance, joint Wald/chi-square inference and
companion F-test results. The optional `auxiliary` parameter returns the
fitted lag regression. Both FPM variants pass 960 deterministic Python
statsmodels/OLS reference cases (3,840 numerical checks) and all earlier
retained diagnostic suites. See `docs/CONTINUATION_0.145.0.md`,
`tools/verify_full_acorr_lm_gfortran.py`, and `example/acorr_lm_example.f90`.

## v0.144.0 — Functional-form misspecification LM test

`linear_lm(resid, exog)` implements the statsmodels diagnostic for nonlinear
specification alternatives: default squared regressors, custom transform
procedures, and precomputed transformation matrices. The result includes
LM and F statistics, both p-values, numerator and denominator degrees of
freedom, and an explicit status. Exported via `statsmodels_diagnostic` and
`statsmodels`. 840 Python statsmodels cases and 5,040 numerical/DF checks pass
in both FPM variants, with full GNU Fortran library compilation and retained
regression test coverage. See `docs/CONTINUATION_0.144.0.md`,
`tools/verify_full_linear_lm_gfortran.py`, and `example/linear_lm_example.f90`.

## v0.143.0 — Non-nested regression model comparison (J and Cox)

`compare_j` (Davidson–MacKinnon J test) and `compare_cox` (Gaussian Cox test)
are available via `statsmodels_diagnostic` and the `statsmodels` umbrella module.
Call either with `(y, X, Z)` or two fitted `regression_results` objects;
`nonnested_results` contains the signed statistic, two-sided p-value,
diagnostic components and status code. Python statsmodels 0.14.6 references
cover 818 directional pairs and 8,304 checks, with strict full-library
GNU Fortran compilation and all earlier nonparametric diagnostics passing.
See `docs/CONTINUATION_0.143.0.md`, `tools/verify_full_nonnested_gfortran.py`
and `example/nonnested_example.f90`.

## v0.141.0 — D’Agostino–Pearson omnibus normality test

`statsmodels_stattools` adds `omni_normtest` with vector and matrix-axis APIs,
transformed skewness/kurtosis scores, the combined chi-square statistic and
p-value, and explicit input status diagnostics. The function is exported through
`statsmodels_nonparametric` and `statsmodels`. The reference suite covers
1,844 Python statsmodels/SciPy datasets with 7,400 numerical checks.
See `docs/CONTINUATION_0.141.0.md`, `tools/verify_omni_normtest_gfortran.py`,
and `example/omni_normtest_example.f90`.

## v0.140.0 — Kim–White robust skewness and kurtosis

`statsmodels_stattools` now includes `robust_skewness`, `robust_kurtosis`,
and `expected_robust_kurtosis`, each exported by `statsmodels_nonparametric`
and `statsmodels`. The first two return four measures; both support vector
and row/column matrix reductions. The kurtosis API supports configurable
percentile bands and optional Gaussian-excess adjustment. Normal-reference
baselines and 2,076 Python statsmodels datasets provide reproducible tests.
See `docs/CONTINUATION_0.140.0.md` and `example/robust_moments_example.f90`.

## v0.139.0 — Exact medcouple robust skewness

`statsmodels_stattools` now provides `medcouple` for univariate samples and 2D
arrays. All variants expose it through `statsmodels_nonparametric` and the
umbrella `statsmodels` module; an optional integer status reports invalid
samples or the kernel memory limit. The implementation agrees numerically with
Python statsmodels's exact (`use_fast=False`) algorithm on 1,005 reproducible
reference datasets, but does not implement its faster O(n log n) approximation.
See `docs/CONTINUATION_0.139.0.md` for usage and verification.

## v0.138.0 — Wald–Wolfowitz runs, median and sign tests

New `statsmodels_runs` module implements `runstest_1samp`, `runstest_2samp`,
`median_test_ksample`, and exact `sign_test`, with structured result types,
nonparametric/umbrella exports, tie handling, validity diagnostics, and
numerical fixtures generated from Python statsmodels 0.14.6. Run
`python3 tools/verify_runs_gfortran.py`; see `docs/CONTINUATION_0.138.0.md`
and `example/runs_example.f90`. The median test intentionally uses the
statsmodels sandbox `2*k-2` degrees of freedom convention (not conventional
`k-1`).

## v0.137.0 — Rank-based Mann–Whitney sample-size and power planning

Adds the Happ–Bathke–Brunner sample-size algorithm from
`statsmodels.stats.nonparametric.samplesize_rank_compare_onetail` with
one- and two-sided alternatives, unequal reference/treatment allocation,
and tie-corrected pooled midranks. The companion Fortran-only
`power_rank_compare_onetail` estimates asymptotic power for a given total
sample size. Both are available via the rank-comparison, nonparametric, and
umbrella modules. See `docs/CONTINUATION_0.137.0.md`,
`example/rank_samplesize_example.f90`, and
`bash tools/verify_rank_samplesize_gfortran.sh`.

## v0.136.0 — Brunner–Munzel and two-sample ordinal rank inference

New `statsmodels_rank_compare` module: `rank_compare_2indep`, `brunner_munzel`,
`rank_compare_2ordinal`, and result methods for stochastic-superiority
hypothesis tests, Student-t or normal confidence intervals, Somers' D,
and two one-sided equivalence testing (TOST). The sample interface uses an
O(n log n) midrank placement algorithm; the ordinal interface accepts
ordered category frequency counts. Both re-export through
`statsmodels_nonparametric` and `statsmodels`.

See `docs/CONTINUATION_0.136.0.md` and `example/rank_compare_example.f90`.

## v0.135.0 — Jonckheere–Terpstra ordered-sample trend test

Adds `jonckheere_terpstra(values, groups, alternative='larger')` and
`jonckheere_terpstra_samples(samples, alternative='larger')` from
`statsmodels.stats.nonparametric`, using tie-aware Kendall asymptotic inference,
Kendall's tau-b and an O(n log n) sorted-block algorithm. Results report the
J statistic, p-value, z statistic, counts, null moments, and diagnostic status.
Available via `use statsmodels` and `use statsmodels_nonparametric`.

Run `bash tools/verify_jonckheere_terpstra_gfortran.sh` and see
`docs/CONTINUATION_0.135.0.md` and `example/jonckheere_terpstra_example.f90`.

## v0.134.0 — Hamilton regression trend-cycle filter

Adds `hamilton_filter(x, h=8, p=4)` for univariate or column-oriented
multivariate time series. Following statsmodels 0.15, the filter fits
one OLS regression of `x(t)` on a constant and the `p` values ending at
`t-h`; it returns full-length `cycle` and `trend` arrays, with the first
`p+h-1` elements as NaNs. It uses the portable rank-aware SVD solver.

Run `bash tools/verify_hamilton_filter_gfortran.sh`; see
`example/hamilton_filter_example.f90` and `docs/CONTINUATION_0.134.0.md`.

## v0.133.0 — Delete-block jackknife for time-series statistics

Adds `statsmodels.tsa.stattools.block_jackknife`, using nonoverlapping contiguous
blocks, bias-corrected pseudovalues, and jackknife standard errors. Scalar and
vector-valued statistic callbacks are supported, including `n_blocks=-1`
(delete-one). See `docs/CONTINUATION_0.133.0.md` and the new example and tests.

## v0.132.0 — Pesaran–Timmermann directional forecast accuracy

Adds `statsmodels_pesaran_timmermann`, with `pesaran_timmermann`
(and `pesaran_timmermann_test`) for predicted-versus-realized sign
association, asymptotic normal tests and explicit variance diagnostics.
Zero values count as nonpositive. The API is available via `use statsmodels` or `use statsmodels_diagnostic`.
Run `bash tools/verify_pesaran_timmermann_gfortran.sh`; see
`example/pesaran_timmermann_example.f90` and
`docs/CONTINUATION_0.132.0.md`.

## v0.130.0 — Grenander local and tail FDR

Adds `statsmodels_local_fdr_grenander` and `local_fdr_correction(pvals, null_proportion, is_sorted)`.
This is the p-value-based estimator introduced in statsmodels 0.15, distinct from the
existing `local_fdr` estimator for Z-scores. Its weighted pool-adjacent-violators
fit estimates a non-increasing p-value density; the results contain both tail
`%fdr` and local `%lfdr` estimates, as well as `%fitted_density` and `%fitted_cdf`.
The result `%status` reports invalid inputs without terminating the program.
P-values that equal zero are handled by their limiting FDR values, unlike the
underflow-prone direct division in the original Python implementation.

Run `bash tools/verify_grenander_fdr_gfortran.sh` to test the implementation.
The reference fixture is generated using statsmodels 0.15 when available or
its published source algorithm with SciPy's independent isotonic regression.
See `docs/CONTINUATION_0.130.0.md` for details.

## v0.129.0 — Local FDR and empirical Gaussian null

Adds `statsmodels_local_fdr` with the `local_fdr` / `local_fdr_fit`
Poisson-density empirical-Bayes estimator, ridge regularization and optional
per-observation null densities. The new `empirical_null_fit` estimates a
Gaussian null distribution (mean, standard deviation and optionally true-null
fraction) using the central-region likelihood and Nelder-Mead optimization;
`empirical_null_pdf` evaluates its fitted density. Both APIs are exported by
`use statsmodels`, with status diagnostics and no external numeric library.

To validate, run `bash tools/verify_local_fdr_gfortran.sh`; see
`example/local_fdr_example.f90` and `docs/CONTINUATION_0.129.0.md`.

## v0.128.0 — Hotelling multivariate mean tests and confidence intervals

The `statsmodels_multivariate_mean` module adds one-sample and
independent two-sample Hotelling T² F-tests, equivalent summary-statistics
interfaces, pointwise and simultaneous multivariate mean contrast confidence
intervals, and confidence ellipsoid membership checks. The Hotelling tests
use unbiased (ddof=1) covariances; the confidence-interval summary API uses
ddof=0, as in Python statsmodels 0.14.6. Both are exported by `use statsmodels`.

Run `bash tools/verify_multivariate_mean_gfortran.sh` and see
`example/multivariate_mean_example.f90` and `docs/CONTINUATION_0.128.0.md`.

## v0.127.0 — Multivariate covariance hypothesis tests

The `statsmodels_multivariate_cov` module provides `test_cov_oneway`
(Box's M), `test_cov_spherical`, `test_cov_diagonal`,
`test_cov_blockdiagonal`, and `test_cov` against a specified covariance.
Supply unbiased (ddof=1) sample covariance matrices. Results include
chi-square statistics/p-values, plus Box's F approximation and degrees of
freedom. Matrices must be finite, symmetric and positive definite.

Run `bash tools/verify_multivariate_cov_gfortran.sh` and see
`example/multivariate_cov_example.f90` and `docs/CONTINUATION_0.127.0.md`.

## v0.120.0 — Incremental RollingOLS and RollingWLS

`rolling_ols_fit` and `rolling_wls_fit` now support
`method='incremental', reset=50`, preserving `method='refit'` as the
backward-compatible default. The incremental path updates weighted normal
cross-products as observations enter and leave a window, recomputes from
scratch periodically, and falls back to rank-revealing full refits when
necessary. It supports expanding windows, `drop`/`skip`/`raise` missing data,
`params_only`, conventional covariance, and HC0–HC3 robust covariance.

For reproducible tests and benchmarks, run:

```bash
bash tools/verify_rolling_gfortran.sh
bash tools/verify_rolling_incremental_gfortran.sh
bash tools/benchmark_rolling_incremental_gfortran.sh
```

See `example/rolling_regression.f90` and `docs/CONTINUATION_0.120.0.md`.

## v0.119.0 — RollingOLS and RollingWLS

The `statsmodels_rolling` module supplies `rolling_ols_fit` and
`rolling_wls_fit` with aligned rolling coefficient paths, expanding windows,
missing-data handling, confidence intervals, and conventional or HC0 robust
covariance. The self-contained per-window fits reuse the existing regression
solver. Run `bash tools/verify_rolling_gfortran.sh` and see
`example/rolling_regression.f90` and `docs/CONTINUATION_0.119.0.md`.

## v0.117.0 — BDS nonlinear independence test

Adds `statsmodels_bds`, implementing `bds`, `bds_test`, and `bds_values`
from `statsmodels.tsa.stattools`. Returns BDS statistics, two-sided
asymptotic p-values, full and truncated correlation sums, variance and
diagnostic status for dimensions `m=2:max_dim`. The Fortran implementation
counts diagonal indicator runs in O(n²) time and O(n) working memory,
avoiding the dense matrix used by Python statsmodels. It matches 240
reference datasets over 718 embedding dimensions.

Run `bash tools/verify_bds_gfortran.sh`; see `example/bds_example.f90`
and `docs/CONTINUATION_0.117.0.md`.

## v0.116.0 — Regression specification and linearity diagnostics

Adds `statsmodels_specification`, with Harvey–Collier recursive-residual
linearity tests, Rainbow central-sample F tests, and White's two-moment
specification test. The results report test statistics, p-values, degrees of
freedom and error status. A fitted `regression_results` is used for the two
linearity tests; `spec_white` also accepts arrays directly.

Run `bash tools/verify_specification_gfortran.sh`. See
`example/specification_tests.f90` and `docs/CONTINUATION_0.116.0.md`.

## v0.115.0 — Forward and regularized knockoff effects

Extends `statsmodels_knockoff` with `effect='forward'` and
`effect='forward_pursuit'` for the `ForwardEffects` variable-entry statistics,
and `effect='lasso'`, `'elastic_net'`, or `'ridge'` for penalized OLS
`RegModelEffects` statistics.  Scalar `alpha`, coefficient-specific
`alpha_vector`, `l1_wt`, `maxiter`, and `tol` are supported.  New standalone
`knockoff_forward_effects` and `knockoff_elasticnet_effects` APIs return
selection order, coefficients and convergence diagnostics. Existing FDR and
knockoff+ selection interfaces are retained.

Run `bash tools/verify_knockoff_effects_gfortran.sh` and see
`example/knockoff_effects.f90` and `docs/CONTINUATION_0.115.0.md`.

## v0.114.0 — Knockoff regression FDR

Adds `statsmodels_knockoff`: equicorrelated fixed-design knockoff matrices,
`regression_fdr_fit` using marginal-correlation or OLS effect scores,
knockoff/knockoff+ estimates, and positive-threshold FDR+ variable selection.
See `example/knockoff.f90` and `docs/CONTINUATION_0.114.0.md`.

## v0.113.0 — Canonical correlation analysis

Adds `statsmodels_cancorr` implementing canonical correlation analysis (CCA)
from `statsmodels.multivariate.cancorr`. `cancorr_fit(endog,exog)`
returns canonical correlations, X/Y coefficient matrices and normalized scores.
`fit%corr_test()` returns sequential Rao-approximate Wilks' lambda F-tests
and four multivariate F tests (Wilks, Pillai, Hotelling–Lawley and Roy).
It uses a portable Jacobi symmetric eigensolver, intrinsic `matmul`, and an
incomplete-beta F-tail calculation; no external BLAS/LAPACK needed.

Run `bash tools/verify_cancorr_gfortran.sh`; see
`example/cancorr.f90` and `docs/CONTINUATION_0.113.0.md`.

## v0.110.0 — Regularized sliced inverse regression

Adds `statsmodels_dimred_regularized` with `sir_fit_regularized` and
`regularized_sir_prepare`, supporting low-rank supervised dimension reduction
with a general quadratic penalty matrix, including second-difference smoothness
penalties. The prepared model provides `%objective`, `%gradient`, and `%fit`;
results contain orthonormal EDR directions, objective, tangent-gradient norm,
iterations, and convergence diagnostics. Independent Grassmann optimization
uses QR retraction and Armijo backtracking. No BLAS/LAPACK needed in the
portable package. Use `bash tools/verify_dimred_regularized_gfortran.sh` and
`example/dimred_regularized.f90` to get started.

See [`docs/CONTINUATION_0.110.0.md`](docs/CONTINUATION_0.110.0.md).

## v0.109.0 — Covariance reduction (CORE)

New `statsmodels_core` implements the likelihood-based `CovarianceReduction`
estimator from `statsmodels.regression.dimred`, including grouped sample
covariances, analytical likelihood and score, and orthonormal projection
optimization. Use `core_fit` or `covariance_reduction_fit`, or prepare a
`covariance_reduction_model` once to call `%loglike`, `%score`, and `%fit`.
It supports real or integer group labels and a configurable reduction
rank, starting matrix, iteration limit and gradient tolerance. The portable
implementation requires no external numerical libraries. See
[`docs/CONTINUATION_0.109.0.md`](docs/CONTINUATION_0.109.0.md).

## Supervised dimension reduction: SIR, PHD, SAVE (v0.108.0)

`statsmodels_dimred` adds `sir_fit` (Sliced Inverse Regression), `phd_fit`
(Principal Hessian Directions, optionally residualized), and `save_fit`
(Sliced Average Variance Estimation, optionally bias-corrected/CSAVE).
These routines return ordered directions and eigenvalues using the
`dimred_results` type and are exported by `use statsmodels` in both FPM
variants. **150 deterministic Python statsmodels numerical reference cases**
pass, covering 644 separately identifiable eigen-directions, plus invalid
input and singular-design tests. The implementation is portable Fortran 2008
without external BLAS/LAPACK.

Run `bash tools/verify_dimred_gfortran.sh` to verify and
`example/dimred.f90` for usage; see
[`docs/CONTINUATION_0.108.0.md`](docs/CONTINUATION_0.108.0.md).

---

## Nodewise regularized inverse covariance (v0.107.0)

`statsmodels_regularized_covariance` adds `regularized_inv_covariance_fit`
(and alias `regularized_inv_covariance`), implementing the estimator behind
Python `statsmodels.stats.regularized_covariance.RegularizedInvCovariance`.
It fits L1-regularized nodewise regressions and constructs an approximate
inverse covariance from their coefficients and residual scales. Unpenalized
fits use Cholesky linear solves; penalized fits use KKT-checked cyclic
coordinate descent. Scalar `alpha` matches the Python API; vector-valued
per-predictor penalties are a documented extension. Both FPM packages expose
`regularized_inverse_covariance_results` through the umbrella `statsmodels`.

**188 deterministic numerical reference cases** (147 direct Python statsmodels
matches, 13 independently converged cases where statsmodels 0.14.6 stops
before reaching LASSO KKT optimality, and 28 vector-penalty cases) are bundled.
Use `bash tools/verify_regularized_covariance_gfortran.sh` and see
[`docs/CONTINUATION_0.107.0.md`](docs/CONTINUATION_0.107.0.md).

---

## Low-rank covariance and correlation factors (v0.106.0)

The `statsmodels_correlation_tools` module now provides
`cov_nearest_factor_homog` (low-rank plus homogeneous-diagonal covariance)
and `corr_nearest_factor` (spectral projected-gradient rank-constrained
correlation approximation). The `factored_psd_matrix` type provides dense
reconstruction, low-rank linear solves and log determinants. **160 covariance
and 90 correlation NumPy / Python statsmodels reference cases** pass, plus
error-condition tests and the earlier correlation repair regression suite.

Run `bash tools/verify_correlation_factor_gfortran.sh` and see
[`docs/CONTINUATION_0.106.0.md`](docs/CONTINUATION_0.106.0.md).

---

## Distance dependence and independence tests (v0.105.0)

The new `statsmodels_dist_dependence` module provides multivariate distance
covariance, distance correlation, distance variance, the six-value
`distance_statistics` summary, and empirical permutation or asymptotic
`distance_covariance_test`. All four combinations of vector/matrix
arguments are supported; observations occupy rows. The optional seeded
Park–Miller shuffle makes permutation tests reproducible without new
dependencies. The compilation of `count_restricted.f90` has also
been made compatible with stricter GNU Fortran compilers by explicitly
forwarding its nested likelihood callback. The portable manifest no longer
links external BLAS/LAPACK libraries; a full-library link without them passed.

**326 independent Python statsmodels 0.14.6 reference cases** (300 numerical,
26 seeded permutation) pass with `-Werror=implicit-interface`, with further
invalid-input, nonlinear-dependence and auto-method tests. Run
`bash tools/verify_dist_dependence_gfortran.sh` and see
[`docs/CONTINUATION_0.105.0.md`](docs/CONTINUATION_0.105.0.md).

---

## Correlation and covariance repair (v0.104.0)

`statsmodels_correlation_tools` adds one-step eigenvalue clipping,
Higham/Dykstra nearest-correlation projection, variance-preserving covariance
repair, and sparse row-wise thresholded correlations. An additional
`cov_ridge_regularize` routine performs minimal uniform diagonal ridge
regularization. Independent Fortran 2008 code uses a Jacobi symmetric
eigensolver with no new dependencies. **365 Python statsmodels 0.14.6 / NumPy
reference configurations** pass in both original and portable package variants.
The nearest-correlation routine explicitly reports an iteration-limit warning
(`%status=2`) while returning the approximate matrix, matching a known
statsmodels convergence behavior.

Run `bash tools/verify_correlation_tools_gfortran.sh` and see
[`docs/CONTINUATION_0.104.0.md`](docs/CONTINUATION_0.104.0.md).

---

## Modified Denton temporal disaggregation (v0.103.0)

`statsmodels_denton` adds proportional first-difference Denton benchmarking:
annual-to-quarterly, quarterly-to-monthly and custom-stride disaggregation,
with exact low-frequency sum constraints and optional post-benchmark
extrapolation. It supports multiple independent series via a rank-two overload,
and uses a banded Cholesky solver for long time series. **240 independently
generated statsmodels 0.14.6 reference cases** pass in both FPM variants.

Run `bash tools/verify_denton_gfortran.sh` and see
[`docs/CONTINUATION_0.103.0.md`](docs/CONTINUATION_0.103.0.md).

---

## Classical seasonal decomposition and STL (v0.98.0)

## New in v0.100.0 — STL-based forecasting

`statsmodels.tsa.forecasting.stl.STLForecast` combines STL decomposition with
nonseasonal AutoReg, SES or Holt forecasts, repeating the final seasonal cycle
in the forecast horizon. `model='external'` permits forecasts from any Fortran
model to be reseasonalized without coupling the model to STL. See
`docs/CONTINUATION_0.100.0.md` and run `bash tools/verify_stl_forecast_gfortran.sh`.


`statsmodels_seasonal` adds additive/multiplicative moving-average seasonal
decomposition (including 2-D series and endpoint extrapolation) plus robust
LOESS-based STL decomposition with configurable smoothing windows and jumps.
**624 independently generated statsmodels 0.14.6 reference cases** pass in
both FPM variants. Run `bash tools/verify_seasonal_gfortran.sh`; see
[`docs/CONTINUATION_0.98.0.md`](docs/CONTINUATION_0.98.0.md).

---

## OLS outlier and influence diagnostics (v0.95.0)

The new `statsmodels_outliers_influence` module includes leverage, internal
and external studentized residuals, Cook's D, DFFITS, DFBETAS, PRESS,
leave-one-out variance and coefficients, covariance ratios, adjusted outlier
p-values, and variance inflation factors (VIF). All procedures are exported
through `use statsmodels`. A standalone GNU Fortran 2008 reference suite
compares 103 models with independent Python statsmodels 0.14.6 results,
including high-leverage points, outliers and a range of multiple-testing
corrections. Both original and portable variants pass.

Run `bash tools/verify_outliers_influence_gfortran.sh` and read
[`docs/CONTINUATION_0.95.0.md`](docs/CONTINUATION_0.95.0.md).

---

## Structural-stability and RESET diagnostics (v0.94.0)

The new `statsmodels_stability` module implements OLS residual CUSUM,
Hansen parameter-stability statistics and Ramsey RESET (fitted values,
regressor powers, and principal-component augmentation; F/chi-square and
HC0-HC3 covariance options). **1,134 statsmodels 0.14.6 reference cases**
pass for both FPM variants; prior robust/weighted/ANOVA/power suites remain
passing. Run `bash tools/verify_stability_gfortran.sh`.

Complete documentation: [`docs/CONTINUATION_0.94.0.md`](docs/CONTINUATION_0.94.0.md).

## Robust trimmed and Winsorized inference (v0.93.0)

The new `statsmodels_robust_compare` module implements one-sample
trimmed and Winsorized statistics, t-tests, confidence intervals, robust
scale transforms, column-wise summaries, and paired/independent Yuen-style
robust comparisons. The one-sample methods match Python statsmodels 0.14.6;
the Yuen-Welch independent-sample extension is independently validated
against SciPy. **1,135 numerical reference cases** pass in both FPM variants
under strict GNU Fortran 2008 checks. Run `bash tools/verify_robust_compare_gfortran.sh`.

Full documentation: [`docs/CONTINUATION_0.93.0.md`](docs/CONTINUATION_0.93.0.md).

## Weighted descriptive statistics, mean comparisons and equivalence (v0.92.0)

The new `statsmodels_weightstats` module implements frequency-weighted
moments, multivariate covariance and correlation, SAS-style weighted
quantiles, one-sample weighted t/z tests and confidence intervals,
independent pooled and unequal-variance mean comparisons, and one-sample,
independent-sample and paired TOST equivalence tests. Standalone Fortran
2008 numerical tests pass 1,150 reference cases generated by Python
statsmodels 0.14.6. Run `bash tools/verify_weightstats_gfortran.sh`.
Full documentation: [`docs/CONTINUATION_0.92.0.md`](docs/CONTINUATION_0.92.0.md).

---

## One-way ANOVA, scale tests and equivalence (v0.91.0)

The `statsmodels_oneway` module implements classical, Welch and Brown-Forsythe
one-way ANOVA, trimmed and Winsorized variants, Levene-type spread tests, and
one-way equivalence tests and power using the noncentral F distribution.
Supports raw observations with group labels, a column-oriented matrix interface,
and summary statistics.  Both FPM variants pass 1,110 Python statsmodels 0.14.6
reference cases; run `bash tools/verify_oneway_gfortran.sh`.
Full documentation: [`docs/CONTINUATION_0.91.0.md`](docs/CONTINUATION_0.91.0.md).

---

## Poisson rate inference (v0.90.0)

The standalone Fortran 2008 `statsmodels_rates` module implements exact, mid-p,
score and Wald inference for one and two Poisson event rates, including unequal
exposures, rate differences and ratios, unconditional E-tests, confidence
intervals and equivalence TOST. It has no external numerical dependencies.
Both FPM variants pass 11,230 Python statsmodels 0.14.6 reference cases; run
`bash tools/verify_rates_gfortran.sh`. See
[`docs/CONTINUATION_0.90.0.md`](docs/CONTINUATION_0.90.0.md).

---

## Proportion confidence intervals and tests (v0.89.0)

The standalone `statsmodels_proportion` module implements one-proportion
Wilson, Agresti–Coull, Clopper–Pearson and Jeffreys confidence intervals,
exact binomial and z-tests, and two-sample difference, risk-ratio and odds-ratio
confidence intervals and hypothesis tests. Both exact and z-based one-sample
and two-sample equivalence tests (TOST) are supported. Both FPM variants pass
1,768 independently generated statsmodels 0.14.6 numerical reference cases;
run `bash tools/verify_proportion_gfortran.sh`. See
[`docs/CONTINUATION_0.89.0.md`](docs/CONTINUATION_0.89.0.md).

---

## Empirical likelihood inference (v0.88.0)

The standalone Fortran 2008 `statsmodels_emplike` module implements
nonparametric empirical-likelihood ratio tests for means, population variances,
Pearson correlations and OLS regression coefficients (joint or profiled tests).
A general estimating-equation solver returns observation weights, dual
multipliers, likelihood-ratio statistics and asymptotic p-values. Tested against
90 independently computed statsmodels 0.14.6 references; run
`bash tools/verify_emplike_gfortran.sh`. See
[`docs/CONTINUATION_0.88.0.md`](docs/CONTINUATION_0.88.0.md).

---

## Statistical power and sample-size planning (v0.87.0)

The independent `statsmodels_power` module adds one-/two-sample t and normal
power, generic F, balanced ANOVA, and chi-square goodness-of-fit power, with
noncentral-distribution calculations and bracketing sample-size solvers.
All routines are exposed by `use statsmodels`. Validated against 1,891
reference cases from Python statsmodels 0.14.6. Run
`bash tools/verify_power_gfortran.sh` and see
[`docs/CONTINUATION_0.87.0.md`](docs/CONTINUATION_0.87.0.md).

---

## Multiple-testing corrections (v0.86.0)

The standalone `statsmodels_multitest` module implements `multipletests`,
`fdrcorrection`, and `fdrcorrection_twostage` with Bonferroni, Šidák,
Holm/ Holm–Šidák, Hochberg, Hommel, Benjamini–Hochberg, Benjamini–Yekutieli,
and two-stage BH/BKY. Stable sorting, alpha thresholds, stepwise adjusted
p-values, and FDR stage diagnostics match statsmodels 0.14.6 across 1,044
independent reference configurations. Use through `use statsmodels`.
Run `bash tools/verify_multitest_gfortran.sh`; details in
[`docs/CONTINUATION_0.86.0.md`](docs/CONTINUATION_0.86.0.md).

---

## Meta-analysis pooling and effect sizes (v0.84.0)

`statsmodels_meta_analysis` implements `combine_effects` for fixed effects and
random effects (DerSimonian–Laird or Paule–Mandel), Cochran's Q, I², H²,
normal/t confidence intervals, HKSJ scale-adjusted intervals and individual
study weights. `effectsize_smd` computes bias-corrected standardized mean
differences; `effectsize_2proportions` provides risk differences, log risk ratios,
log odds ratios, and arcsine differences with continuity corrections. All
routines are available through `use statsmodels`. Run
`bash tools/verify_meta_analysis_gfortran.sh` and see
[`docs/CONTINUATION_0.84.0.md`](docs/CONTINUATION_0.84.0.md).


## Causal mediation analysis (v0.83.0)

`statsmodels_mediation` provides `mediation_fit`, with Gaussian, binomial-logit,
and Poisson regression for both the mediator and outcome. Supports optional
exposure–mediator interaction, simulation-based ACME/ADE, percentile intervals,
parametric coefficient draws and nonparametric bootstrap. The same functions
are exported from the public `statsmodels` module. Run
`bash tools/verify_mediation_gfortran.sh` to verify eight Python-reference
cases and two bootstrap comparisons. See `docs/CONTINUATION_0.83.0.md`.

## New in v0.81.0: copula dependence models

The `statsmodels_copula` module implements Gaussian and Student-t copulas
(multivariate density/simulation), and bivariate Clayton, Frank, and Gumbel
copulas (density, CDF, conditional sampling, Kendall-tau fitting, and
maximum pseudo-likelihood with fixed Student-t degrees of freedom).
Run `bash tools/verify_copula_gfortran.sh`; documentation:
[`docs/CONTINUATION_0.81.0.md`](docs/CONTINUATION_0.81.0.md).

---

## New in v0.79.0: instrumental variables and GMM

## Structural VAR (SVAR) identification (v0.80.0)

The `statsmodels_svar` module implements A/B restricted structural vector autoregression.
It reuses the existing reduced-form `var_fit` and exports `svar_fit`, `svar_fit_from_var`,
and `svar_results` through the public `statsmodels` module. Available results include
structural Gaussian likelihood, identification rank diagnostics, structural impulse
responses (`irf`) and shock forecast-error variance shares (`fevd`).

**Validation:** `bash tools/verify_svar_gfortran.sh` (20 statsmodels 0.14.6
reference cases). Example: `example/svar_identification.f90`. Details and limitations:
`docs/CONTINUATION_0.80.0.md`.


The new standalone `statsmodels_iv_gmm` module implements `IV2SLS`, closed-form
one-/two-/iterated `LinearIVGMM`, and callback-based nonlinear `IVGMM`. Supports
HC0/HC1, Bartlett HAC and homoscedastic weighting, sandwich covariance,
Hansen J tests, and rank-checked Cholesky solves. Validated against **21
independent Python statsmodels 0.14.6 reference cases** in both packages.
Run `bash tools/verify_iv_gmm_gfortran.sh`; details in
`docs/CONTINUATION_0.79.0.md`.

---

## New in v0.78.0: mixed-frequency DynamicFactorMQ

The `statsmodels_dynamic_factor_mq` module implements a common-factor VAR
state-space model for monthly and quarterly series (with 1–2–3–2–1 quarterly
aggregation), arbitrary missing observations, ragged-edge Kalman nowcasts,
state smoothing, Gaussian likelihood, expectation-maximization estimation,
and joint multistep forecast covariance. Run
`bash tools/verify_dynamic_factor_mq_gfortran.sh` and see
`docs/CONTINUATION_0.78.0.md` for details.

# statsmodels-fortran v0.77.0 — VARMAX vector ARMA models

## v0.126.0: SCAD-penalized generalized estimating equations

`statsmodels_gee` adds `gee_fit_regularized` (alias `gee_scad_fit`) and
`gee_regularized_results`, implementing local quadratic approximation of the
SCAD nonconvex penalty for Gaussian, Bernoulli-logit, and Poisson-log GEE.
It supports independent and exchangeable working correlations, fixed link
offsets, cluster sandwich covariance, coefficient selection, convergence
history, and optional fixed dispersion. This is a port of
`statsmodels.genmod.generalized_estimating_equations.GEE.fit_regularized`
for canonical links. All coefficients (including an explicit intercept) are
penalized, as in the Python reference.

```fortran
fit = gee_fit_regularized(y, x, groups, 0.08_dp, family='poisson', &
                          cov_struct='exchangeable', max_iter=200)
```

See `example/gee_regularized_example.f90` and
`docs/CONTINUATION_0.126.0.md`. Verify with
`bash tools/verify_gee_regularized_gfortran.sh`.


Adds `statsmodels.tsa.statespace.varmax.VARMAX` with vector AR, MA and ARMA
models (orders through 3), optional exogenous regressors and deterministic
trends, full/diagonal innovation covariance, measurement error, missing
observations, Kalman filtering and smoothing, Gaussian maximum-likelihood
estimation, and joint cross-variable/cross-horizon forecast uncertainty.
**25 independent statsmodels 0.14.6 fixed-parameter cases and nine
SciPy-based MLE comparisons pass** in both variants.

Run `bash tools/verify_varmax_gfortran.sh` or
`fpm run --example varmax_forecast`. Documentation:
[`docs/CONTINUATION_0.77.0.md`](docs/CONTINUATION_0.77.0.md).

---

# statsmodels-fortran v0.76.0 — Multivariate dynamic factor models

New `statsmodels.tsa.statespace.dynamic_factor.DynamicFactor` family, with
static and dynamic factors (VAR orders 0–3), scalar/diagonal/full observation
error covariance, separate AR and joint VAR observation error dynamics,
optional exogenous regressors, Kalman filtering and smoothing, NaN missing
data, stationary or known initialization, parameter MLE, and full joint
cross-horizon forecast uncertainty. **26 independent Python statsmodels 0.14.6
reference cases and eight likelihood-optimization comparisons pass** in both
FPM variants. The new Fortran 2008 module is standalone and requires no
additional libraries.

Run `bash tools/verify_dynamic_factor_gfortran.sh` or
`fpm run --example dynamic_factor_forecast`. Full description and limitations:
[`docs/CONTINUATION_0.76.0.md`](docs/CONTINUATION_0.76.0.md).

---

# statsmodels-fortran v0.75.0 — Gaussian Markov-switching models

Added `markov_regression_fit` and `markov_autoregression_fit` for Gaussian
MarkovRegression and MarkovAutoregression with up to six regimes and up to
four AR lags. Includes Hamilton filtering, Kim smoothing, fixed-parameter
likelihoods, EM parameter fitting, shared/switching regime coefficients and
variances, and unconditional mixture forecasts for Markov regression.
**21 independently generated statsmodels 0.14.6 reference cases** and
**five synthetic-data MLE comparisons** pass in both FPM variants. The
Python AR(2+) switching-variance broadcasting behavior is reproduced by
default, with an option to request mathematically aligned current-regime
variance instead.

Run `bash tools/verify_markov_switching_gfortran.sh` or
`fpm run --example markov_switching_forecast`. For a full API description,
validation, and limitations, see
[`docs/CONTINUATION_0.75.0.md`](docs/CONTINUATION_0.75.0.md).

---

# statsmodels-fortran v0.74.0 — Stochastic cycles and Fourier seasonality

Extended the `UnobservedComponents` structural state-space family with a
stochastic two-state rotating cycle (optionally damped) and trigonometric
frequency-domain seasonality with configurable harmonics, optionally stochastic.
The existing Kalman filtering/smoothing, Gaussian likelihood, estimation,
missing observations, and full forecast covariance are reused.
**16 independent Python statsmodels 0.14.6 fixed-parameter cases** and
**two new optimized-likelihood comparisons** pass alongside the previous
structural-model regression tests in both FPM package variants.

Run `bash tools/verify_structural_cycle_gfortran.sh` or
`fpm run --example structural_cycles_forecast`. API, models, and limitations:
[`docs/CONTINUATION_0.74.0.md`](docs/CONTINUATION_0.74.0.md).

---

# statsmodels-fortran v0.73.0 — Structural time-series models

New `statsmodels.tsa.statespace.structural.UnobservedComponents`-style
`unobserved_components_fit`, supporting local level, local linear trend,
smooth trend, random walk, and additive deterministic or stochastic dummy
seasonality. Includes Gaussian Kalman filtering and backward state smoothing,
approximate diffuse or known initialization, missing data, maximum-likelihood
variance estimation, and joint multistep forecast covariance and normal
intervals. Both FPM variants have the same dependency-free Fortran 2008
module, **20 independent statsmodels 0.14.6 fixed-parameter reference cases
and six ML optimizer reference cases**.

Run `bash tools/verify_structural_gfortran.sh` or
`fpm run --example structural_forecast`. Full details in
[`docs/CONTINUATION_0.73.0.md`](docs/CONTINUATION_0.73.0.md).

---

# statsmodels-fortran v0.72.0 — Linear state-space exponential smoothing

New `statsmodels.tsa.statespace.exponential_smoothing.ExponentialSmoothing`-style
`ss_exponential_smoothing_fit`, with a scalar Kalman filter, backward
information smoother, concentrated Gaussian likelihood, free-parameter
estimation, additive trends / damped trends / seasonal states, NaN missing
values, and forecasts with pointwise normal intervals and full covariance.
The independent numerical checks include **18 Python statsmodels 0.14.6
fixed-parameter reference cases** and **4 MLE likelihood comparisons**.
Both FPM variants provide the same standalone Fortran 2008 module.

Run `bash tools/verify_ss_exponential_smoothing_gfortran.sh`, or
`fpm run --example ss_exponential_smoothing_forecast`. Full details in
[`docs/CONTINUATION_0.72.0.md`](docs/CONTINUATION_0.72.0.md).

---

# statsmodels-fortran v0.71.0 — Theta forecasting

New `statsmodels.tsa.forecasting.theta.ThetaModel`-style OLS/SES Theta
forecaster with classical seasonal decomposition, a lag-period ACF seasonality
test (with optional first differencing), additive and multiplicative seasonal
patterns, and forecasts using arbitrary theta values. The standalone Fortran
implementation is validated against **13 independent statsmodels 0.14.6**
numerical reference fixtures, including forecast components and multiple
forecast horizons.

Run `bash tools/verify_theta_gfortran.sh` or
`fpm run --example theta_forecast`. See
[`docs/CONTINUATION_0.71.0.md`](docs/CONTINUATION_0.71.0.md).

---

# statsmodels-fortran v0.70.0 — Holt–Winters and ETS exponential smoothing

New `statsmodels.tsa.holtwinters.ExponentialSmoothing`-style
`holt_winters_fit` estimator for simple, trend, damped and seasonal smoothing,
and `statsmodels.tsa.exponential_smoothing.ets.ETSModel`-style `ets_fit` for
additive/multiplicative innovations state-space models and Gaussian ML.
Supports known, heuristic and estimated initial states, fitted values, filtered
states, numerical optimization, likelihood and forecasting. The portable
Fortran implementation has **18 independently generated statsmodels 0.14.6**
numerical reference cases, including forecasts and likelihoods.

Run `bash tools/verify_exponential_smoothing_gfortran.sh` or
`fpm run --example exponential_smoothing_forecast`. See
[`docs/CONTINUATION_0.70.0.md`](docs/CONTINUATION_0.70.0.md).

---

# statsmodels-fortran v0.69.0 — Principal component analysis (PCA)

New `statsmodels.multivariate.pca.PCA`-style estimator `pca_fit`, with
series-weighted principal components, two-stage GLS PCA, and missing-data
options (`drop-row`, `drop-col`, `drop-min`, `fill-em`). Returns eigenvalues,
explained-variance proportions, factor scores, loadings, projections,
R-squared and Bai–Ng information criteria. The eigendecomposition is
implemented in portable Fortran; the `svd` and `nipals` methods are not yet
implemented and are explicitly rejected.

Numerical references are generated with Python statsmodels 0.14.6. Run
`bash tools/verify_pca_gfortran.sh` and `fpm run --example pca_multivariate`.
See [`docs/CONTINUATION_0.69.0.md`](docs/CONTINUATION_0.69.0.md).

---

# statsmodels-fortran v0.68.0 — Factor analysis (principal axes and ML)

This version introduces `statsmodels.multivariate.factor.Factor`-style
exploratory factor analysis, with `factor_fit` and `factor_fit_corr` for
raw observations or a supplied correlation matrix.

- **Principal-axis** extraction (`method='pa'`) with SMC or unit
  communality initialization and iterative eigendecomposition.
- **Maximum-likelihood** factor extraction (`method='ml'`) using a
  deterministic PA start, analytic-gradient BFGS and IC3-like rotation.
- **Rotations**: varimax, quartimax, biquartimax, equamax, promax;
  Bartlett and regression factor-score coefficients and scores.
- Frozen numerical comparisons with Python statsmodels 0.14.6, covering
  uniquenesses, ML objective, rotation loadings, and scoring coefficients.

Run `bash tools/verify_factor_gfortran.sh` and
`fpm run --example factor_analysis`. See
[`docs/CONTINUATION_0.68.0.md`](docs/CONTINUATION_0.68.0.md).

---

# statsmodels-fortran v0.67.0 — MANOVA and Bayesian mixed GLMs

Two new algorithm families were added:

- `manova_fit(y, x, l, m, c)` / `manova_mv_test`: multivariate linear
  hypothesis tests `L B M = C` from `statsmodels.multivariate.manova.MANOVA`,
  reporting Wilks, Pillai, Hotelling–Lawley, and Roy statistics with approximate
  F-tests and p-values.
- `binomial_bayes_mixed_glm_fit` and `poisson_bayes_mixed_glm_fit`:
  posterior-mode Bayesian GLMMs corresponding to `statsmodels.genmod.bayes_mixed_glm`
  `fit_map`. Gaussian fixed-effect priors and log-random-effect-SD priors;
  arbitrary random-effect design `z(n,q)` with shared variance classes `ident(q)`;
  analytic gradients/Hessians, damped-Newton optimization, Laplace covariance,
  and fixed-only/conditional predictions. Variational Bayes (`fit_vb`) is not included.

Both modules are dependency-free standard Fortran 2008, with numerical reference
fixtures generated by Python statsmodels 0.14.6.

Run `bash tools/verify_manova_bayes_glmm_gfortran.sh` or
`fpm run --example manova_multivariate` and
`fpm run --example bayesian_mixed_glm`.

See [`docs/CONTINUATION_0.67.0.md`](docs/CONTINUATION_0.67.0.md).

---

# statsmodels-fortran v0.65.0 — Grouped-data models and MixedLM

This release adds **three new regression estimators**, extending coverage of
`statsmodels.discrete.conditional_models` and `statsmodels.regression.mixed_linear_model`:

- `conditional_logit_fit(y,x,groups,offset,...)`: **ConditionalLogit** with an exact
  dynamic-programming likelihood, analytic gradient/Hessian, covariance, and
  within-group fitted probabilities.  Do not include an intercept column.
- `conditional_poisson_fit(y,x,groups,offset,...)`: **ConditionalPoisson** using
  the within-group multinomial conditional likelihood, analytic inference,
  and fitted conditional expected counts.  Do not include an intercept column.
- `mixedlm_fit(y,x,groups,reml,...)`: **Gaussian random-intercept MixedLM**,
  with profiled ML/REML, fixed-effect standard errors, variance components,
  random-intercept BLUPs and marginal/conditional predictions.  Include an
  intercept column in `x` if desired.

All three have frozen reference comparisons against Python statsmodels 0.14.6
and are exported by the umbrella `statsmodels` module.

Run `bash tools/verify_conditional_mixedlm_gfortran.sh` or the examples
`fpm run --example conditional_grouped` and
`fpm run --example mixedlm_random_intercept`.

See [`docs/CONTINUATION_0.65.0.md`](docs/CONTINUATION_0.65.0.md).

---

# statsmodels-fortran v0.64.0 — Competing risks and GEE

This release expands coverage of **new statsmodels algorithms** rather than
adding more bootstrap/checkpoint infrastructure:

- `cumincidence_right` (`statsmodels.duration.CumIncidenceRight`): Aalen–Johansen
  cause-specific cumulative incidence under independent right censoring,
  Dinse–Larson-style standard errors, optional frequency weights, and prediction
  on an observed-time grid including censor-only times.
- `gee_fit` (`statsmodels.GEE`): correlated Gaussian (identity), Bernoulli
  (logit), and Poisson (log) regression with independence/exchangeable
  working correlation, cluster-robust and model-based covariance, offsets,
  arbitrary integer group labels, and predictions. Supply an intercept column
  explicitly if desired.

See [`docs/CONTINUATION_0.64.0.md`](docs/CONTINUATION_0.64.0.md).
Run `bash tools/verify_duration_gee_gfortran.sh` or the examples
`fpm run --example competing_risks` and `fpm run --example gee_correlated`.

## Prior release: v0.63.0 — Survival and duration algorithms

New statistical methods from `statsmodels.duration`: Kaplan–Meier survival
estimation with Greenwood standard errors, two-group log-rank tests, and Cox
proportional-hazards regression with Breslow/Efron ties, stratification,
delayed entry, and offsets. These additions are independent of the earlier
count-model bootstrap work.

See [`docs/CONTINUATION_0.63.0.md`](docs/CONTINUATION_0.63.0.md).
Run `bash tools/verify_duration_gfortran.sh` or
`fpm run --example survival_duration`.

---

# statsmodels-fortran v0.62.0 — Durable adaptive joint-bootstrap region checkpoints

Adaptive multivariate joint-bootstrap confidence regions now support
cross-process checkpoint-and-resume of the **entire scheduler**, including
inserted candidate midpoints, confidence-sequence certification,
per-null random-number states and failed refits. It accepts a larger global
simulation budget on restart while retaining all earlier simulations.
Existing nonadaptive checkpoints and inference defaults remain intact.

See [`docs/CONTINUATION_0.62.0.md`](docs/CONTINUATION_0.62.0.md).
Run `bash tools/verify_count_joint_adaptive_checkpoint_gfortran.sh` for the
cross-process tests, or `fpm run --example count_joint_adaptive_checkpoint -- init`
and then `-- resume` from the same working directory.

---

# statsmodels-fortran v0.61.0 — Adaptive multivariate joint-bootstrap regions

Adds adaptive in-memory continuation of joint restricted wild-cluster draws,
anytime-valid Monte Carlo decision bounds with optional simultaneous allocation,
and certified-edge midpoint refinement for caller-supplied candidate graphs.
Existing joint-region calls remain unchanged. Run
`bash tools/verify_count_joint_adaptive_gfortran.sh` and
`fpm run --example count_joint_adaptive_region`.
See [`docs/CONTINUATION_0.61.0.md`](docs/CONTINUATION_0.61.0.md).

---

# statsmodels-fortran v0.60.0 — Studentized joint count-regression bootstrap and checkpoints

Adds refitted cluster-sandwich studentization and durable checkpoints for joint
ZIP/ZINB/hurdle bootstrap tests and their supplied-grid confidence regions.
See [`docs/CONTINUATION_0.60.0.md`](docs/CONTINUATION_0.60.0.md).

# statsmodels-fortran v0.59.0 — Joint count-regression restrictions

The new release adds joint Wald tests, null-constrained nonlinear wild-cluster
bootstrap tests, and confidence-region membership for matrices of linear
restrictions on zero-inflated and hurdle count-model coefficients. See
[`docs/CONTINUATION_0.59.0.md`](docs/CONTINUATION_0.59.0.md).

Run `bash tools/verify_count_joint_gfortran.sh` or
`fpm run --example count_joint_restrictions`.

# statsmodels-fortran v0.58.0 — Wild-cluster bootstrap checkpointing

Persistent cross-process checkpointing for restricted-null wild-cluster bootstrap,
including score, coefficient, and studentized nonlinear refits, and cached
per-null restart of restricted-wild confidence-set inversion. See
[`docs/CONTINUATION_0.58.0.md`](docs/CONTINUATION_0.58.0.md).

```sh
bash tools/verify_count_wild_checkpoint_gfortran.sh
fpm test
fpm run --example count_wild_checkpoint -- init
fpm run --example count_wild_checkpoint -- resume
```

---

# statsmodels-fortran v0.55.0 — Global bootstrap simulation budgets

Add `max_total_reps` to adaptive, simultaneous, certification-aware parametric LR
confidence-set inversion. A shared simulation budget now covers initial nulls,
continuation batches, and midpoint nulls, while retaining each `max_reps`
per-null limit and certification requirements.

```fortran
ci = fit%parametric_lr_confidence_set(4, grid, &
    n_reps=19, max_reps=39, batch_reps=10, &
    adaptive_reps=.true., mc_control='simultaneous', &
    certification_aware=.true., max_total_reps=120, &
    boundary_tol=0.02_dp, max_refinements=2)
print *, ci%n_total_simulations, ci%total_reps_remaining
print *, ci%n_budget_skipped_refinements, ci%n_blocked_boundaries
```

The preceding v0.54.0 behavior is unchanged when the new argument is omitted.
See [`docs/CONTINUATION_0.55.0.md`](docs/CONTINUATION_0.55.0.md) for
formulas, validation, limitations, and the complete result interface.

Run `fpm test` and `fpm run --example count_parametric_global_budget`.

---

# statsmodels-fortran v0.54.0 — Certification-aware confidence-set refinement

Opt into `certification_aware=.true.` with `adaptive_reps=.true.` and
`mc_control='simultaneous'` to resample ambiguous boundary candidates
before proposing new nulls, and to construct confidence-set brackets only
from *MC-certified* opposite decisions. The previous provisional behavior
remains the default. See
[`docs/CONTINUATION_0.54.0.md`](docs/CONTINUATION_0.54.0.md).

```fortran
ci = fit%parametric_lr_confidence_set(4, grid, &
    n_reps=19, max_reps=39, batch_reps=10, &
    adaptive_reps=.true., mc_control='simultaneous', &
    certification_aware=.true., boundary_tol=0.02_dp)
print *, ci%n_priority_batches, ci%n_blocked_boundaries
print *, ci%accepted, ci%provisional_accepted
```

Run `fpm run --example count_parametric_certified_refinement`.

---

# statsmodels-fortran v0.53.0 — Simultaneous Monte Carlo inference

**v0.53.0** adds `mc_control='simultaneous'` to adaptive
`fit%parametric_lr_confidence_set(...)` for ZIP, ZINB-2 and hurdle models.
Each proposed null, including adaptively refined boundary nulls, receives
an anytime-valid per-null confidence sequence using a summable global
Monte Carlo risk budget, a stable null-evaluation ID, and a distinct
reproducible random stream. Certified accepted/rejected decisions are
reported separately from unresolved grid classifications. The default
`mc_control='pointwise'` remains backward compatible.

```fortran
ci = fit%parametric_lr_confidence_set(4, null_grid, &
    adaptive_reps=.true., n_reps=199, max_reps=1999, &
    batch_reps=100, mc_control='simultaneous', mc_error_rate=0.05_dp)
print *, ci%mc_null_error_rate, ci%mc_evaluation_order
print *, ci%mc_certified_accept, ci%mc_certified_reject
```

Read [`docs/CONTINUATION_0.53.0.md`](docs/CONTINUATION_0.53.0.md)
for statistical assumptions, numerical tests, and Monte Carlo versus
model-level confidence caveats. Run `fpm run --example count_parametric_simultaneous_mc`.

---

# statsmodels-fortran v0.52.0 — Anytime-valid Monte Carlo confidence sequences

**v0.52.0** adds beta-binomial mixture confidence sequences as the default
adaptive parametric-bootstrap stopping rule. Set `mc_sequence='hoeffding'`
to retain the previous look-corrected bounds, and `mc_error_rate=...`
(default 0.05) to control pointwise Monte Carlo miscoverage. See
[`docs/CONTINUATION_0.52.0.md`](docs/CONTINUATION_0.52.0.md).

The `parametric_lr_confidence_set(...)` method for ZIP, ZINB-2, and hurdle
Poisson/NB2 can now allocate extra simulated-response LR refits **only at
Monte Carlo-ambiguous null hypotheses**. Set `adaptive_reps=.true.`,
`n_reps` (pilot attempts), `max_reps` (per-null cap), and `batch_reps`
(increment per look). Earlier simulations, RNG states and null fits are
cached, not recomputed. Results report attempted simulation counts and
conservative look-adjusted uncertainty bounds.

```fortran
ci = fit%parametric_lr_confidence_set(4, null_grid, &
    n_reps=39, seed=12345, adaptive_reps=.true., &
    max_reps=399, batch_reps=40)
print *, ci%n_reps_used, ci%n_total_simulations
print *, ci%decision_uncertain, ci%n_budget_exhausted
```

The fixed-simulation API is unchanged when `adaptive_reps` is omitted.
Monte Carlo uncertainty and failed nonlinear refits must be reviewed before
using inverted confidence limits. See
[`docs/CONTINUATION_0.51.0.md`](docs/CONTINUATION_0.51.0.md).

```bash
fpm test
fpm run --example count_parametric_adaptive_reps
```

---

# statsmodels-fortran v0.50.0 — Parametric LR confidence sets and Monte Carlo diagnostics

Adds `cov_type='cluster2'` with `groups=...`, `groups2=...` to ZIP, ZINB-2,
hurdle Poisson, and hurdle NB2 fits. Inference uses inclusion-exclusion
`V_1 + V_2 - V_intersection`, with optional CR1 correction applied separately
to each dimension, and a `min(G1,G2)-1` Student-t reference heuristic. Partial
and joint marginal-effect standard errors automatically use the full two-way
covariance.

For **one-way** clustered fits, `fit%wild_bootstrap(...)` computes fast
Rademacher score-multiplier p-values and confidence intervals for coefficients;
`effects%wild_bootstrap_joint(...)` does the same for joint average marginal
effects. This procedure does **not** refit a restricted model and is not a
full finite-cluster wild bootstrap. See
[`docs/CONTINUATION_0.46.0.md`](docs/CONTINUATION_0.46.0.md).

Try `fpm test` and `fpm run --example count_twoway_wild`, or use
`bash tools/verify_gfortran.sh` when FPM is unavailable.

---

# statsmodels-fortran v0.43.0 — joint count/zero marginal effects

Adds total unconditional-mean marginal effects for covariates occurring in
both the zero and count equations of ZIP/ZINB-2 and hurdle Poisson/NB2.
Specify paired fitted-design columns using
`fit%joint_marginal_effects(count_design, count_columns=[...], gate_columns=[...])`.
The returned `count_marginal_effects` includes `ame_joint`, `ame_se_joint`,
`ame_ci_lower_joint`, `ame_ci_upper_joint`, pointwise joint effects, and
full-covariance delta-method confidence intervals. Separate partial effects
remain available. Non-identical count/gate column ordering is supported.
See [`docs/CONTINUATION_0.43.0.md`](docs/CONTINUATION_0.43.0.md).

```fortran
! Given a successfully fitted hurdle model and a common design X:
effects = fit%joint_marginal_effects(X, count_columns=[2,3],gate_columns=[2,3])
print *, effects%ame_joint, effects%ame_se_joint
print *, effects%ame_ci_lower_joint, effects%ame_ci_upper_joint
```

Try `fpm test` and `fpm run --example hurdle_nb_zero`, or run
`bash tools/verify_gfortran.sh` when FPM is unavailable.

---

# statsmodels-fortran v0.42.0 — NB2 zero-hurdle and marginal-effect inference

This release extends hurdle Poisson/NB2 regression with an optional NB2 **zero**
process (`zero_dist='negbin'`) and adds delta-method standard errors and normal
confidence intervals for pointwise and average marginal effects in ZIP, ZINB,
and hurdle models. The default censored-Poisson zero process is unchanged.

Two independent positive dispersion parameters are fitted when both hurdle
components are NB2. The reported parameter ordering follows
`[zero coefficients, zero alpha (when NB2), count coefficients, count alpha (when NB2)]`.
An intercept-only NB2 zero process with a constant offset is rejected because its
dispersion parameter is not identifiable. See
[`docs/CONTINUATION_0.42.0.md`](docs/CONTINUATION_0.42.0.md) for formulas, API,
reproducible Python reference comparisons, uncertainty limitations, and examples.

```fortran
fit = hurdle_negative_binomial_fit(y, x, zero_dist='negbin')
if (fit%status == 0) then
    effects = fit%marginal_effects(x, confidence_level=0.95_dp)
    print *, effects%ame_count, effects%ame_se_count
    print *, effects%ame_ci_lower_count, effects%ame_ci_upper_count
end if
```

Try `fpm test` and `fpm run --example hurdle_nb_zero`, or
`tools/verify_gfortran.sh` when FPM is unavailable.

---

# statsmodels-fortran v0.40.0 — Count distributions, diagnostics, and model comparison

Extends the v0.39.0 ZIP and ZINB-2 maximum-likelihood estimators with
**full count-probability tables**, arbitrary-count PMF/log-PMF/CDF predictions,
Pearson and randomized quantile residuals, PIT intervals, zero-count calibration,
per-observation log scores, and AIC/BIC comparisons against ordinary Poisson
and NB2 regressions. No existing estimator interface was changed.

Use `fpm test` and `fpm run --example zero_inflated_models`; see
[release notes](docs/CONTINUATION_0.40.0.md) for new APIs and limitations.

---

# statsmodels-fortran v0.39.0 — ZIP and ZINB-2 regression

Adds maximum-likelihood **zero-inflated Poisson (ZIP)** and **zero-inflated
negative binomial (ZINB-2)** regression, including separate logit inflation
predictors, optional offset/exposure, analytic scores, observed-Hessian
covariance and new-data mean/zero-probability/variance predictions. Previous
Poisson GLM, NB2 and other model APIs are unchanged.

`zero_inflated_poisson_fit` and `zero_inflated_negative_binomial_fit` return
`zero_inflated_results`, available from `use statsmodels` or
`use statsmodels_zero_inflated`. See [v0.39.0 release notes](docs/CONTINUATION_0.39.0.md),
`test/test_zero_inflated.f90`, and `tools/reference_zero_inflated.py`.

```sh
fpm build
fpm test
fpm run --example zero_inflated_models
```

---

# statsmodels-fortran v0.38.0 — Ordered Logit and Ordered Probit

Adds proportional-odds Ordered Logit and ordered-normal Probit maximum-likelihood
estimators with threshold estimates, observed-Hessian standard errors,
class probabilities and expected ordinal predictions. Categories are coded
0,...,J-1, with no explicit constant column in the design matrix. Both
integer and real-valued integer-coded responses are accepted. Previous APIs
are unchanged. See [v0.38.0 release notes](docs/CONTINUATION_0.38.0.md).

```sh
fpm build
fpm test
fpm run --example ordered_regression
```

---

# statsmodels-fortran v0.37.0 — discrete regression (Probit and NB2)

Adds `probit_fit` for Bernoulli responses with a standard-normal link, and
`negative_binomial_fit` for NB2 count regression with a log link and an
**estimated** dispersion parameter, `alpha`. Fits use analytic scores,
damped BFGS maximum likelihood, and an observed-information covariance
estimated by finite differences of the analytic score. Asymptotic z tests,
AIC/BIC, response predictions, conditional variances, and convergence status
are provided. Existing APIs are unchanged.

The NB2 parameter vector is `[beta, alpha]` (the optimizer internally
works with `log(alpha)`). A positive dispersion interior MLE is required;
Poisson-boundary cases may return nonconvergence rather than a forced fit.

See [v0.37.0 release notes](docs/CONTINUATION_0.37.0.md).

```sh
fpm build
fpm test
fpm run --example discrete_models
```

---

# statsmodels-fortran v0.35.0 — mixed-variable kernel regression and KDE

Adds `var_type='c'/'u'/'o'` combinations to `kernel_reg_fit` and
`kde_multivariate_fit`: Gaussian, Aitchison–Aitken, and Wang–Ryzin
kernels, respectively. KDE supports mixed PDF/CDF, and both regression
and KDE support mixed leave-one-out bandwidth cross-validation. Existing
continuous-only calls remain compatible. Frozen numerical comparisons use
Python statsmodels 0.14.6. For important categorical bandwidth and
marginal-effect limitations, see
[the v0.35.0 release notes](docs/CONTINUATION_0.35.0.md).

```sh
fpm test
fpm run --example mixed_kernels
```

---

# statsmodels-fortran v0.34.0 — cross-validated kernel bandwidths

Adds `bw_method='cv_ls'` for continuous KernelReg (local constant and local
linear), and `bw_method='cv_ml'` or `'cv_ls'` for continuous multivariate KDE.
Provides optimized CV scores and iteration diagnostics while retaining fixed
and normal-reference bandwidths. Tests compare results with Python statsmodels
0.14.6. See [v0.34.0 release notes](docs/CONTINUATION_0.34.0.md).

```sh
fpm run --example kernel_bandwidth_cv
```

---

# statsmodels-fortran v0.33.0 — continuous kernel regression and multivariate KDE

## v0.33.0: Continuous kernel regression and multivariate KDE

`kernel_reg_fit(y, x, bw, reg_type='ll'/'lc', xvals=...)` implements
Gaussian product-kernel local-linear and local-constant regression for
continuous predictors, with optional prediction gradients.
`kde_multivariate_fit(x, bw=...)` provides product-Gaussian PDF and joint CDF
evaluation for continuous variables. See
[docs/CONTINUATION_0.33.0.md](docs/CONTINUATION_0.33.0.md).
The default bandwidth uses a normal-reference rule; statsmodels KernelReg
uses CV by default, which is not yet available here. The local-constant
derivative follows the mathematical conditional-mean gradient rather than
statsmodels 0.14.6's reported marginal-effect convention.

```sh
fpm run --example kernel_regression_multivariate
```


The new `statsmodels_quantile` module implements median and arbitrary linear
quantile regression with iid/robust kernel-density covariance estimates,
three bandwidth selectors, pseudo R², predictions, and coefficient confidence
intervals. Six estimator/kernel/bandwidth combinations are validated against
Python statsmodels 0.14.6. Existing model interfaces are unchanged.

See [v0.31.0 release notes](docs/CONTINUATION_0.31.0.md),
`test/test_quantile.f90`, `tools/reference_quantreg.py`, and
`fpm run --example quantile_regression`.

---

# statsmodels-fortran v0.29.0 — scale-stable VECM residual diagnostics

The multivariate VECM residual whiteness test now evaluates covariance
projections by scaled Cholesky triangular solves rather than explicitly
forming an innovation-covariance inverse. Residual normality statistics are
computed after unit-RMS column scaling. Cointegration-space and adjustment-
space likelihood-ratio tests use QR-based subspace checks and complements.
Public method names and arguments are unchanged; no covariance regularization
is used. Numerically singular/ill-conditioned inputs produce error statuses.

New reference test: `test/test_vecm_projection_stability.f90`; independent
Python check: `tools/reference_vecm_projection_stability.py`.
See [v0.29.0 release notes](docs/CONTINUATION_0.29.0.md).
Example: `fpm run --example vecm_projection_stability`.

---

# statsmodels-fortran v0.28.0 — QR-based constrained likelihood solves

Replaces dense inverse operations in constrained VECM alpha/beta likelihood
optimization and feasible restriction construction with pivoted QR and scaled
Cholesky solves. Adds `vecm_restriction_diagnostics(R)` for detecting
near-dependent restriction rows without squaring their condition number.
Constraint tests remain invariant when different rows use very different units.

See [v0.28.0 release notes](docs/CONTINUATION_0.28.0.md),
`test/test_vecm_restriction_qr.f90`, and
`tools/reference_vecm_restriction_qr.py`. Example:
`fpm run --example vecm_restriction_qr`.

---

# statsmodels-fortran v0.27.0 — stable canonical whitening and Wald inference

The Johansen/VECM generalized eigenproblem now uses unit-RMS column scaling
and triangular solves, avoiding explicit covariance and Cholesky inverses.
VECM coefficient-covariance and Wald tests likewise use scaled SPD solves.
No public API changes and no covariance regularization were introduced.

Reference: `tools/reference_vecm_cholesky_stability.py`. Test:
`test/test_vecm_cholesky_stability.f90`. Example:
`fpm run --example vecm_cholesky_stability`.
See [v0.27.0 release notes](docs/CONTINUATION_0.27.0.md).

---

# statsmodels-fortran v0.26.0 — QR-stable VECM regressions

The VECM and Johansen nuisance-regression path now uses scaled,
column-pivoted Householder QR instead of normal-equation inversion. The
VECM coefficient-information calculation also uses QR factors for its
design cross-product inverse. This improves stability with badly scaled
or nearly collinear external regressors, while rejecting rank-deficient
inputs without silently regularizing them. Existing APIs are unchanged.

The independent SciPy reference is in
`tools/reference_vecm_qr_stability.py`, with a Fortran regression test in
`test/test_vecm_qr_stability.f90` and a runnable example:
`fpm run --example vecm_qr_stability`.
See [v0.26.0 release notes](docs/CONTINUATION_0.26.0.md).

---

# statsmodels-fortran v0.23.0 — Multi-start VECM likelihood optimization

Adds `nstarts=1..32` to `lr_alpha`, `lr_alpha_coefficients`,
`lr_alpha_beta`, `lr_joint_linear`, and their null-bootstrap counterparts.
`nstarts=1` is the compatible default. With multiple starts the code retains
the lowest converged restricted Gaussian negative log likelihood and reports
`starts_attempted`, `starts_converged`, `best_start`, `total_iterations`,
and `gradient_inf_norm` in `vecm_lr_results`. Restarts are deterministic and
satisfy the affine restrictions by construction. A multi-start search **does
not guarantee a global optimum**. The Python/SciPy reference independently
verifies a rank-two VECM LR value, and new Fortran tests cover diagnostics,
constraints, failure handling, and bootstrap reproducibility.

See [v0.23.0 notes](docs/CONTINUATION_0.23.0.md),
`test/test_vecm_multistart.f90`, and `tools/reference_vecm_multistart.py`.
Example: `fpm run --example vecm_multistart`.

---

# statsmodels-fortran v0.22.0 — Coupled VECM bootstrap inference

Adds `fit%lr_joint_linear_bootstrap(R,q,replications,...)` and
`fit%lr_alpha_beta_bootstrap(R_alpha,q_alpha,R_beta,q_beta,replications,...)`.
The new restricted-null residual bootstrap refits the VECM and the **same**
fully coupled Gaussian likelihood-ratio restriction on each simulated draw.
It returns empirical p-values and 90/95/99% critical values. A numerical
reference generator independently uses SciPy likelihood minimization, with
statsmodels 0.14.6 for unrestricted fitting.

See [v0.22.0 notes](docs/CONTINUATION_0.22.0.md),
`test/test_vecm_joint_linear_bootstrap.f90`, and
`tools/reference_vecm_joint_linear_bootstrap.py`.

Example: `fpm run --example vecm_joint_linear_bootstrap`. The small bootstrap
replication count in the example is for reproducibility, not applied inference.
This is an independent Fortran extension, not a native statsmodels API.

---

# statsmodels-fortran v0.21.0 — Joint linear VECM coefficient restrictions

Adds `fit%lr_alpha_beta(R_alpha,q_alpha,R_beta,q_beta)` for simultaneous
linear restrictions on adjustment and normalized cointegration coefficients,
and `fit%lr_joint_linear(R,q)` for restrictions mixing **both** types of
coefficients in the same equations. Both re-optimize the restricted Gaussian
likelihood. Independent SciPy reference comparisons and compiled Fortran
tests are included. See [v0.21.0 notes](docs/CONTINUATION_0.21.0.md),
`test/test_vecm_joint_linear.f90` and `tools/reference_vecm_joint_linear.py`.

Example: `fpm run --example vecm_joint_linear`. Convergence status and
normalization limitations are documented; these methods are extensions to
this Fortran port, not direct statsmodels Python methods.

---

# statsmodels-fortran v0.20.0 — General alpha likelihood-ratio tests and bootstrap

Adds `fit%lr_alpha(R,q,maxiter)`, `fit%lr_alpha_coefficients(equations,columns,q)`
and `fit%lr_alpha_bootstrap(R,q,replications,...)`. These methods test general
linear restrictions on VECM adjustment coefficients **while re-estimating the
free normalized cointegration coefficients**. Numerical tests match independent
SciPy Gaussian likelihood optimization and a seeded restricted-null bootstrap.
See [v0.20.0 notes](docs/CONTINUATION_0.20.0.md),
`test/test_vecm_alpha_lr.f90` and `tools/reference_vecm_alpha_lr.py`.
Example: `fpm run --example vecm_alpha_lr`. Small bootstrap replication counts
are for reproducibility, not applied inference.

---

# statsmodels-fortran v0.19.0 — Bootstrap inference for joint VECM restrictions

Version 0.19.0 adds `fit%lr_joint_bootstrap(G, R, q, replications, ...)`,
which resamples innovations from a **jointly restricted** Gaussian VECM and
re-estimates the same restrictions in each bootstrap draw. It also adds
`fit%wald_alpha_coefficients(equations, columns, q)` for sparse coefficient
hypotheses using the existing cross-equation covariance-aware Wald method.

The reference test matches independent NumPy/SciPy Gaussian optimization
with statsmodels 0.14.6 on 12 seeded replications. See
[`docs/CONTINUATION_0.19.0.md`](docs/CONTINUATION_0.19.0.md) for numerical
results, limitations, and usage. Bootstrap inference with a small number of
replications is not reliable.

---

# statsmodels-fortran v0.18.0 — Joint VECM LR restrictions and weak-exogeneity bootstrap

New type-bound VECM methods:

- `fit%lr_joint(G, R, q, maxiter)` jointly restricts the adjustment space
  `alpha=G*Psi` and normalized cointegration coefficients
  `R*vec(beta_free)=q` under a re-estimated Gaussian likelihood. It reports
  a chi-square LR test, the constrained alpha/beta estimates, and convergence.
- `fit%lr_weak_exogeneity_bootstrap(variables, replications, significance, seed)`
  calibrates weak-exogeneity LR tests by simulating **under the restricted
  null VECM**, refitting each bootstrap sample, and reporting empirical
  p-values and 90/95/99% critical values.

The new routines reproduce independent SciPy/statsmodels numerical references;
see [v0.18.0 notes](docs/CONTINUATION_0.18.0.md),
`test/test_vecm_joint_weak_bootstrap.f90`, and
`tools/reference_vecm_joint_weak_bootstrap.py`. The Python reference uses
statsmodels 0.14.6 to fit the unrestricted VECM and independently implements
these additional tests. Build with `fpm test`, or use
`bash tools/verify_gfortran.sh`. Example:
`fpm run --example vecm_joint_weak_bootstrap`.

These tests are **not** native statsmodels APIs. Bootstrap results from the
20-draw demonstration are not sufficiently precise for applied inference.

---

# statsmodels-fortran v0.17.0: restricted-null bootstrap VECM LR tests

Version 0.16.0 adds `fit%lr_coint_space_bootstrap(H,replications,significance,seed)`
for finite-sample Monte Carlo calibration of Johansen cointegration-space
likelihood-ratio restrictions. It estimates the VECM **under the null**, draws
centered whole-vector residual shocks, simulates and re-estimates the
unrestricted rank-`r` VECM, and reports a plus-one bootstrap p-value and
90/95/99 percent empirical critical values. The original asymptotic LR test
and IRF bootstrap are unchanged. It supports existing trend/seasonal/exogenous
VECM designs, with fixed initial levels and covariate paths.

New type: `vecm_lr_bootstrap_results` (fields `observed`, `pvalue`,
`critical_value`, `critical_values`, `statistics`, `replications`, `successful`,
`status`, and `message`). Typical use:

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: vecm_fit, vecm_results, vecm_lr_bootstrap_results

type(vecm_results) :: fit
type(vecm_lr_bootstrap_results) :: boot
! y(n,k), H(k+inside,s) supplied by the caller.
fit = vecm_fit(y, k_ar_diff=1, coint_rank=1, deterministic='co')
boot = fit%lr_coint_space_bootstrap(H, 999, significance=0.05_real64, seed=2026)
if (boot%status == 0) print *, boot%observed%statistic, boot%pvalue, boot%critical_values
```

Restrictions must be a **common linear space** for all cointegrating vectors,
not arbitrary column-specific or affine LR restrictions. The bootstrap is
conditional on the chosen model and covariates, and small replication counts
are only suitable for quick tests. See
[v0.17.0 implementation notes](docs/CONTINUATION_0.16.0.md),
`test/test_vecm_lr_null_bootstrap.f90`,
`tools/reference_vecm_lr_null_bootstrap.py`, and
`example/vecm_lr_null_bootstrap.f90`. For a direct compiler check run
`bash tools/verify_gfortran.sh`, or use `fpm test` and
`fpm run --example vecm_lr_null_bootstrap`.

---

# statsmodels-fortran v0.15.0: LR tests and residual-bootstrap VECM IRFs

This release adds `fit%lr_coint_space(H)` to test the common linear restriction
`beta=H*phi` on the (possibly augmented) cointegrating space using a
re-estimated Gaussian Johansen likelihood ratio and asymptotic chi-square
p-value. It also adds `fit%irf_bootstrap(periods,replications,alpha,orth,seed)`
for reproducible **residual-bootstrap**, pointwise percentile confidence bands
on VECM impulse responses. These are *not* statsmodels' Gaussian Monte Carlo
IRF error bands. The existing API and both numerical backends are unchanged.

The new result types are `vecm_lr_results` and
`vecm_irf_bootstrap_results`. See
[v0.15.0 continuation notes](docs/CONTINUATION_0.15.0.md),
`test/test_vecm_bootstrap_lr.f90`, and runnable
`example/vecm_lr_bootstrap.f90`. Use `fpm test` or
`bash tools/verify_gfortran.sh`.

---

# statsmodels-fortran v0.14.0: VECM cointegration restrictions and residual diagnostics

Version 0.14.0 extends v0.13.0 without breaking existing interfaces. It adds
`fit%wald_beta(R,q)`, `fit%wald_coint(R,q)`, `fit%test_whiteness(nlags,adjusted)`,
and `fit%test_normality()`. The Wald methods test **free normalized beta
entries**, not arbitrary cointegration-space hypotheses. Residual tests match
Python statsmodels 0.14.6 portmanteau and multivariate Jarque–Bera values on
rank-one and rank-two reference datasets. Both statistics and p-values are
compared in `test/test_vecm_diagnostics.f90`. Full API details and statistical
assumptions: [v0.14.0 continuation notes](docs/CONTINUATION_0.14.0.md).

Try `fpm test` and `fpm run --example vecm_residual_inference`; or run
`bash tools/verify_gfortran.sh` when FPM is not installed.

---

# statsmodels-fortran v0.13.0: seasonal VECM, lag selection, and joint restrictions

Version 0.13.0 extends the **existing v0.12.0 API** without breaking old calls.

## New public functions and result types

* `vecm_select_order(y,maxlags,ic='bic',deterministic='co',seasons=4,exog=x,exog_coint=xi)`
  returns `type(vecm_order_results)`. Scores `aic(0:maxlags)`,
  `bic(0:maxlags)`, `hqic(0:maxlags)`, `fpe(0:maxlags)` and individually selected
  lag orders `selected_aic`, `selected_bic`, `selected_hqic`, `selected_fpe`
  are exposed; `selected_lag` uses the criterion given in `ic`.
* `vecm_fit(y,k_ar_diff,coint_rank,deterministic,exog,exog_coint,&
  seasons=4,first_season=0)` supports optional centered seasonal effects
  (`seasons=0` for none, or >=2). `first_season` uses zero-based indexing
  to match statsmodels and may be larger than the cycle length.
* `fit%seasonal(k,seasons-1)` and `fit%stderr_seasonal(k,seasons-1)`
  contain unrestricted seasonal coefficients and asymptotic standard errors.
  Seasonal effects are automatically added to level forecasts, with the
  appropriate future season for each horizon.
* `fit%wald_alpha_joint(R,q)` tests linear hypotheses over
  `reshape(fit%alpha,[k*coint_rank])`, in Fortran column-major order.
  Restriction matrix `R` is `(num_restrictions, k*coint_rank)`.
* `fit%wald_short_run(R,q)` tests linear hypotheses over
  `reshape(fit%short_run_params,[k*nshort])`, in column-major order.
  `fit%short_run_params` has shape `(k,nshort)` and the short-run regressor
  order is the lagged differences (oldest lags last), unrestricted intercept,
  centered seasonal indicators, unrestricted linear trend, then exog.
  `R` has shape `(num_restrictions,k*nshort)`. Both methods return
  `type(vecm_wald_results)` and treat `q` as an optional nonzero null vector.

## Lag selection convention

To reproduce `statsmodels.tsa.vector_ar.vecm.select_order` version 0.14.6,
selection fits **unrestricted auxiliary VAR models of order p=1..maxlags+1**,
not rank-constrained VECMs. Each model uses an identical sample starting after
`maxlags+1` initial levels, with the VAR's default intercept. The optional
VECM deterministic terms and exogenous regressors enter the auxiliary VAR
as additional columns. Seasonal indicators in the auxiliary VAR are uncentered;
`first_season` is not an argument to the reference Python selector and defaults
to zero there. This is intentionally distinct from the centered VECM dummies.

## Example

```fortran
use statsmodels, only: vecm_fit, vecm_select_order, &
    vecm_results, vecm_order_results, vecm_wald_results
! With populated real(real64) y(n,k):
type(vecm_order_results) :: choice
type(vecm_results) :: fit
type(vecm_wald_results) :: test
choice=vecm_select_order(y,maxlags=4,ic='bic',seasons=4, &
    deterministic='co')
if (choice%status/=0) error stop 'Selection failed'
fit=vecm_fit(y,choice%selected_lag,1,deterministic='co',seasons=4)
if (fit%status/=0) error stop 'VECM fit failed'
print *, fit%seasonal,fit%forecast(4)
! R is a populated (nrestr, k*coint_rank) restriction matrix:
test=fit%wald_alpha_joint(R)
```

The complete runnable example is `example/vecm_seasonal_selection.f90`.
The reference generator `tools/generate_test_vecm_seasonal.py` creates the
`test/test_vecm_seasonal.f90` regression test against Python statsmodels
0.14.6. Tests cover three auxiliary-VAR specifications, three seasonal
VECM fits, exogenous regressors, nonzero Wald restrictions, forecasts,
and invalid/singular inputs.

### Statistical limitations

Wald tests use the estimated asymptotic joint covariance conditional on the
fitted normalized cointegrating vectors; they **do not** include the
cointegration-vector estimation uncertainty or small-sample correction.
They test alpha and short-run coefficients but not unrestricted nonlinear
hypotheses or Johansen rank restrictions. The parameter ordering is explicitly
Fortran column-major, rather than Python row-major. Seasonal dummies are
unrestricted short-run terms, not seasonal unit-root or seasonal cointegration
models. Sample selection requires enough data for every candidate VAR order.

Reference for API alignment:
https://www.statsmodels.org/v0.14.6/generated/statsmodels.tsa.vector_ar.vecm.select_order.html

---

# Version 0.12.0: VECM inference, trends and exogenous regressors

`vecm_fit` now supports unrestricted/restricted deterministic linear trends
(`lo` / `li`), combinations with constants (`colo`, `coli`, `cilo`, `cili`),
and optional matrices `exog` and `exog_coint`. The new model output includes
standard errors, asymptotic z-statistics and two-sided p-values for `alpha`,
`beta` and `gamma`, standard errors for both types of deterministic/exogenous
coefficients, and a joint chi-square Wald test of the loading coefficients
through `fit%wald_alpha(equation,R,q)`.

```fortran
use statsmodels, only: vecm_results, vecm_wald_results, vecm_fit
! y(n,k), x(n,nexo), xi(n,nexi), x_future(steps,nexo),
! xi_future(steps-1,nexi) are populated real(real64) arrays.
type(vecm_results) :: fit
type(vecm_wald_results) :: test
fit = vecm_fit(y,1,1,deterministic='coli',exog=x,exog_coint=xi)
if (fit%status/=0) error stop 'VECM failed'
print *, fit%alpha, fit%stderr_alpha, fit%pvalues_alpha
test = fit%wald_alpha(1,reshape([1.0_real64],[1,1]))
print *, test%statistic, test%pvalue
print *, fit%forecast(4,exog_future=x_future,exog_coint_future=xi_future)
```

`exog` is aligned with the **current** time step and `exog_coint` with the
**previous** time step, as in Python statsmodels. When forecasting, `exog_future`
needs `steps` rows, while `exog_coint_future` needs at least `steps-1` rows;
the first future period uses the last historical restricted regressor. The
forecast routines return empty arrays if required future inputs are absent.

The additional numerical reference test is
`test/test_vecm_inference.f90`, generated by
`tools/generate_test_vecm_inference.py`. See
[the v0.12.0 notes](docs/CONTINUATION_0.12.0.md) for output shapes and
statistical limitations.

---

# Version 0.11.0: Johansen cointegration and VECM

This release adds `coint_johansen`, `select_coint_rank`, and `vecm_fit`
from the new `statsmodels_vecm` module. The fitted VECM supports rank-restricted
Gaussian estimation, three deterministic specifications (`n`, `co`, `ci`),
level forecasts, VAR-equivalent coefficients, impulse responses and Gaussian
prediction intervals.

```fortran
use statsmodels, only: coint_johansen, select_coint_rank, vecm_fit, &
    johansen_results, coint_rank_results, vecm_results
! y(n_time,n_variables) is a populated real(real64) matrix of levels.
type(johansen_results) :: test
type(coint_rank_results) :: selected
type(vecm_results) :: fit

test=coint_johansen(y,det_order=0,k_ar_diff=1)
selected=select_coint_rank(y,det_order=0,k_ar_diff=1,method='trace')
if (selected%status/=0) error stop 'Johansen rank selection failed'
if (selected%rank>0) then
    fit=vecm_fit(y,k_ar_diff=1,coint_rank=selected%rank,deterministic='co')
    if (fit%status/=0) error stop 'VECM estimation failed'
    print *, fit%beta, fit%alpha, fit%forecast(4)
end if
```

The new `test/test_vecm.f90` compares nine Johansen configurations, eleven
VECM specifications, impulse responses, forecasts and intervals with Python
statsmodels 0.14.6. The reference script is `tools/reference_vecm.py`.
See the [v0.11.0 technical notes](docs/CONTINUATION_0.11.0.md) for array shapes,
statistical conventions, attribution and current limitations.

---

## Version 0.10.0: Multivariate vector autoregression (VAR)

The new `statsmodels_var` module implements `var_fit` (OLS VAR(p) with optional
constant/linear/quadratic trend) and `var_select_order` (AIC/BIC/HQIC/FPE on a
common sample). Its `var_results` methods implement Gaussian multistep
forecasts and forecast covariance/intervals, orthogonalized/unorthogonalized
impulse-response functions, Cholesky forecast-error variance decompositions,
and system Granger causality F/Wald tests.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : var_fit, var_results, var_select_order, &
    var_order_results, granger_causality_results
! real(real64) :: y(n_time,n_variables), already populated
type(var_results) :: fit
type(var_order_results) :: order
type(granger_causality_results) :: gc
order=var_select_order(y,maxlags=6,ic='bic')
if (order%status/=0) error stop 'VAR order selection failed'
fit=order%fit
print *, fit%forecast(4)
print *, fit%fevd(6)
gc=fit%granger_causality([1],[2],kind='f')
print *, gc%statistic, gc%pvalue
```

**Numerical comparison:** The 220-observation, three-variable VAR(2) fixture
matches Python statsmodels 0.14.6 to the reference tolerances for estimates,
likelihood, IC, forecasts, IRFs, variance decomposition, and Granger causality.
See the [v0.10.0 technical notes](docs/CONTINUATION_0.10.0.md) for array
shapes, estimator conventions and known limitations. `test/test_var.f90`
provides the reproducible Fortran reference test and
`tools/reference_var.py` regenerates the Python reference values.

---

## Version 0.9.0: Kalman smoother and SARIMAX residual checks

Public `sarimax_smooth(fit)` returns the full one-step Gaussian innovations,
innovation variances, standardized errors, filtered state and smoothed state
paths, and estimated MA disturbances. Diffuse-initialized models expose the
regular states **after** diffuse collapse; initial diffuse smoothing remains
unsupported. `sarimax_diagnostics(fit,lags=...,arch_lags=...)` returns
Ljung-Box, Jarque-Bera, Engle ARCH LM and Durbin-Watson diagnostics on regular
standardized innovations. The standalone `het_arch` test is also available.

```fortran
use statsmodels, only: sarimax_mle, sarimax_results, sarimax_smooth, &
    sarimax_smoothing_results, sarimax_diagnostics, sarimax_diagnostic_results
! type(sarimax_results) :: fit
! type(sarimax_smoothing_results) :: states
! type(sarimax_diagnostic_results) :: tests
fit = sarimax_mle(y,[1,0,1],[0,0,0,0],include_intercept=.false.)
states = sarimax_smooth(fit)
tests = sarimax_diagnostics(fit,lags=10,arch_lags=5)
print *, states%standardized_errors, tests%ljung_box_pvalue
```

See the [v0.9.0 technical notes](docs/CONTINUATION_0.9.0.md) for
statistical conventions, API shapes, diffuse caveats and numerical
comparisons with Python statsmodels 0.14.6.

---

## Version 0.8.0: exact diffuse seasonal SARIMAX and lag-order selection

`initialization='diffuse'` now works with `sarimax_mle`, including ordinary
and seasonal differencing and optional exogenous regressors. It evaluates
Gaussian likelihood on **original levels** with exact diffuse Kalman states
and calculates forecasts / forecast variances on the original scale.
The default (`initialization='differenced'`) remains unchanged.

```fortran
use statsmodels, only: sarimax_mle, sarimax_results, &
    sarimax_select_order, sarimax_order_selection_results
! y(n), x(n,k), x_future(steps,k) are real(real64).
type(sarimax_results) :: fit
type(sarimax_order_selection_results) :: chosen

fit=sarimax_mle(y,order=[1,0,0],seasonal_order=[0,1,0,4], &
    exog=x,initialization='diffuse')
if (fit%status/=0) error stop trim(fit%message)
print *,fit%params,fit%llf,fit%aic,fit%bic
print *,fit%forecast(5,exog_future=x_future)

chosen=sarimax_select_order(y,max_order=[1,0,1], &
    max_seasonal_order=[1,1,1,4],ic='bic',initialization='diffuse')
if (chosen%status/=0) error stop trim(chosen%message)
print *,chosen%selected_order,chosen%selected_seasonal_order
print *,chosen%criterion_value
```

Order selection tests up to 81 (p,q,P,Q) combinations, **keeping (d,D,s)
fixed**, using AIC, BIC or HQIC. See
[full technical and numerical reference notes](docs/CONTINUATION_0.8.0.md).
The original eleven tests and six examples are supplemented by two new tests
and a new example; all are self-contained Fortran programs.

---

## Version 0.7.0: multiplicative SARIMA and SARIMAX

New `sarimax_mle` handles seasonal AR/MA polynomials, ordinary/seasonal
differencing, and optional exogenous regressors, with exact Gaussian
stationary Kalman likelihood on differenced data. The returned
`sarimax_results` provides coefficient standard errors (when the observed
information is positive definite), likelihood/AIC/BIC, forecasts on the
original level scale, forecast variances and Gaussian intervals.

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: sarimax_mle, sarimax_results
type(sarimax_results) :: fit

! Quarterly seasonal ARIMA
fit=sarimax_mle(y,order=[1,0,1],seasonal_order=[1,1,1,4], &
                include_intercept=.false.)
if (fit%status/=0) error stop trim(fit%message)
print *, fit%params, fit%llf, fit%forecast(4)

! Quarterly regression with seasonal ARIMA errors; X has shape (n,k)
fit=sarimax_mle(y,order=[1,0,0],seasonal_order=[0,1,0,4],exog=x)
if (fit%status/=0) error stop trim(fit%message)
print *, fit%forecast(4,exog_future=x_future)
print *, fit%forecast_interval(4,exog_future=x_future)
```

The default v0.7.0 likelihood is conditional on the first ordinary/seasonal
differencing levels, as in Python statsmodels
`SARIMAX(...,simple_differencing=True)`. Version 0.8.0 adds the optional
full diffuse seasonal initialization. See the
[original v0.7.0 technical notes](docs/CONTINUATION_0.7.0.md).

## Version 0.6.0: exact diffuse state-space ARIMA

The new option `arima_mle(y,p,d,q,initialization='diffuse')` integrates
differencing *inside* the Kalman state, with exact diffuse initialization of
the unknown initial level (`d=1`) and slope (`d=2`). Forecast means and
variances are computed directly in the original level units. The old
`initialization='differenced'` option is the default and is still supported;
`arima_css` remains unchanged. `fit%diffuse_initialized` identifies the
new filtering mode. See [the technical notes](docs/CONTINUATION_0.6.0.md)
for its statistical equivalence to differenced ARMA in this restricted model
class, log-likelihood normalization, reference tests and limitations.

```fortran
fit=arima_mle(y,p=1,d=1,q=1,initialization='diffuse')
if (fit%status/=0) error stop trim(fit%message)
print *, fit%forecast(5), fit%forecast_variance(5)
```

## Version 0.5.0: stationary Gaussian ARMA MLE and forecast intervals

The new `arima_mle(y,p,d,q,include_intercept=...,max_iter=...,tol=...)`
uses an exact stationary ARMA Gaussian innovations likelihood computed with a
Kalman filter, a concentrated variance estimate, and a line-searched BFGS
optimizer. The older `arima_css` remains unchanged and still uses conditional
least squares. Both return `arima_results`.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : arima_mle, arima_results
! type(arima_results) :: fit
fit = arima_mle(y,p=1,d=0,q=1)
if (fit%status /= 0) error stop 'ARMA MLE failed'
print *, fit%params, fit%bse, fit%sigma2, fit%llf
print *, fit%forecast(5)
print *, fit%forecast_variance(5)
print *, fit%forecast_interval(5,alpha=0.05_real64)
```

- `fit%params`: `[mean if requested, phi(1:p), theta(1:q)]`, not including
  the fitted `sigma2`. `fit%mean` is the stationary mean of the differenced
  process; `fit%intercept = fit%mean * (1-sum(fit%ar))` is the equivalent
  AR equation intercept. The MA convention is `+ theta * past_shock`.
- `fit%bse` and `fit%cov_params` are obtained from the finite-difference
  **observed profile likelihood Hessian** (the statsmodels `cov_type='approx'`
  convention), only when `fit%inference_available` is true. The innovation
  variance itself is not included in `bse`.
- `fit%forecast(steps)` is computed from the final filtered state.
  `fit%forecast_variance(steps)` is on the original observation scale, and
  `fit%forecast_interval(steps,alpha)` returns a `(steps,2)` array of
  pointwise Gaussian limits. **Parameter uncertainty is excluded** from these
  prediction intervals.
- Default `include_intercept` is true for `d=0`, false for `d>0`. With
  `d=1,2`, the exact stationary ARMA likelihood is applied to the *d-th
  differenced observations*, conditional on the first `d` levels.
  **This is not statsmodels' diffuse-initialized full ARIMA likelihood**.
  For comparisons use `statsmodels.tsa.arima.ARIMA(diff(y,n=d),
  order=(p,0,q),trend='c' or 'n')`. With `d=1`, a mean for first differences
  represents linear drift in levels; with `d=2` it represents quadratic drift.
- Supported: univariate finite real64 data, `p+q<=12`, `d=0:2`, stationary
  AR and invertible MA coefficients. No seasonal ARIMA, time-varying regressors,
  missing data, diffuse initialization, or robust ARMA covariance. The MLE
  optimizer can fail to converge for near-unit-root or ill-conditioned models.
- Status is zero only after successful optimization; inspect `fit%message`.
  The effective sample for `arima_mle` is `n-d`, versus `n-d-max(p,q)` for CSS.
  Likelihood, AIC, and BIC from the two estimators are **not comparable**.

Nine regression cases in `test/test_arima_mle.f90` compare exact MLE
coefficients, concentrated variances, log likelihoods, AIC/BIC,
observed-Hessian standard errors and forecast/variance against Python
statsmodels 0.14.6. The integrated forecast variances are separately checked
using an ARMA impulse-response formula. Regenerate the fixtures with
`python tools/reference_arima_mle.py` (needs Python SciPy and statsmodels).

[Implementation and validation details](docs/CONTINUATION_0.5.0.md).

## Version 0.4.0 (historical): Automatic ADF lag selection and conditional ARIMA

New in this release:

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: adfuller, stationarity_results, arima_css, arima_results
type(stationarity_results) :: unit_root
type(arima_results) :: model
real(real64), allocatable :: pred(:)

unit_root = adfuller(y, maxlag=8, regression='c', autolag='aic')
model = arima_css(y, p=1, d=1, q=1, include_intercept=.false.)
if (model%status /= 0) error stop trim(model%message)
pred = model%forecast(5)
```

- `adfuller` now supports `autolag='aic'`, `'bic'`, and `'t-stat'`, returning
  `usedlag` and `icbest`; omitting `autolag` preserves the fixed-lag behavior
  of v0.3.0 rather than changing to Python's default AIC selection.
- `arima_css` supports nonseasonal ARIMA(p,d,q) with `d=0,1,2`, conditional
  least-squares estimation of AR and MA terms, conditional Gaussian AIC/BIC,
  innovation residuals, and recursive forecasts.
- **ARIMA limitation:** CSS is *not* statsmodels' default exact state-space
  Gaussian likelihood. This release has no ARIMA standard errors, forecast
  intervals, exogenous effects, or seasonality. Model-selection scores are
  conditional; interpret accordingly.
- For full API notes and validation, see
  [v0.4.0 continuation notes](docs/CONTINUATION_0.4.0.md).

## Version 0.3.0: stationarity tests and lag selection

The following time-series methods are available from `use statsmodels`:

```fortran
use statsmodels, only: stationarity_results, lag_order_results, adfuller, kpss, autoreg_select_order
! type(stationarity_results) :: adf, stationarity
! type(lag_order_results) :: lag_choice
adf = adfuller(y, maxlag=2, regression='c')
stationarity = kpss(y, regression='ct', nlags=-1)
lag_choice = autoreg_select_order(y, maxlag=8, ic='bic', trend='c')
```

- `adfuller`: fixed number of augmented lags (0 or greater); `'n'`, `'c'`, `'ct'`; MacKinnon (1994) approximate p-values and MacKinnon (2010) sample-size-adjusted critical values. With the default `autolag='none'`, `maxlag` is the exact lag count; v0.4.0 adds optional automatic selection.
- `kpss`: `'c'` or `'ct'`; `nlags=-1` (default) uses Hobijn automatic bandwidth; nonnegative `nlags` selects a fixed Bartlett long-run variance bandwidth. P-values are clipped to [0.01, 0.10], as in statsmodels.
- `autoreg_select_order`: consecutive AR orders from 0 through maxlag, with AIC/BIC/HQIC on a *common sample* trimmed by `maxlag`. Returns arrays indexed `0:maxlag` and `selected_lag`. Does not support nonconsecutive subset search (`glob=True`).
- All three return `status=0` on success, nonzero for invalid input or fitting errors.
- `stationarity_results%critical_values` for ADF are ordered 1%, 5%, 10%; for KPSS they are 10%, 5%, 1%.
- `test/test_stationarity.f90` includes a reproducible set of reference expectations from Python statsmodels 0.14.6. `tools/reference_stationarity.py` regenerates the Fortran test file (needs Python NumPy and statsmodels).

# statsmodels-fortran (v0.9.0 package)

A small, **unofficial** Fortran Package Manager (fpm) library implementing selected
algorithms and results from Python [statsmodels](https://www.statsmodels.org/).
This is an *incremental translation of numerical functionality*, not a conversion
of the entire Python package or a claim of API equivalence.

This **portable version** reuses selected files from the supplied **SciFort**
package: native-Jacobi SVD, numerical linear algebra, Student-t and normal
probabilities, incomplete-beta and incomplete-gamma functions. It does not
require BLAS or LAPACK and does not access Python at runtime.

The companion **NumPy-backend version** uses the supplied `numpy_fortran.f90`
for SVD and pseudoinverse, together with SciFort for distribution functions,
and needs external BLAS/LAPACK. Both variants pass the same tests.


**Release 0.2.0:** Regression linear-constraint t/F/Wald tests; Koenker and
Breusch–Pagan, White, Breusch–Godfrey and Jarque–Bera diagnostics;
and Bernoulli-logit and Poisson-log GLMs with IRLS, inference and prediction.
See **[new functionality, APIs and testing](docs/CONTINUATION_2026-11-12.md)**.

## Build and test

Source filenames omit the package prefix: for example, `src/theta.f90`
declares `module statsmodels_theta`. Module names retain the prefix, and
`src/statsmodels.f90` remains the umbrella module.

Requires a Fortran 2008 compiler (tested with GNU Fortran) and `fpm`.
The FPM tests also use a C compiler for the platform runtime helper below.

On Windows GNU builds with a static Fortran runtime, the FPM tests also link
`test/windows_locale.c`. This test-only adapter copies CRT locale query strings
before a subsequent locale change can invalidate them. It prevents intermittent
crashes in libgfortran's locale restoration during fixture input. It does not
change the statistical calculations or the library's public interface.

```sh
fpm build
fpm test
fpm run --example demo
fpm run --example diagnostics_glm
fpm run --example arima_stationarity
fpm run --example arma_exact
fpm run --example arima_diffuse
fpm run --example sarimax_seasonal
fpm run --example sarimax_smoothing
```

There are no network dependencies or extra libraries for this version.
To run the tested direct-GNU-Fortran fallback where fpm is unavailable:

```sh
bash tools/verify_gfortran.sh
```

With a parent project using FPM, set its dependency to the unpacked folder,
for example:

```toml
[dependencies]
statsmodels_fortran = { path = "../statsmodels-fortran-portable" }
```

## Example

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
    if (fit%status /= 0) error stop 'OLS failed'
    print *, 'intercept, slope:', fit%params
    print *, 'HC3 standard errors:', fit%bse
    print *, 'p-values:', fit%pvalues
    print *, 'R-squared:', fit%rsquared
end program example_ols
```

**Important:** As in `sm.OLS(y, X)`, an intercept is *not* added by default.
Pass `add_intercept=.true.` to prepend ones if no constant column is present,
or call `add_constant(x)` yourself.

## Available functionality

| Python reference | Fortran API | Notes |
| --- | --- | --- |
| `sm.OLS(y, X).fit()` | `ols(y, x, ...)` | SVD pseudoinverse; includes rank detection |
| `sm.WLS(y, X, weights=w).fit()` | `wls(y, x, weights, ...)` | Strictly positive, finite weights |
| `cov_type='nonrobust'` | `cov_type='nonrobust'` | Classical covariance, t statistics |
| `'HC0'`–`'HC3'` | `cov_type='HC0'`, etc. | Robust sandwich covariance; normal inference by default |
| `'HAC'` | `cov_type='HAC', hac_lags=2` | Bartlett/Newey–West; optional `hac_correction=.true.` |
| `fit.params`, `fit.bse`, `fit.tvalues`, `fit.pvalues` | `fit%params`, etc. | Includes `cov_params` and `normalized_cov_params` |
| `fit.rsquared`, `fit.ssr`, `fit.scale` | `fit%rsquared`, etc. | Also adjusted R², F, F p-value, llf, AIC, BIC |
| `fit.predict(X_new)` | `fit%predict(x_new)` | Handles internally inserted constant |
| `fit.conf_int(alpha=...)` | `fit%conf_int(alpha)` | Returned array has shape (k,2) |
| `tsa.stattools.acovf` | `acovf(x, nlags, adjusted)` | Demeaned covariance, 0 through `nlags` |
| `tsa.stattools.acf` | `acf(x, nlags, adjusted)` | Exact lagwise, non-FFT algorithm |
| `tsa.stattools.pacf_yw` | `pacf_yw(x, nlags, adjusted)` | Durbin–Levinson; default adjusted |
| `stats.acorr_ljungbox` | `call acorr_ljungbox(x, nlags, q, p, model_df)` | Q and chi-square tail p-values |
| `stats.durbin_watson` | `durbin_watson(resid)` | Conventional unweighted ratio |
| `adfuller(..., autolag='AIC')` | `adfuller(y,maxlag,autolag='aic')` | AIC/BIC/t-stat automatic lag search |
| `ARIMA(...).fit()` (subset) | `arima_mle(y,p,d,q)` | Exact stationary ARMA likelihood on differences (legacy default) |
| `SARIMAX(...,use_exact_diffuse=True)` (subset) | `arima_mle(y,p,d,q,initialization='diffuse')` | Full integrated state-space likelihood, `d=1,2` |
| `ARIMA(...).fit()` (CSS) | `arima_css(y,p,d,q)` | Conditional least squares retained |
| `ARIMAResults.forecast` (subset) | `arima_fit%forecast(steps)` | Filtered-state or CSS level forecast depending on estimator |
| `ARIMAResults.get_forecast()` (subset) | `m%forecast_variance(steps)` | Available for exact MLE only |
| `ARIMAResults.get_forecast()` (subset) | `m%forecast_interval(steps,alpha)` | Pointwise normal prediction intervals |
| `tsa.AutoReg(y, lags=p, trend='c'/'n').fit()` | `autoreg_fit(y, p, trend)` | Consecutive lags only; Gaussian MLE covariance |
| `AutoRegResults.forecast(steps)` | `ar%forecast(steps)` | Recursive mean forecast; no prediction intervals |

| `tsa.statespace.SARIMAX` (subset) | `sarimax_mle(y,order,seasonal_order,exog=...)` | Seasonal ARIMA and regression with SARIMA errors; likelihood after differencing |
| `SARIMAXResults.get_forecast()` (subset) | `fit%forecast(steps,exog_future=...)` | Original-level forecasts and intervals |

The two-sided confidence-interval tail probability `alpha` defaults to 0.05.
For coefficient tests, the default reference distribution is Student t for
`nonrobust` and standard normal for robust covariances, following statsmodels;
override with `use_t=.true.` or `.false.` as required.

`regression_results%status` is zero on a successful fit. On invalid regression
inputs, inspect `%message`. Invalid lag settings in time-series tools and
invalid predict shapes currently raise `error stop`.

**Array bounds:** Lag outputs have logical lags 0 through `nlags`; the returned
Fortran arrays are allocated with lower bound zero, but ordinary assignment to
an unallocated allocatable may reset the lower bound to one. The *first element*
(whatever its index after assignment) is lag zero.

## Implementation and limitations

- Entirely real(`real64`), with observation vectors `y(n)` and design matrices
  `x(n,k)`, one variable per column. No DataFrame, formula, missing-data, or
  graphical layer. Inputs must be finite. Cases with `n <= k` are rejected.
- A nonzero, exactly constant column is recognized as an intercept. More
  complex linear combinations implying a constant are not detected yet.
- Numerically rank-deficient designs return SVD minimum-norm estimates. The
  degrees of freedom are rank-aware; model F tests are currently omitted if
  the design is rank-deficient. Some robust covariance estimators are undefined
  for leverage near 1.
- HAC supports only Bartlett weights with fixed bandwidth. No clustering,
  multiway covariances, GLS, panel covariance, or small-sample options other
  than the specified HAC correction.
- AutoReg supports only consecutive lags `1:p`, no exogenous regressors,
  seasonal terms, missing values, or parameter constraints. It uses the
  conditional likelihood and Gaussian asymptotic standard errors, as in
  `statsmodels.tsa.AutoReg`. ARIMA now offers conditional least squares,
  exact stationary Gaussian ARMA Kalman likelihood on differences, and
  exact diffuse-initialized full integrated state space for `d=1,2`.
  Seasonal SARIMAX provides exact diffuse initialization on the original
  level scale as an alternative to likelihood after differencing.
- The current SVD is SciFort's pure-Fortran Jacobi algorithm. For large dense
  designs the companion NumPy/LAPACK version should generally be faster.
- No intercept inference from arbitrary column spans, quadratic-trend ADF,
  formula parsing, or plotting yet.

## Verification

The original `test/test_regression.f90` and `test/test_tsa.f90` compare OLS,
WLS, HC0/1/2/3/HAC, inference, confidence intervals, ACF, PACF, Ljung–Box and
AutoReg against numerical reference values produced using Python statsmodels
**0.14.6**. `tools/make_test_fixtures.py` regenerates these reference fixtures
from a local statsmodels installation. The direct GNU Fortran verification script exercises the complete test suite and examples for both backends. New `test/test_diagnostics.f90` and `test/test_glm.f90` cover the
0.2.0 additions, with numerical goldens from statsmodels 0.14.6. The v0.4.0 suite adds `test_adf_autolag.f90` and `test_arima.f90`; v0.5.0 adds `test_arima_mle.f90`, and v0.6.0 adds `test_arima_diffuse.f90`, and v0.7.0 adds
`test_sarimax.f90` and `test_sarimax_extra.f90`; see the continuation notes. `fpm` itself was not available to run `fpm test`.

## Source attribution

See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The newly written
`statsmodels*.f90` files are MIT-licensed, and the copied SciFort files keep
their MIT headers. The numerical regression/time-series code is a new Fortran
implementation following documented public formulas; it does not incorporate
Python statsmodels source. The tests use statsmodels as a numerical reference.

## Next areas to add

1. Full diffuse-initialized *seasonal* SARIMAX; improved optimization near boundaries.
2. GLM offsets/exposures, grouped binomial and additional distribution families.
3. Regression influence measures and remaining specification diagnostics.
4. Structural VAR, VECM/cointegration, robust and quantile regression.

This project is independent of, and not endorsed by, the statsmodels authors.


## v0.17.0: likelihood-ratio restrictions on VECM parameters

Added `fit%lr_weak_exogeneity(indices)`, `fit%lr_adjustment_space(G)`, and
`fit%lr_beta(R, q)` for LR inference on adjustment loadings and normalized
cointegrating relationships. The latter can impose different restrictions
on separate cointegrating vectors, including nonzero or cross-vector
restrictions, with numerical constrained-likelihood optimization.

See [`docs/CONTINUATION_0.17.0.md`](docs/CONTINUATION_0.17.0.md) for usage,
identification assumptions, limitations, mathematical references and tests.
Run `fpm run --example vecm_restrictions` for an example.


## v0.19.0: joint-restriction residual bootstrap

`fit%lr_joint_bootstrap(G, R, q, replications, significance, seed, maxiter)`
computes a null-constrained residual-bootstrap distribution for **joint**
restrictions on adjustment loadings and normalized cointegration coefficients.
It refits both restricted and unrestricted models for each successful draw.
`fit%wald_alpha_coefficients(equations, columns, q)` accepts sparse
coefficient-level restrictions on alpha, including nonzero null values;
this is an ergonomic wrapper around the existing full-covariance Wald test.

See [v0.19.0 documentation](docs/CONTINUATION_0.19.0.md) and
`tools/reference_vecm_joint_bootstrap.py` for an independent numerical check.
The methods are original extensions, not native Python statsmodels APIs.

## v0.24.0: multi-start legacy VECM likelihood-ratio tests

The `lr_beta`, `lr_joint` and `lr_joint_bootstrap` methods now accept
`nstarts=1..32`. The default remains one start. Optimizer convergence and
start selection are reported in the standard `vecm_lr_results` diagnostic
fields. Fully fixed beta restrictions require no optimization; singular
covariance and nonconvergent fits are reported as failures, not regularized
silently. The analytic `lr_coint_space` and `lr_adjustment_space` tests do not
need multi-start optimization. See
[`docs/CONTINUATION_0.24.0.md`](docs/CONTINUATION_0.24.0.md).

The new `test_vecm_beta_multistart` case and `vecm_beta_multistart` example
check independent SciPy/NumPy reference results; the standalone reference is
`tools/reference_vecm_beta_multistart.py`.

## v0.25.0: numerical conditioning diagnostics

The new `vecm_covariance_diagnostics` checks SPD covariances and reports
unit-invariant correlation reciprocal condition numbers, raw covariance
reciprocal condition numbers, and explicit near-singularity diagnostics.
VECM fitting and constrained likelihood estimation reject dangerously
ill-conditioned innovation covariances without covariance jitter. See
`docs/CONTINUATION_0.25.0.md`.

## v0.30.0: robust linear models (RLM)

The new `statsmodels_robust` module adds `rlm_fit` with Huber, Tukey biweight
and Hampel M-estimators, MAD scale estimation, and H1/H2/H3 robust covariance.
It includes predictions, standard errors and observation weights, with the
original OLS/WLS interfaces unchanged. New tests cover all nine
estimator/covariance combinations against Python statsmodels 0.14.6.

See [`docs/CONTINUATION_0.30.0.md`](docs/CONTINUATION_0.30.0.md),
`tools/reference_rlm.py` and `fpm run --example robust_regression`.

## v0.32.0: nonparametric LOWESS and kernel density estimation

The new `statsmodels_nonparametric` module implements `lowess_fit`, the
`lowess` sorted-array convenience function, and `kde_univariate_fit`.
LOWESS supports robust reweighting, interpolation acceleration (`delta`),
and prediction at supplied `xvals`. Direct univariate KDE supports seven
kernels, Scott/Silverman/normal-reference bandwidths, optional weights,
clipping and evaluation of density or the exact kernel-mixture CDF.

```fortran
use statsmodels, only: lowess_fit, lowess_results, kde_univariate_fit, kde_results
! Assume x(:) and y(:) are populated real(real64) arrays.
type(lowess_results) :: smoother
type(kde_results) :: kde
smoother = lowess_fit(y, x, frac=0.3_real64, it=3)
kde = kde_univariate_fit(y, kernel='gau', bw_method='silverman')
```

For full examples and scope limits see
[`docs/CONTINUATION_0.32.0.md`](docs/CONTINUATION_0.32.0.md).
Run `fpm test` or `fpm run --example lowess_kde`.

## Conditional KDE (v0.36.0)

`kde_conditional_fit(y, x, dep_type='c', indep_type='cu', bw=[...])`
fits the mixed-variable conditional product-kernel density `f(y|x)`.
The fitted object provides `fit%pdf(y_eval, x_eval)` and
`fit%cdf_at(y_eval, x_eval)`; both accept omitted arguments to evaluate at
training observations. Bandwidths are in dependent-then-independent order.
Use `bw_method='cv_ml'` or `bw_method='cv_ls'` to select them automatically.
See [`docs/CONTINUATION_0.36.0.md`](docs/CONTINUATION_0.36.0.md).


### v0.41.0: Hurdle count regression and marginal effects

Both FPM variants provide `hurdle_poisson_fit` and
`hurdle_negative_binomial_fit` (censored-Poisson zero process and
zero-truncated Poisson or NB2 positive process), along with analytic mean
marginal effects for ZIP, ZINB-2, hurdle Poisson, and hurdle NB2.
`compare_count_models` accepts the optional `hurdle_poisson` and
`hurdle_nb2` arguments. See `docs/CONTINUATION_0.41.0.md` for equations,
API examples, references, tests, and distinctions from statsmodels.

```sh
fpm test
fpm run --example hurdle_models
# or tools/verify_gfortran.sh (uses gfortran and, for the nonportable variant, system BLAS/LAPACK)
```


### v0.44.0: HC0/HC1 robust count-regression inference

Pass `cov_type='HC0'` or `cov_type='HC1'` to ZIP, ZINB-2, hurdle
Poisson, or hurdle NB2 fitting functions. The default remains
`cov_type='nonrobust'`. Robust covariance is automatically used in
`fit%marginal_effects(...)` and `fit%joint_marginal_effects(...)` for
partial and shared-covariate delta-method inference, including cross-process
covariance. `fit%cov_params_nonrobust` retains the inverse observed information;
`fit%score_obs` contains the analytic per-observation scores on the reported
parameter scale when HC0/HC1 was requested.

See [`docs/CONTINUATION_0.44.0.md`](docs/CONTINUATION_0.44.0.md) and
run `fpm run --example count_robust_inference` or `fpm test`.


### v0.45.0: One-way cluster-robust covariance and marginal-effects inference

Set `cov_type='cluster'` and pass `groups=cluster_id` (integer cluster label
for each observation) to ZIP, ZINB-2, hurdle Poisson or hurdle NB2 fits. By
default, the covariance uses CR1 finite-cluster scaling; set
`cluster_correction=.false.` for uncorrected CR0. Coefficient p-values and
partial/joint marginal-effects confidence intervals use Student-t with
`fit%df_inference = fit%n_groups-1` degrees of freedom. Existing covariance
choices and default fitting behavior are unchanged.

See [`docs/CONTINUATION_0.45.0.md`](docs/CONTINUATION_0.45.0.md),
`fpm test` or `fpm run --example count_cluster_inference`.


### v0.47.0: Null-constrained wild-weighted count-model bootstrap

ZIP, ZINB, and hurdle fit objects fitted with `cov_type='cluster'` now provide
`fit%restricted_wild_bootstrap(parameter_index=..., null_value=...,
n_reps=..., seed=...)`. The default `statistic='score'` reoptimizes the
null-constrained **weighted nonlinear likelihood** for each cluster-weight
draw and reports a null-centered profile-score p-value. Experimental
`statistic='coefficient'` instead reoptimizes all coefficients with a null-score
correction. The result includes `n_success`/`n_failed` diagnostics. This is
not a conventional fully studentized wild-cluster bootstrap-t. See
`docs/CONTINUATION_0.47.0.md` for limitations and formulas.
Run `fpm run --example count_restricted_wild` and `fpm test`.

### v0.48.0: Grid-inverted confidence sets and studentized wild refits

Use `fit%restricted_wild_confidence_set(parameter_index,null_grid,...)` to
invert the one-way restricted-null score (or coefficient/studentized) tests on
a user-supplied grid, with explicit acceptance regions, finite grid brackets
and failure status for each null. `fit%restricted_wild_bootstrap(...,
statistic='studentized')` recomputes a cluster-sandwich covariance at every
nonlinearly reweighted refit instead of reusing the original fit's SE. Both
methods are experimental for small-cluster inference and do not simulate new
count responses. See [`docs/CONTINUATION_0.48.0.md`](docs/CONTINUATION_0.48.0.md)
for model and API details, statistical limitations and validation.


### v0.49.0: Adaptive bootstrap CI boundaries and simulated-response parametric LR

`fit%restricted_wild_confidence_set(...)` now accepts optional
`boundary_tol` and `max_refinements` to bisect successful acceptance/rejection
boundaries and reuse existing null tests. Its expanded grid and refined
boundary brackets are returned with explicit resolution and convergence flags.

`fit%parametric_lr_bootstrap(parameter_index, null_value=..., n_reps=..., seed=...)`
simulates **new count responses from the null-constrained ZIP, ZINB-2, or hurdle
model**, refits both constrained and unrestricted likelihoods, and provides a
Monte Carlo LR p-value, null critical value and failed-refit diagnostics. This
is a **conditional-independent parametric bootstrap**, not a cluster-respecting
wild bootstrap. The fitted response, design matrices and log offset/exposure
are retained even for nonrobust fits. Both procedures are documented in
[`docs/CONTINUATION_0.49.0.md`](docs/CONTINUATION_0.49.0.md).

Run `fpm test` and `fpm run --example count_parametric_adaptive`.

### v0.50.0: Parametric-bootstrap LR confidence sets and Monte Carlo uncertainty

`fit%parametric_lr_confidence_set(parameter_index,null_grid,...)` now inverts
**synthetic-response** restricted-null likelihood-ratio tests for ZIP, ZINB-2,
and all hurdle zero/count combinations. Optional `boundary_tol` and
`max_refinements` refine successful accept/reject boundary brackets without
recomputing earlier nulls. Multiple accepted components and failed tests are
retained explicitly. `fit%parametric_lr_bootstrap(...)` also reports the
Monte Carlo p-value resolution, a smoothed MC standard error and a 95% Wilson
interval on the LR-tail probability. Grid results flag p-values whose MC
uncertainty spans the acceptance cutoff, even if the geometric brackets are
narrow. Conditional independence and correctly specified counts are still
required; this is not cluster-robust inference. See
[`docs/CONTINUATION_0.50.0.md`](docs/CONTINUATION_0.50.0.md).

Run `fpm test` and `fpm run --example count_parametric_lr_ci`.

### v0.56.0: Durable parametric-LR bootstrap checkpoints

The single-null `fit%parametric_lr_bootstrap(...)` method now accepts
`checkpoint_file`, `resume_checkpoint`, and `checkpoint_every`. It saves
completed LR draws and RNG state in two alternating binary files, verifies
the original fitted counts and design on resume, and avoids recomputing
completed synthetic-data likelihood fits. This works for ZIP, ZINB-2, and
hurdle Poisson/NB2. The larger confidence-set inversion scheduler is not yet
restartable; see [`docs/CONTINUATION_0.56.0.md`](docs/CONTINUATION_0.56.0.md)
for exact scope, validation, and limitations.

Run `bash tools/verify_count_lr_checkpoint_gfortran.sh` or
`fpm run --example count_lr_checkpoint -- init` and then `... -- resume`.

### v0.57.0: Checkpoint entire adaptive bootstrap confidence sets

Both zero-inflated and hurdle `parametric_lr_confidence_set` methods now accept
`checkpoint_file` and `resume_checkpoint` for complete two-slot persistence
of the refined null grid, per-null nonlinear bootstrap draws, RNG streams,
simultaneous MC error allocations, and global-budget scheduling. On resume
the global simulation cap may increase without repeating stored draws.
See [`docs/CONTINUATION_0.57.0.md`](docs/CONTINUATION_0.57.0.md),
`example/count_ci_checkpoint.f90`, and
`tools/verify_count_ci_checkpoint_gfortran.sh`.


### v0.66.0: Conditional multinomial logit and correlated random-slope MixedLM

`conditional_mnlogit_fit` implements an exact grouped multinomial
conditional likelihood via dynamic programming, with analytic information,
standard errors and category probabilities. `mixedlm_fit(...,exog_re=z)`
fits two correlated Gaussian group random effects under ML or REML, including
random slopes and group conditional predictions. The original group
conditional-logit/Poisson and random-intercept-only interfaces are unchanged.
See [`docs/CONTINUATION_0.66.0.md`](docs/CONTINUATION_0.66.0.md).

Run `bash tools/verify_conditional_mnlogit_slopes_gfortran.sh`, and the
examples `conditional_multinomial` and `mixedlm_random_slopes`.

### v0.82.0: Penalized generalized additive models

The `statsmodels_gam` module implements `GLMGam`-style penalized B-spline
models for Gaussian, binomial, and Poisson responses, with quantile or equal
knots, multiple smooth terms, offsets, and effective degrees of freedom.
See `docs/CONTINUATION_0.82.0.md`. Verify with
`bash tools/verify_gam_gfortran.sh`.


### v0.85.0 — Contingency tables

`statsmodels.stats.contingency_tables` is available through `use statsmodels`:
`table2x2`, `stratified_table`, `mcnemar`, `cochrans_q`,
`squaretable_symmetry`, and `squaretable_homogeneity`. These provide odds
and risk ratios, pooled Mantel–Haenszel estimates, Breslow–Day and Tarone
homogeneity checks, tests for paired binary observations, and symmetry / marginal
homogeneity of larger square tables. Zero-cell correction follows the respective
statsmodels 0.14.6 conventions. Full details:
`docs/CONTINUATION_0.85.0.md`. Run
`bash tools/verify_contingency_tables_gfortran.sh` for a dependency-free test.

## v0.96.0: unit-root tests

New `statsmodels_unitroot` module provides the structural-break Zivot–Andrews
unit-root test and the range unit-root test; see
`docs/CONTINUATION_0.96.0.md`. Reproduce the statsmodels 0.14.6 comparisons
with `bash tools/verify_unitroot_gfortran.sh`.

## Time-series trend and band-pass filters (v0.97.0)

The `statsmodels_filters` module implements Hodrick–Prescott (`hpfilter`),
Baxter–King (`bkfilter`), and Christiano–Fitzgerald (`cffilter`) trend/cycle
filters. Both the original and portable FPM variants offer 1-D results,
plus multivariate Baxter–King and Christiano–Fitzgerald filtering. A
478-case independent statsmodels 0.14.6 test suite is supplied.

Run `bash tools/verify_filters_gfortran.sh` and see
[`docs/CONTINUATION_0.97.0.md`](docs/CONTINUATION_0.97.0.md).

## Multiple seasonal-trend decomposition (v0.99.0)

`statsmodels_mstl` adds `mstl_fit` (alias `mstl_decompose`) to estimate
multiple seasonal components by iterative STL fitting. The API supports
explicit and default seasonal windows, robust or nonrobust STL controls,
fixed or automatically estimated Box-Cox transformations, automatic sorting
of periods, and omission of periods too long for the sample. The result
has trend, residual, and one seasonal column per retained period.

See [`docs/CONTINUATION_0.99.0.md`](docs/CONTINUATION_0.99.0.md).
The 120-case independent statsmodels 0.14.6 regression suite is run with
`bash tools/verify_mstl_gfortran.sh`.

### New in v0.102.0: Bayesian Gaussian imputation

`statsmodels_bayes_mi` adds `bayes_gauss_initialize`, posterior simulation
for a multivariate Gaussian mean and covariance (Gibbs sampling with
Gaussian and inverse-Wishart priors), conditional draws of missing values,
and `bayes_gauss_fit` for OLS multiple-imputation analysis with Rubin pooling.
The update stages are checked against statsmodels 0.14.6 with identical
standard-normal inputs. See `docs/CONTINUATION_0.102.0.md`.

Run `bash tools/verify_bayes_mi_gfortran.sh` for the new tests.

## Inter-rater reliability and agreement (v0.111.0)

`use statsmodels` or `use statsmodels_inter_rater` exports
`aggregate_raters`, `to_table`, `fleiss_kappa`, `randolph_kappa` and
`cohens_kappa`. Cohen's function returns a `kappa_results` derived type,
including unweighted and custom-weighted agreement, asymptotic variance,
confidence bounds, and z/p-value inference. Raw integer rater categories may
be automatically relabeled or interpreted as explicit zero-based labels via
`n_cat`. For code and limitations, see `docs/CONTINUATION_0.111.0.md`.

```sh
bash tools/verify_inter_rater_gfortran.sh
```


## Normality and distribution goodness-of-fit tests (v0.112.0)

`use statsmodels` or `use statsmodels_gof` to call `lilliefors` / `kstest_fit`
(`dist='norm'` or `'exp'`), `kstest_normal`, `kstest_exponential`, and
`normal_ad`. These return `gof_test_results` with `%statistic`, `%pvalue`,
`%status`, `%message`, and, for Lilliefors, `%d_plus` and `%d_minus`.
`anderson_statistic_normal(x)` returns the A² statistic alone; optional
`mean_value` and `std_value` supply a fully specified normal CDF.

Calibration is reproduced from the statsmodels 0.14.6 BSD-3-Clause simulation
critical-value tables (including the asymptotic continuation above 1,600
observations). For exponential Lilliefors, `pvalmethod='approx'` is overridden
to the calibrated table method as in Python statsmodels. Normal `approx` uses
the Dalal–Wilkinson approximation only when its p-value is <= 0.1.
The Anderson–Darling p-value uses the Stephens adjustment for fitted mean and
sample standard deviation, not the unadjusted known-parameter null.

```sh
bash tools/verify_gof_gfortran.sh
```

For the full API and source provenance see `docs/CONTINUATION_0.112.0.md`.

## v0.118.0: Autoregressive distributed lag and error-correction models

The new `statsmodels_ardl` module exports `ardl_fit`, `uecm_fit`,
`ardl_select_order` and the five-case Pesaran-Shin-Smith asymptotic
cointegration bounds test (`uecm_results%bounds_test(case)`). ARDL supports
recursive forecasting with supplied future predictors. The package also
exports these routines through `use statsmodels`. See
`docs/CONTINUATION_0.118.0.md` and `example/ardl_example.f90`.
Run `bash tools/verify_ardl_gfortran.sh` for the cross-language tests.

## Recursive least squares (v0.121.0)

`statsmodels_recursive_ls` implements expanding-window `RecursiveLS` with exact
initial OLS values, Kalman-style coefficient updates, recursive residuals,
CUSUM/CUSUM-square paths and critical bands. Both package variants export
`recursive_ls_fit`, `recursive_ls`, `recursive_ls_results`, and
`recursive_ls_bounds_results` through `use statsmodels`. See
`docs/CONTINUATION_0.121.0.md` for numerical validation and limitations.


## Tukey HSD and Games-Howell simultaneous comparisons (v0.122.0)

`statsmodels_multicomp` adds `pairwise_tukeyhsd(y,groups,alpha)` for
Tukey-Kramer comparisons with unequal group counts and integer or character
labels. Pass `use_var='unequal'` for Games-Howell comparisons with group-specific
variances and Welch-Satterthwaite degrees of freedom. `tukeyhsd(means,counts,mse)`
and `games_howell(means,counts,variances)` use summary statistics. Outputs include
adjusted p-values, simultaneous confidence intervals, rejection decisions, and
studentized-range quantiles. All numerical integrations are performed in Fortran
without optional numerical libraries. See `docs/CONTINUATION_0.122.0.md`.

Run `bash tools/verify_multicomp_gfortran.sh` from either package root.

## v0.123.0 — GLSAR with autoregressive errors

`glsar_fit(y,x,order=2,maxiter=5)` iteratively estimates AR(p) residual
coefficients via adjusted Yule–Walker equations, then fits GLS to the
whitened observations. `glsar_fit_given_rho(y,x,rho)` performs a
single GLS fit with fixed AR coefficients. All methods are exported
through `use statsmodels`. No intercept is added implicitly.

Run `bash tools/verify_glsar_gfortran.sh`; see
`docs/CONTINUATION_0.123.0.md` for numerical verification.

Full-library GNU Fortran build verification: 94/94 portable modules and
all selected regressions passed. FPM was not available to verify Windows builds.


## v0.124.0 — Quadratic Inference Functions (QIF)

`statsmodels_qif` adds `qif_fit` and `qif_objective` for the Gaussian,
Poisson-log, and Bernoulli-logit families with independence, exchangeable,
and autoregressive covariance bases. `qif_results` provides coefficients,
model selection criteria (except independence), moment-based covariance,
Wald inference, optimization history and fitted predictions.

Run `bash tools/verify_qif_gfortran.sh`; see `example/qif_example.f90` and
`docs/CONTINUATION_0.124.0.md` for numerical validation and limitations.

## Categorical generalized estimating equations (v0.125.0)

`src/categorical_gee.f90` implements `ordinal_gee_fit` and
`nominal_gee_fit` under independent working correlation, with cluster-robust
standard errors, model-based covariance, and category-probability predictions.
Ordinal GEE adds its own cutpoint intercepts; do not add a constant to `x`.
Nominal GEE uses the highest category as baseline and does not add an intercept.
Both accept integer category and cluster labels, including non-contiguous labels.
Only the independence working covariance is provided in this release.
The nominal mean derivative deliberately follows statsmodels 0.14.6 (and is
not identical to the exact multinomial maximum-likelihood derivative).

Run `bash tools/verify_categorical_gee_gfortran.sh` to check the numerical
reference fixtures, or `python tools/make_categorical_gee_reference.py` to
regenerate them using Python statsmodels. See
`docs/CONTINUATION_0.125.0.md` for limitations and details.


### Forecast accuracy: Diebold–Mariano test (v0.131.0)

`use statsmodels, only : diebold_mariano_test, diebold_mariano_results`
for comparing two forecasts by MSE, MAE/MAD, MAPE or polynomial loss.
Use `horizon`, `lags`, `kernel='bartlett'` or `'uniform'`,
`harvey_adj=.true.`, and `alternative='two-sided'`, `'larger'` or
`'smaller'` to control the test. `diebold_mariano_from_losses` accepts
caller-computed losses and `diebold_mariano_from_diff` accepts their
differential. See `docs/CONTINUATION_0.131.0.md`.

### Robust skewness (v0.139.0)

`medcouple(y [, status])` calculates the exact robust skewness for a rank-one sample.
`medcouple(y2d [, axis, status])` processes columns (axis=1, default) or rows
(axis=2); axes are **Fortran 1-based**, unlike Python. Both generic
functions are exposed through `statsmodels_stattools`,
`statsmodels_nonparametric`, and `statsmodels`. The exact kernel uses
quadratic space and time, with a 20-million-pair memory safety cap;
the faster approximate medcouple algorithm is not implemented.


## Added in v0.142.0 — Goldfeld–Quandt heteroskedasticity test

`het_goldfeldquandt` is now exported by both `statsmodels_diagnostic` and the umbrella `statsmodels` module. It returns a `goldfeldquandt_results` derived type with the F ratio, p-value, residual mean squares and degrees of freedom, and status/error fields. Sorting by a designated regression-column value, integer or fractional sample splitting, exclusion of a middle block, and increasing/decreasing/two-sided alternatives are available. See `docs/CONTINUATION_0.142.0.md` and `example/goldfeldquandt_example.f90`.

### Encompassing non-nested regression comparison (v0.146.0)

`compare_encompassing(y, X, Z)` and `compare_encompassing(results_x, results_z)`
perform the two Davidson--MacKinnon Wald F-tests for whether one OLS
regression encompasses the other. Both results are returned in an
`encompassing_results` derived type as `%x` and `%z`, each with `statistic`,
`pvalue`, `df_num`, `df_denom` and `status`; the top-level object also has
`status` and `message`. Non-nested designs are required. `cov_type=` accepts
`nonrobust`, `HC0`, `HC1`, `HC2`, `HC3`, `HAC`, optionally with `hac_lags=` and
`hac_correction=`. Provide intercepts explicitly in both design matrices.
See `example/encompassing_example.f90` and `docs/CONTINUATION_0.146.0.md`.

### Vuong non-nested likelihood comparison (v0.147.0)

`compare_vuong(loglikeobs1, loglikeobs2, nparams1, nparams2, correction, alternative)`
provides the Vuong non-nested likelihood comparison on *matched, observation-wise*
log-likelihood contributions. `vuong` is an alias. The result `vuong_results`
returns a signed normal z-statistic, p-value, sample SD, mean log-likelihood
ratio, AIC/BIC penalty, status, and diagnostic message. Corrections are `none`,
`aic`, `bic`; alternatives are `two-sided`, `larger`, `smaller`. Parameter
counts are required for AIC/BIC. Identical contributions have zero comparison
variance and return status 4 (not a misleading p-value). This function matches
`statsmodels.stats.diagnostic.compare_vuong` (added in statsmodels 0.15.1),
although it accepts raw log-likelihood vectors rather than model result objects.
**Only use for non-nested or appropriate overlapping models on the same data;**
no distinguishability/preliminary test is performed. See
`docs/CONTINUATION_0.147.0.md` and `example/vuong_example.f90`.

## Engle–Granger cointegration (v0.158.0)

`statsmodels_tsa` and `statsmodels` now export `coint` and `coint_results`.
Use `coint(y0, y1, trend="c", maxlag=..., autolag="aic")`, with y1 either one series or a matrix.

## v0.192.0: Deterministic time-series regressors

The `statsmodels_deterministic` module implements integer-position variants of `statsmodels.tsa.deterministic.TimeTrend`, `Seasonality`, `Fourier`, and `DeterministicProcess`. The factory `deterministic_process(nobs, ...)` returns a model with `in_sample()`, `out_of_sample(steps)`, and `range(first,last)` methods. The result type contains `values`, `names`, `status`, and `message`. All time positions and ranges are one-based and inclusive. See `docs/CONTINUATION_0.192.0.md`.


## v0.196.0 — Hannan–Rissanen ARMA estimator

The public `hannan_rissanen` function estimates nonseasonal ARMA coefficients by long-AR Yule–Walker initialization, innovations OLS, and optional bias correction. Sparse AR and MA lag subsets are supported. The algorithm is tested against 320 statsmodels 0.14.6 reference datasets; see `docs/CONTINUATION_0.196.0.md`.

Run `python tools/verify_hannan_rissanen_gfortran.py --all` for reproducible tests.

## v0.200.0 (2026-11-23) — grouped ProcessMLE and exact GP covariance adaptation

Added a grouped nonstationary Gaussian process regression likelihood, analytic
score, BFGS maximum likelihood fit, standard errors and predictors; generated
170 Python statsmodels comparison fixtures and five fit cases. Added a portable
exact-GP utility supporting derivative observations and full observation-noise
covariance, including covariance/derivative formulas adapted from the Apache-2.0
`ots22/gpf` repository, plus 65 independent NumPy reference cases. Credited
`gpf` and the MIT `fortgp` reference project in third-party notices.
Detailed coverage and tests: `docs/CONTINUATION_0.200.0.md`.

## v0.201.0 (2026-11-23) — sparse projected-process DTC and FITC GPs

Added `statsmodels_gp_projected` with diagonal independent observation noise,
arbitrary inducing locations, anisotropic RBF covariance, derivative inputs,
full joint predictive covariance, DTC and FITC covariance approximations,
and an independently checked Gaussian log marginal likelihood. Source is
attributed to Apache-2.0 `ots22/gpf`; FITC is a new extension. Detailed
coverage, tests and limitations: `docs/CONTINUATION_0.201.0.md`.

## v0.210.0 (2026-11-23) — GP-1/GP-2 generalized-Poisson regression

Added generalized-Poisson count regression with Newton likelihood fitting,
analytic score and observed information, alpha inference, offsets/exposures,
intercept insertion and count prediction. Verified against Python statsmodels
0.14.6 with 32 fitted and eight underdispersion reference datasets. Detailed
results, assumptions and limitations: `docs/CONTINUATION_0.210.0.md`.


## v0.241.0 (2026-11-25) — Poisson dispersion and zero-inflation diagnostics

Added the four public count diagnostics in `src/poisson_diagnostics.f90`:
seven Dean/Cameron–Trivedi tests (including HC3), regression-adjusted zeros,
van den Broek and Jansakul–Hinde scores. Corrected the upstream CT NB1
predictor and JH degrees of freedom, with optional compatibility conventions.
All 96 fitted-model reference datasets and 3,909 scalar comparisons passed.
See `docs/CONTINUATION_0.241.0.md`.

## v0.243.0 (2026-11-25) — binomial rejection regions and equivalence power

Added exact equal-tail and TOST rejection regions, exact binomial TOST
power and normal-based TOST power with normal or binomial probability
calculation. Reused bundled SciFort stable incomplete-beta tails and
improved existing one-sided binomial p-values. Corrected negative power
for empty rejection regions, ambiguous inactive-tail endpoints and
negative upper-count rounding. Added 2,935 independent reference cases
and a public example. See `docs/CONTINUATION_0.243.0.md`.

## v0.256.0 (2026-11-26) — equality-constrained GLM estimation

Added `glm_fit_constrained` for Bernoulli-logit and Poisson-log models using
a pivoted null-space parameterization for `R*beta=q`, with transformed covariance
and likelihood-ratio inference. Added offsets to the existing canonical GLMs
and prediction interface. See `docs/CONTINUATION_0.256.0.md`.

## v0.264.0 (2026-11-26) — stationary GEE

Added `gee_stationary_fit` and `gee_stationary_results` to `statsmodels_gee`
with arbitrary integer measurement times or within-cluster grid order, lagwise
residual moments, banded Cholesky solves, and positive-definite shrinkage.
See `docs/CONTINUATION_0.264.0.md`.


## v0.265.0 (2026-11-26) — bias-reduced GEE covariance

Added Mancl–DeRouen covariance selection for independence, exchangeable, AR(1),
nested, unstructured and stationary GEE, using coefficient-space cluster
leverage corrections and explicit singular deletion diagnostics. See
`docs/CONTINUATION_0.265.0.md`.

## v0.273.0 (2026-11-26) — continuously updated IV/GMM

Added linear and nonlinear continuously updated GMM estimation, a public criterion/gradient
routine, HC0/HC1/Bartlett-HAC/iid weighting, full derivatives of the parameter-dependent weight
matrix and convergence diagnostics. Reuses the existing IV/GMM inference and prediction API.
See `docs/CONTINUATION_0.273.0.md`.


## v0.274.0 (2026-11-26) — one-way clustered IV/GMM

Added cluster-robust covariance for IV2SLS, clustered one-step/two-step/iterated
linear and nonlinear GMM, and continuously updated clustered GMM, including
analytic projected cluster-sum covariance derivatives, optional CR1 correction,
and rank safeguards. See `docs/CONTINUATION_0.274.0.md`.

## v0.279.0 (2026-11-27) — kernel ridge regression

Added `kernel_ridge_fit` and `kernel_ridge_select` with six built-in kernels,
custom kernel callbacks, out-of-sample prediction, optional unpenalized
intercept, exact leave-one-out diagnostics from one Cholesky factorization
and joint scale/ridge grid selection by LOOCV or GCV. See
`docs/CONTINUATION_0.279.0.md`.

## v0.280.0 (2026-11-27) — orthogonal-series density estimation

Added `density_orthopoly_fit`, `density_orthopoly_select` and
`orthopoly_vander` with five orthogonal basis options, automatic or explicit
finite support, least-squares CV order selection, and optional clipping and
normalization. See `docs/CONTINUATION_0.280.0.md`.

## v0.281.0 (2026-11-27) — maximum product-of-spacings estimation

Added `mps_fit`, `fit_mps`, `logmps` and `mps_criterion` with CDF/log-tail
callbacks, optional analytic derivatives, grouped ties, BFGS fitting,
inverse-Hessian inference and approximate Moran goodness-of-fit. See
`docs/CONTINUATION_0.281.0.md`.

## v0.282.0 (2026-11-27) — binned continuous-distribution estimation

Added `fitbinned`, `fitbinnedgmm`, `binned_distribution_fit` and
`binned_probabilities` with multinomial likelihood, two-step optimal GMM,
legacy and identity weights, stable log tails, conditional ranges,
multinomial covariance and goodness-of-fit. See
`docs/CONTINUATION_0.282.0.md`.

## v0.283.0 (2026-11-27) — transformed continuous distributions

See `docs/CONTINUATION_0.283.0.md` for monotone and two-branch transforms.

## v0.284.0 (2026-11-27) — Azzalini skew distributions

See `docs/CONTINUATION_0.284.0.md` for skew-normal and skew-t distribution routines.

## v0.285.0 (2026-11-27) — multivariate rectangle probabilities

See `docs/CONTINUATION_0.285.0.md` for randomized quasi-Monte Carlo normal and t probabilities.

## v0.286.0 (2026-11-27) — panel regression

Added `panel_fit` and `repanel_cov` for pooled, between, fixed-effects and
random-effects panel regression, iterative two-way absorption,
variance-component estimation and clustered inference. See
`docs/CONTINUATION_0.286.0.md`.

## v0.287.0 (2026-11-27) — panel AR(1) regression

Added `panel_ar1_fit` with conditional and stationary profile estimation,
integer time gaps, entity fixed effects, known or estimated autoregression,
and HC/cluster covariance. See `docs/CONTINUATION_0.287.0.md`.

## v0.288.0 (2026-11-27) — short-panel feasible GLS

Added `short_panel_gls_fit` and `short_panel_gls2_fit` for unrestricted
within-entity covariance, residual moment and Gaussian EM updates for
balanced/unbalanced panels, covariance regularization, and clustered
inference. See `docs/CONTINUATION_0.288.0.md`.

## v0.289.0 (2026-11-27) — discrete information-theoretic statistics

Added Shannon, Renyi and Tsallis entropies, joint/conditional entropy, mutual
information, KL and generalized divergences, equal-frequency and equal-width
discretization, and weighted empirical joint probability tables. See
`docs/CONTINUATION_0.289.0.md`.
