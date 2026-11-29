# Continuation 0.286.0 — panel-data regression

Base: the complete v0.285.0 ZIP. All 1909 archived files were checked
against the extracted source tree before modifications. This release adds
panel regression motivated by `statsmodels.sandbox.panel.panelmod`.
Upstream `PanelModel` cannot be imported with current pandas because it
imports the removed `pandas.Panel` class. Its two-way demeaning is
unfinished for general unbalanced panels; random-effects fitting is
also unfinished. The Fortran module implements the statistical models
independently rather than preserving these upstream defects.

## Public interfaces

```fortran
use statsmodels, only : panel_fit, panel_regression_fit, panel_regression_results, repanel_cov
! f = panel_fit(y, x, entity, time, model='fixed', effects='twoway', &
!               cov_type='cluster_entity', add_intercept=.true.)
! f = panel_fit(y, x, entity, model='random')
! f = panel_fit(y, x, entity, model='random', variance_effect=0.5_dp, variance_error=1.0_dp)
```

`panel_fit` is an alias for `panel_regression_fit`. It returns a
`panel_regression_results`. All real arrays are real64. `y(n)`, `x(n,k)`
and `entity(n)` are required. `time(n)` is optional unless a time effect
or time covariance is requested. Labels are arbitrary default-kind
integers; data need not be sorted or balanced. Repeated entity/time cells
are supported and are grouped together in the intersection covariance.

Optional arguments:

- `model`: `'pooled'` (default), `'between'`, `'fixed'`, `'random'`.
- `effects`: `'entity'` (default; alias `'oneway'`), `'time'`, or `'twoway'`
  (alias `'twoways'`). Pooled regression ignores effects in estimation.
  Between and random-effects models support one effect dimension only.
- `add_intercept`: default false; prepend a constant if the design does
  not already contain a nonzero constant. Fixed effects absorb it.
- `between_weighted`: default false; weight each group mean by its
  observation count if true. Only for between regression.
- `cov_type`: `'nonrobust'` (default), `'HC0'`, `'HC1'`, `'cluster_entity'`
  (alias `'cluster'`), `'cluster_time'`, or `'cluster_twoway'`.
  Between regression permits the first three only because aggregation
  discards observation-level cluster information.
- `cluster_correction`: default true; CR1 factor
  `G/(G-1)*(n-1)/df_resid` for each cluster dimension and intersection.
  Includes all absorbed degrees of freedom; no nested-effect exemptions.
- `use_t`: defaults to true for nonrobust and cluster covariance, false
  for HC0/HC1. Student-t reference df is residual df for nonclustered
  inference and G-1 (minimum of both cluster counts minus 1) otherwise.
  All robust and feasible-GLS inference is asymptotic/approximate.
- `tolerance`, `maxiter`: scaled two-way demeaning tolerance (default
  1e-12) and maximum sweeps (default 10000). Nonconvergence is a failure,
  not silently treated as a successful fit.
- `variance_effect`, `variance_error`: optional pair of known variance
  components for random-effects GLS. Require finite effect variance >=0
  and positive error variance. If omitted, estimate both as described below.

Result fields:

- `params`, `cov_params`, `bse`, `tvalues`, `pvalues`, `conf_int(alpha)`.
  Estimates are ordered by `column_index` (1-based column numbers in
  the design **after** optional intercept insertion). The FE estimator
  reports `absorbed_columns` and only returns coefficients for identifiable
  columns. Individually absorbed columns are removed; joint rank failures
  are reported instead of arbitrary pseudoinverse coefficients. The
  absorption threshold is 10 times the projection tolerance on max-abs
  scaled columns; SVD checks numerical identification of the retained design.
- `rank_effects`, `rank`, `df_resid`, `df_inference`, `ncomponents`,
  `iterations`, `nobs`, `nobs_fit`, `nentity`, `ntime`, `nclusters`.
  Entity/time labels and counts are returned in ascending label order.
  `ncomponents` refers to the bipartite incidence graph for two-way FE.
- `fittedvalues`, `resid`, `transformed_resid`, `ssr`, `scale`,
  `normalized_cov_params`, `rsquared`. Between results are ordered by
  `estimation_labels`; others retain the original observation order.
  `ssr` is computed in transformed/weighted coordinates. `scale` is
  SSR/df except for random effects (the supplied or estimated error
  variance). The normalized covariance is the transformed-design bread
  in original coefficient units. Pooled/between R-squared is centered
  when an explicit constant exists; FE and RE use uncentered transformed
  R-squared. These definitions are not the same as all R-squared measures
  reported by Stata or linearmodels.
- `absorbed_effect` for FE is the fitted sum of all absorbed effects in
  original observation order. It is invariant to the choice of reference
  categories; separate entity/time coefficient normalizations are not
  provided. `fittedvalues` for RE is the marginal fixed-part prediction,
  not conditional BLUP prediction of random effects.
- `variance_effect`, `variance_error`, `variance_truncated`, `theta` for RE.
  `theta` is ordered by the selected entity/time labels.
- `status`: 0 success, 1 invalid input, 2 numerical identification or
  variance-component failure, 3 two-way projection limit, 4 cluster
  covariance failure. `message` describes the reason. Two-way cluster
  covariance can be indefinite; no PSD projection is applied. Negative
  diagonal entries yield NaN standard errors and inference, with a warning
  in `message`; this is not a failure of the coefficient estimate.

`repanel_cov(groups, variances [,status])` constructs the dense matrix
`sum_j variance(j)*D_j*D_j' + variance(last)*I` for one or several additive
random-intercept dimensions. `groups` is an `(n,d)` integer matrix and
`variances` has `d+1` entries. Unlike the inconsistent upstream `sigmas`
convention, these are explicitly variances (not standard deviations).
This routine returns only the covariance, not its inverse or square root.
Invalid inputs return a `(0,0)` matrix and nonzero optional status. This
helper is dense; one-way RE fitting does not allocate an n-by-n matrix.

## Algorithms

Fixed effects use the Frisch-Waugh-Lovell theorem. One-way effects are
removed by subtracting group means. Two-way effects are removed by
alternating projections onto the orthogonal complements of the entity and
time dummy spaces, not by a single pass of double demeaning (which is
inaccurate on unbalanced panels). Per-column scaling and a user-controlled
projection tolerance control roundoff and identification. The bipartite
entity/time graph has `C` connected components, giving the exact dummy
rank `G+T-C`, including disconnected panels. Residual df is
`n-rank_effects-rank(X_within)`. For weakly connected panels, iterative
projection can be slow and numerical absorption is tolerance dependent.
The implementation reports a projection-limit status rather than returning
an unconverged estimate. It does not support observation weights for FE.

Between estimation regresses group averages; count weighting is optional.
One-way random-effects GLS estimates the error variance from within
residuals divided by `n-G-rank(X_within)`; a rank-deficient within design
can still identify a residual sum of squares for this preliminary step.
For the full-rank unweighted between design, the residual maker `M_B`
satisfies

```
E[SSR_B] = sigma_effect^2 * (G-k) + sigma_error^2 * trace(M_B diag(1/T_g)).
```

Use this moment equation for the effect variance (truncate at zero).
For balanced panels this is the familiar within/between variance formula.
Estimated RE requires a full-rank between design and positive within
error variance. Supplying both variance components bypasses this step.
Whitening uses `theta_g = 1 - sqrt(sigma_error^2 /
(sigma_error^2 + T_g*sigma_effect^2))`; no dense covariance is needed.
Model-based covariance is `sigma_error^2 * inverse(X_star' X_star)`.
Variance-component estimation uncertainty is not propagated into this
plug-in covariance. Two-way random effects, ML/REML variance estimates,
conditional random-effect predictions, Hausman tests and dynamic panel
estimators are not included in this release.

Sandwich covariance uses the transformed design and residuals for
OLS/WLS/FE, and original-observation GLS scores
`(sigma_error^2 * Omega^{-1} X)_i * residual_i` for RE. Cluster sums use
the existing O(n log n) sandwich routines. HC0/HC1 for RE treat these
scores as uncorrelated across observations; entity clustering is normally
preferable when within-entity errors may be dependent. Two-way clustering
uses the Cameron-Gelbach-Miller inclusion/exclusion formula. Inference
requires a sufficiently large number of independent clusters.

## Verification

`tools/generate_panel_regression_reference.py` uses independent dense dummy
QR projection, NumPy least squares, SciPy symmetric GLS whitening and
explicit cluster score aggregation. It generates 384 reference fits,
including balanced/unbalanced panels, disconnected components, repeated
cells, time-invariant regressors, variance truncation, supplied variance
components, and the Grunfeld investment dataset. All 384 direct comparisons
with statsmodels 0.14.6 OLS or GLS passed in the generator. For FE, slope
estimates, residuals and every requested covariance are also compared to
full-rank explicit dummy-variable OLS; for RE the known-covariance GLS
coefficients and (where requested) normalized covariance are compared.
The old `PanelModel` wrapper itself cannot be imported with pandas 2.3.5.

The GNU Fortran 14.2 runtime-checked suite passed all 384 fits and 105437
scalar checks (maximum scaled discrepancy 8.59757e-13), including 12
fits with variance estimates truncated to zero. Additional checks cover
permutation invariance, intercept/column mapping, nonconvergence, joint
rank deficiency, missing time labels, invalid variances and dense
multi-component covariance construction. The example ran successfully.

All 207 library units and 597 test/example sources compiled or were reused
from the prior verified build. The 461 pending/dependent test/example
sources were recompiled. Eight earlier runtime suites passed: regression,
GLS, sandwich covariance, panel sandwich covariance, OneWayLS, Theil GLS,
general GMM and multivariate probabilities. FPM itself was unavailable;
verification used `gfortran -std=f2018 -Werror=implicit-interface -fcheck=all
-O0` and the verification script. Existing callback code generates GNU
linker executable-stack warnings. Not every example or test was executed.

```sh
fpm test --target test_panel_regression
fpm run --example panel_regression_example
python tools/verify_panel_regression_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement `statsmodels.sandbox.regression.ar_panel.PanelAR1`: panel
regression with within-entity AR(1) errors and profile estimation of the
AR coefficient. Include conditional Cochrane-Orcutt and stationary
Prais-Winsten likelihood/GLS transformations, arbitrary time ordering,
gaps in observation times, optional fixed effects, and model-based and
cluster-robust inference. This introduces another panel econometric
algorithm without requiring changes to the existing estimators.
