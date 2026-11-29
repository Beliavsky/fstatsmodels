# Continuation 0.287.0 — panel AR(1) regression

Base: complete v0.286.0 archive; all 1916 archived files matched the extracted
source tree by CRC before modification. This release adds an independent
implementation motivated by `statsmodels.sandbox.regression.ar_panel.PanelAR1`.
The upstream conditional SSR objective assumes consecutive observations and
contiguous sorted groups. The Fortran implementation retains this objective
for regular panels and adds stationary likelihood, arbitrary ordering, and
correct gap-dependent transitions and variance adjustments.

## Public API

```fortran
use statsmodels, only : panel_ar1_fit, panel_ar1_results
! type(panel_ar1_results) :: f
! f = panel_ar1_fit(y, x, entity, time, fixed_effects=.true., cov_type='cluster')
! f = panel_ar1_fit(y, x, entity, method='conditional', objective='ssr')
! f = panel_ar1_fit(y, x, entity, time, rho=0.6_dp, add_intercept=.true.)
```

`y(n)` and `x(n,k)` are real64, `entity(n)` and optional `time(n)` are
integer arrays. Entity labels can be arbitrary integers. If time is given,
observations are internally sorted by entity and time using stable merge
sort. Within-entity duplicate times are rejected. If time is omitted, each
entity's observations are taken in their original input order with a unit
step. Time differences are computed using int64 to prevent overflow of the
default integer difference. The time unit is chosen by the caller; it must
represent a discrete unit of the AR(1) process.

Optional arguments:

- `method`: `'prais-winsten'` (default; alias `'stationary'`) includes
  the first observation of every group. `'cochrane-orcutt'` (alias
  `'conditional'`) omits each group's first observation from the objective.
- `objective`: `'ml'` or `'ssr'`. Defaults to `'ml'` for stationary,
  `'ssr'` for conditional, matching upstream's regular-panel objective.
  Use `'ml'` with irregular gaps to account for the variance and determinant
  changes, and for stationary estimation. SSR with varying whitening scales
  can favor near-unit-root solutions and is not likelihood estimation.
- `rho`: optional known AR coefficient strictly between -1 and 1. If
  omitted, optimize the chosen profile objective on `rho_bounds`, default
  [-0.99,0.99]. `grid_size` (default 41, range 3..10001) is the coarse grid
  size; refine each grid-detected local minimum (including endpoints) using
  bounded golden-section search with `tolerance` (default 1e-9) on rho.
  The result is the best encountered objective, not a guarantee of a global
  minimum. A supplied known rho need not be inside the search interval.
- `fixed_effects`: default false; fit an intercept per contributing entity
  via exact weighted absorption, not a dense dummy matrix. Individually
  time-invariant or nearly time-invariant columns (scaled range threshold
  1e-12) are dropped. Joint collinearity of retained columns is checked by
  SVD. Supports an empty slope design for entity-intercept-only models.
- `add_intercept`: default false; prepend a constant if none exists.
  With fixed effects the constant is absorbed. Returned `column_index`
  refers to the design after any intercept insertion.
- `cov_type`: `'nonrobust'` (default), `'HC0'`, `'HC1'`, `'cluster'`
  (alias `'cluster_entity'`). `cluster_correction` (default true) uses
  G/(G-1)*(m-1)/df, with contributing entities G and transformed row count m.
  `use_t` defaults true for nonrobust/cluster and false for HC0/HC1.
  Student reference df is G-1 for cluster and df otherwise. HC and cluster
  scores are computed in the whitened coordinates; clustering by entity
  preserves the full within-entity GLS score.

## Method

For independent entities with a common stationary AR coefficient rho and
unit-step innovation variance sigma^2, consecutive recorded observations
separated by d>0 have q=rho^d and conditional innovation variance
sigma^2*(1-q^2)/(1-rho^2). The row of the transformed design and response is

    w*(v_current-q*v_previous), w=sqrt((1-rho^2)/(1-q^2)).

In stationary estimation the first row is sqrt(1-rho^2)*v_first.
Cochrane–Orcutt omits that row. This exact precision factor is sparse and
never constructs an n by n covariance matrix. The whitened entity dummy
has value w*(1-q) on transition rows and sqrt(1-rho^2) on stationary first
rows. Projection onto these group dummies followed by a scaled SVD solves
for the slopes, and back substitution recovers the intercepts.

With m transformed rows, transformed residual sum of squares S and weights
w_i, the Gaussian profile log likelihood is

    sum(log(w_i)) - m/2*(log(2*pi*S/m)+1).

The stationary form uses all observations, while the conditional form
uses only the conditional transitions. The criterion is minus this
likelihood for ML and the unscaled transformed SSR for SSR. Internally the
response and design are scaled to stabilize least squares.

## Results and limitations

- `rho`, `rho_estimated`, `boundary`, `evaluations`, `criterion`, `loglike`,
  `ssr`, `scale`. The reported scale is SSR/df, an estimate of unit-step
  innovation variance, whereas profile likelihood uses SSR/m. Profile
  estimates of rho may be biased, especially with short panels and many
  fixed effects; no incidental-parameters correction is applied.
- `params`, `normalized_cov_params`, `cov_params`, `bse`, `tvalues`,
  `pvalues`, `conf_int(alpha)` refer to the identifiable regression slopes
  (or all design coefficients without fixed effects). Bread is in original
  coefficient units. Inference treats the known/fitted rho as fixed; no
  standard error for rho or joint rho-beta inference is currently provided.
- `resid` and `fittedvalues` retain input order and are level quantities,
  not forecasts conditional on a previous innovation. `transformed_resid`
  is sorted by entity/time and contains the rows indexed by `row_index`
  (one-based original row indices). `entity_effects` is ordered by sorted
  `entity_labels` and is empty for non-FE fits. In conditional FE fitting,
  a singleton's effect, level fitted value and residual are NaN because it
  does not contribute to estimation; stationary singletons are supported.
- `nobs`, `nobs_fit`, `nentity`, `nclusters`, `rank_effects`, `rank`,
  `df_resid`, `df_inference`, `column_index`, `absorbed_columns`.
  `nclusters` counts contributing groups for all covariance choices. df is
  m-rank-rank_effects. The estimate of rho is not deducted from regression df.
- `status=0` successful (boundary solutions are flagged in `message`),
  `status=1` invalid input, `status=2` rank, degrees of freedom, feasibility
  or identification failure. No transitions and numerically flat profiles
  are rejected. Some schedules do not distinguish positive and negative
  rho (e.g. all even gaps); the search is not an identifiability proof and
  callers may impose sign restrictions with `rho_bounds`. Unit roots,
  entity-specific AR coefficients, noninteger time gaps, time/two-way
  fixed effects, and non-Gaussian likelihoods are not implemented.

## Verification

`tools/generate_panel_ar1_reference.py` generates 138 deterministic reference
fits using independent dense rectangular precision factors and explicit
entity dummy regressions in NumPy. It cross-checks coefficients and
covariance with statsmodels 0.14.6 OLS in all 138 cases and additionally
compares 69 stationary fits with dense GLS. There are 80 direct comparisons
with the original `PanelAR1.fit_conditional` objective. Fixtures include
positive/negative rho, estimated/supplied rho, unbalanced and irregular time
schedules, singletons, entity-only designs, all covariance types, finite
sample corrections, both profile objectives, and bounds.

The runtime-checked Fortran test passed all 138 cases and 21133 scalar
checks (maximum scaled discrepancy 5.39608e-8), including 8 boundary fits.
Additional checks cover permutation invariance, implicit consecutive time,
intercept-only and FE-only models, duplicate times, missing time labels,
rank deficiency, invalid rho and bounds, no transitions, large integer time
gaps, and numerical nonidentification. The example runs both estimators.

All 208 library units and 599 test/example sources compiled or were reused
from the source-verified prior build; 463 pending test/example files were
recompiled. Nine earlier runtime regression suites also passed. Verification used GNU Fortran 14.2 with runtime checks and
strict implicit interfaces. FPM was unavailable. Existing callback code
may produce GNU executable-stack linker warnings. Not every test was run.

```sh
fpm test --target test_panel_ar1
fpm run --example panel_ar1_example
python tools/verify_panel_ar1_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

Implement `statsmodels.sandbox.panel.panel_short.ShortPanelGLS` and
`ShortPanelGLS2` for common unrestricted within-entity covariance matrices
and iterative feasible GLS. Include balanced and unbalanced panels,
user-supplied covariance, pairwise residual covariance estimation or
likelihood-based missing-time covariance updates, positive-definiteness
checks/shrinkage, cluster-robust inference and iteration diagnostics. This
extends the new panel models beyond a common AR(1) structure.
