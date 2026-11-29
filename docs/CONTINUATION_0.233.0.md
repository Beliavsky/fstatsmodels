# v0.233.0 — Cox residual diagnostics and cluster-robust covariance

Extends `statsmodels_duration` and its `statsmodels` re-exports with
martingale, Schoenfeld and score residuals, risk-weighted covariate averages,
and one-way cluster-robust covariance, following `PHRegResults` and
`PHReg.robust_covariance` in statsmodels 0.14.6. No new runtime dependency.

## Interface

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : phreg_fit, phreg_results, &
    phreg_diagnostics, phreg_diagnostic_results

type(phreg_results) :: fit
type(phreg_diagnostic_results) :: diag
! time, entry, offset: real(dp) vectors, x: real(dp) (n,k)
! event: 0/1 integer vector, strata and groups: integer vectors
fit = phreg_fit(time, event, x, ties='efron', entry=entry, &
    strata=strata, offset=offset, groups=groups)
if (fit%status /= 0) error stop 'Cox fit failed'
print *, fit%params, fit%bse, fit%n_clusters
print *, fit%cov_params, fit%naive_cov_params

diag = phreg_diagnostics(time, event, x, fit%params, ties=fit%ties, &
    entry=entry, strata=strata, offset=offset, groups=groups)
if (diag%status /= 0) error stop 'Cox diagnostics failed'
print *, diag%martingale_residuals
print *, diag%schoenfeld_residuals
print *, diag%score_residuals
```

`phreg_fit` appends optional `groups` to the existing argument list. When
omitted, inference is unchanged. When supplied, `cov_params`, `bse`,
`zvalues` and `pvalues` use the CR0 cluster sandwich. `naive_cov_params`
retains the inverse observed information, `cov_type='cluster'`, and
`n_clusters` counts informative clusters. Model coefficients, log likelihood,
baseline estimates and predictions are unchanged. `groups` need not match
`strata` and can cross stratum boundaries. Both accept arbitrary integer
labels. `status=0` is required before using fit inference; if the MLE
converged but cluster covariance failed, `converged` may still be true.

`phreg_diagnostics` accepts arbitrary finite coefficients (not necessarily
an MLE). `ties`, `entry`, `strata`, `offset`, `groups`, and
`statsmodels_compat` are optional. The default tie method is Breslow;
entry, strata and offsets follow `phreg_fit`. Supply the same options as
used in fitting. If `groups` is omitted, all residuals and the information
are still returned, but covariance and cluster arrays are not allocated.
This can be used for residuals at regularized coefficients, but covariance
here is for the unpenalized model and is not valid post-selection inference.

## Results and statistical algorithm

At a distinct failure time t within a stratum, the risk set contains rows
with `entry < t <= time`; failures belong to this risk set. Let `D` be the
number of failures, `w_i=exp(x_i beta+offset_i)` (scaled locally by the
maximum log hazard), and `R=sum(w_i)` over the risk set.

- `martingale_residuals(n)` = event indicator minus the sum of `D*w_i/R`
  over the individual's observed at-risk interval. This is the Breslow
  baseline convention for either tie method, consistent with the existing
  right-continuous baseline cumulative hazard. Their sum is zero up to
  roundoff, even away from the MLE.
- `weighted_covariate_averages(m,k)` is the ordinary hazard-weighted risk-set
  mean at each distinct failure, ordered by `event_strata(m)` then
  `event_times(m)`.
- `schoenfeld_residuals(n,k)` is x minus the event-time risk-set mean for
  failures; censored rows are NaN. For Efron ties, subtract the average of
  all D substep means (defined below). Thus the sum over event rows equals
  the partial likelihood score.
- `score_residuals(n,k)` are observation-level centered contributions to
  the partial likelihood gradient, in original input row order. For Efron
  ties, let substep l=0,...,D-1 have failure weights multiplied by
  `1-l/D`, and let `p_il` be the normalized adjusted risk weights and
  `mu_l` their covariate mean. Add
  `(I[i fails at t]/D - p_il)*(x_i-mu_l)` at each substep. For Breslow
  the weights are unchanged at every substep. The sum over all rows
  equals the exact score. The implementation aggregates the substep
  coefficients before accumulating observation-level contributions.
- `informative(n)` is true if a row was at risk at any observed failure.
  Rows that never enter such a risk set have zero martingale and score
  residuals by default. No artificial contributions from event-free
  strata are added.
- `model_score(k)` and `information(k,k)` are the exact partial likelihood
  gradient and negative Hessian evaluated at `params`, using the model's
  requested tie method. Singular information is permitted for residuals
  alone.
- With `groups`, `cluster_labels(G)` contains sorted informative group
  labels and `cluster_scores(G,k)` the sums of individual score residuals
  within each group. If A is the inverse observed information and U is
  the matrix of cluster scores, `naive_covariance=A` and
  `robust_covariance=(U A)^T (U A)`. This is CR0, with no finite-sample
  correction, normal rather than Student-t inference, and at least two
  informative clusters. Clusters must be independent of each other.
  Few clusters can give unreliable inference; rank-deficient cluster
  covariance is possible and is not silently inverted.

The routine uses risk-set scans like the existing Cox fitter; diagnostics
are not a new sorted-sweep Cox fitter. The main cost is O(n*m*k^2) for
information evaluation and O(n*m*k + D_total*k) for residuals, with dense
n-by-k residual arrays and m-by-k risk means. Cluster aggregation uses a
stable sort, O(n log n), plus dense k-by-k covariance operations. There is
no automatic multiway clustering, CR1/CR2 correction, missing-data deletion,
or time-varying covariate expansion. `status=1` indicates invalid data or
numerical evaluation failure; `status=2` indicates cluster covariance could
not be computed. Residuals may still be available on covariance failure.

## Compatibility with statsmodels 0.14.6

`statsmodels_compat=.true.` on the diagnostic function uses the upstream
Breslow-style score and Schoenfeld residuals regardless of Efron likelihood,
with the Efron information retained if requested. This reproduces the
upstream sandwich when the risk sets agree and all rows are informative.
It also uses the upstream left-limit step hazard (excludes the increment at
the most recent failure even for a later censor) without subtracting
pre-entry exposure for martingale residuals. Undefined score rows and rows
outside the stratum's event-time boundary filter get NaN in the respective
residual arrays. The exact model score remains available independently of
the residual convention.

The compatibility switch does NOT reproduce upstream risk-set bugs. In
particular, the strict entry boundary of the Fortran fitter remains in
force (statsmodels includes entry equal to an event time). Upstream
score residuals can become misleading for individuals entering and
leaving between consecutive failures; Fortran uses the explicit risk set.
Upstream robust covariance propagates NaNs from noninformative rows;
Fortran excludes these rows from the cluster sum in both modes. Upstream
martingale residuals can also raise `KeyError` when stratum labels are not
consecutive zero-based integers, because the baseline dictionary is indexed
by stratum position rather than label. The Fortran routine uses actual
labels in both modes. The default mode does not have these legacy
martingale/score conventions. Censored Schoenfeld residuals are NaN, as
in upstream implementation despite the upstream docstring saying zero.
`phreg_fit(groups=...)` always uses the corrected default convention;
use `phreg_diagnostics(...,statsmodels_compat=.true.,groups=...)` to obtain
the legacy-style sandwich for comparison.

## Verification

`tools/generate_phreg_diagnostics_reference.py` generates 48 deterministic
datasets at arbitrary coefficients and at the MLE. All have explicit
NumPy substep risk-set references; 32 also match statsmodels at arbitrary
coefficients (score, information, weighted averages and all three legacy
residuals, plus robust covariance) and fitted coefficients. In the 16
edge-case datasets, fitted coefficients are obtained from an independent
SciPy root solve with the explicitly calculated score and information.
Cases include tied/untied failures, both tie conventions, delayed entry,
strata and offsets, arbitrary and singleton cluster labels, event-free
strata, early/late censoring, no-risk gaps, strict entry boundaries,
reordered observations, cluster relabeling and common offset shifts.
The tests also verify NaN masks, score and martingale identities,
robust-fit invariance and invalid/singular inputs.

All **48 cases and 67,425 scalar comparisons** passed, maximum scaled
numerical error `8.6517e-10` in both runtime-checked and optimized builds.
See `docs/BUILD_VERIFICATION_0.233.0.md`.

```sh
python tools/generate_phreg_diagnostics_reference.py
python tools/verify_phreg_diagnostics_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_phreg_diagnostics
fpm run --example phreg_diagnostics_example
```

## Recommended next development

Implement `SurvfuncRight.quantile`, `quantile_ci`, and `simultaneous_cb`:
Kaplan–Meier survival quantiles, inversion-based quantile confidence
intervals, and Hall–Wellner simultaneous confidence bands. These are
additional survival inference algorithms, not just formatting utilities.

## Attribution

Independent mathematical implementation following the statsmodels 0.14.6
`duration/hazard_regression.py` interfaces and Cox score/residual methods.
Statsmodels, NumPy and SciPy are used only to create and check references.
The upstream BSD-3-Clause license remains in
`licenses/statsmodels-BSD-3-Clause.txt`.
