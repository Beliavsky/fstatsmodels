# v0.346.0 — Upstream inference audit

This release fills the four targeted items in the v0.345.0 upstream translation
inventory. All six routines have a numerical counterpart in statsmodels 0.14.6;
no proposed supplementary extensions have been implemented in this release.

## Interfaces

- `nonequivalence_poisson_2indep(count1, exposure1, count2, exposure2, low, upp,
  method, compare)` returns `poisson_rate_test_result`. The lower-bound test
  uses the smaller alternative and the upper-bound test uses the larger
  alternative. Equal bounds are permitted. Both boundary statistics and p-values
  are available. The main statistic follows the surprising upstream `np.choose`
  convention (the boundary with the larger p-value), and the raw p-value is
  twice the smaller tail probability. For exact conditional methods the raw
  value can exceed one, just as in Python 0.14.6; cap at one if needed for reporting.
  The existing two-rate method validations and numerical limits apply.
- `samplesize_confint_proportion(proportion, half_length, alpha, method)` is an
  elemental real-valued function for the normal approximation. The result is
  continuous; round up for an integer sample size. Invalid inputs produce NaN.
- `chisquare_effectsize(probs0, probs1, correction, cohen)` normalizes cell
  frequencies, with optional `correction=[nobs,df]` and `cohen=.false.` for the
  squared effect size. The optional matrix overload takes native Fortran
  `axis=1` (columns) or `axis=2` (rows) and broadcasts singleton non-reduced
  dimensions; it requires two rank-two arrays. Invalid shapes return an empty
  array. Invalid frequencies and undefined zero-cell corrections produce NaN.
  An uncorrected positive mass in a zero-null cell gives infinity unless there
  is also a jointly zero cell.
- `ztest(x1, x2, value, alternative, usevar, ddof)` returns `weighted_test_result`.
  `zconfint(x1, x2, value, alpha, alternative, usevar, ddof)` returns
  `weighted_interval_result`, with the center shifted by `value` as upstream.
  `ztost(x1, low, upp, x2, usevar, ddof)` returns `weighted_tost_result`.
  The standalone zconfint is pooled-only, like the upstream routine; ztest and
  ztost also allow unequal variances. `ddof` is real and defaults to one.
  Rank-two samples are processed by column and singleton columns broadcast;
  mixed-rank operands and array-valued scalar options are not exposed. Empty or
  incompatible matrix shapes return an empty results array. Degenerate or
  nonfinite standard errors return a nonzero status rather than a numerical
  warning with NaN/Inf. The sample computations are scaled before variance
  calculation. The interval uses a lower-tail normal quantile to avoid
  cancellation at very small alpha.

All six are exported by the real `statsmodels` umbrella module. No new external
dependencies. See `example/upstream_inference_example.f90`.

## Verification

Reference: installed Python statsmodels 0.14.6, NumPy and SciPy. Regenerate with
`python tools/generate_upstream_inference_reference.py`. Run
`bash tools/verify_upstream_inference_gfortran.sh` from the source tree.

GNU Fortran 14.2.0, `-std=f2008 -Werror=implicit-interface`, fresh targeted builds:

- 538 independent upstream cases, 4,836 numerical and validation checks, in
  both checked (`-O0 -fcheck=all,no-array-temps`) and optimized
  (`-O3 -march=native`) builds. Max scaled discrepancy 3.81e-14.
- Previous rates suite: 11,230 cases; proportions: 1,768; goodness of fit:
  663 numerical cases and 14 validation/invariance checks; weighted statistics:
  1,150 cases. All passed. Ten original reference fixtures were restored from
  the initial attachment to allow these suites to run in the reduced archive.
- Actual umbrella module recompiled using unchanged dependencies from the
  prior build; the integrated example compiled and ran successfully.
- FPM was unavailable. The full project and all prior runtime suites were not
  rebuilt/retested from scratch.

## Next development

Continue the upstream numerical audit, including result methods and newer
statsmodels functionality. Keep the proposed supplementary extensions deferred.
