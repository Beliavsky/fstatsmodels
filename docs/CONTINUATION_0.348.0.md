# v0.348.0 — CRV3 and cluster-jackknife inference (upstream statsmodels 0.15.0)

## Scope and references

Translates the one-way CRV3 and cluster-jackknife covariance estimators added to
`statsmodels.stats.sandwich_covariance.cov_cluster` and the OLS/WLS results API
in statsmodels 0.15.0. This is an upstream translation, not a supplementary
extension.

- https://www.statsmodels.org/stable/generated/statsmodels.stats.sandwich_covariance.cov_cluster.html
- https://www.statsmodels.org/stable/_modules/statsmodels/regression/linear_model.html
- https://www.statsmodels.org/dev/_modules/statsmodels/stats/sandwich_covariance.html
- MacKinnon, Nielsen and Webb, Fast and Reliable Jackknife and Bootstrap
  Methods for Cluster-Robust Inference, Queen's Economics Department Working
  Paper 1485 (2022), subsequently published in Journal of Applied Econometrics.

## API

Existing positional arguments are preserved. New optional arguments are appended
to `ols` and `wls`: integer vector `groups`, `use_correction` (default true), and
`df_correction` (default true). The new `cov_type` values are `cluster-crv3`
and `cluster-jk`.

```fortran
use statsmodels, only: ols, wls, regression_results, &
    cov_cluster, sandwich_covariance_result

type(regression_results) :: fit
type(sandwich_covariance_result) :: jk

fit = ols(y,x,add_intercept=.true.,cov_type='cluster-crv3', &
          groups=group,use_t=.true.)
if (fit%status == 0) then
    print *, fit%params, fit%bse, fit%pvalues
    print *, fit%conf_int()
end if
fit = wls(y,x,weights,add_intercept=.true.)
jk = cov_cluster(fit,group,crv_type='cluster-jk')
if (jk%status == 0) print *, jk%cov
```

`group` may contain arbitrary integer labels (including negative and sparse
labels); observations need not be sorted. At least two groups are required.
Full-sample and all deleted-group designs must have full numerical rank.

- CRV3 sums outer products of deleted-cluster coefficient estimates minus the
  full-sample coefficient estimate. `cluster-jk` instead centers on the mean
  of the deleted-cluster estimates.
- `use_correction=.true.` multiplies the sum by `(G-1)/G`; no other correction
  is applied to these two types. `G` is the number of distinct groups.
- `df_correction=.true.` uses `G-1` for t and F inference, including confidence
  intervals and restriction tests. Set `use_t=.true.` for t inference; normal
  inference remains the default for robust covariance types, as in the existing
  Fortran regression API. `fit%df_resid` remains `n-rank` for scale and fit
  statistics, and `fit%df_resid_inference` records adjusted degrees of freedom
  (zero means use `df_resid`). `fit%n_clusters` records G.
- `cov_cluster` now accepts optional `crv_type`; only the new jackknife modes
  support WLS. The previous default CRV1 and two-way CRV1 paths are unchanged
  and retain their previous OLS-only contract. The new WLS post-fit path uses
  weights stored in `regression_results%weights` by `wls`. `cov_cluster` returns
  covariance only; use `ols` or `wls` with the new covariance type to obtain
  adjusted inference. `cov_cluster_2groups` rejects CRV3 and cluster-jk.

The full-sample fit already computes the weighted design SVD, `Xw=U S V'`.
In the orthonormal design coordinates the coefficient displacement for deleting
cluster g is obtained by solving `(I-Ug'Ug) z = -Ug'ew_g` and mapping back with
`V S^-1 z`. The computation avoids taking differences of large raw cross
products and avoids explicitly refitting all observations for every group.
Sorting group indices takes O(n log n) typical time, followed by O(n k^2 + G k^3)
work for the ordinary path, for k regression columns. The additional workspace
is linear in sample size for fixed k. If deletion nearly destroys identification,
the retained rows of U are factored directly instead. This exceptional fallback
may be more expensive. A numerical rank check uses a tolerance in the orthonormal
basis; extremely ill-conditioned deleted designs may be rejected even if their
mathematical rank is full. The mean-centered covariance accumulates centered
scatter online rather than storing all the deleted estimates. No additional
external libraries are required.

## Verification and limitations

- GNU Fortran 14.2 checked (`-O0 -fcheck=all,no-array-temps`) and optimized
  (`-O3 -march=native`) builds both passed the new suite. All 132 independent
  datasets (1,056 combinations of type, covariance correction and df correction)
  and 71,891 numerical/validation checks passed in each build. Maximum scaled
  discrepancies were 8.8202e-11 (checked) and 8.7751e-11 (optimized).
- Reference generator explicitly refits each retained sample with Python
  statsmodels 0.14.6 OLS/WLS and independently computes the covariance and
  reference t/F/normal statistics with NumPy and SciPy. The installed Python
  is not statsmodels 0.15.0, so the new Python covariance API itself was not run.
- Includes highly unbalanced leverage, arbitrary integer labels, rescaled WLS
  weights, invalid input, singular deleted designs, and a 100,000-observation
  singleton-cluster comparison with HC3. The latter agrees when the correction
  factor is disabled. `test/test_cluster_jackknife.f90` reads the new fixture.
- The integrated build recompiled 69 affected source units and linked all
  248 library source objects (unchanged units reused). The example and seven
  prior suites passed: regression, sandwich covariance (128 cases), panel
  sandwich (216), contrast tools, outliers influence, ANOVA LM and GLSAR.
  The existing executable-stack warning from `conditional.o` remains unrelated.
  A complete clean build and every previous runtime test were not rerun. FPM
  was unavailable. Because `regression_results` has new fields, recompile all
  dependent modules rather than linking older compiled objects.
- Formal inference assumes independent clusters with suitable asymptotic
  regularity; finite-cluster correction is not a guarantee of valid inference
  with very few clusters. Rank-deficient model F covariance is not inverted;
  use a lower-dimensional identifiable contrast. Two-way jackknife and nonlinear
  model jackknife inference are outside this upstream scope.

To reproduce the new checked and optimized tests using GNU Fortran, run
`bash tools/verify_cluster_jackknife_gfortran.sh` from the project root. To
regenerate the reference data, run
`python tools/generate_cluster_jackknife_reference.py`.

Next upstream priority: deterministic robust covariance estimation (`CovDetMCD`,
then `CovDetMM`) and deterministic robust regression (`RLMDetSMM`). See
`UPSTREAM_TRANSLATION_GAPS.md`. Supplementary extensions remain deferred.
