# v0.372.0 — robust positive-response GLM covariance (upstream translation)

This release implements the score-based sandwich covariance used by
`statsmodels.genmod.generalized_linear_model.GLMResults` and
`statsmodels.stats.sandwich_covariance` (reference: installed statsmodels
0.14.6). It is an upstream translation, not a supplementary extension.

## API

The existing `glm_gamma`, `glm_inverse_gaussian`, `glm_gamma_log`,
`glm_inverse_gaussian_log` and `glm_tweedie_log` accept optional trailing
keywords `cov_type`, `hac_lags`, `groups`, `use_correction`, `groups2`, and
`kernel`. Existing positional arguments and nonrobust defaults are unchanged.

```fortran
fit = glm_gamma(y,x,link='log',add_intercept=.true.,cov_type='HC0')
fit = glm_gamma(y,x,link='log',add_intercept=.true.,cov_type='HAC',hac_lags=4)
fit = glm_gamma(y,x,link='log',add_intercept=.true.,cov_type='cluster',groups=group)
fit = glm_gamma(y,x,link='log',add_intercept=.true.,cov_type='cluster', &
    groups=group,groups2=year)
```

- `HC0`, `HC1`, `HC2`, and `HC3` (also lowercase) are identical score-based
  uncorrected White covariances in upstream GLMResults 0.14.6. They are **not**
  the four distinct leverage/correction estimators available for OLS.
- `HAC` (or `hac`) requires `hac_lags` from zero to n-1; `kernel` is
  `bartlett` (default) or `uniform`. `use_correction` defaults false;
  when true it multiplies the covariance by n/(n-k).
- `cluster` uses arbitrary integer group labels. A second label vector
  requests two-way clustering, with the intersection term subtracted.
  `use_correction` defaults true and applies G/(G-1)*(n-1)/(n-k) separately
  for each cluster dimension and intersection, using physical row count.
  At least two distinct clusters per dimension are required.
- `cov_type`, `n_clusters` (minimum count for two-way clusters), and
  `hac_lags` are stored in the result. The selected covariance propagates to
  `bse`, `zvalues`, `pvalues`, and existing delta-method marginal effects.
  Normal-reference inference is retained. Point estimates, dispersion,
  likelihood, and predictions are unchanged. Undefined standard errors for
  negative covariance diagonals are NaN; zero standard errors have undefined
  z/p values. Invalid options or singular observed information return a
  nonzero status and diagnostic message; do not use inference on failure.

## Algorithm

For variance power p, mean mu, link g and weights f (frequency) and v
(precision), the unit-dispersion score is
`x*f*v*(y-mu)/(mu**p*g'(mu))`. Robust covariance uses inverse observed
information on both sides of the score cross-product. The expected information
weight is `f*v/(mu**p*g'(mu)**2)`; for a power link `g(mu)=mu**a` the observed
weight multiplies this by `1+(p+a-1)*(y-mu)/mu`. Set a=0 for the log link.
Dispersion cancels. Response and design scaling and a symmetric eigensolve
handle nonsingular observed information without assuming positive definiteness.

HC/HAC scores are divided by sqrt(f) so individual rows contribute frequency
rather than squared frequency. For zero frequency the score and information
are exactly zero, avoiding upstream 0/0 in hessian_factor and sandwich arrays.
Cluster scores instead retain the full frequency before summation, matching
row replication for uncorrected covariance. HAC keeps physical row order;
it does not expand frequency-weighted rows. Grouping uses the existing shared
O(n log n) cluster-score kernel in `statsmodels_sandwich_covariance`.
No new external numerical dependencies are required.

## Verification

`python tools/verify_glm_power_robust_gfortran.py` builds the entire library
and runs the new and eleven previous GLM tests and examples. `--optimized`
is an available option, but was not run for this release.
`python tools/generate_glm_power_robust_reference.py` regenerates the fixture.
GNU Fortran 14.2 clean checked compilation of all 252 library source units
passed. The new suite passed 64 datasets (all eight family/link combinations),
640 covariance configurations, 64 integer-frequency replication checks,
4,936 covariance element comparisons, with maximum matrix-scaled error
1.075e-9. For 48 datasets with positive frequencies, the generator verifies
covariance against actual Python GLM.fit results; for 16 with zero frequencies,
it uses Python score/Hessian on positive-weight rows and the exact zero-score
limit at the original positions. Tests also verify standard errors, p-values,
unchanged fitted estimates, HAC(0)=HC0, legacy log-link wrappers and invalid
options. The eleven previous GLM regression programs and both examples passed.
FPM was unavailable; Windows/FPM, optimization, and the entire historical
runtime suite were not tested. The preexisting executable-stack warning for
conditional.o is unchanged.

Remaining gaps include weighted regularization, weighted margin aggregation,
additional family weights and links, optional t-reference inference,
panel HAC and cluster-jackknife covariance for power GLMs. No proposed
supplementary extension was implemented in this release.
