# v0.411.0 — Panel HAC and Driscoll–Kraay GLM covariance

## API

All seven ordinary GLM families and their translated links (including legacy
log-link wrappers) accept `cov_type='hac-panel'` or `cov_type='hac-groupsum'`.
The same options are available on `glm_fit_constrained_general`, where the
sandwich is evaluated in the free coefficient coordinates. The original
positional arguments are unchanged; the optional `time(:)` and
`hac_correction` arguments are appended.

```fortran
fit = glm_poisson(y,x,add_intercept=.true.,cov_type='hac-panel', &
    groups=firm,hac_lags=2,use_t=.true.)
fit = glm_poisson(y,x,add_intercept=.true.,cov_type='hac-groupsum', &
    time=period,hac_lags=2,hac_correction='cluster',use_t=.true.)
```

Panel HAC requires stacked, equally spaced time series, with each panel
contiguous in row order. It forms panel boundaries at changes of `groups`,
or at decreases of `time` if `groups` is absent. If both are supplied, the
group labels define the boundaries. Unbalanced panels are supported. The
maximum lag must be smaller than the longest panel. Group-sum HAC sums scores
within integer time periods before applying HAC across those periods. All
integer periods between the minimum and maximum label must be represented;
negative or shifted labels are accepted. Its covariance is insensitive to
row order, but the upstream reference df convention described below is not.
Both methods require `hac_lags`; `groups2` is not supported for these types.
The kernel can be `bartlett` (default) or `uniform`.

`hac_correction` selects `none`, `hac` or `cluster`. The default is `hac`
for panel HAC and `cluster` for group-sum HAC, matching the upstream fitted
results API (the standalone OLS functions retain their own defaults).
`use_correction=.false.` disables the default correction; explicit
`hac_correction` takes precedence over that logical option. `hac` multiplies
by n/(n-k); `cluster` multiplies by G/(G-1)*(n-1)/(n-k), where G is the
number of panel segments or distinct periods, respectively. Here n is the
physical row count, and k is the number of estimated coefficients. Covariance
scaling does not affect the reference degrees-of-freedom correction.

Both estimators use observed information and the same score convention as
upstream HAC: analytic weights enter linearly and frequency weights enter
as square roots. Zero-frequency rows retain their positions and contribute
zero scores (they do not shorten the panel or compress its time axis).
The original OLS routines and the three GLM sandwich engines share the
same score-level kernels. The estimator can produce indefinite covariance
with the uniform kernel; negative diagonal entries have undefined inference.

For `use_t=.true.` and the default `df_correction=.true.`, panel HAC uses
number of panel segments minus one. Group-sum HAC follows statsmodels
0.14.6's fitted-result API: it uses the number of decreases in the supplied
time sequence as reference df (not the number of distinct periods minus
one). Thus time-sorted data may require `df_correction=.false.` to obtain
positive Student-t reference df. This is separate from the group-sum
covariance correction, which uses the number of distinct periods.

## Verification

The deterministic reference generator uses 102 previously generated datasets
covering all translated family/link combinations, including grouped binomial,
fractional frequency/analytic weights, offsets and non-unit dispersion.
There are 816 ordinary direct fitted-result comparisons, 204 independently
fitted reduced constrained-model comparisons, and 204 zero-frequency limit
comparisons using active-row score/Hessian calculations padded with zero
scores. The reference generator compares the covariance of the direct fits
with upstream's tuple-based sandwich estimators. Tests include unbalanced
panels, group/time boundary selection, shifted time labels, zero and long
bandwidths, default and explicit corrections, and normal/Student-t inference.

The GNU Fortran 14.2 runtime-checked build compiled all 255 library source
units. The new test passed 1,020 ordinary and 204 constrained configurations,
22,860 numerical comparisons, maximum scaled error 7.20717453e-8. The suite
also checks panel lag-zero equivalence to HC0, full uniform within-panel
bandwidth equivalence to uncorrected cluster covariance on unweighted data,
lag-zero group-sum equivalence to clustering by time, and rejection of
invalid lags, missing time/group labels, missing periods, unknown correction
and one-panel cluster scaling. All 59 prior regression programs and 39
prior examples passed in the clean build. The new program and example were
compiled and executed against the same clean checked static library.

Reproduce with `python tools/generate_glm_panel_hac_reference.py` and
`python tools/verify_glm_panel_hac_gfortran.py`. FPM, Windows, optimized
builds and the complete historical runtime suite were not tested. The
existing executable-stack linker warning remains.

## Scope and next priorities

This release expands existing upstream numerical functionality to GLM
results, reusing the panel covariance kernels already available for OLS.
Selected-model regularized refits and the older canonical constrained API
have not yet been extended with these panel covariance arguments. Fully fixed
generalized constrained fits still support nonrobust covariance only. No new
robust score-test variants were introduced. Keep the distinction between the
upstream algorithms and supplementary interface integrations.
