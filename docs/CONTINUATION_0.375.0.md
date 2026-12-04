# v0.375.0 — robust covariance for weighted canonical GLMs

## Scope and API

This is a translation of upstream statsmodels GLMResults functionality, not
an independent extension. The reference implementation is statsmodels 0.14.6.
The rank-one and grouped-binomial overloads of `glm_binomial`, and
`glm_poisson`, now accept optional arguments appended to their old interfaces:
`cov_type`, `hac_lags`, `groups`, `use_correction`, `groups2`, and `kernel`.
Default covariance is unchanged (`nonrobust`). Existing callers need to
recompile because the result type has three additional metadata components:
`cov_type`, `hac_lags`, and `n_clusters` (minimum count for two-way clustering).

```fortran
fit = glm_binomial(success_failure,x,add_intercept=.true., &
    freq_weights=freq,var_weights=prec,cov_type='HC0')
fit = glm_poisson(counts,x,add_intercept=.true.,exposure=expo, &
    freq_weights=freq,cov_type='HAC',hac_lags=4,kernel='bartlett')
fit = glm_poisson(counts,x,add_intercept=.true.,exposure=expo, &
    cov_type='cluster',groups=firm,groups2=year)
```

`HC0` through `HC3` (also lowercase) are identical score-based White
covariances in the upstream GLM implementation; they are not the separate
leverage-adjusted OLS formulas. HAC requires an explicit lag in [0,n-1],
uses Bartlett by default, optionally uniform, and defaults to no correction.
One- and two-way cluster estimators accept arbitrary integer labels and default
to small-sample corrections. At least two distinct labels per clustering
dimension are required. `use_correction` changes HAC and cluster corrections,
not HC. Physical row count and parameter count enter corrections, not summed
frequency weights. Group labels and time order refer to physical rows.
Invalid covariance requests set `status=3` after the successful point fit.
Always check status before using inference. Normal-based inference is retained;
cluster-adjusted t tests and additional panel HAC methods are not added.

## Numerical method

For logit-binomial and log-Poisson, the expected and observed information
coincide. The existing model-based covariance is therefore the sandwich
bread. The unweighted canonical score is the design row times the response
residual, including trial count for grouped binomial. The score is multiplied
by variance weight and either square root of frequency (HC/HAC) or full
frequency (cluster). Multiply the design by the inverse information before
accumulating score outer products, using existing cluster aggregation helpers.
Two-way clustering adds both one-way estimates and subtracts the intersection
estimate with the corresponding correction factors. Zero-frequency rows have
zero scores: no division by zero is needed. They remain in HAC ordering and
physical-row correction counts. This implements the mathematical zero-weight
limit of the upstream score sandwich, whose 0.14.6 implementation may produce
NaNs for these rows. Integer frequency replication matches HC0 and uncorrected
cluster covariance, not necessarily HAC or corrected clusters. Upstream warns
that weighted robust covariance combinations are experimental; these tests
establish numerical agreement, not general statistical validity for all weight
interpretations.

The covariance replaces `cov_params`, and updates `bse`, `zvalues`, `pvalues`.
Point estimates, fitted means and model diagnostics are unchanged. Indefinite
covariance (possible with two-way clustering and uniform HAC) is retained rather
than projected to positive semidefinite. A negative diagonal gives NaN for
inference on that coefficient. Zero variance gives zero standard error and NaN
for its test statistic and p-value, consistent with the existing power-GLM
Fortran convention. Marginal-effect aggregation is still unweighted.

## Verification

`python tools/generate_glm_robust_reference.py` generates 80 deterministic
reference datasets covering Bernoulli, grouped binomial, binomial proportions,
Poisson counts with exposure and precision-weighted Poisson rates. References
use upstream score and Hessian functions and sandwich estimators, taking the
active-row limit for zero frequencies. All 600 direct `GLMResults` covariance
checks (positive-frequency datasets) passed during generation. The reference
generator independently checks equality of observed and expected information.

The Fortran regression passed 800 reference covariance configurations, 80
zero-lag HAC/HC0 consistency checks, 100 integer-frequency replication checks,
96 equivalent-response representation checks and omitted-weight checks.
Total covariance-element comparisons: 6,968; maximum matrix-scaled discrepancy
`max(abs(actual-reference))/max(abs(reference))` was 1.062804e-14.
All seven negative covariance diagonals yielded NaN inference. Invalid types,
lag ranges, kernels, group shapes and one-cluster inputs, and offset-only
models were checked. All 252 library source units compiled from scratch with
GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`. Twenty previous GLM/dependent-model
regression programs and three sandwich covariance suites passed, as did the
new example and the three previous examples in the verification script.
Use `python tools/verify_glm_robust_gfortran.py` to reproduce the checks.
The pre-existing executable-stack linker warning from conditional.o remains.
FPM, optimized builds and the full historical test suite (including QIF with
its omitted fixture) were not run.

## Next upstream gap

Weighted elastic-net regularization and selected-model refits for canonical
binomial/Poisson GLMs, followed by additional links and family coverage.
Weighted marginal-effect aggregation remains a proposed extension, not an
upstream translation gap.
