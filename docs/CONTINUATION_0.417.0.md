# v0.417.0 — Stationary GEE for additional log-link families

## Numerical functionality

`gee_stationary_fit` accepts Gamma, inverse Gaussian, fixed-alpha negative
binomial (NB2) and compound-Poisson Tweedie families with log links. Optional
`alpha` and `var_power` arguments are appended to the existing interface
(defaults 1 and 1.5). The constrained GEE dispatcher forwards both parameters.
The original Gaussian, binomial and Poisson interfaces are unchanged.

```fortran
fit = gee_stationary_fit(y,x,groups,time,max_lag=2, &
    family='negative_binomial',alpha=0.5_dp,cov_type='bias_reduced')
fit = gee_stationary_fit(y,x,groups,grid=.true.,max_lag=2, &
    family='tweedie',var_power=1.5_dp)
```

The solver reuses the shared family-specific variance and working-moment
routines, the weighted log-response starting projection, and the existing
banded Cholesky algorithm. Predictor increments for the new families are
limited to two log units. Gamma, inverse Gaussian and Tweedie estimate
Pearson dispersion; NB2 uses unit dispersion. The existing lag-specific
moment estimator, raw and feasible correlation arrays, positive-definite
shrinkage, lag pair counts and contributing-cluster counts are retained.
Grid mode uses within-group observation order; nongrid mode uses integer
measurement-time distances. Lags with no contributing cluster have zero
correlation. Robust, naive and Mancl–DeRouen bias-reduced covariance, prediction,
unweighted QIC and score tests, and linear constraints are supported.

## Weighting and classification

The existing supplementary precision-weight convention is retained: normalized
observation weights enter the diagonal precision factors and Pearson scale,
while square-root pair weights enter lag association means. Grid mode uses
mean within-cluster residual variance; nongrid mode uses pooled residual
variance. Common precision-weight scaling leaves coefficients, correlations,
scale and robust covariance unchanged and inversely scales naive covariance.
Upstream does not provide this weighted association estimator. Correlation
shrinkage and unsupported-lag handling are existing numerical safeguards, not
additional distinct upstream algorithms.

## Verification

`tools/generate_gee_stationary_extended_reference.py` independently solves dense
cluster estimating equations using explicitly enumerated lag pairs and the
minimum eigenvalue of the working correlation matrices. It creates 48 datasets
(four families, six schedules/settings, and two weight configurations). The
cases cover both grid and nongrid modes, irregular and shuffled measurement
times, unequal cluster sizes, singletons, lag orders 1 through 4, offsets,
zero responses for NB2/Tweedie, six NB2 alpha values and six Tweedie powers.
Sixteen cases activate correlation projection. In comparable unweighted cases,
the generator verifies 48 direct statsmodels 0.14.6 fits (all three covariance
types) and 16 direct added-regressor score tests. The constrained references
use equivalent reduced designs, with an independently computed nuisance-adjusted
score. Fixture regeneration was byte-identical.

The Fortran suite passed all 48 datasets, 210 ordinary/weighted/equivariance
fits, 144 analytical QIC comparisons, 24 added-regressor tests, 24 restriction
tests and 78,647 numerical comparisons. The maximum scaled discrepancy
abs(actual-reference)/(1+abs(reference)) was 1.5660623380988167e-11. Tests
include all three covariance choices, lag counts, raw and shrunk correlations,
unit weights, common weight scaling, row reversal, response-unit scaling and
invalid family inputs.

GNU Fortran 14.2 compiled all 255 library source units from scratch with
Fortran 2018, implicit-interface errors and runtime checking. The initial
verification command reached the test-compilation stage before the new test
source was written; the completed test and regression executables were linked
against the same clean static library. All 18 targeted regression programs
and six examples passed, including the historical 36-case stationary suite.
The existing executable-stack linker
warning remains. FPM, optimized builds, Windows and the complete historical
runtime suite were not tested.

```sh
python tools/verify_gee_stationary_extended_gfortran.py
```

For the wider targeted regression suite, first extract the optional v0.413.0
historical GEE fixture archive over the project and add `--regressions`.

## Remaining limitations

Only the previously translated links are supported. Gamma and inverse Gaussian
responses must be positive; NB2 and Tweedie permit zeros but reject all-zero
responses. NB2 alpha must lie in [1e-8,1e8], Tweedie variance power strictly
between 1 and 2, and new log predictors in [-30,30]. The existing stationary
solver's rank, association and convergence restrictions remain. Weighted QIC,
weighted score tests, weighted constrained GEE, custom dispersion, nongrid AR(1),
and general-family SCAD GEE remain pending. Next: unstructured working
correlation for the four new families.
