# v0.63.0 — New algorithms from `statsmodels.duration`

The emphasis of this release is **new statistical methods**, not enhancements to
existing count-model bootstrap infrastructure. It introduces a survival-analysis
module, following the interfaces and numerical conventions of Python
statsmodels 0.14.6 where practical.

## What is implemented

The new `src/duration.f90` is exported by the umbrella
`use statsmodels` module in both the SciFort-portable and BLAS/LAPACK variants.
It contains three independently useful algorithms:

1. **Kaplan–Meier product-limit survival estimation** (`survfunc_right`).
   Supports right censoring, ties, delayed entry (left truncation), and
   Greenwood standard errors. The result's `predict(times)` method evaluates
   the right-continuous step function.
2. **Two-sample Mantel–Haenszel log-rank test** (`survdiff`). Computes the
   chi-square statistic, its chi-square(1) tail probability, the observed-minus-
   expected event count, and its null variance. Supports right censoring,
   tied failures, arbitrary integer labels for **two** groups, and delayed entry.
3. **Cox proportional-hazards regression** (`phreg_fit`). Maximizes the partial
   likelihood by damped Newton iteration with analytic score and observed
   information. Supports **Breslow** and **Efron** tie methods, fixed log-hazard
   offsets, integer strata labels, and delayed entry, as well as coefficient
   covariance and Wald z tests.

Cox results include log hazard ratios (`params`), hazard ratios
(`hazard_ratios`), standard errors (`bse`), covariance (`cov_params`), partial
log likelihood (`llf`), and Breslow cumulative baseline hazards, labeled by
stratum. Methods `predict_hr(exog, offset)` and
`predict_survival(exog, query_times, strata, offset)` provide predictions.

**No intercept column** should be supplied to Cox regression: its effect is
not separately identified from the baseline hazard.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : phreg_fit, phreg_results
integer, parameter :: dp = real64
! duration(n): observed event/censor times
! status(n): 1 for event, 0 for censored
! x(n,k): design matrix without intercept
! ... set duration, status and x ...
type(phreg_results) :: model
model = phreg_fit(duration, status, x, ties='efron')
if (model%status /= 0) error stop 'Cox regression did not converge'
print *, model%hazard_ratios
print *, model%bse
```

The executable `example/survival_duration.f90` is complete and builds with:

```sh
fpm run --example survival_duration
```

### Formulas

For failure time `t` with `d` events among `r` people at risk, the KM estimate
is updated by `S(t) = S(t-) * (1 - d/r)` and Greenwood's variance uses
`S(t)^2 sum[d/(r*(r-d))]` (with zero SE after extinction).

The two-group log-rank test accumulates `O1 - E1`, where `E1 = d*r1/r`, and
variance `V = d*(r-d)*r1*(r-r1)/(r^2*(r-1))`. It reports `(O1-E1)^2 / V`.

For each Cox event time, let `S0`, `S1`, `S2` denote weighted risk-set
moments, and `E0`, `E1`, `E2` the weighted moments among the tied failures.
Breslow subtracts `d*log(S0)` from the event linear predictors; Efron
subtracts `sum_{j=0}^{d-1} log(S0 - (j/d)*E0)`. Analytic gradients and
negative Hessians use the corresponding first and second weighted moments.
Newton steps solve the SPD information system, using backtracking to
maintain a nondecreasing partial log likelihood. The baseline is estimated
from Breslow increments `d/S0` even when Efron ties are used for coefficients.

**Baseline convention:** The Fortran `baseline_cumulative_hazard` includes
an event's jump *at* that event time and predictions are right-continuous.
Python statsmodels' baseline arrays are left-continuous at the listed event
points. For example, our baseline value at the first failure matches
statsmodels' value at the *next* distinct failure time.

## Numerical validation

`tools/reference_duration.py` generates frozen reference values using
Python statsmodels 0.14.6. `test/test_duration.f90` verifies:

- KM survival probabilities and Greenwood SE against `SurvfuncRight`;
- genuinely delayed-entry KM against a separate `SurvfuncRight(entry=...)` reference;
- log-rank chi-square and p-value against `survdiff`, with/without delayed entry;
- Cox Breslow and Efron coefficients, observed-information SEs, and partial
  log likelihood against `PHReg`;
- stratified Efron Cox with nontrivial delayed entry and fixed offsets;
- Cox baseline first jump, hazard-ratio predictions, survival predictions;
- exact agreement between Breslow/Efron on a data set with no ties;
- invalid predictor, censoring, and entry data and an all-censored KM sample.

Frozen Cox coefficients on the 240-observation fixture:

| Configuration | beta1 | beta2 | log partial LL |
|---|---:|---:|---:|
| Breslow ties | 0.4159856475 | -0.3450900225 | -751.4503788131 |
| Efron ties | 0.4371365462 | -0.3595077820 | -742.6418746761 |
| Efron, strata, late entry, offset | 0.2304636271 | -0.3167439624 | -566.7901594865 |

Run in either variant:

```sh
bash tools/verify_duration_gfortran.sh
fpm test
fpm run --example survival_duration
```

The standalone GNU Fortran script uses strict Fortran 2008 compilation, `-O3`,
and runtime checking, independently of the larger and slower existing suite.

## Scope and current limitations

- First release targets time-invariant Cox covariates. No time-dependent
  covariates, competing risks, frailty, regularized Cox fitting, or robust
  clustered covariance yet.
- The log-rank test currently handles exactly **two groups** with ordinary
  (unweighted) risk-set comparison.
- Cox baseline survival prediction supports the strata seen at observed event
  times. A new stratum without events produces missing (NaN) predictions.
- The implementation uses a simple risk-set scan at every distinct failure
  time, which is quadratic in the number of observations in the worst case;
  it has not been optimized for very large event histories.
- Cox regression has a positive-definite information requirement; rank
  deficiency or poorly identified coefficients produce nonzero `status`.
- Survival analysis is statistical software, not validated clinical decision
  support. Results for real decisions require independent verification.

The next substantial statsmodels.duration additions would be competing-risk
cumulative incidence (`CumIncidenceRight`) or Cox proportional-hazards
residual diagnostics. These are **new algorithms**; checkpoint portability
is explicitly deferred.
