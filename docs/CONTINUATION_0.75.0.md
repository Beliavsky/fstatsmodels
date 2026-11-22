# v0.75.0 — Gaussian Markov-switching regression and autoregression

This release adds a new, independent **regime-switching** time-series family
based on `statsmodels.tsa.regime_switching.MarkovRegression` and
`MarkovAutoregression` (verified against Python statsmodels **0.14.6**).
Both full FPM packages contain identical, dependency-free Fortran 2008 in
`src/markov_switching.f90` and export the new API through the
`statsmodels` convenience module.

The new module provides:

- `markov_regression_fit`: 2–6 regimes, regime-specific or shared Gaussian
  means, constant or switching residual variances, optional regressors and
  switching or shared regression slopes; optional no-intercept (`trend='n'`).
- `markov_autoregression_fit`: 2–6 regimes, autoregression orders **1–4**,
  regime-dependent or shared means and autoregressive coefficients, shared or
  regime-dependent noise variances, optional no-intercept; maintains the joint
  distribution over the current and previous `order` regimes.
- Hamilton's **scaled forward filter** and Kim's **backward smoother** in each
  case. Marginal and full joint filtered, predicted and smoothed probabilities
  are available, along with one-step fitted means, residuals, individual
  log-likelihood contributions, full log likelihood, AIC and BIC.
- Constrained Gaussian **expectation–maximization (EM)** when parameters are
  unspecified. The regression M-step performs weighted least squares with
  shared/switching constraints; the AR M-step alternates joint-regime-weighted
  lag regression and regression for regime means. A small pivoted linear solver
  is embedded in the module, so no BLAS/LAPACK dependency is introduced.
- Regime-mixture forecast **means, variances, and future regime probabilities**
  from the regression model, conditional on fitted parameters (including
  a future design matrix for exogenous regressors).
- Diagnostic status, input shape / transition / variance checks and explicit
  refusal to forecast AR models until joint future-lag propagation is added.

## Quick start

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: markov_regression_fit, markov_autoregression_fit, &
    markov_switching_results, markov_forecast_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(100), x(100,2), future_x(6,2)
type(markov_switching_results) :: reg, ar
 type(markov_forecast_results) :: fc
! ... supply the observed series and regressors ...
reg = markov_regression_fit(y,2,exog=x,switching_variance=.true.,max_iter=500)
if (reg%status==0) then
    fc=reg%forecast(6,exog_future=future_x)
    print *, reg%llf,reg%transition,reg%smoothed_probabilities(:,reg%nobs)
    if (fc%status==0) print *, fc%mean,fc%variance
end if
ar = markov_autoregression_fit(y,2,1,switching_ar=.true.,max_iter=500)
if (ar%status==0) print *, ar%ar,ar%llf
```

The complete working example `example/markov_switching_forecast.f90` evaluates
both models with **fixed** parameters, then forecasts the regression.
For estimated parameters, omit the corresponding fixed-parameter arrays and
leave `optimized=.true.` (which is the default when any parameter group is
unspecified). Known parameter arrays can be combined with fitting the
remaining groups. If `optimized=.false.`, missing parameter groups receive
explicit documented initial values, and the supplied/initial model is simply
evaluated.

### Input conventions

- `y(n)`: **finite** real-valued observations. This module does not yet support
  NaN/missing observations, dates, or time-varying transitions.
- `k_regimes`: between 2 and 6.
- `transition(k,k)`: **left-stochastic** matrix with
  `transition(i,j) = Pr(S_t=i | S_(t-1)=j)`; **columns** sum to one.
- `initial_probabilities(k)`: probabilities before the first likelihood
  observation. When omitted, stationary probabilities are computed from the
  supplied/estimated transition matrix at each EM iteration.
- `intercept(k)`: regime means, *not* ordinary AR intercepts. By default these
  switch by regime. With `trend='n'`, all means must be zero.
- `exog(n,m)` and `beta(m,k)`: regression model only, with **no intercept
  column** in `exog` when `trend='c'`. `switching_exog=.false.` constrains all
  columns of `beta` to be shared. `switching_intercept=.false.` constrains
  all means to be equal. Both defaults are true.
- `ar(order,k)`: in an AR model, coefficients for lags 1..`order` by regime.
  `switching_ar=.false.` constrains each lag's coefficient across regimes.
  The default is true.
- `sigma2(k)`: positive Gaussian noise variances. A shared variance is
  selected by `switching_variance=.false.` (default); in that case all `k`
  input values must agree. There is no scalar-variance shortcut.
- `max_iter` (default 500) and `tol` (default `1e-9`) control EM iterations.
  A success `status=0` means the model is valid; inspect `converged` and
  `message` to distinguish convergence from hitting `max_iter`.

### State and result shapes

`markov_switching_results` includes `nobs` likelihood observations:
`size(y)` for regression, `size(y)-order` for autoregression. AR fitting
conditions on the first `order` input values, like statsmodels.

- `transition(k,k)`, `initial_probabilities(k)`, `intercept(k)`,
  `coefficients(k_exog,k)`, `ar(order,k)`, `sigma2(k)`
- `predicted_probabilities(k,nobs)`, `filtered_probabilities(k,nobs)`,
  `smoothed_probabilities(k,nobs)`
- `predicted_joint(k**(order+1),nobs)`, `filtered_joint(...)`,
  `smoothed_joint(...)` with the current regime as the **fastest-varying
  base-`k` digit**. For regression, `order=0`, so joint and marginal arrays
  are the same size.
- `fittedvalues(nobs)`, `resid(nobs)`, `loglikeobs(nobs)`;
  `llf`, `aic`, `bic`, `n_params`, `iterations`, `converged`, `status` and
  `message`.

`markov_forecast_results` is returned by `reg%forecast(steps,exog_future)`.
It provides `mean(steps)`, `variance(steps)`, and
`regime_probabilities(k,steps)`; the output integrates across the uncertainty
in next-period regimes and Gaussian observation errors. These are *marginal*
forecast variances, not a joint forecast covariance matrix.

## Mathematical details

Let the regime transition be `P(i,j)`. The regression mean is

```
E(y_t | S_t = i) = mu_i + x_t' beta_i,
y_t | S_t=i ~ Normal(E(y_t | S_t=i), sigma_i^2).
```

The centered Markov AR(`p`) conditional mean is

```
E(y_t | S_t=i, S_(t-1)=j_1, ..., S_(t-p)=j_p) =
    mu_i + sum_(l=1)^p phi_(l,i) * (y_(t-l) - mu_(j_l)).
```

For AR models, the filtered state enumerates **`k**(p+1)` joint regime
paths**. The transition from a previous path appends a new current regime,
shifting earlier regimes one position. The filter uses log-sum-exp
normalization for stable Gaussian likelihood evaluation; the Kim smoother
combines the previous filtered path probabilities with future smoothed/
predicted path ratios. Full joint posterior weights are also used in the
AR EM M-step. The cost of large `k`, `p` is exponential; combinations
exceeding **4096** joint paths are rejected before allocation.

### statsmodels switching-variance broadcasting compatibility

A verified peculiarity of Python statsmodels **0.14.6** (also visible in its
current upstream source) concerns `MarkovAutoregression` with `order >= 2`
**and** `switching_variance=True`. Its conditional variance array is reshaped
as `(k_regimes,1,1)` regardless of AR order; NumPy right-aligns this shape
with the higher-rank joint-regime array. As a result, the variance effectively
indexes the **`order-1` lagged regime** rather than the current regime.

To reproduce the Python package's computed likelihood, the default
`statsmodels_variance_alignment=.true.` follows that broadcasting behavior
for AR(2+) with switching variances. Set it to **`.false.`** to instead
apply each regime's variance to the **current** regime, as specified by the
usual mathematical Markov autoregression. This optional argument only
exists on `markov_autoregression_fit`. It is irrelevant to AR(1), to shared
variances and to MarkovRegression. EM variance updates use the same setting.

The default is about reproducing *existing software behavior*, not endorsing
the misaligned variance as the desired statistical specification.

## Independent validation

`tools/generate_markov_reference.py` produces **21 frozen Python statsmodels
0.14.6 reference fixtures** in `test/data/markov_ref_*.txt`.
`test/test_markov_switching.f90` checks *every* reference case at tolerance
`2e-7` for:

1. Exact total Gaussian log likelihood and every observation's log likelihood;
2. Predicted, filtered and Kim-smoothed marginal regime probabilities;
3. One-step fitted conditional means; and
4. **All** entries of filtered and smoothed joint probabilities for AR models.

The cases cover 2- and 3-regime regressions, switching and common variances,
no intercept, shared/switching exogenous coefficients, shared means, AR orders
**1, 2, 3 and 4**, shared/switching AR coefficients and means, switching
variances, and known stationary initialization. They include several
`order >= 2` switching-variance Python compatibility checks.

`tools/generate_markov_ml_reference.py` simulates five deterministic synthetic
data sets and fits each using Python statsmodels' L-BFGS optimizer with
near-generating-value initial parameters. The five frozen references check
EM estimation for common and switching variances, exogenous regression,
common AR(1), and switching AR(1). Fortran EM's log likelihoods are within
**0.05** of the independently optimized statsmodels likelihoods on these
examples (model labels may permute); the tests allow a conservative `0.10`
log-likelihood shortfall. EM will not always match an L-BFGS maximum exactly,
especially because the stationary initialization and transitions are coupled.

`tools/verify_markov_switching_gfortran.sh` additionally checks invalid
inputs and forecast probability normalization, and independently compiles the
example with a minimal public-API module stub. Both full FPM packages also
retain the earlier structural, linear state-space exponential-smoothing,
Theta, Holt–Winters and ETS tests.

### Reproduce

```sh
cd statsmodels-fortran             # or statsmodels-fortran-portable
bash tools/verify_markov_switching_gfortran.sh
bash tools/verify_structural_cycle_gfortran.sh
bash tools/verify_structural_gfortran.sh
bash tools/verify_ss_exponential_smoothing_gfortran.sh
bash tools/verify_theta_gfortran.sh
bash tools/verify_exponential_smoothing_gfortran.sh
fpm test
fpm run --example markov_switching_forecast

# To regenerate fixtures (requires numpy and statsmodels 0.14.6):
python tools/generate_markov_reference.py
python tools/generate_markov_ml_reference.py
```

The new standalone test uses `gfortran -std=f2008 -O2 -fcheck=all` and no
external numerical library. **FPM was not available in the development
environment**, so the complete `fpm test` suite and a fresh whole-package
rebuild remain unverified. The Markov module and both standalone test
programs, and its public-API example (with minimal module stub) compile and
run in both variants.

## Current limitations and next development

- Only Gaussian observation noise and *time-homogeneous* regime transitions;
  no Markov TVTP (`exog_tvtp`), exogenous AR regression or variable-specific
  switching masks yet. No trend terms beyond `'c'`/`'n'`.
- AR forecasting beyond the next observation requires a different joint-path
  propagation scheme and is **not implemented**. Its `forecast` method returns
  `status=1`, not a potentially misleading approximation.
- No asymptotic standard errors, information/Hessian, prediction interval or
  parameter bootstrap for these models. Regression forecasts are conditional
  on fixed fitted parameters; regime mixtures are non-Gaussian.
- The EM optimizer is deterministic and simple, but is vulnerable to local
  maxima and label switching. For the best likelihood, consider multiple
  initializations or a general constrained optimization method.
- When variance parameters are fixed or others are fixed, `n_params` and
  information criteria count all structurally active parameters, not only
  free parameters, mirroring the convention in prior packages.

**Recommended next new family:** `statsmodels.tsa.statespace.dynamic_factor`
(`DynamicFactor`) or `statsmodels.tsa.statespace.varmax` (`VARMAX`), rather than
further adjusting Markov EM infrastructure. An alternative extension of the
new family is time-varying transition probabilities via logistic regression.
