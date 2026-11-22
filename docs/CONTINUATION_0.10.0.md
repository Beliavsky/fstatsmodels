# v0.10.0: Vector autoregression (VAR) and multivariate forecasting

This release adds an independently written Fortran module `var.f90`.
All routines are also exported from the umbrella `use statsmodels` module.
The existing OLS/WLS, GLM, ARIMA, SARIMAX, stationarity-test, and diagnostic APIs
remain unchanged.

## Public entry points

| statsmodels | Fortran | Result |
|---|---|---|
| `VAR(y).fit(lags, trend=...)` | `var_fit(y,lags,trend=...)` | `type(var_results)` |
| `VAR(y).select_order(maxlags)` | `var_select_order(y,maxlags,ic=...,trend=...)` | `type(var_order_results)` |
| `fit.forecast(y_history,steps)` | `fit%forecast(steps[,history=...])` | `(steps,k)` |
| `fit.forecast_cov(steps)` | `fit%forecast_cov(steps)` | `(k,k,steps)` |
| `fit.forecast_interval(...)` | `fit%forecast_interval(steps[,alpha=...])` | `(steps,k,2)` |
| `fit.irf(periods).irfs` | `fit%irf(periods)` | `(k,k,periods+1)` |
| `fit.irf(periods).orth_irfs` | `fit%irf(periods,orth=.true.)` | `(k,k,periods+1)` |
| `fit.fevd(periods).decomp` | `fit%fevd(periods)` | `(k,periods,k)` |
| `fit.test_causality(caused,causing,kind=...)` | `fit%granger_causality(caused,causing,kind=...)` | `type(granger_causality_results)` |

`y(time,variable)` is a rectangular `real(real64)` array with no missing or
non-finite entries. Variable lists passed to Granger tests are **1-based**
integer arrays. All test and estimation procedures return a `status` integer;
zero indicates success. Failed estimators return a descriptive `%message`.

### Estimation

`var_fit` uses ordinary least squares in each equation on the same common
regressor matrix, reusing the package's established SVD regression solver.
Regressor columns are (intercept/trends, lag-1 variables, lag-2 variables,
...). `fit%params` has shape `(k_trend+k*lags,k)`; `fit%coefs` has shape
`(response, predictor, lag)`.

`trend='c'` (default) adds a constant; `'n'`, `'ct'` and `'ctt'` select no
constant, constant + linear trend, and constant + linear + quadratic trend.
Trend time indices start at 1 for the first observation.

* `sigma_u` is the unbiased system residual covariance: `E'E/(nobs-kreg)`.
* `sigma_u_mle` is the Gaussian MLE covariance: `E'E/nobs`.
* `llf` is the maximized multivariate Gaussian log likelihood using the ML
  covariance.
* `aic`, `bic`, and `hqic` follow **statsmodels VAR per-observation criteria**:
  `logdet(sigma_u_mle) + penalty/nobs`, not the univariate `-2*llf + penalty`
  convention. `fpe` uses the finite-sample multivariate correction.
* The model requires full-column-rank regressors and a positive definite
  residual covariance; otherwise `status/=0`.

`var_select_order` evaluates consecutive candidate orders from 0 through
`maxlags` (or 1 through `maxlags` if `trend='n'`), fitting all candidates with
**the same first `maxlags` observations excluded**. This permits fair AIC,
BIC, HQIC and FPE comparisons, as in statsmodels. Scores for each candidate
are stored in `choice%aic(0:maxlags)`, etc. Candidates skipped or invalid
have a `huge` score. `choice%fit` is **refitted** with the selected order
using all available observations, so its `aic` or `bic` may differ from
`choice%criterion_value` based on the common selection sample.

### Forecasting and responses

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : var_fit, var_results, var_select_order, &
    var_order_results, granger_causality_results

! y(n_time,n_vars) has been populated.
type(var_results) :: fit
type(var_order_results) :: choice
type(granger_causality_results) :: gc
real(real64), allocatable :: mean(:,:), cov(:,:,:), irf(:,:,:), shares(:,:,:)

choice=var_select_order(y,maxlags=6,ic='bic')
if (choice%status/=0) error stop 'VAR order selection failed'
fit=choice%fit
mean=fit%forecast(8)
cov=fit%forecast_cov(8)
irf=fit%irf(8,orth=.true.)
shares=fit%fevd(8)
gc=fit%granger_causality([1],[2],kind='f')
```

`forecast(steps)` uses the final `p` observed time rows. Optionally supply
`history` as `(at_least_p,k)` to replace the initial lagged observations.
For trend models, deterministic forecast time still advances from the end of
the original training series; the optional history does not reset the time
origin. `forecast_cov` and `forecast_interval` assume **fixed estimated
coefficients**, so parameter-estimation uncertainty is excluded.
`forecast_interval(:,:,1)` contains pointwise lower Gaussian bounds and
`(:,:,2)` upper bounds.

`irf(:,:,1)` is the impact/horizon-0 response; `irf(:,:,h+1)` is the
horizon-`h` response. An orthogonalized shock uses the **lower Cholesky
factor of `sigma_u`**, so the FEVD and orthogonalized IRFs depend on the
variable ordering. In `fevd(response,horizon,shock)` the shocks' contributions
sum to one over the last dimension.

### Granger causality

`fit%granger_causality(caused,causing[,kind='f'|'wald'])` tests whether all
selected lag coefficients on the causing variables are zero in all caused
equations. It uses the **full system** restriction covariance
`Sigma_u (X'X)^-1` (Kronecker structure), not a separate univariate test.
The system F statistic has numerator degrees of freedom
`lags*size(caused)*size(causing)` and denominator degrees of freedom
`neqs * fit%df_resid`. For `kind='wald'`, the asymptotic chi-square test
uses the same joint Wald statistic without the F rescaling.

### Numerical reference and verification

The new `tools/reference_var.py` generates a deterministic three-series VAR
dataset in Python using no random draws. `test/test_var.f90` generates the
same observations in Fortran and compares **VAR(2)** coefficients, residual
covariance, Gaussian likelihood, all four criteria, one- to four-step
forecasts and forecast covariance, un/orthogonalized IRFs, FEVD, and F/chi2
Granger causality with reference results from **statsmodels 0.14.6**.
It also verifies automatic order selection (`bic` picks 2, `aic/hqic/fpe`
pick 3), deterministic trends, a VAR(0) mean model and invalid inputs.

Re-run the reference generation:

    python tools/reference_var.py

Run the full GNU Fortran source tests without FPM:

    bash tools/verify_gfortran.sh

Or use the included FPM manifest:

    fpm build
    fpm test
    fpm run --example var_multivariate

**Scope:** This is a finite-order, reduced-form, Gaussian VAR estimation and
forecasting module, not a VARMAX, structural VAR (SVAR), VECM, cointegration,
multivariate GARCH, missing-data model, or state-space VAR. It does not yet
compute IRF confidence bands/bootstrap inference, stability roots,
asymptotic standard errors for FEVD, or forecast intervals allowing for
parameter uncertainty. There is no formula/DataFrame or plotting interface.

## Attribution

This module is an independent Fortran implementation of standard published
VAR equations and the publicly documented statsmodels API; **no Python
statsmodels source code has been translated or embedded**. The included
`licenses/statsmodels-BSD-3-Clause.txt` remains relevant to the earlier
MacKinnon stationarity numerical tables described in `THIRD_PARTY_NOTICES.md`.
