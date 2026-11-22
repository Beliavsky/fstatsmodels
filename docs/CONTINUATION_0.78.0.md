# v0.78.0 — Mixed-frequency dynamic factor models (`DynamicFactorMQ`)

This release introduces a new statistical algorithm family inspired by
`statsmodels.tsa.statespace.dynamic_factor_mq.DynamicFactorMQ` (Python
statsmodels **0.14.6**). Both FPM variants include the independent Fortran 2008
module `src/dynamic_factor_mq.f90`, with public symbols:

- `dynamic_factor_mq_fit`
- `dynamic_factor_mq_results`
- `dynamic_factor_mq_forecast_results`

Unlike v0.76.0's ordinary `DynamicFactor` model, `DynamicFactorMQ` handles
**monthly and quarterly data in one monthly-indexed series**. The quarterly
measurements aggregate the current and preceding four monthly factor/error
states and can be missing outside quarterly release months. The main use case
is forecasting and nowcasting when the latest monthly and quarterly releases
arrive at different times (the **ragged edge**).

## Supported model and representation

For `m` latent factors, `nM` monthly series and `nQ` quarterly series:

```
f_t       = A_1 f_(t-1) + ... + A_p f_(t-p) + u_t;  u_t ~ N(0,Q)
e_(i,t)   = rho_i e_(i,t-1) + v_(i,t);               v_(i,t) ~ N(0,sigma_i^2)
y_(i,t)   = lambda_i' f_t + e_(i,t)                   i = 1..nM
y_(j,t)   = lambda_j' sum_{k=0}^4 w_k f_(t-k)
            + sum_{k=0}^4 w_k e_(j,t-k)                j = nM+1..nM+nQ
w          = [1,2,3,2,1]
```

When `idiosyncratic_ar1=.false.`, monthly idiosyncratic disturbances are
independent observation noise; the quarterly idiosyncratic process has zero AR
coefficient but retains five state lags to implement the aggregation. This
follows statsmodels' `DynamicFactorMQ` representation.

Factor orders `p=1..3`, `m=1..3`, and a single *joint* VAR factor block are
supported (with `m<=nM`). The factor innovation covariance `Q` is a full SPD
matrix, and separate series have independent positive-variance idiosyncratic
shocks. The number of states is `m*max(p,5) + nM + 5*nQ` (with monthly AR1)
when `nQ>0`, or `m*p+nM` for monthly-only data. When monthly AR1 is disabled,
subtract `nM`. The current state limit is 64.

The stationary initial covariance is evaluated by discrete Lyapunov doubling.
Optional caller-specified first-period predicted state and covariance are
supported. A Kalman filter omits missing individual observations (`NaN`) at
each time step. A Durbin–Koopman backward information smoother obtains
smoothed factor and disturbance states without inverting singular filtered
covariances. Full cross-series/cross-horizon forecast covariances and
pointwise 95%-normal prediction intervals are available.

## Example and API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : dynamic_factor_mq_fit, dynamic_factor_mq_results, &
    dynamic_factor_mq_forecast_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(120,3)  ! first 2 columns monthly; last is quarterly
real(dp) :: load(3,1),a(1,1,1),q(1,1),rho(3),sigma2(3)
type(dynamic_factor_mq_results) :: fit
type(dynamic_factor_mq_forecast_results) :: fc
! ... populate y and specify missing entries with ieee_quiet_nan ...
fit=dynamic_factor_mq_fit(y,2,k_factors=1,factor_order=1, &
    loadings=load,factor_ar=a,factor_cov=q,idiosyncratic_ar=rho, &
    idiosyncratic_var=sigma2,optimized=.false.)
if (fit%status==0) then
    fc=fit%forecast(6)
    if (fc%status==0) print *,fc%mean,fc%variance
end if
```

A complete deterministic program using the umbrella module is
`example/dynamic_factor_mq_forecast.f90`. It creates simulated monthly and
quarterly measurements, withholds the latest releases, evaluates the model,
and reports a nowcast and six months of forecasts.

`dynamic_factor_mq_fit(y,k_endog_monthly,...)` parameters:

| Name | Description |
| --- | --- |
| `y(nt,n)` | Monthly-indexed data, monthly columns **first**; NaN denotes missing |
| `k_endog_monthly` | Number of monthly series; required, at least 1 |
| `k_factors` | Number of shared latent factors, 1–3; default 1 |
| `factor_order` | Joint factor VAR lag order, 1–3; default 1 |
| `loadings(n,m)` | Optional **fixed** factor loading matrix |
| `factor_ar(m,m,p)` | Optional **fixed** factor VAR coefficient blocks |
| `factor_cov(m,m)` | Optional **fixed** SPD factor innovation covariance |
| `idiosyncratic_ar(n)` | Optional **fixed** series AR1 coefficients |
| `idiosyncratic_var(n)` | Optional **fixed** positive variances |
| `idiosyncratic_ar1` | Use AR1 series errors, default true; when false, supplied AR coefficients must be zero |
| `optimized` | EM-estimate parameter groups not supplied, default true if any are absent |
| `max_iter`, `tol` | EM iteration count (default 100) and likelihood tolerance (default 1e-6) |
| `initial_state(s)` | Optional known *predicted* state before observation 1 |
| `initial_covariance(s,s)` | Known predicted covariance; required with `initial_state` |

`fit%status=0` denotes a numerically evaluated fit, not necessarily EM
convergence: check `fit%converged`, `fit%iterations`, and `fit%message`.
`fit%predicted_state`, `fit%filtered_state`, `fit%smoothed_state`, their
covariances, `fit%fittedvalues`, `fit%forecast_error_cov`, `fit%loglikeobs`,
`fit%llf`, AIC and BIC, `fit%design`, `fit%transition`, `fit%state_noise`,
`fit%obs_noise`, and fitted parameter arrays are available.
`fit%forecast(steps)` returns `(steps,n)` means/variances/95%-normal intervals
and `covariance(n,n,steps,steps)`. Quarterly observation predictions are
provided for **every future month** as latent aggregate nowcasts; read the
rows corresponding to future quarter-end months for published quarterly
forecast dates. Calendar alignment is the caller's responsibility.

## Expectation–maximization estimation

For unspecified parameter groups, the program iterates:

1. E-step: Kalman filtering and smoothing of the latent states and their
   covariance matrices; adjacent-time moments are calculated from the
   smoothed state covariances and lag-one smoother gain.
2. M-step: constrained monthly/quarterly factor loading regression; factor
   VAR least squares and innovation covariance update; idiosyncratic AR(1)
   regressions and innovation variance updates; optional monthly white-noise
   variance update.
3. Rebuild the stationary state-space system, evaluate the new likelihood,
   and check relative tolerance / stability.

Parameter groups supplied by the caller are **held fixed**. Stationarity
checks reject unstable transitions; variances must remain positive. Factor
rotational identification is not enforced, as in statsmodels. There is no
requirement for the user to run Python during Fortran evaluation or EM fitting.

## Independent numerical verification

Reference generator: `tools/generate_dynamic_factor_mq_reference.py`.
The **16 frozen statsmodels 0.14.6 cases pass** with GNU Fortran 14.2.0,
`-std=f2008 -O2 -fcheck=all`. They check likelihood and individual log density,
observation, transition, process/measurement covariance matrices, predicted,
filtered and smoothed states/covariances, fitted means, one-step forecast
covariance, out-of-sample forecast means and variances, and full analytical
cross-horizon covariance. Cases include: multiple factors, joint VAR(1–3),
multiple quarterly series, missing releases at the ragged edge, no quarterly
series, both types of idiosyncratic errors, and known initial states.

Restricted EM benchmark generator:
`tools/generate_dynamic_factor_mq_ml_reference.py`. **Five separate SciPy
numerical likelihood optimizations** hold all model groups fixed except the
series-specific idiosyncratic variances. Fortran's EM likelihoods come within
`0.045` log-likelihood units of these independent numerical optima (the
stationary initial-state distribution is parameter-dependent and this first
EM implementation does not include its exact derivative in the M-step).
All five EM fits converged to the specified likelihood tolerance, and an
additional unrestricted-group EM test demonstrates a likelihood improvement.

Run from either FPM variant:

```sh
bash tools/verify_dynamic_factor_mq_gfortran.sh
fpm test
fpm run --example dynamic_factor_mq_forecast
```

Only the first command was verified here; the full FPM build/test is checked
separately if an FPM executable is available. Python/statsmodels/SciPy are
needed only to **regenerate** frozen reference fixtures.

## Limitations and next algorithms

This is a **substantial, compatible subset**, not a complete copy of Python
`DynamicFactorMQ`. Fortran currently implements **one shared factor VAR block**;
Python's sparse per-series factor loading maps and arbitrary separate factor
blocks / multiplicities are not yet implemented. Input standardization is
not automatic (`standardize=False` equivalent), and date-indexed quarterly
alignment / publication calendars must be handled by the caller.

Unrestricted EM may terminate at local solutions or a maximum-iteration cap.
Unlike statsmodels' EM, the current M-step does not estimate the initial
stationary-state distribution separately; this can yield small restricted
likelihood differences. The implementation does not yet provide forecast news
decompositions, historical-news updates, or asymptotic parameter uncertainties.

For the **next distinct algorithm family**, implement instrumental-variable
regression and generalized method of moments from
`statsmodels.sandbox.regression.gmm` (beginning with `IV2SLS`, `IVGMM`, and
`LinearIVGMM`). These introduce estimation under endogeneity and overidentified
moment conditions rather than refining the existing time-series optimizers.
Structural VAR (`statsmodels.tsa.vector_ar.svar_model.SVAR`) is another
substantial later addition.
