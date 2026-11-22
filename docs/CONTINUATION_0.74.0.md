# v0.74.0 — Stochastic cycles and Fourier seasonality for structural models

This release extends the `statsmodels.tsa.statespace.structural.UnobservedComponents`
subset implemented in v0.73.0. Both FPM variants now include **stochastic cycles,
damped cycles, and trigonometric frequency-domain seasonal states**, individually
or together with local-level, local-linear-trend, smooth-trend, random-walk,
and dummy seasonal components.

The change is independent Fortran 2008 in `src/structural.f90`.
The public `statsmodels` umbrella module already re-exports
`unobserved_components_fit`, `unobserved_components_results` and
`uc_forecast_results`; new optional keywords are available through the same
function. Previous positional arguments are unchanged. The new keywords were
appended after `tol`.

## A working example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : unobserved_components_fit, &
    unobserved_components_results, uc_forecast_results
implicit none
integer, parameter :: dp=real64
type(unobserved_components_results) :: fit
type(uc_forecast_results) :: fc
real(dp) :: y(96)
! ... fill y with observations ...

fit=unobserved_components_fit(y,model='local level', &
    frequency_seasonal_periods=7,frequency_seasonal_harmonics=2, &
    stochastic_frequency_seasonal=.true., &
    cycle=.true.,stochastic_cycle=.true.,damped_cycle=.true., &
    cycle_frequency_bounds=[0.2_dp,0.9_dp],max_iter=1800)
if (fit%status==0.or.fit%status==2) then
    fc=fit%forecast(8)
    print *, fit%cycle_frequency,fit%cycle_damping
    print *, fc%mean, fc%stderr
end if
```

For a faster and fully reproducible example using **fixed parameters**, see
`example/structural_cycles_forecast.f90`. It uses the public `statsmodels`
module, includes two Fourier harmonics and a stochastic damped cycle, and
prints six-step forecasts and Gaussian pointwise 95% intervals.

## New structural states and equations

An optional Fourier seasonal component with period `p>=2` and
`h` harmonics, `1<=h<=floor(p/2)`, adds `2h` states, ordered as
`[gamma_1, gamma_1_star, ..., gamma_h, gamma_h_star]`.
For harmonic `j`, let `lambda_j = 2*pi*j/p`. Its transition block is

```text
[ cos(lambda_j)    sin(lambda_j) ]
[-sin(lambda_j)    cos(lambda_j) ]
```

The observation design selects the first state of **each** harmonic pair.
When `stochastic_frequency_seasonal=.true.`, each state gets an independent
Gaussian innovation with the *same* variance
`sigma2_frequency_seasonal`. This matches the state layout and parameter
tying used by statsmodels 0.14.6. Without this option, the Fourier
component is deterministic conditional on its initial state. Omitted
`stochastic_frequency_seasonal` defaults to true when a Fourier period is
specified, matching Python statsmodels. If harmonics are omitted, their
count defaults to `floor(p/2)`.

An optional cycle adds two states `[cycle, cycle_auxiliary]` with transition

```text
            [ cos(omega)    sin(omega) ]
T_cycle = r [                       ]
            [-sin(omega)    cos(omega) ]
```

The frequency `omega` is in **radians per observation** (cycle period
`2*pi/omega` observations); `r=1` for an undamped cycle, or
`0<r<=1` for a damped cycle. The observation equation includes the
first cycle state. With `stochastic_cycle=.true.`, two independent Gaussian
cycle-state noises have the shared variance `sigma2_cycle`. By default,
cycles have no process noise, like Python statsmodels.

State order is

```text
level, [trend], [dummy-seasonal states],
[Fourier states ordered by harmonic], [cycle, cycle_auxiliary]
```

All components enter the observation additively. The existing Kalman
filter, backward information smoother, Gaussian log likelihood, NaN handling,
and full joint forecast covariance are reused unchanged. The system matrices
`transition`, `design`, and `state_covariance` are available in fit results.

## Added optional input keywords

| Keyword | Meaning / validation | Default |
|---|---|---|
| `frequency_seasonal_periods` | One trigonometric seasonal period, integer 2..120 | absent |
| `frequency_seasonal_harmonics` | Number of harmonic pairs, 1..floor(period/2) | floor(period/2) |
| `stochastic_frequency_seasonal` | Stochastic Fourier states | true if period provided |
| `sigma2_frequency_seasonal` | Nonnegative common disturbance variance, only for stochastic Fourier seasonality | ML-estimated when `optimized` |
| `cycle` | Include two-state cycle | false |
| `stochastic_cycle` | Include Gaussian cycle disturbances | false |
| `damped_cycle` | Use fitted or fixed cycle damping | false |
| `sigma2_cycle` | Nonnegative common cycle disturbance variance, only when stochastic | ML-estimated when `optimized` |
| `cycle_frequency` | Known frequency in rad/observation, strictly inside bounds | estimated if `optimized` |
| `cycle_damping` | Known damping factor in (0,1], when damped | estimated if `optimized` |
| `cycle_frequency_bounds` | Two frequencies `[low,high]`, 0<=low<high<=pi | `[0,pi]` |

The old `optimized=.false.` evaluation mode still works. If a cycle frequency
is not specified **and** `optimized=.false.`, the fixed default is the
midpoint of the fitting bounds (`pi/2` for default bounds). If a damped cycle
is selected with no provided damping and `optimized=.false.`, damping defaults
to `0.9`. In automatic optimization, unfixed variances use positive
log-parameterization, cycle frequency uses a bounded logistic transform and
cycle damping uses a logistic transform in `(0,1)`.

New `unobserved_components_results` members:

- `freq_seasonal_periods`, `freq_seasonal_harmonics`,
  `stochastic_freq_seasonal`
- `cycle`, `stochastic_cycle`, `damped_cycle`
- `sigma2_freq_seasonal`, `sigma2_cycle`
- `cycle_frequency`, `cycle_damping`

`k_states` includes the new states; `n_params`, `aic` and `bic` include the
additional variance and cycle transition parameters if structurally present,
even when known parameters are supplied (consistent with the existing count
of structurally active parameters).

## Validation against Python statsmodels

The independent Python fixture generator is
`tools/generate_structural_cycle_reference.py` (uses statsmodels 0.14.6 and
NumPy). The generated fixtures are
`test/data/uc_cycle_ref_*.txt` (16 files).

**16 new fixed-parameter cases** check numerical agreement of:

- One-step fitted values, innovations, and innovation variances.
- Every predicted, filtered, and smoothed state.
- Gaussian log likelihood after initial diffuse burn, including missing data.
- Full transition, design, and process covariance matrices.
- Eight-step forecasts, predictive variances, and **all entries** of the
  full joint forecast covariance, not just its diagonal.

The cases include stationary and stochastic cycles, damped and undamped
cycles, Fourier seasons with periods 4, 5, 6, 7, 8, 9 and 12, one through
four harmonic pairs, stochastic and deterministic Fourier states,
concurrent dummy and Fourier seasonality, combinations of all the structural
components, known and approximate diffuse initialization, and missing data.
Absolute comparison tolerance is `4e-6` for states and forecast covariances.

**Two new optimized-parameter comparisons**:

1. Synthetic damped-cycle series with three fixed variances and a bounded
   free frequency / damping pair: Python statsmodels 0.14.6 `fit` gives
   `llf = -40.45598409975213`, `omega = 0.54968113`, `r = 0.99269145`.
   The Fortran estimator agrees to `1e-4` on all three values.
2. Stochastic Fourier seasonality (`p=7`, `h=3`) with three free variances:
   the optimized Gaussian log likelihood agrees with statsmodels
   (`-158.17522665524146` within the documented tolerance).

The **20 earlier structural fixed-parameter cases and six earlier ML cases**
continue to pass; these are run by the same verification shell script.

To reproduce from either FPM package directory:

```sh
bash tools/verify_structural_cycle_gfortran.sh
bash tools/verify_structural_gfortran.sh
bash tools/verify_ss_exponential_smoothing_gfortran.sh
bash tools/verify_theta_gfortran.sh
fpm test
fpm run --example structural_cycles_forecast

# Optional regeneration of the frozen statsmodels fixtures:
python tools/generate_structural_cycle_reference.py
```

The standalone GNU Fortran check uses `-std=f2008 -O2 -fcheck=all` and requires
no external numerical libraries. FPM is not installed in the development
environment; `fpm test` has not been run. A clean whole-library compile also
remains unverified; only the updated module, its tests, and the public API
example have been compiled independently.

## Scope and next algorithms

- Only **one** Fourier seasonal period can be specified per model, whereas
  statsmodels allows a list of multiple Fourier seasonal components.
- Frequency-domain seasons must use integer periods 2..120. Exogenous
  regressors, additional autoregressive state blocks, and the exact diffuse
  state-space filter are not implemented in this module.
- ML optimization of frequency and damping is nonconvex; good bounds or
  supplied initial/fixed frequencies may matter. The optimizer is a portable
  Nelder–Mead variant rather than statsmodels' default L-BFGS.
- Forecast intervals are pointwise and conditional on fitted parameters.
  There is no parameter-uncertainty adjustment.
- As before, there is no time/date index metadata.

**Suggested next new algorithms:** Add `statsmodels.tsa.regime_switching`
Markov-switching regression and autoregression (`MarkovRegression`,
`MarkovAutoregression`), including Hamilton filtering, smoothing, and the
regime transition matrix. Another time-series option is adding autoregressive
latent states to `UnobservedComponents`, but new algorithm families should
be prioritized over further optimizer refinements.
