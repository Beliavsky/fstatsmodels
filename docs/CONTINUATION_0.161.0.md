# Statsmodels-to-Fortran v0.161.0 — ARMA sample generation and spectral density

## New algorithms

Added a new MIT-licensed `src/arma_simulation.f90` module with
implementations of two algorithms from `statsmodels.tsa.arima_process`:

- `arma_generate_sample(ar, ma, nsample, scale=..., burnin=..., innovations=..., distrvs=..., status=...)`
  simulates an ARMA time series using the lag-polynomial difference equation.
  A rank-two overload accepts `nsample=[rows, columns]`, `axis=1` (time in rows)
  or `axis=2` (time in columns), and an optional rank-two `innovations` array.
- `arma_periodogram(ar, ma, w, sd, worn=..., whole=..., frequencies=..., status=...)`
  evaluates the theoretical ARMA frequency response using the selected frequency grid.
  The default is 512 frequencies on `[0, pi)`; `whole=.true.` uses `[0, 2*pi)`.
  An explicit `frequencies` array overrides the generated grid.

The following structured interfaces provide metadata and error diagnostics:
`arma_generate_sample_result` and `arma_periodogram_result`, returning
`arma_simulation_results` and `arma_periodogram_results`, respectively.
All public symbols are re-exported via `statsmodels_arma_process`,
`statsmodels_tsa`, and the umbrella `statsmodels` module; the core routines
are also public in `statsmodels_arma_simulation`.

## Numerical conventions and scope

Both functions use AR and MA lag polynomials **including lag zero**. The
usual ARMA(1,1) with AR coefficient 0.7 and MA coefficient 0.3 is represented
by `ar=[1,-0.7]` and `ma=[1,0.3]`.

The simulation implements `scipy.signal.lfilter(ma,ar,eta)` with zero initial
conditions, followed by discarding `burnin` initial observations. The default
innovations are drawn from a standard normal distribution using Fortran's
`random_number` intrinsic and a Box–Muller transform; the random generator
is different from NumPy's. For reproducible tests or custom distributions,
pass **unscaled** innovations as an array, or supply a Fortran procedure
`subroutine distrvs(noise)` for the vector overload. `scale` multiplies the
innovations before filtering. The matrix overload supports explicitly supplied
rank-two innovations and the default Gaussian generator; a matrix callback
is not included. The original Python argument `axis=0` for the first dimension
corresponds to Fortran `axis=1`; Python `axis=1` corresponds to Fortran `axis=2`.

The spectral density follows statsmodels' frequency-response definition:

    w[k] = k*pi/n            (whole=.false.)
    w[k] = k*2*pi/n          (whole=.true.),  k = 0,...,n-1
    H(w) = MA(exp(-i*w)) / AR(exp(-i*w))
    sd(w) = abs(H(w))**2 / sqrt(2*pi)

`arma_periodogram` is a theoretical spectral-response estimator, not an
empirical periodogram of simulated samples. It intentionally reproduces
statsmodels' existing `1/sqrt(2*pi)` normalization. It does not multiply by an
additional innovation variance, unlike some textbook spectral-density
conventions. This module reports a nonzero status for spectral poles or
nonfinite responses instead of returning Inf/NaN as SciPy may do.

AR stationarity and MA invertibility are not prerequisites for finite-horizon
simulation, and the theoretical frequency response can be evaluated for
nonstationary polynomials unless a requested frequency hits a pole.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : arma_generate_sample, arma_periodogram
real(real64), allocatable :: sample(:), w(:), density(:)
integer :: st

sample=arma_generate_sample([1.0_real64,-0.7_real64], &
        [1.0_real64,0.3_real64],4,innovations=[1.0_real64,0.0_real64, &
        -1.0_real64,0.5_real64],status=st)
if (st/=0) error stop 'Simulation failed'
call arma_periodogram([1.0_real64,-0.7_real64], [1.0_real64,0.3_real64], &
        w,density,worn=16,status=st)
if (st/=0) error stop 'Spectral response failed'
```

The runnable sample is `example/arma_simulation_example.f90`.

## Reproducible verification

From the root directory of either FPM package:

```shell
python tools/generate_arma_simulation_reference.py
python tools/verify_arma_simulation_gfortran.py
```

The fixed reference generator uses Python statsmodels 0.14.6 and
NumPy/SciPy to create 590 univariate simulation cases, 220 multivariate
simulation cases, and 830 spectral calculations. Innovations are passed to
Python statsmodels via a deterministic callback and to Fortran via the
`innovations` argument, avoiding differences between RNG implementations.
The focused Fortran suite also tests invalid arguments, nonfinite and
singular denominators, the white-noise spectrum, callable generators,
and zero-length requests.

The full verifier compiles all source modules in dependency order using GNU
Fortran 2018, strict implicit-interface checking, and runtime bounds checking;
links the new test and example; and runs 16 pre-existing regression suites.
See `docs/BUILD_VERIFICATION_0.161.0.md` for the measured results.

## Suggested next distinct algorithm

Implement `statsmodels.tsa.arima_process.lpol_fima` and `lpol_fiar`,
providing coefficients of fractional-integration operators, and the seasonal
lag-polynomial helpers, or extend into a separate unused statistics subpackage.
