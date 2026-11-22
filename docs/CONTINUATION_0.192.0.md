# Statsmodels-to-Fortran continuation: v0.192.0

Date: 2026-11-20

## New algorithm family: deterministic time-series regressors

This release implements an integer-observation-index subset of
`statsmodels.tsa.deterministic`, as provided by statsmodels 0.14.6. Both the
standard BLAS/LAPACK and portable FPM variants include the new source file
`src/deterministic.f90`; its interfaces are also re-exported from
`src/statsmodels.f90`.

### Public interfaces

- `time_trend(nobs, order=, constant=, first=)` constructs a constant and/or
  polynomial terms `t, t**2, ...`, starting with observation `first` (default 1).
- `seasonality(nobs, period, initial_period=, first=)` constructs full one-hot
  seasonal indicators, using the same phase convention as Python `Seasonality`.
- `fourier_terms(nobs, period, order, first=)` constructs ordered pairs
  `sin(2*pi*k*(t-1)/period)` and `cos(2*pi*k*(t-1)/period)` for `k=1,...,order`,
  accepting non-integral periods.
- `deterministic_process(nobs, period=, constant=, order=, seasonal=,
  fourier=, drop=, initial_period=)` configures a reusable model.
- `model%in_sample()`, `model%out_of_sample(steps)`, and
  `model%range(first,last)` generate design matrices with stable column order.
  Ranges are **one-based and inclusive**. The optional `initial_period` is an
  extension to the Python `DeterministicProcess` constructor.

All evaluation methods return `deterministic_terms_result`, which has a
`values(nobs,nterms)` matrix, `names(nterms)` labels, `status` (zero means
success), and `message` diagnostics. `deterministic_process_model` similarly
exposes `status` and `message`.

### Details and numerical behavior

- Polynomial time trends use the first observation at t=1, matching Python's
  row-position convention, regardless of the values of a Pandas index.
- When a constant accompanies seasonal dummies, the first seasonal indicator
  is omitted to avoid the dummy-variable trap. Otherwise all indicators are
  retained. Both matrices and column names are consistent between in-sample,
  forecast, and range evaluations.
- Fourier columns use the Python sin/cos ordering and require
  `2*fourier_order <= period`.
- Optional `drop=.true.` employs reorthogonalized modified Gram-Schmidt to
  retain the leftmost numerically independent columns. This is portable and
  does not depend on external LAPACK. Its tolerance is more conservative than
  statsmodels' rank-revealing QR in some near-singular cases.
- A `DeterministicProcess` constructor disallows using `seasonal` and `fourier`
  simultaneously, matching the upstream API. Custom additional terms are not
  yet supported; standalone matrices can be concatenated by the caller.

### Verification

`tools/generate_deterministic_reference.py` generates 460 reference datasets
against Python statsmodels 0.14.6, covering ordinary trends, shifted seasonal
phases, fractional-period Fourier terms, combined in-sample/forecast/range
matrices, several polynomial degrees, and collinearity dropping in stable
cases. The fixture is `test/data/deterministic_reference_0192.txt`.

`test/test_deterministic.f90` checks 79,350 numerical, dimensional, API and
validation assertions against these references. The maximum relative-scaled
error is approximately `2.8422e-14` with GNU Fortran.

From either FPM project directory:

```sh
python tools/verify_deterministic_gfortran.py
python tools/verify_deterministic_gfortran.py --all
```

For fast verification against previously compiled, ABI-compatible objects,
use `--reuse /path/to/previous-build-directory` as described in the verifier.
The test also checks the umbrella module, and a new
`example/deterministic_example.f90` demonstrates historical and forecast
seasonality and fractional-period Fourier harmonics.

### Limitations and suggested next work

- This version uses consecutive integer observation positions rather than
  Pandas DateTimeIndex/PeriodIndex, calendar-aware deterministic terms, or
  manually supplied out-of-sample calendar labels.
- `additional_terms` and the calendar-specific subclasses are not yet
  translated; new custom numerical terms can be concatenated externally.
- `drop=.true.` uses a numerical rank tolerance rather than reproducing
  statsmodels' exact QR pivoting behavior on extremely ill-conditioned
  Fourier systems. Reference cases involving that ambiguity are tested
  without automatic dropping; independent rank checks use stable cases.
- Upstream `DeterministicProcess.out_of_sample()` returns the wrong number of
  rows for an *empty* term collection; the Fortran code intentionally returns
  the requested `steps` by zero columns.
- Polynomials are limited to order 12 to avoid extreme overflow. Very large
  time indices and polynomial orders can still overflow floating-point.
- Native Windows `fpm build` has not been run in the available environment.

Suggested development after this release: the date/calendar-specific Fourier
and seasonality helpers, or an entirely new statsmodels statistical algorithm.
