# Continuation v0.98.0 — Classical seasonal decomposition and STL

Date: 2026-11-16. Extends v0.97.0 with `statsmodels.tsa.seasonal`
algorithms. Both the original NumPy-backed and portable SciFort-backed FPM
packages include identical implementations, examples, reference fixtures and
GNU Fortran verification scripts. Numerical references use **statsmodels
0.14.6**.

## New Fortran module

`src/seasonal.f90` exports the generic `seasonal_decompose` and the
aliases `stl_fit` and `stl_decompose`, along with result derived types
`seasonal_decomposition_results` (univariate) and
`seasonal_decomposition_results_2d` (multivariate classical decomposition).
The results contain `observed`, `trend`, `seasonal`, and `resid` arrays, the
integer `period`, `status` (0 on success) and a diagnostic `message`. STL
additionally fills `robust_weights`; this field is deliberately unallocated
for the classical method. Invalid inputs return nonzero status rather than
terminating the process.

### Classical decomposition

`seasonal_decompose(x, period, model, filt, two_sided, extrapolate_trend)`

- `x`: 1-D `real(real64)` time series or 2-D time-by-series matrix.
- `period`: integer seasonal frequency (at least two complete cycles required).
- `model`: `"additive"` (default) or `"multiplicative"`, allowing abbreviations.
  Multiplicative decomposition requires positive observations.
- `filt`: optional 1-D convolution coefficients; default is a centered `p`
  moving average for odd `p` or a `p+1` filter with half-weight endpoints for
  even `p`.
- `two_sided`: optional logical, default `.true.`; `.false.` uses only the
  present and preceding values.
- `extrapolate_trend`: optional nonnegative integer, default zero. Positive
  values trigger separate least-squares line extrapolations of the undefined
  trend at the beginning and end. When zero, undefined trend and residual
  entries are returned as IEEE NaNs, matching statsmodels.

Additive component equation: `x = trend + seasonal + resid` (at finite
positions). Multiplicative: `x = trend * seasonal * resid`.
Seasonal means are estimated by seasonal phase, then centered to sum to zero
(additive) or to have mean one (multiplicative).

### Seasonal-trend decomposition using LOESS (STL)

`stl_fit(x, period, seasonal, trend, low_pass, seasonal_deg, trend_deg, &`
`        low_pass_deg, robust, seasonal_jump, trend_jump, low_pass_jump, &`
`        inner_iter, outer_iter)`

`stl_decompose` is an interchangeable alias. `x` is one finite 1-D series;
`period` is an integer at least two. The current implementation requires at
least one full cycle (`size(x) >= period`).

- Odd `seasonal` span defaults to 7 (minimum 3).
- The odd `trend` span defaults to the smallest odd integer at least
  `ceil(1.5 * period / (1 - 1.5 / seasonal))` and must exceed `period`.
- The odd `low_pass` span defaults to the smallest odd number greater than
  `period`.
- `seasonal_deg`, `trend_deg`, `low_pass_deg` accept 0 or 1 (default 1).
- The three positive `*_jump` parameters default to 1; values above 1 fit
  LOESS at selected observations and linearly interpolate between them.
- With `robust=.false.` (default), the inner/outer iteration defaults are
  `(5, 0)`. With `.true.`, they default to `(2, 15)`; user-supplied values
  override these defaults.
- With robust fitting, bi-square weights are recomputed from absolute
  residuals using six times the median absolute residual and returned in
  `robust_weights`. With non-robust fitting, weights are all one.

STL alternates between season-specific LOESS smooths of detrended data, a
`period`/`period`/3 moving-average low-pass filter, low-pass LOESS smoothing,
and LOESS trend smoothing. Seasonal subseries are extrapolated one cycle at
both ends, reproducing the original Cleveland decomposition algorithm.
The implementation supports outliers and changing seasonal patterns.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only : seasonal_decompose, stl_fit, seasonal_decomposition_results
implicit none
integer, parameter :: dp = real64
integer :: i
real(dp) :: x(120)
type(seasonal_decomposition_results) :: classical, stl
x = [(10.0_dp + 0.06_dp*real(i,dp) + &
      2.0_dp*sin(2.0_dp*acos(-1.0_dp)*real(i,dp)/12.0_dp), i=1,120)]
classical = seasonal_decompose(x, period=12, extrapolate_trend=12)
stl = stl_fit(x, period=12, robust=.true.)
if (classical%status /= 0 .or. stl%status /= 0) error stop 'decomposition failed'
print *, classical%trend(40), stl%trend(40), stl%robust_weights(40)
```

A complete example is in `example/tsa_seasonal.f90`.

## Numerical reference tests

Fixture generator: `tools/generate_seasonal_fixtures.py` (requires Python
statsmodels **0.14.6** and NumPy). Files are in `test/fixtures/seasonal_*.txt`
and preserve double-precision inputs and expected trend, seasonal, residual,
and STL robustness-weight components.

| Family | Tests | Maximum scaled absolute error |
|---|---:|---:|
| Classical 1-D | 348 | 3.33e-14 |
| Classical multivariate | 96 | 4.40e-15 |
| STL configurable windows, degrees, jumps, robustness | 168 | 8.82e-13 |
| STL default parameter paths | 12 | 1.84e-12 |
| **Total** | **624** | **1.84e-12** |

The scaled error is `abs(Fortran - reference) / (1+abs(reference))` and checks
all nonmissing output components, with matching IEEE NaN positions in the
classical method. STL robustness weights are compared when the reference
residuals are larger than 1e-10 in absolute value; when a series is fit to
machine precision, minute changes in rounding can cause large relative
changes in the *weights* even while the fitted components agree to floating
point precision. All test cases still check fitted components and residuals.

Run the standalone verification in **either** package:

```bash
bash tools/verify_seasonal_gfortran.sh
```

The script uses GNU Fortran with `-std=f2008`, `-fcheck=all`, and warnings
enabled, runs all reference tests and the example, and validates imports
through a minimal public `statsmodels` module. To regenerate fixtures:

```bash
python tools/generate_seasonal_fixtures.py
```

These are targeted tests. The full `fpm test` and completely clean
compilation of every older module are **not** claimed to have passed.

## Scope and known limitations

- STL is a one-dimensional additive decomposition. Multiplicative
  seasonality is available via classical decomposition, but an MSTL-style
  multiple-seasonality decomposition is not included yet.
- Custom classical convolution filters are 1-D and shared by the columns
  of a multivariate input; arbitrary separate filter matrices are not
  supported.
- Classical decomposition requires two complete periods and finite data;
  STL also requires finite data and at least one complete period.
- STL smoothing has the same conventional time complexity as the original
  algorithm, with a robust-weight heapsort of O(n log n).
- No time-index or pandas metadata is represented in Fortran.

## Source attribution

Classical moving-average decomposition uses the textbook calculation and
follows the statsmodels 0.14.6 API. The STL implementation is a Fortran
adaptation of the algorithm in `statsmodels/tsa/stl/_stl.pyx` (Kevin Sheppard,
2019; BSD-3-Clause), itself based on the NETLIB Fortran STL implementation
of Cleveland, Cleveland, McRae, and Terpenning (1990). The corresponding
BSD-3-Clause license is retained in `licenses/statsmodels-BSD-3-Clause.txt`,
and `THIRD_PARTY_NOTICES.md` records provenance.

- [statsmodels time-series documentation](https://www.statsmodels.org/v0.14.6/tsa.html)
- [STL Cython implementation](https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/tsa/stl/_stl.pyx)
- Cleveland, R.B., Cleveland, W.S., McRae, J.E., and Terpenning, I. (1990),
  *STL: A Seasonal-Trend Decomposition Procedure Based on LOESS*.

## Recommended next new algorithm family

Implement `statsmodels.tsa.seasonal.MSTL` for **multiple seasonal periods**, for
example daily plus weekly seasonality in hourly series, with iterative STL
and optional Box-Cox preprocessing. Alternatively, add the forecasting wrapper
`statsmodels.tsa.forecasting.stl.STLForecast` using the new STL result type.
