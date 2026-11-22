# Continuation v0.99.0 — MSTL: Multiple Seasonal-Trend Decomposition using LOESS

Date: 2026-11-16. Extends the v0.98.0 two-variant Fortran translation of
Python statsmodels, adding `statsmodels.tsa.seasonal.MSTL` (statsmodels 0.14.6).
The new Fortran module is `src/mstl.f90` in **both** the original
NumPy-backed and portable SciFort-backed FPM packages. It uses the unchanged
`statsmodels_seasonal` STL core introduced in v0.98.0, without adding external
dependencies.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: mstl_fit, mstl_decompose, mstl_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(504)
type(mstl_results) :: fit
! Fill y with a finite hourly series ...
fit = mstl_fit(y, periods=[24, 168], iterate=2)
if (fit%status /= 0) error stop 'MSTL fit failed'
! fit%seasonal(:,1) contains daily seasonality; column 2 is weekly.
```

`mstl_fit` and `mstl_decompose` are interchangeable names. The full signature
is:

```fortran
mstl_fit(x, periods, windows, iterate, lmbda, auto_lmbda, &
         trend, low_pass, seasonal_deg, trend_deg, low_pass_deg, &
         robust, seasonal_jump, trend_jump, low_pass_jump, &
         inner_iter, outer_iter)
```

All arguments except `x` and `periods` are optional:

- `x(:)`: one-dimensional finite double-precision observations. A time index
  is not required. Unlike the classical decomposition interface, MSTL is 1-D.
- `periods(:)`: integer seasonal periods, each >=2. **Periods are sorted** into
  ascending order before fitting. As in statsmodels 0.14.6, periods at least
  half the sample length are excluded; if all periods are excluded, the
  routine returns a nonzero status.
- `windows(:)`: matching odd STL seasonal LOESS smoother spans, >=3; a supplied
  window follows its corresponding period when the pairs are sorted. If
  omitted, the sorted periods receive windows 11, 15, 19, ... .
- `iterate`: number of seasonal refinement passes (default 2); MSTL forces one
  pass when only one seasonal component survives filtering.
- `lmbda`: finite real Box-Cox exponent for strictly positive observations.
  **In this Fortran implementation, `lmbda=0.0_dp` applies the log transform**
  mathematically specified by Box-Cox. Statsmodels **0.14.6** unintentionally
  skips its Box-Cox transform for a numeric zero (a Python truthiness check),
  so this case deliberately differs from that particular Python release.
- `auto_lmbda`: `.true.` estimates Box-Cox lambda by maximizing the Gaussian
  profile likelihood. Requires positive, nonconstant data. Cannot be used
  together with a fixed `lmbda`.
- `trend`, `low_pass`, `seasonal_deg`, `trend_deg`, `low_pass_deg`, `robust`,
  `seasonal_jump`, `trend_jump`, `low_pass_jump`, `inner_iter`, `outer_iter`
  are the same options as in `stl_fit` and are forwarded to **every** component's
  STL fit. The window/degree/jump restrictions of STL still apply.

On success, the `mstl_results` derived type contains:

| Field | Meaning |
|---|---|
| `observed(:)` | Original data, or the Box-Cox-transformed data when enabled |
| `trend(:)` | Trend from the final STL pass |
| `seasonal(:,:)` | Time x retained-seasons matrix, columns sorted by period |
| `resid(:)` | `observed - trend - sum(seasonal, dim=2)` |
| `robust_weights(:)` | Robustness weights from the final STL fit |
| `periods(:)`, `windows(:)` | Retained periods and smoothing windows |
| `boxcox_lambda`, `boxcox_applied` | Selected lambda and transformation flag |
| `iterations` | Actual number of refinement passes |
| `status`, `message` | Diagnostic status (`0`, `OK` on success) |

This is an *additive* decomposition of the optionally transformed series;
seasonal components and trend are not automatically back-transformed to the
original scale. A transformed result must be interpreted on its transformed
scale, matching statsmodels' `DecomposeResult` convention.

## Algorithm

1. Validate input, pair and sort periods/windows, and filter periods >= n/2.
2. Optionally apply fixed or MLE-selected Box-Cox to the original data.
3. Set each seasonal component to zero. For each of `iterate` passes, and for
   each retained period, first add its previous seasonal estimate back into
   the deseasonalized series, fit that series with the existing STL numerical
   routine, then subtract the updated seasonal estimate.
4. Take the trend and robustness weights from the last STL fit. Compute the
   residuals from the final deseasonalized series minus that trend.

The implementation follows the ordering and iterative update logic in
`statsmodels.tsa.stl.mstl.MSTL.fit`, reusing the BSD-licensed STL numerical
implementation introduced in v0.98.0 rather than implementing another
smoother. The Box-Cox MLE uses golden-section optimization of the concentrated
Gaussian log likelihood; it may differ slightly from SciPy's Brent optimizer.

## Independent numerical verification

Reference generator: `tools/generate_mstl_fixtures.py` (requires Python
statsmodels **0.14.6**, SciPy, and NumPy). Fixture:
`test/fixtures/mstl_reference.txt`. It covers **120** deterministic models,
including one, two, or three seasonal periods; input period reordering;
explicit and default windows; one to four refinement passes; robust and
nonrobust STL; custom STL degrees, windows, jumps, and iteration settings;
fixed and MLE-estimated Box-Cox; and exclusion of too-long periods.
The generator also tests STL results at their full numerical precision.

Results for both FPM variants using GNU Fortran with `-std=f2008`, `-O2`,
`-fcheck=all`, and interface warnings:

- **120/120 numerical fixtures pass** in each variant.
- Maximum scaled numerical discrepancy over component arrays is
  `3.016e-7`, occurring in the automatic-Box-Cox case; the maximum lambda
  discrepancy from SciPy optimization is `1.842e-7`.
- Fixed-lambda and nontransformed cases use a tighter `2e-8` acceptance
  threshold, and auto-Box-Cox cases use `2e-5` to allow for numerical
  optimizer differences. Result structure and periods/windows are checked
  exactly, as is the number of MSTL iterations.
- Independent input-validation checks exercise nonfinite values, zero/negative
  Box-Cox inputs, invalid periods, wrong window array length, invalid even
  windows, invalid iteration counts, and incompatible Box-Cox controls.
- The public-import example `example/tsa_mstl.f90` reconstructs a synthetic
  hourly series with 24-hour and 168-hour seasons to near floating-point
  roundoff.

Run from either package directory:

```bash
bash tools/verify_mstl_gfortran.sh
```

Regenerate the same fixture:

```bash
python tools/generate_mstl_fixtures.py
```

A minimal `statsmodels` re-export module compiles and links the example.
Both actual umbrella modules were updated to export `mstl_fit`,
`mstl_decompose`, and `mstl_results`; this targeted check does not constitute
a completely fresh compilation of the older full codebase. Complete
`fpm test` and clean whole-library builds remain unverified.

## Scope and limitations

- MSTL requires a single finite 1-D series and at least one retained period.
  Period inference from pandas time-index metadata is not available.
- Box-Cox requires strictly positive observations; automatic lambda
  estimation uses bounded one-dimensional optimization and may be less
  accurate on extreme data. A numeric fixed zero lambda uses log, unlike
  statsmodels 0.14.6's falsey-zero behavior.
- An STL smoothing window, trend window, or low-pass window may require
  careful choice when the series is short relative to its period.
- Robust STL can be numerically sensitive for nearly degenerate short-period
  decompositions after many robust outer iterations; the reference set avoids
  comparing those unstable paths at machine precision. All normal multi-
  season and robust cases were tested independently.
- The algorithm does not provide MSTL forecasting or fitted seasonal
  confidence intervals.

## Attribution

The MSTL iteration scheme is adapted from `statsmodels/tsa/stl/mstl.py`
(statsmodels 0.14.6; BSD-3-Clause). The existing STL core follows the
Cleveland et al. (1990) NETLIB/STL algorithm and the statsmodels Cython port.
The statsmodels BSD-3-Clause license and notices are preserved in
`licenses/statsmodels-BSD-3-Clause.txt` and `THIRD_PARTY_NOTICES.md`.
Reference implementation: <https://github.com/statsmodels/statsmodels/blob/v0.14.6/statsmodels/tsa/stl/mstl.py>.

## Recommended next distinct algorithm

Implement `statsmodels.tsa.forecasting.stl.STLForecast`, composing STL seasonal
adjustment with an externally supplied forecasting model (and adding seasonal
component extrapolation). Alternatively, advance into another statsmodels
family such as nonparametric kernel density bandwidth selectors.
