# Continuation v0.96.0 — Structural-break and range unit-root tests

Date: 2026-11-15. This release builds on v0.95.0 and adds two algorithms
from `statsmodels.tsa.stattools` 0.14.6, without modifying the existing
`adfuller` and `kpss` implementations.

## New module and public exports

`src/unitroot.f90` provides `zivot_andrews`,
`range_unit_root_test`, `za_results`, and `range_unitroot_results`. Both
FPM variants export them through their public `statsmodels` module.
Both test functions are stateless and return `status=0`, or a nonzero
status and descriptive `message` when the data or model is invalid.

| Function | Output | Supported options |
|---|---|---|
| `zivot_andrews(x, trim, maxlag, regression, autolag)` | Minimal auxiliary t-statistic, table-based p-value, simulated 1/5/10% critical values, lag count, **0-based** break position | `'c'` (intercept), `'t'` (trend), `'ct'` (both), `trim=0.15`, Schwert maximum-lag default, `'aic'`/`'bic'`/`'t-stat'`/`'none'` |
| `range_unit_root_test(x)` | Number of new record highs/lows, statistic, discrete table p-value, 10/5/2.5/1% critical values | Univariate finite data, sample size **25 through 5000** |

The Zivot–Andrews test is implemented using the **Baum single-lag-selection
approximation employed by statsmodels 0.14.6**: ADF selects a lag order from
an intercept-and-trend regression *once*, before searching over admissible
break periods. This differs from choosing lag order separately for every
break date in the original Zivot–Andrews procedure. For a fixed lag count,
the implementation builds and evaluates the same normalized level, trend,
break-dummy, and lagged-difference regression columns as statsmodels.

The range unit-root statistic counts strict new extrema after the first
observation, divided by the square root of the sample size. Ties are not
recorded. The reference p-values are **discrete categories**, rather than
continuous interpolation between p-value levels, matching statsmodels 0.14.6.
The four critical values are linearly interpolated in sample size from the
published simulation table. Observations outside the table's sample-size
range return a nonzero status rather than extrapolating.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : za_results, range_unitroot_results, &
    zivot_andrews, range_unit_root_test
implicit none
type(za_results) :: za
type(range_unitroot_results) :: rur
real(real64) :: x(120)
integer :: i
x(1) = 0.0_real64
do i = 2, size(x)
    x(i) = 0.85_real64*x(i-1) + sin(0.87_real64*real(i,real64))
end do
za = zivot_andrews(x, regression='ct', maxlag=3, autolag='bic')
rur = range_unit_root_test(x)
if (za%status /= 0 .or. rur%status /= 0) error stop 'unit-root test failed'
print *, 'ZA statistic, p-value, zero-based break index:', &
    za%statistic, za%pvalue, za%break_index
print *, 'RUR statistic, p-value:', rur%statistic, rur%pvalue
```

A complete example is in `example/unitroot_tests.f90`.

## Numerical verification

Independent fixtures are generated using Python statsmodels **0.14.6**:

```bash
python tools/generate_unitroot_fixtures.py
bash tools/verify_unitroot_gfortran.sh
```

The fixture generator is deterministic (uses explicitly seeded NumPy RNGs),
and each case includes the full observed series as well as all target
statistics, p-values, break positions, lags, and critical values.

| Reference family | Cases | Compared outputs |
|---|---:|---|
| Zivot–Andrews | 56 | Statistic, p-value, 1/5/10% critical values, ADF-selected lag and optimal break index |
| Range unit root | 70 | Statistic, discrete p-value and 10/5/2.5/1% critical values |
| **Total** | **126** | **All pass in both FPM variants** |

The maximum absolute discrepancy in the two test statistics among these
fixtures is approximately **7.7e-13**. Tests also reject constant and
insufficient-length observations, invalid break regressions and trim
fractions, and invalid range-test sizes. The script compiles the **actual**
`statsmodels_regression`, `statsmodels_tsa`, and `statsmodels_unitroot` sources
under GNU Fortran 2008 with runtime bounds checks, plus the NumPy vendor
module under Fortran 2018 for the original variant. It additionally compiles
and runs a standalone example using a minimal local umbrella module.

The previous `verify_stability_gfortran.sh` and
`verify_outliers_influence_gfortran.sh` suites also passed unchanged in
both variants after adding the new module.

A complete clean compilation of the full existing umbrella module and the
entire `fpm test` suite was not performed in this checkpoint: FPM was not
available in the development environment. The new public exports were added
to both real umbrella source files, but the standalone validation example
uses a *minimal* umbrella to avoid compiling the entire legacy library.

## Scope and limitations

- Tests accept finite, nonmissing real-valued vectors; no automatic handling
  of missing values or selection of multiple structural breaks.
- The ZA probability and critical-value tables reproduce statsmodels' Monte
  Carlo calibration; extrapolation of these tables beyond their endpoints is
  clamped as in statsmodels.
- The 0-based ZA break index is intentional for comparison with Python;
  add one to index a Fortran array at that breakpoint.
- Explicit `maxlag=0` with `autolag='none'` means **zero lags** in Fortran.
  statsmodels 0.14.6 instead falls back to its Schwert default for this
  particular combination because of a truthiness check; the explicit
  zero-lag choice is more consistent with the caller's request.
- On a collinear break design or insufficient observations the function
  returns a nonzero status instead of raising a Python exception.
- Range-test sample sizes outside 25–5000 return an error status, matching
  the supported calibration interval rather than silently extrapolating.

## Attribution

Statistical methods: Zivot and Andrews (1992), Baum (2004/2015); Aparicio,
Escribano, and Sipols (2006). Numerical lookup-table values and Python
reference fixtures are based on the statsmodels 0.14.6 BSD-3-Clause source:
https://www.statsmodels.org/v0.14.6/_modules/statsmodels/tsa/stattools.html.
See `THIRD_PARTY_NOTICES.md` for the explicit attribution.

**Suggested next distinct algorithms:** Implement the trend/cycle filters in
`statsmodels.tsa.filters`, starting with Hodrick–Prescott (`hpfilter`), then
Baxter–King (`bkfilter`) and Christiano–Fitzgerald (`cffilter`).
