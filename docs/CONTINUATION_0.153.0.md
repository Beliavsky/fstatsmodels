# Statsmodels-to-Fortran continuation — v0.153.0

**Implemented new algorithm:** `statsmodels.tsa.stattools.pacf_ols`, the ordinary-least-squares partial autocorrelation estimator, in addition to the existing Yule–Walker and Burg PACF methods.

## Method and compatibility

For a finite sample `x(1:n)` and each lag `k=1,...,p`, the PACF is the **last** coefficient of a least-squares autoregression of order `k`:

- **Efficient (default):** for each lag `k`, regress `x(k+1:n)` on a column of ones and the corresponding `k` lag columns. Each regression uses all `n-k` available observations and estimates an intercept separately.
- **Common-sample:** subtract the *whole-series* mean first, then for every lag regress the globally demeaned `x(p+1:n)` on its `k` demeaned lags **without** an intercept. All regressions use `n-p` observations, as in statsmodels.
- **Adjusted:** optionally multiply lag `k`'s coefficient by `n/(n-k)`; lag 0 is 1 in all modes. Since these are OLS coefficients, values outside [-1,1] are possible, especially after adjustment.

The optional `nlags` defaults to `max(1, min(int(10*log10(n)), n/2))` for integer-division `n/2`, following Python statsmodels 0.14.6. Explicit `nlags=0` yields only lag zero; negative values or lags above `n/2` produce a status error. At least 2 finite observations are required.

The regressions use the existing portable SciFort minimum-norm SVD least-squares solver (`scifort_linalg_svd:svd_lstsq`) with its default NumPy-compatible singular-value threshold. This supports underdetermined short-sample regressions and rank-deficient designs without new external dependencies. The original FPM variant retains its existing BLAS/LAPACK dependencies for other modules.

## Fortran interfaces

Added `src/pacf_ols.f90`, exported by `statsmodels_pacf_ols`, `statsmodels_tsa`, and umbrella `statsmodels`:

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : pacf_ols, pacf_ols_result, pacf_ols_results
real(real64) :: series(120)
real(real64), allocatable :: efficient_values(:)
type(pacf_ols_results) :: common
integer :: status
! ... fill series ...
efficient_values = pacf_ols(series, nlags=12, efficient=.true., status=status)
if (status /= 0) error stop 'PACF OLS failed'
common = pacf_ols_result(series, nlags=12, efficient=.false., adjusted=.true.)
if (common%status /= 0) error stop trim(common%message)
! common%pacf(0:12) uses lag-based indexing.
```

- `pacf_ols(x, nlags, efficient, adjusted, status)` returns an allocatable `real(real64)` vector of length `nlags+1`, including lag 0; `status` is optional.
- `pacf_ols_result(x, nlags, efficient, adjusted)` returns a `pacf_ols_results` derived type with `%pacf(0:nlags)`, `%nlags`, `%nobs`, `%efficient`, `%adjusted`, `%status`, and `%message`.
- Status codes: 0 successful, 1 insufficient or nonfinite input, 2 invalid lag count, 3 numerical failure. A failed result has an empty PACF array when validation fails; a least-squares failure preserves already computed lower-order values, with later coefficients set to quiet NaN.
- For direct function-call array assignments, the **receiving** allocatable array may have lower bound 1. Use the derived-type result or offset by `lbound(array,1)` to index by lag.
- The algorithm uses O(n*p) design storage at its largest lag; separate SVDs for each lag cost approximately O(n*p³) across the full sequence. This deliberately preserves the direct statsmodels algorithm rather than introducing a different estimator.

## Verification

`tools/generate_pacf_ols_reference.py` calls **Python statsmodels 0.14.6 directly**, writing a reproducible 940-case fixture to `test/fixtures/pacf_ols_reference.dat`. It covers AR and MA processes, Gaussian noise, discrete and heavy-tailed data, seasonality, trends, mean offsets, adjusted/unadjusted estimates, both sample modes, default and specified lags, and sample sizes from 2 to 125. The Fortran tests also check `nlags=0`, invalid lags, empty and nonfinite inputs, rank-deficient constant series, and the adjustment multiplier.

`test/test_pacf_ols.f90` verifies both the direct array and derived-type APIs: **940 reference cases, 7,898 numerical/interface checks** in each variant, maximum scaled discrepancy **3.65814e-14**, where `scaled = abs(actual-expected)/(1+abs(expected))`; the rejection threshold is `5e-8`, comfortably larger than the observed discrepancy. Both packages passed all retained v0.152.0 regression suites.

From either package root:

```sh
python tools/generate_pacf_ols_reference.py       # optional; reference fixture supplied
python tools/verify_full_pacf_ols_gfortran.py     # full library, example, new and retained tests
fpm build --flag '-Werror=implicit-interface'      # optional when FPM is available
```

Build verification is recorded separately in `docs/BUILD_VERIFICATION_0.153.0.md`. Native Windows/MinGW FPM compilation was not performed.

## References and licensing

- [statsmodels 0.15.1 `pacf_ols` documentation](https://www.statsmodels.org/dev/generated/statsmodels.tsa.stattools.pacf_ols.html)
- [statsmodels 0.15.1 implementation](https://www.statsmodels.org/devel/_modules/statsmodels/tsa/stattools/_stattools.html)
- Box, Jenkins, Reinsel and Ljung (2015), *Time Series Analysis: Forecasting and Control*, page 66.

This is an independent Fortran implementation distributed under the package MIT license. Statsmodels (BSD-3-Clause) is credited for its statistical API and reference calculations.

**Suggested next distinct algorithm:** `statsmodels.tsa.stattools.levinson_durbin`, providing the full autoregressive coefficient arrays, innovation variances, and reflection coefficients from autocovariances, beyond the existing PACF-only Yule–Walker interface.
