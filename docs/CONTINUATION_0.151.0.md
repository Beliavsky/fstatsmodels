# Statsmodels-to-Fortran continuation — v0.151.0

**Implemented next algorithms:** `statsmodels.tsa.stattools.ccovf` and `statsmodels.tsa.stattools.ccf`, following the new `pccf` support added in v0.150.0. This adds distinct time-series estimators rather than revisiting the existing regression implementations.

## Algorithms and conventions

`ccovf(x,y,adjusted,demean,fft)` returns `len(x)` values for nonnegative lags `k=0,...,n-1`, pairing `x(k+1:k+L)` with `y(1:L)` where `L = min(n-k,m)`, `n=len(x)` and `m=len(y)`. Optionally subtract each series' **own** full-sample mean. The numerator is the cross-product of those samples; `adjusted=.true.` (default) divides it by `L`, while `adjusted=.false.` divides it by `n`.

**Unequal-length correction:** statsmodels 0.15 corrected the adjusted denominator to `min(n-k,m)` and uses the full correlation slice beginning at `len(y)-1`; these are used here. For equal-length inputs, formulas match statsmodels 0.14.6. The returned length remains `len(x)` even when the two inputs have different lengths. `ccovf(x,y)` and `ccovf(y,x)` are generally not equal.

`ccf(x,y,adjusted,fft,nlags,alpha)` always uses *demeaned* cross-covariances and divides by the product of full-sample, population-standard-deviation estimates (`ddof=0`), as in Python statsmodels. `nlags` is a **count**, not a maximum lag: the returned vector has length `nlags` and contains lags `0,...,nlags-1`. Default is `len(x)` and `nlags=0` yields an empty vector. With `alpha`, the normal-reference confidence intervals are the estimated values plus or minus `Phi^{-1}(1-alpha/2)/sqrt(len(x))`; these are **not** clipped to `[-1,1]`.

Both `ccovf` and `ccf` accept `fft=.false.` for a direct O(n*min(n,m)) summation or `fft=.true.` (default) for an **actual radix-2 FFT linear convolution**. The latter has O((n+m)log(n+m)) asymptotic arithmetic complexity; convolution is padded to avoid circular wrap-around. No external FFT package, system BLAS/LAPACK, or Python runtime is added.

Constant inputs have undefined CCF; an array of IEEE NaNs is returned with status 3. Nonfinite inputs return NaNs with status 1, and empty input or invalid lag count gives status 1 with an empty array. Invalid `alpha` gives status 2. The result type also includes a message string; the array functions optionally return an integer `status`.

## Fortran public APIs

Added `src/crosscorr.f90` in both packages. Its names are re-exported from `statsmodels_tsa` and the umbrella `statsmodels` module:

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: ccovf, ccf, ccf_result, ccf_results
real(real64) :: x(120), y(90)
real(real64), allocatable :: cv(:), rho(:), bounds(:,:)
integer :: status
type(ccf_results) :: fit
! ... populate time-ordered x and y ...
cv = ccovf(x, y, adjusted=.true., demean=.true., fft=.true., status=status)
rho = ccf(x, y, nlags=20, fft=.false., alpha=0.05_real64, &
          status=status, confint=bounds)
fit = ccf_result(x, y, nlags=20, alpha=0.05_real64)
if (fit%status /= 0) error stop trim(fit%message)
```

Full signatures:

- `ccovf(x, y, adjusted, demean, fft, status)` returns an allocatable `real(real64)` array of length `size(x)` on valid input.
- `ccf(x, y, adjusted, fft, nlags, alpha, status, confint)` returns an allocatable `real(real64)` array, with optional `(nlags,2)` bounds.
- `ccf_result(x, y, adjusted, fft, nlags, alpha)` returns `type(ccf_results)` with `%values`, optionally `%confint`, `%nobs_x`, `%nobs_y`, `%nlags`, `%adjusted`, `%fft`, `%status`, and `%message`.

All dummy arguments have explicit `intent`; all arrays have explicit ranks. Status meanings: `0` successful; `1` invalid data/shape/lags; `2` invalid `alpha`; `3` zero-variance / undefined cross-correlation.

## Tests and verification

The deterministic generator `tools/generate_crosscorr_reference.py` uses `scipy.signal.correlate` for the numerator and separately computes each normalization and confidence-interval formula, using NumPy and SciPy. It generates `test/fixtures/crosscorr_reference.dat` with **1,244 cases**, varying input lengths (including unequal sizes), lag counts including zero, adjusted/unadjusted denominators, demeaning, direct/FFT flags, alpha, symmetries, constants, simulated time-series dependence, trends, discrete/heavy-tailed samples, and FFT sizes crossing powers of two. **265 equal-length cases** were additionally verified directly against the installed Python statsmodels 0.14.6 `ccovf` and, for nonconstant inputs, `ccf`.

`test/test_crosscorr.f90` checks values, confidence intervals, statuses, both array/result interfaces, metadata, invalid inputs, and direct-versus-FFT parity. Each package passed **1,244 cases and 509,178 numerical/interface checks**, maximum scaled discrepancy **1.0839e-11** using `abs(actual-reference)/(1+abs(reference))` for finite values.

Both packages compiled and linked with GNU Fortran 14.2.0, `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`, and passed the retained PCCF, Leybourne–McCabe, variance-break, Vuong, encompassing, autocorrelation LM, linear LM, nonnested, Goldfeld–Quandt, and six earlier nonparametric suites. **Portable:** 112 source modules. **Original:** 113 source modules; uses system BLAS/LAPACK for existing unrelated code. The original variant's first build attempt hit an execution-time limit after 80 modules; its completed run reused the resulting compiled modules for unchanged sources and then passed all tests. Native Windows FPM compilation remains untested.

To repeat from either FPM package root:

```sh
python tools/generate_crosscorr_reference.py       # optional: reference fixture is included
python tools/verify_full_crosscorr_gfortran.py      # compile whole library and run retained tests
fpm build --flag '-Werror=implicit-interface'       # if FPM is available
```

## References and next development

- [statsmodels `ccovf` docs](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.ccovf.html)
- [statsmodels `ccf` docs](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.ccf.html)
- [statsmodels 0.15 source](https://www.statsmodels.org/dev/_modules/statsmodels/tsa/stattools/_stattools.html)
- Brockwell and Davis (2016), *Introduction to Time Series and Forecasting*, third edition, p. 242.

The statsmodels code is BSD-3-Clause licensed; this is an independent Fortran implementation of the documented method, under the repository's MIT license.

**Recommended next algorithm:** `statsmodels.tsa.stattools.pacf_burg`, Burg's method for partial autocorrelations and innovation variance estimation. It is a distinct estimator and can be tested directly against Python statsmodels 0.14.6, while complementing the already available Yule–Walker PACF.
