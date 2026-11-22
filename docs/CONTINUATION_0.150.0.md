# Statsmodels-to-Fortran continuation — v0.150.0

**Implemented next algorithm:** `statsmodels.tsa.stattools.pccf`, the partial cross-correlation function introduced in statsmodels 0.15.0.

## Algorithm

`pccf(x,y)` estimates the correlation between `x(t)` and `y(t+h)` at positive lags `h=1,...,nlags` after linearly removing all intervening observations of **both** time series. Lag direction matters: `pccf(x,y)` is generally different from `pccf(y,x)`.

New `src/pccf.f90` implements three approaches matching the statsmodels 0.15 source:

1. Default `method='ywm'` (aliases `'ywmle'`, `'yw_mle'`) applies a **bivariate Levinson–Durbin recursion** to 2-by-2 forward and backward lag autocovariance matrices, always dividing sample covariances by the full sample size `n`.
2. `method='yw'` (aliases `'ywa'`, `'ywadjusted'`, `'yw_adjusted'`) uses the same recursion but divides covariance at lag `h` by `n-h`.
3. `method='ols'` fits two ordinary least-squares regressions with an intercept on the `2(h-1)` intermediate observations and correlates the two residual vectors. At lag 1, no regression is required.

The Yule–Walker recurrence works in O(n×nlags + nlags²) arithmetic with 2-by-2 matrices; the OLS method requires repeated least-squares solves, is more expensive, and can become sensitive for nearly collinear carriers. There are no FFT, plot-generation, or GPU dependencies.

Sample sizes, orientation, tie/constant detection, singular correlation handling, aliases, and the upper lag limit follow the Python API where practicable. For omitted `nlags`, use `max(1,min(int(10*log10(n)),n/2-1))`. Explicit `nlags` must be positive and at most `n/2`. Nonfinite inputs and unequal lengths are rejected. Constant or perfectly collinear bivariate input gives undefined (NaN) Yule–Walker correlations. As in Python, the OLS route can produce NaNs when there are too few observations or residual variance is zero.

Optional normal-reference confidence intervals are `pccf(h) ± Phi^{-1}(1-alpha/2)/sqrt(n)`. Asymptotic intervals are not clipped to `[-1,1]`, following statsmodels.

## Fortran public APIs

The functions/types are exported by `statsmodels_pccf`, re-exported by `statsmodels_tsa`, and available through the umbrella `statsmodels` module.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : pccf, pccf_result, pccf_results
real(real64) :: x(120), y(120)
real(real64), allocatable :: values(:), bounds(:,:)
type(pccf_results) :: fit
integer :: status
! ... supply the chronological observations x, y ...
values = pccf(x, y, nlags=10, method='ywm', alpha=0.05_real64, &
              status=status, confint=bounds)
fit = pccf_result(x, y, nlags=10, method='ols', alpha=0.05_real64)
if (fit%status /= 0 .and. fit%status /= 3) error stop trim(fit%message)
```

`pccf(x,y,nlags,method,alpha,status,confint)` returns an allocatable rank-1 `real(real64)` vector of length `nlags`; `status` is optional and `confint` is an optional allocatable rank-2 output array of shape `(nlags,2)` if `alpha` is present. `pccf_result(x,y,nlags,method,alpha)` returns `%values`, optionally `%confint`, plus `%nlags`, `%nobs`, `%method`, `%status`, and `%message`.

Status meanings: `0` successful calculation; `1` invalid shape, finite-data validation, or lag count; `2` invalid method or alpha; `3` valid input but at least one statistically undefined coefficient (returned as NaN). The array-returning function returns a zero-length vector on validation errors; check `status` or the result object. If alpha is omitted, the confidence-interval array remains unallocated.

## Tests and numerical verification

`tools/generate_pccf_reference.py` independently implements the published NumPy/SciPy 0.15.0 formulas because the installed Python statsmodels is **0.14.6**, which does not provide `pccf`. The fixture `test/fixtures/pccf_reference.dat` contains **809 deterministic cases** varying sample length, lag count, method, aliases, adjusted denominator, directionality, sampling distributions, trends, asymmetric dependence, normal confidence intervals, and constant/collinear input. The Fortran `test/test_pccf.f90` checks values, intervals, array and result-object entry points, statuses, and invalid-input conditions. Cases with exactly singular residual regressions are avoided in the regular reference set because their near-zero machine residuals have ill-defined correlations.

Both package variants passed **809/809 reference datasets** and **15,177 numerical/interface checks** with maximum scaled discrepancy `1.05032e-10`, using normalized absolute error `abs(actual-expected)/(1+abs(expected))` for finite entries. Both passed all prior retained regression/time-series/nonparametric suites and umbrella-module linkage. See `BUILD_VERIFICATION_0.150.0.md` for details.

From either FPM package root:

```sh
python tools/generate_pccf_reference.py        # optional; pre-generated fixtures included
python tools/verify_full_pccf_gfortran.py       # strict full-library build and retained tests
fpm build --flag '-Werror=implicit-interface'   # if fpm installed
```

GNU Fortran 14.2.0, `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`. The original variant links system BLAS/LAPACK for its existing NumPy compatibility module; the portable variant builds without system BLAS/LAPACK. Native Windows/MinGW FPM compilation was not tested. A pre-existing executable-stack linker warning persists in the legacy `statsmodels_emplike` object.

## References and next development

- [statsmodels 0.15 partial cross-correlation API](https://www.statsmodels.org/stable/generated/statsmodels.tsa.stattools.pccf.html)
- [statsmodels bivariate recursion and OLS source](https://www.statsmodels.org/devel/_modules/statsmodels/tsa/stattools/_stattools.html)
- Heyse and Wei (1985), *Inverse and partial lag autocorrelation for vector time series*.
- The statsmodels code is BSD-3-Clause; this port is an independent Fortran implementation with algorithm attribution, under this repository's MIT license.

**Recommended next algorithm:** `statsmodels.tsa.stattools.ccovf` and `ccf`, raw cross-covariance and cross-correlation with optional bias adjustment and interval calculation. Neither public function is currently provided by the new package; they would complement the newly added PCCF with a distinct pair of time-series statistics.
