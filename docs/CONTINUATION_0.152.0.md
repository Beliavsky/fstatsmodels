# Statsmodels-to-Fortran continuation — v0.152.0

**Implemented next algorithm:** `statsmodels.tsa.stattools.pacf_burg`, Burg's partial-autocorrelation and order-specific innovation-variance estimation. This is a separate time-series estimator from the existing Yule–Walker PACF, PCCF, and cross-correlations.

## Mathematical method

The implementation follows the Burg recurrence from the Python statsmodels 0.14.6 `pacf_burg` reference function, which is also documented in 0.15.1. With a centered series (unless `demean=.false.`), reversed forward/backward residual vectors are initialized to `x(n:1:-1)` and updated recursively with reflection coefficients. At each order `m`, the estimate is `2*dot_product(backward,forward)/d(m)` with statsmodels' normalizing recurrence. The `sigma2(0:m)` output gives order-specific innovation variance estimates, with `sigma2(0)` equal to the population variance of the centered input. No external BLAS/LAPACK or Python dependency was added.

For n observations, `nlags` defaults to `min(int(10*log10(n)), n-1)`. To follow the Python API, zero or negative explicit `nlags` is promoted to one; values above `n-1` return status 2. `demean` defaults to true.

## Fortran interfaces

Added `src/pacf_burg.f90`, exported through `statsmodels_tsa` and umbrella `statsmodels`:

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: pacf_burg, pacf_burg_result, pacf_burg_results
real(real64) :: series(100)
real(real64), allocatable :: values(:), variance(:)
integer :: status
! ... fill series ...
values = pacf_burg(series, nlags=12, demean=.true., sigma2=variance, status=status)
if (status /= 0) error stop 'pacf_burg failed'
block
    type(pacf_burg_results) :: result
    result = pacf_burg_result(series, nlags=12)
    if (result%status /= 0) error stop trim(result%message)
    ! result%pacf(0:12) and result%sigma2(0:12) use lag-based indexing
end block
```

- `pacf_burg(x, nlags, demean, sigma2, status)`: returns a real(real64) allocatable array, with allocatable optional variance output and integer status.
- `pacf_burg_result(x, nlags, demean)`: returns `pacf_burg_results`, containing `%pacf`, `%sigma2`, `%nlags`, `%nobs`, `%demean`, `%status`, and `%message`.
- The **derived-type** arrays explicitly start at lag index 0. When assigning the direct function-return array expression to a Fortran allocatable variable, the receiving variable may have lower bound 1; use `lbound(values,1)` or `result%pacf(0:)` rather than assuming the direct array starts at 0.
- Status: 0 successful; 1 empty/short/nonfinite input; 2 lag count larger than `n-1`; 3 singular/undefined Burg recursion. For singular samples, the result-type PACF has value 1 at lag zero and NaN at undefined later lags, with defined lower-order variances preserved.
- Computational complexity: O(n * nlags) time, O(n + nlags) workspace.

## Verification

`tools/generate_pacf_burg_reference.py` uses **direct calls to installed Python statsmodels 0.14.6** to construct the deterministic fixture `test/fixtures/pacf_burg_reference.dat`. The 867 cases cover autoregressive, moving-average, normal, skewed, heavy-tail, discrete, alternating, seasonal, trending, scaled, and offset processes; default and explicit lag choices; and both centering choices. Very high lag orders of nearly constant series were restricted in the accuracy suite since the Burg recursion approaches singularity there. Separate diagnostic tests cover constant and nonfinite inputs and invalid lag choices.

`test/test_pacf_burg.f90` verifies both the array and derived-type interfaces against each Python fixture, including innovation variance. Each package passed **867 cases, 22,788 numerical/interface checks**, maximum scaled difference **1.83706e-9**, where scaled difference is `abs(actual-expected)/(1+abs(expected))`. The largest errors arise in near-degenerate recursions (numerical cancellation), not routine samples.

Both FPM package variants compiled with GNU Fortran 14.2.0, `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`, and passed the umbrella-module example, all Burg fixtures, and retained time-series and regression suites. Portable: **113 source modules**. Original: **114 source modules**, linked with system BLAS/LAPACK for existing unrelated code. Initial clean module builds compiled all modules; the final regression scripts reused unchanged compiled objects after an umbrella-module export fix. Native Windows/MinGW FPM compilation remains untested.

From either package root:

```sh
python tools/generate_pacf_burg_reference.py         # optional, fixture already included
python tools/verify_full_pacf_burg_gfortran.py       # whole library and retained tests
fpm build --flag '-Werror=implicit-interface'        # optional if FPM is installed
```

## References, licensing, and next development

- [statsmodels 0.14.6 `pacf_burg`](https://www.statsmodels.org/v0.14.6/generated/statsmodels.tsa.stattools.pacf_burg.html)
- [statsmodels 0.15.1 `pacf_burg` source](https://www.statsmodels.org/devel/_modules/statsmodels/tsa/stattools/_stattools.html)
- Brockwell and Davis (2016), *Introduction to Time Series and Forecasting*.

The independent Fortran implementation is under the package MIT license. Statsmodels is BSD-3-Clause licensed and credited for the algorithm and reference API.

**Recommended next new algorithm:** `statsmodels.tsa.stattools.pacf_ols`, adding the OLS partial-autocorrelation estimator with efficient and common-sample lag regressions, as a distinct estimator rather than further refinements to Burg's recursion.
