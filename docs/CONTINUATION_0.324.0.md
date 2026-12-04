# v0.324.0 — Long-memory diagnostics and variance-ratio tests

Continues v0.323.0's recommended development, adding independent algorithms
related to statsmodels' time-series and fractional-integration facilities.
These routines are not literal translations of an upstream statsmodels API.
Both `statsmodels` and `statsmodels_tsa` export them. No additional Fortran
runtime dependencies are required.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels_tsa, only : lo_rs_test, rescaled_range, variance_ratio_test, &
    detrended_fluctuation_analysis, rescaled_range_results, variance_ratio_results, dfa_results
! Given a declared and initialized real(dp) vector x:
type(rescaled_range_results) :: r
type(variance_ratio_results) :: v
type(dfa_results) :: d
r = lo_rs_test(x)                       ! automatic AR(1) bandwidth
r = lo_rs_test(x, bandwidth=12)         ! fixed bandwidth
r = rescaled_range(x)                   ! classical, bandwidth zero
v = variance_ratio_test(x, lag=8)       ! x is increments, not levels
v = variance_ratio_test(x, lag=8, robust=.false.)
d = detrended_fluctuation_analysis(x, [8,16,32,64,128], order=2)
```

The DFA example assumes at least 256 observations. Check `status==0` before
using results. A complete executable is `example/long_memory_diagnostics_example.f90`.

## Rescaled range and Lo's modified R/S

Let u be the demeaned series, S_t its cumulative sum including S_0=0, R the
range of S_t, and gamma_j = sum(u_t u_{t-j})/n. The Bartlett long-run variance
estimate is V_q = gamma_0 + 2 sum_{j=1}^q (1-j/(q+1)) gamma_j.
The classical range ratio is R/sqrt(gamma_0); the modified test statistic is
R/sqrt(n*V_q). `rescaled_range(x)` is a shortcut for `lo_rs_test(x,0)`.
`range_ratio` always stores the classical unnormalized ratio; `statistic`
uses the selected bandwidth, and `long_run_variance_ratio` is V_q/gamma_0.
The implementation evaluates n*V_q as the sum of squared zero-padded moving
sums of width q+1 divided by q+1, which avoids the potentially cancelling
weighted sum of autocovariances and costs O(n+q) time with O(n) storage.

`bandwidth` may be supplied in 0..n-1. If omitted, the AR(1) plug-in selects
floor((1.5*n)^(1/3) * (2*abs(rho)/(1-rho**2))^(2/3)), clipped to n-1,
where rho is the sample lag-one autocorrelation with the full-sample sum of
squares denominator. A zero autocorrelation gives bandwidth zero.

`rs_limit_cdf(x)` and `rs_limit_sf(x)` evaluate the asymptotic range of a
standard Brownian bridge. The upper-tail series is
2 sum_{k>=1} (4*k*k*x*x-1) exp(-2*k*k*x*x). A Jacobi-transformed positive
series is used for small x, with logarithmic scaling for extreme tails.
`p_lower`, `p_upper` and `pvalue=min(1,2*min(p_lower,p_upper))` are asymptotic
probabilities, not exact finite-sample tests. In particular, the bandwidth-zero
null requires the usual independent/short-memory normalization assumptions;
using a positive bandwidth corrects for short-range autocorrelation under
Lo's asymptotic assumptions. The automatic bandwidth is a heuristic, and
large bandwidths or small samples may produce poorly calibrated tests.

Reference: Lo, A. W. (1991), Long-term memory in stock market prices,
*Econometrica* 59(5), 1279–1313.

## Variance ratio

`variance_ratio_test(x,lag,robust)` uses the overlapping, finite-sample
corrected Lo–MacKinlay statistic. Pass the observed increments (e.g. log
returns), not the levels of a price series. The unknown drift is estimated
as the increment sample mean. For n increments and horizon k in 2..n-1,

    sigma1^2 = sum(u_t^2)/(n-1)
    sigmak^2 = sum_{t=k}^n (sum_{j=0}^{k-1} u_{t-j})^2 /
               [k*(n-k+1)*(1-k/n)]
    VR = sigmak^2 / sigma1^2

The `variance` field is the asymptotic variance of VR, not the data variance.
By default the heteroskedasticity-robust variance is

    sum_{j=1}^{k-1} [2*(k-j)/k]^2 *
        sum_{t=j+1}^n u_t^2*u_{t-j}^2 / (sum_{t=1}^n u_t^2)^2.

With `robust=.false.` it is 2*(2*k-1)*(k-1)/(3*k*n). The `statistic` is
(VR-1)/sqrt(variance), and `pvalue` is the two-sided standard normal tail.
There is no multiple-horizon adjustment, known-drift or nonoverlapping option.
These asymptotic approximations are most useful when n is large relative to k.
The homoskedastic test is O(n); the robust test is O(n*k) and returns a budget
status if n*(k-1) exceeds 100 million.

Reference: Lo, A. W. and MacKinlay, A. C. (1988), Stock market prices do not
follow random walks: evidence from a simple specification test, *Review of
Financial Studies* 1(1), 41–66.

## Detrended fluctuation analysis

`detrended_fluctuation_analysis(x,scales,order,two_sided)` integrates the
centered input, divides the profile into nonoverlapping segments of each
specified length, and detrends each using an orthogonal polynomial basis.
`order=1` (default) uses linear detrending, and `order=2` uses quadratic
detrending. The default `two_sided=.true.` repeats segmentation from the
opposite end, incorporating observations discarded by forward segmentation;
when n is a multiple of the segment length, the two passes duplicate segments
without changing their pooled fluctuation. This option concerns segmentation,
not a two-sided hypothesis test.

Each fluctuation F(s) is the square root of the mean squared residual over
all included segment observations. Return values include `scales`, `segments`,
`fluctuation`, `log_fluctuation`, and the ordinary least squares slope
`exponent`, intercept and `r_squared` from log(F(s)) on log(s). The exponent
is descriptive; the scales are correlated, and no conventional regression
p-value or confidence interval is reported. For stationary fractional noise,
the usual scaling interpretation is approximately H=d+1/2; for integrated
processes and other nonstationary inputs the interpretation differs. The caller
chooses strictly increasing scales, each at least order+2 and at most floor(n/2),
with at least two scales. Time is O(n*number_of_scales), with a work limit of
100 million observation-scale-pass operations. A perfectly detrended profile
at any requested scale makes its log fluctuation undefined, and returns
`lmd_degenerate` (near-machine-precision fluctuations are also rejected).

Reference: Peng, C.-K. et al. (1994), Mosaic organization of DNA nucleotides,
*Physical Review E* 49(2), 1685–1689.

## Validation and numerical limits

Input vectors must be finite, length 3 to 1,000,000, and nonconstant. Data are
shifted and scaled before centering and summing, with compensated cumulative
sums. DFA reports fluctuations in the units of the input, returning a numerical
status if the result is unrepresentable. The scaled R/S and variance-ratio
statistics are invariant to location and nonzero changes of scale up to
floating-point error. Extremely mixed dynamic ranges and cancellation in
small increments of long cumulative profiles can reduce accuracy. Missing
values are not omitted. Status codes: success 0, invalid 1, degenerate 2,
numerical 3, budget 4. No new dependency on BLAS or LAPACK.

The independent generator uses direct autocovariances, overlapping sums,
NumPy polynomial least squares, SciPy normal tails and high-precision mpmath
Brownian-bridge range probabilities. It covers 96 datasets (192 R/S tests,
192 variance-ratio tests, 96 DFA fits), 118 distribution arguments, and
additional invalid input, affine invariance, long-data and budget checks.
The new test passed 5,368 checks under GNU Fortran 14.2 with bounds and
explicit-interface checking, and also at `-O3 -march=native`. Maximum scaled
statistic/fit discrepancy was 3.64e-13 and maximum relative probability
discrepancy (denominator floored at 1e-300) was 3.26e-12.

```
python tools/generate_long_memory_diagnostics_reference.py
python tools/verify_long_memory_diagnostics_gfortran.py --all --regressions --jobs 5
```

The first command is optional when the reference fixture is present. It needs
NumPy, SciPy and mpmath. The second runs the new tests and example, compiles
all library/test/example sources and optionally runs six prior regression
suites. The reduced-size archive includes the fixture for every suite invoked
by this command, but excludes unrelated bulky older reference fixtures and data
files. Apply the incremental update to the original source tree to retain them.

## Suggested next development

Implement multiple-horizon joint variance-ratio inference (Chow–Denning and
wild-bootstrap tests), or structural-change algorithms such as Bai–Perron
multiple-break dynamic programming with minimum segment lengths and selection
of the number of breaks. The latter adds a distinct estimation algorithm.

### Integrated build results

The integrated GNU Fortran 14.2 verification completed successfully: all 245
library source units and 673 test/example source files compiled; the new
suite and example ran, and six older runtime regression suites passed
(ARFIMA, FFT filtering, ARMA processes, lag polynomials, block jackknife,
and Diebold–Mariano). Compilation used `-std=f2018 -Werror=implicit-interface
-fcheck=all -fbacktrace -O0`. FPM was unavailable in the verification
environment. The linker issued the existing executable-stack warning for
some older callback implementations. The separate optimized run tested the
new diagnostic module and its full reference suite at `-O3 -march=native`.
