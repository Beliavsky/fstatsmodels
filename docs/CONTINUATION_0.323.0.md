# v0.323.0 — Fractional integration and ARFIMA

This release builds on the existing `lpol_fiar` and `lpol_fima` translations
from statsmodels and adds independent ARFIMA simulation, conditional forecasting
and long-memory estimators. The GPH and Whittle estimators are independent
extensions rather than direct translations of upstream statsmodels estimators.
The new APIs are exported by both `statsmodels` and `statsmodels_tsa`.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : fractional_difference, arfima_simulate, &
    arfima_forecast, gph_fit, local_whittle_fit, arfima_whittle_fit, &
    arfima_filter_results, arfima_forecast_results, long_memory_results
! Given a finite vector x and a vector of innovations e:
type(arfima_filter_results) :: y
type(arfima_forecast_results) :: pred
type(long_memory_results) :: fit
y=fractional_difference(x,0.3_dp)
y=arfima_simulate(e,0.3_dp,ar=[1.0_dp,-0.2_dp],ma=[1.0_dp,0.1_dp])
fit=gph_fit(x,m=50)
fit=local_whittle_fit(x,m=50)
fit=arfima_whittle_fit(x,ar=[1.0_dp,-0.2_dp],ma=[1.0_dp,0.1_dp])
if (fit%status==0) pred=arfima_forecast(x,fit%d,10, &
     ar=[1.0_dp,-0.2_dp],ma=[1.0_dp,0.1_dp],sigma2=fit%sigma2)
```

The code excerpt assumes the data vectors are already declared and initialized.
See `example/arfima_example.f90` for a complete runnable program.

## Filtering, simulation and forecasting

`fractional_filter(x,d,method,max_lag)` and `fractional_difference` apply
(1-L)^d; `fractional_integrate` applies (1-L)^(-d). The first output corresponds
to the first observation with zero presample observations. `max_lag` optionally
truncates the polynomial at the specified lag (including lag zero); default is
all lags needed for the finite record. Coefficients come from `lpol_fiar`.
Integer differencing terminates automatically when the remaining coefficients
are zero. The methods are `auto` (default), `direct` and `fft`. The automatic
selector uses direct compensated convolution for a small work product and
zero-padded FFT linear convolution otherwise. Explicit direct work is limited
to 100 million coefficient/observation pairs. Vectors are limited to one
million observations, consistent with the lag-polynomial utility. FFTs are
scaled before multiplication to reduce unnecessary overflow; very wide mixed
dynamic ranges and strongly cancelling filters can still lose relative accuracy.

`arfima_simulate(innovations,d,ar,ma,method)` applies
MA(L)/[AR(L)(1-L)^d], and `arfima_filter` applies the inverse. Coefficients are
lag polynomials in statsmodels ordering: AR=[1,-phi_1,...] and
MA=[1,theta_1,...]. Finite, nonzero leading coefficients need not equal one;
the default AR and MA polynomials are both [1]. Filtering and simulation are
formal finite-record operations and do not require stationarity/invertibility.
Innovations must be supplied by the caller; the example generates standard
normal draws with Box–Muller and discards a burn-in period. Long memory implies
that finite burn-in is only an approximation to a stationary presample.
`arfima_impulse_response(d,n,ar,ma,method)` filters a unit impulse.

`arfima_forecast(x,d,steps,ar,ma,sigma2,method)` recovers past innovations
under zero presample conditions, appends zero future shocks and simulates the
resulting conditional mean. It returns `forecast`, `innovations`, `impulse`,
`variance` and `covariance`. If psi are the impulse coefficients, its horizon
covariance is sigma2 * sum_{k=1}^{min(i,j)} psi(i-k) psi(j-k). The implementation
computes this in O(steps^2) time using the previous diagonal entry. Forecasts
exclude parameter and presample uncertainty and assume known zero mean;
subtract a known/estimated mean beforehand and restore it afterward. Forecast
horizons are limited to 512, and n+steps <= 1000000. There is no unconditional
stationary Gaussian simulation or exact finite-sample prediction via Toeplitz
conditioning in this release.

## Covariances and spectra

`arfima_acovf(d,nlags,sigma2,status)` returns lags zero through nlags,
for stationary ARFIMA(0,d,0), with -0.5 < d < 0.5. The gamma ratio for lag
zero is exp(log_gamma(1-2d)-2 log_gamma(1-d)) times sigma2. The ratio of
successive covariances is (k-1+d)/(k-d). `arfima_acf` uses unit innovation
variance and divides by lag-zero covariance. The recurrence handles
negative d and white noise without alternating gamma signs or poles.

`arfima_spectrum(d,frequencies,ar,ma,sigma2,status)` returns the density per
radian, sigma2/(2*pi) * |MA(exp(-iw))/AR(exp(-iw))|^2 *
|2 sin(w/2)|^(-2d). Frequencies must be in [-pi,pi]. The spectrum and parametric
Whittle fit require stationary AR and invertible MA polynomials, verified
with a Schur step-down recursion. At frequency zero the spectrum has the
correct zero for negative d and positive infinity for positive d and positive
innovation variance. Variance defaults to one.

## Estimation

`fractional_periodogram` evaluates the exact positive Fourier frequencies
2*pi*j/n, j=1,...,floor((n-1)/2), excluding DC and Nyquist. The normalization
is |DFT|^2/n (without 2*pi) so the innovation variance is the scale in the
parametric model. Inputs are rescaled and demeaned, with log powers retained.
For non-power-of-two records Bluestein convolution computes the original
Fourier grid with a power-of-two FFT, not a zero-padded substitute grid.

`gph_fit(x,m)` regresses log periodogram ordinates on a constant and
-2 log(2 sin(w/2)). It returns unconstrained d, intercept, residual sum of
squares (`objective`), OLS standard error and the conventional asymptotic
standard error pi/sqrt(6*sum(centered_regressor^2)). At least three usable
frequencies are required. Exact zero ordinates make log-regression undefined;
these are rejected. Small computed ordinates are subject to FFT roundoff.

`local_whittle_fit(x,m,bounds)` uses the low-frequency spectral approximation
G*w^(-2d). Default m is floor(sqrt(n)), clipped to the available frequencies,
for both local Whittle and GPH. Select m appropriately for the data: larger m
may reduce variance but increase bias from short-memory contamination. The
local Whittle `sigma2` field is the fitted low-frequency scale G in the
periodogram normalization, not generally the innovation variance. Its
conventional asymptotic standard error is 1/(2 sqrt(m)) for an interior
estimate. `arfima_whittle_fit(x,ar,ma,m,bounds)` estimates d and innovation
variance conditional on the supplied short-memory polynomials, using all
positive non-Nyquist frequencies by default. It is not a joint ARMA/d
estimator. For both Whittle methods, bounds default to [-0.49,0.49] and must
lie strictly inside (-0.5,0.5).

Let z be the log spectral shape regressor, and offset the known log ARMA
spectral shape (zero for local Whittle). For fixed d, profile out the scale:

    log_scale = log(mean(exp(log_periodogram-offset-d*z)))
    objective = log_scale + mean(offset+d*z)

The average profiled objective is minimized. Its score is mean(z) minus the
normalized weighted mean of z; curvature is the weighted variance of z.
The score is monotone, so bisection finds the interior minimum, or selects
the relevant bound. Evaluation uses log-sum-exp. The reported `stderr` is the
profile observed-information approximation (1/sqrt(m*curvature)); at a bound
it is left at -1 rather than reporting ordinary Wald inference. The
`log_sigma2` field retains the fitted scale even when exponentiation
underflows or overflows. No missing-value treatment, tapering, robust standard
errors, automatic bandwidth choice beyond the default or finite-sample bias
correction is implemented.

## Diagnostics and verification

Structured results use status 0 for success, 1 for invalid input, 3 for
numerical failure and 4 for computational budget exhaustion. Filter results
include `nfft` (zero for direct computation); periodogram results include
`nobs` and the FFT work length; estimator results include `nobs`, `m`, `score`,
`curvature`, `iterations`, `converged` and `at_boundary` as appropriate.
Array functions return empty arrays on invalid parameters. Finite inputs are
required; no NaN omission is implemented. The Fortran code has no new external
runtime dependencies.

Run the new example/test with FPM, or use GNU Fortran:

```
python tools/verify_arfima_gfortran.py --all --jobs 4
```

The reference fixture is included in this reduced-size archive. Regenerate it
with `python tools/generate_arfima_reference.py` (NumPy, SciPy, mpmath and
statsmodels). The `--regressions` flag also requires older fixtures that are
omitted from the reduced-size archive; restore them from the earlier full
archives or regenerate them with the corresponding generators.

Verification on GNU Fortran 14.2 used runtime checks and explicit-interface
checking. Independent references use high-precision generalized binomial
coefficients, gamma ratios, SciPy direct filtering and frequency responses,
NumPy FFTs, least squares and SciPy root finding. The suite comprises 112
filter/simulation/forecast cases, 32 covariance/spectrum cases, 96 estimation
datasets (288 estimator comparisons), 960 upstream coefficient comparisons
in the generator, and 154,545 numerical and decision checks in the Fortran
suite. 68 of the Whittle fits attain a parameter bound. Maximum discrepancies
were approximately 3.35e-11 (vector-scaled filtering/forecasting), 2.47e-14
(relative covariance/spectrum) and 3.76e-13 (scaled estimation). A 100003-point
FFT reconstruction, arbitrary-length periodogram and direct budget check pass.

## Suggested next development

Implement long-memory/structural-change diagnostics, for example rescaled
range analysis and Lo's modified R/S test, detrended fluctuation analysis, and
variance-ratio diagnostics with heteroskedasticity-robust inference. These add
new testing algorithms rather than refining existing estimators. Joint
ARMA/fractional Whittle estimation can be developed separately later.

### Integrated build results

All 244 library source units and 671 test/example sources compiled or were
reused after source equality checks. Seven earlier runtime regression suites
passed: FFT filtertools, ARMA process, ARMA simulation, lag polynomials,
ARMA FFT, VARMA filtering and VAR. Four omitted fixtures were temporarily
restored from v0.302.0 to run these suites; they remain omitted from the
reduced-size archive. The new suite also passed with GNU Fortran
`-O3 -march=native`, with maximum vector-scaled filtering error 4.01e-11,
relative covariance/spectrum error 4.43e-14 and scaled fitting error 3.75e-13.
FPM was unavailable. The linker emitted a pre-existing executable-stack
warning from some older procedure-callback routines.
