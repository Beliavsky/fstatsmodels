# v0.328.0 — Automatic portmanteau and generalized spectral tests

Adds `automatic_portmanteau_test`, `automatic_portmanteau_results`,
`generalized_spectral_test`, and `generalized_spectral_results` to
`statsmodels_long_memory_diagnostics`, with exports through both umbrella
modules `statsmodels` and `statsmodels_tsa`. These are independently
implemented econometric extensions, not translations of existing Python
statsmodels APIs. No new external dependencies are required.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels_tsa, only : automatic_portmanteau_test, automatic_portmanteau_results, &
    generalized_spectral_test, generalized_spectral_results, lmd_success
type(automatic_portmanteau_results) :: aq
type(generalized_spectral_results) :: gs
! Initialize returns(:) before use.
aq = automatic_portmanteau_test(returns, max_lag=20)
gs = generalized_spectral_test(returns, nboot=999, seed=12345, wild='mammen')
! A truncated-lag version reduces computational cost for long series:
gs = generalized_spectral_test(returns, max_lag=20, nboot=199)
! Statistics only, no simulated p-value:
gs = generalized_spectral_test(returns, nboot=0)
```

Check `status==lmd_success` before accessing results. Chronologically
ordered returns or other observed stationary series are expected, not
price levels. See `example/serial_dependence_example.f90`.

## Escanciano–Lobato automatic portmanteau statistic

Let n be the sample size, u the centered data, and m=n-j for lag j.
The routine computes

    gamma(j) = sum(u(j+1:n)*u(1:m))/m
    tau(j) = sum((u(j+1:n)*u(1:m))**2)/m
    z(j) = sqrt(n)*gamma(j)/sqrt(tau(j))
    Q(p) = sum(z(1:p)**2).

The default is `robust=.true.`. For `robust=.false.` use the squared
sample variance (denominator n) in place of tau; this is intended for
an IID null, not general conditional heteroskedasticity. With
`adjusted=.false.` both gamma and robust tau use denominator n instead
of m. These options make finite-sample normalization choices explicit.
With the default `adjusted=.true.`, the n-j normalization follows the
formulation in Du, Escanciano and Zhu (2024).

For `q=2.4` (default) and `d=max_lag`, use penalty per lag c=log(n)
if max(abs(z)) <= sqrt(q*log(n)), or c=2 otherwise. The selected lag
is the first maximizer of Q(p)-c*p over p=1,...,d. The statistic AQ
is Q(selected lag), not the penalized objective. The p-value is the
chi-square(1) survival function erfc(sqrt(AQ/2)), under the appropriate
fixed-maximum-lag asymptotics. The limit need not be accurate for tiny
samples, very large d, or estimated-model residuals for which extra
estimation corrections would be necessary. A robust zero pair-product
variance at any candidate lag returns `lmd_degenerate` rather than
silently setting the standardized autocorrelation to zero.

Arguments: x has 3 to 1,000,000 finite observations; d defaults to
min(10,n-1) and must be in 1:n-1; q must be finite and positive.
The approximate work guard is n*d <= 200 million. Computation is
O(n*d) time and O(n+d) working storage; data are location-shifted
and scaled internally for numerical stability.

Results: `status`, `nobs`, `max_lag`, `lag`, `robust`, `adjusted`,
`aic` (true if the AIC penalty is selected), `q`, `penalty` (per lag),
`max_z`, `statistic`, `pvalue`, `zstat`, `q_path`, `criterion`.

## Escanciano–Velasco generalized spectral statistic

This implements the Gaussian-weighted Cramer–von Mises statistic in
Escanciano and Velasco (2006), equations (14)-(15), and the fixed-design
multiplier bootstrap in section 4. We use the scale-invariant version:
standardize the input u by its population sample standard deviation
and mean; bandwidth b is measured in sample standard deviations
(default 1). The paper's Gaussian weight on unstandardized predictors
can be recovered by choosing b=1/original_sample_sd, when that value
is representable. The statistic is normalized by the original sample
variance through the standardization of the response. The default
bandwidth convention is a deliberate finite-sample choice and does not
claim bitwise parity with R vrtest.

For lag j, m=n-j, r=u(j+1:n)-mean(u(j+1:n)), and the predictor
Gram matrix is K(i,k)=exp(-0.5*((u(i)-u(k))/b)**2), i,k=1,...,m.
Let H=I-11'/m and G=HKH. The lag contribution is

    D(j) = r' G r / (m*(pi*j)**2).

The statistic is sum(D(j)), j=1,...,d. The default d=n-1 uses every
available lag; the last lag has just one observation and contributes
exactly zero. A user-supplied d truncates the statistic and changes the
alternative against which it has power. This test addresses pairwise
conditional-mean predictability (including nonlinear alternatives);
it does not test full serial independence, arbitrary joint-lag
nonlinear interactions, or conditional variance constancy. Parameters
estimated in other models may require additional adjustments.

The bootstrap fixes the lagged predictor Gram matrices. A common
weight w(t) is used for response time t in every lag. For each draw
replace r(i) with r(i)*w(i+j) in the centered Gram quadratic form,
without re-estimating the lagged predictors or separately standardizing
the bootstrap samples. Centering G is essential for the bootstrap,
even though r sums to zero for the observed statistic. The code builds
the sum of all these weighted Gram operators (in the original time
coordinates) once. Thus each bootstrap evaluation costs O(n**2), not
O(d*n**2). The setup costs O(d*n**2), with smaller leading principal
submatrices at high lags, and two O(n**2) matrices are stored. The
implementation uses K-1 and an expm1-style Taylor series for nearly
constant kernels, periodic direct row-sum refresh, and compensated
quadratic-form summation. Negative values within roundoff are clamped
to zero; a materially negative or nonfinite statistic is an error.

`nboot` defaults to 199 and accepts 0:100000; `seed` defaults to 12345
and accepts 1:2147483646. Local Park–Miller RNG matches earlier wild
bootstrap routines and does not alter intrinsic random state.
`wild='mammen'` is the default, `'rademacher'` is the other bounded
multiplier law, and `'normal'` is an optional unbounded extension
(not covered by the bounded-support assumption of the original
bootstrap theorem as stated). The one-sided p-value is
(1+count(Dstar>=Dobs))/(nboot+1), including ties within a floating-point
tolerance. `mcse` is the approximate Monte Carlo standard error.
When nboot=0, pvalue and mcse are NaN, and bootstrap_statistics is
unallocated. No distribution-free asymptotic p-value is asserted.
If the observed and all simulated statistics are zero, p=1.

The routine requires 3 to 2500 finite, nonconstant observations;
d must be 1:n-1, bandwidth must be finite and positive. The memory
limit and approximate work guard

    n**2*(2+nboot) + sum_{j=1}^d (n-j)**2 <= 200 million

can impose much smaller effective limits for full-lag tests. This is
an operation-count guard, not a wall-clock guarantee. For long series
reduce d and/or the number of bootstrap draws; FFT or low-rank
approximations are not implemented. Very extreme bandwidths may
produce underflow or effectively zero kernel variation. The optional
normal multiplier draws and the bandwidth scaling choice are
implementation extensions, rather than exact software translations.

Results: `status`, `nobs`, `max_lag`, `nboot`, `seed`, `wild`,
`bandwidth`, `statistic`, `pvalue`, `mcse`, `lag_contributions`,
`bootstrap_statistics`.

Shared status constants: `lmd_success=0`, `lmd_invalid=1`,
`lmd_degenerate=2`, `lmd_numerical=3`, `lmd_budget=4`.

## Validation

Run `python tools/generate_serial_dependence_reference.py` to regenerate
the fixtures with NumPy/SciPy. The independent reference calculates
separate dense centered Gram matrices and per-lag bootstrap quadratic
forms, rather than the aggregated Fortran operator. Run

    python tools/verify_serial_dependence_gfortran.py --all --regressions --jobs 4

with GNU Fortran. Tested with GNU Fortran 14.2: 246 library units and
681 test/example sources compiled (byte-identical unchanged units reused
from the previous checked build); 81 automatic portmanteau and 64 spectral
reference datasets, 6,232 numerical/validation checks, maximum scaled
discrepancy 1.7764e-14; all nine previous regression suites passed. The
new suite also passed in a fresh optimized build with -O3 -march=native.
FPM was unavailable. The reduced archive retains the fixtures needed for
all ten runtime suites; it is not the complete historical fixture set.

## References

- Escanciano, J. C. and Lobato, I. N. (2009). An automatic Portmanteau
  test for serial correlation. Journal of Econometrics 151, 140–149.
  https://doi.org/10.1016/j.jeconom.2009.03.001
- Escanciano, J. C. and Velasco, C. (2006). Generalized spectral tests
  for the martingale difference hypothesis. Journal of Econometrics
  134, 151–185. https://doi.org/10.1016/j.jeconom.2005.06.019
- Du, Z., Escanciano, J. C. and Zhu, G. (2024). Automatic portmanteau
  tests with applications to market risk management. Stata Journal.
  https://ageconsearch.umn.edu/record/340231/files/Zhu.pdf

## Recommended next development

Implement Hong's kernel-based generalized spectral tests for nonlinear
serial dependence, or (a distinct algorithm) Dominguez–Lobato integrated
conditional-mean tests with Cramer–von Mises and Kolmogorov–Smirnov
statistics and a fixed-design wild bootstrap.
