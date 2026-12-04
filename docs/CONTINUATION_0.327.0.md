# v0.327.0 — Wright and automatic variance-ratio tests

Adds `wright_variance_ratio_test`, `wright_vr_results`,
`automatic_variance_ratio_test`, `automatic_vr_results`, and
`quadratic_spectral_kernel` to `statsmodels_long_memory_diagnostics`. The
new names are also exported by `statsmodels` and `statsmodels_tsa`.
These are independent econometric extensions of statsmodels-inspired
random-walk diagnostics, not literal translations of Python statsmodels
APIs. The implementation uses the existing bundled normal quantile and
radix-2 FFT routines; no new external dependencies are required.

## Usage

```fortran
use statsmodels_tsa, only : wright_variance_ratio_test, wright_vr_results, &
    automatic_variance_ratio_test, automatic_vr_results, lmd_success
! Declare and initialize returns(:) as real(real64).
type(wright_vr_results) :: wr
type(automatic_vr_results) :: avr
wr = wright_variance_ratio_test(returns, [2,4,8,16])
wr = wright_variance_ratio_test(returns, [2,4,8,16], method='r2', nsim=1999, seed=12345)
wr = wright_variance_ratio_test(returns, [2,4], method='s1', location=0.0_dp)
! For a small sample only:
wr = wright_variance_ratio_test(returns, [2,3], method='r1', exact=.true.)
avr = automatic_variance_ratio_test(returns)
avr = automatic_variance_ratio_test(returns, nboot=999, seed=12345, wild='normal')
avr = automatic_variance_ratio_test(returns, bandwidth=4.5_dp)
```

Use chronological increments/returns, not price levels. Check
`status==lmd_success` before accessing result arrays. A complete runnable
program is in `example/extended_variance_ratio_example.f90`.

## Wright statistics and reference laws

Let n be the sample size and a(t) the score at observation t. The Wright
statistic at horizon q uses the *uncorrected* overlapping-window ratio

    VR(q) = sum_{t=q}^n (a(t)+...+a(t-q+1))**2 / (q * sum(a**2))
    phi(q) = 2*(2*q-1)*(q-1)/(3*q*n)
    Z(q) = (VR(q)-1)/sqrt(phi(q)).

This is deliberately different from the finite-sample corrected
Lo–MacKinlay ratio used by the earlier `variance_ratio_test`. The four
lower-case method strings define the scores and their null inference:

- `'r1'` (default): midranks minus (n+1)/2. The common standardizing
  factor cancels from the ratio. Under exchangeability the reference
  is a uniform permutation of the observed rank scores.
- `'r2'`: normal scores Phi^{-1}(midrank/(n+1)). Do not re-center
  the normal scores in the presence of ties. The reference is a uniform
  permutation of the observed normal scores. Rank methods handle ties
  by conditioning on their observed multiset, not by breaking ties
  randomly. `nties` for R1/R2 counts repeated observations beyond the
  first member of each tie group (n minus the number of distinct values).
- `'s1'`: +1 when x(t) is strictly greater than a fixed location and -1
  otherwise. `location` defaults to zero and can be specified only for
  this method. Any observation equal to the null location returns
  `lmd_invalid`: atoms there would invalidate the fair-sign null used
  here. The reference is independent equiprobable signs, not a
  permutation of the observed sign count. This tests the fair-sign
  assumption implied by a continuous conditional median at the specified
  location; it is not an exact test for arbitrary mean-zero asymmetric
  martingale differences. A series of all positive (or all negative)
  signs is testable.
- `'s2'`: +1 for observations above the estimated sample mean, -1
  otherwise. This uses scaled/centered data for numerical stability;
  equality is assigned to -1. `nties` counts scores exactly at the
  estimated location in floating-point arithmetic. The reported
  `location` is the scaled-arithmetic sample mean. For this method we
  use **conditional permutation of the observed signs** under an
  exchangeable-return null. This is an implementation choice for
  estimated-mean signs, not the unconditional Wright S2 reference law
  for dependent heteroskedastic returns. Near-equalities at the
  estimated mean can be affected by roundoff.

There must be 3 to 1,000,000 finite observations and 1 to 256 distinct
integer horizons in 2:n-1. All-equal rank or estimated-mean data return
`lmd_degenerate`. The sorting/scoring cost is O(n log n), and each
replicate computes all overlapping ratios using compensated prefix sums
in O(n*k) time, with k the number of horizons.

For k horizons the joint statistic is M = max(abs(Z)). Each replicate
uses the same randomized score series for every horizon. Individual
p-values compare abs(Z) at the same horizon, adjusted p-values compare
its observed abs(Z) to the replicate's M, and the joint p-value compares
M to the replicate's M. Ties are included using a tolerance of
128*epsilon*max(1,abs(observed)). `worst_lag` is the first maximizing
horizon, with original input order preserved. No normal approximation
is reported for Wright statistics.

- `nsim` defaults to 999 and accepts 0:100000. With `nsim=0` and
  `exact=.false.`, only statistics are computed; p-values and MCSE are
  NaN and `null_max` is unallocated.
- With `exact=.true.` the routine overrides `nsim` with the enumeration
  size: n! for rank or estimated-mean signs (n<=9), or 2**n for fixed
  location signs (n<=20). Duplicate score arrangements are counted
  with their permutation multiplicity. The work guard can impose a
  smaller effective maximum. Enumeration p-values are exceedances / total,
  including the observed arrangement; MCSE is zero.
- Otherwise simulations use local Park–Miller state (seed 1:2147483646,
  default 12345) and Fisher–Yates shuffling with rejection-based discrete
  indices for permutations. Independent fair signs use the same local
  RNG. Monte Carlo p-values use (1+exceedances)/(nsim+1). The approximate
  MCSE is sqrt(p*(1-p)/(nsim+1)); it is not a confidence interval.

The work guard is n*(k+5)*(nsim+1) plus 64*n for R2 normal scores, at
most 200 million. It is an approximate operation-count guard, not a
wall-clock guarantee. Exact inference refers to the enumerated reference
law under its stated null assumptions, up to floating-point tie handling.
The Monte Carlo tests do not claim exact size in dependent series.

`wright_vr_results` fields: `status`, `nobs`, `method`, `location`,
`nties`, `exact`, `nsim`, `seed`, `lags`, `ratio`, `zstat`, `statistic`,
`worst_lag`, `pvalue`, `pvalues`, `adjusted_pvalues`, `mcse`, `null_max`.

## Automatic variance-ratio test

The Choi statistic estimates a normalized long-run variance with the
quadratic-spectral kernel (QS). Define u as demeaned, scaled returns,
and S = sum(u**2). The biased autocorrelation at lag j is

    rho(j) = sum(u(j+1:n)*u(1:n-j))/S
    K(x) = 3*(sin(t)/t-cos(t))/t**2, t=6*pi*x/5
    delta = 2*sum_{j=1}^{n-1} K(j/b)*rho(j)
    VR(b) = 1+delta
    AVR(b) = sqrt(n/b)*delta/sqrt(2).

All n-1 lags are used, without truncation at the bandwidth. The public
`quadratic_spectral_kernel` is elemental and uses a Taylor series at
zero/small arguments. `ratio_minus_one` retains delta directly to avoid
loss from subtracting 1 from a rounded ratio.

Automatic bandwidth uses the scalar AR(1) version of Andrews (1991):

    pilot = sum(u(2:n)*u(1:n-1))/sum(u(1:n-1)**2)
    r = max(-0.999, min(0.999, pilot))
    alpha = 4*r**2/(1-r)**4
    b = max(1, min(n, 1.3221*(alpha*n)**0.2)).

The pilot is OLS with no intercept on demeaned returns. `pilot_ar1`
reports the unclipped coefficient; the pilot clipping and real-valued
bandwidth limits [1,n] are explicit numerical conventions for near-unit
roots and near-zero pilot coefficients. They avoid zero/undefined
bandwidth in small or nearly uncorrelated samples. A supplied `bandwidth`
(in [1,n]) disables the automatic selector. These centering, fitting and
clipping conventions may differ from other software, including R vrtest;
bit-for-bit agreement with `Auto.VR` is not claimed.

The two-sided asymptotic p-value is erfc(abs(AVR)/sqrt(2)), derived under
appropriate IID null asymptotics (n and b large, n/b large). It can be
unreliable in finite samples or under conditional heteroskedasticity.
For the all-lag autocovariances, the default `fft` flag is true for
n>128, otherwise false. The FFT path zero-pads to nextpow2(2*n-1) and
uses an inverse transform of squared Fourier magnitudes. It costs
O(n log n) time and O(n) working storage; the direct path costs O(n**2).
The approximate per-evaluation work guard is 2*nfft*log2(nfft)+5*n for
FFT, or n*(n-1)/2+5*n for direct sums; multiplied by nboot+1 it must
not exceed 200 million. This is not a runtime estimate.

## Kim-style wild bootstrap for AVR

`nboot` defaults to zero and accepts 0:100000. `wild` accepts
`'rademacher'` (default), `'mammen'`, and `'normal'`. Each draw multiplies
demeaned returns by independent mean-zero, variance-one weights, then
re-centers the synthetic series. If bandwidth was selected automatically,
it is **reselected in every draw**; if fixed, it remains fixed. The
bootstrap p-value compares absolute signed statistics and applies the
same tolerance and +1 correction as the Monte Carlo Wright tests.
Local RNG behavior matches the previous Chow–Denning implementation;
it does not affect the application's intrinsic random state. Failed
(constant or nonfinite-statistic) draws are returned as NaN and excluded;
`nvalid`/`nfailed` report counts, and `lmd_degenerate` is returned if all
fail. Inference is conditional on successful draws and may be unreliable
if many fail. No bootstrap p-value is reported when nboot=0. The
approximate bootstrap MCSE is based on the count of valid draws plus one.
This wild bootstrap does not guarantee correct size for arbitrary serial
dependence or heteroskedasticity; it is not a block bootstrap.

`automatic_vr_results` fields: `status`, `nobs`, `automatic`, `fft`,
`bandwidth`, `pilot_ar1`, `ratio`, `ratio_minus_one`, `statistic`, `pvalue`,
`nboot`, `seed`, `wild`, `nvalid`, `nfailed`, `bootstrap_pvalue`,
`bootstrap_mcse`, `bootstrap_statistics`, `bootstrap_bandwidths`.

Status constants are unchanged: `lmd_success=0`, `lmd_invalid=1`,
`lmd_degenerate=2`, `lmd_numerical=3`, `lmd_budget=4`.

## References

- Wright, J. H. (2000). Alternative variance-ratio tests using ranks and
  signs. Journal of Business & Economic Statistics 18(1), 1–9.
  DOI: 10.1080/07350015.2000.10524842.
- Choi, I. (1999). Testing the random walk hypothesis for real exchange
  rates. Journal of Applied Econometrics 14(3), 293–308.
- Andrews, D. W. K. (1991). Heteroskedasticity and autocorrelation
  consistent covariance matrix estimation. Econometrica 59(3), 817–858.
- Kim, J. H. (2009). Automatic variance ratio test under conditional
  heteroskedasticity. Finance Research Letters 6(3), 179–185.
- R vrtest documentation, Auto.VR:
  https://search.r-project.org/CRAN/refmans/vrtest/html/Auto.VR.html

## Verification

The reference generator uses SciPy midranks and normal quantiles, direct
sliding-window sums, Python exhaustive permutations and sign products,
independent local RNG code, long-double centering, direct autocovariance
sums and independently evaluated QS kernel. The 71 Wright datasets and
68 AVR datasets exercise ties, all methods, exact and simulated nulls,
multiple horizons, automatic and fixed bandwidths, extreme scales, large
common offsets, near-unit roots, and all three bootstrap distributions.
The test additionally checks direct versus FFT agreement, permutation
and scale invariance, RNG preservation, invalid data and work guards.

```sh
python tools/generate_extended_variance_ratio_reference.py  # optional, NumPy/SciPy
python tools/verify_extended_variance_ratio_gfortran.py --all --regressions --jobs 5
```

The standalone GNU Fortran 14.2 checked build passed 10,282 checks with
maximum scaled discrepancy 7.4320e-14; the optimized build
`-O3 -march=native` passed the same checks (7.3859e-14). The integrated
checked build compiled all 246 library source units and 679 example/test
files, ran the example, and passed eight earlier runtime suites
(Chow–Denning, multiple breaks, long-memory diagnostics, ARFIMA, stability,
breakvar, block jackknife and Diebold–Mariano). Existing executable-stack
linker warnings from `glm_power_enet.o` and the block-jackknife test
object did not cause failures. FPM is unavailable in the test environment.

## Suggested next development

Implement the automatic portmanteau test of Escanciano and Lobato (2009),
with data-driven lag selection and heteroskedasticity-robust autocorrelation
statistics. Consider nonlinear martingale-difference diagnostics such as
the generalized spectral test of Escanciano and Velasco in a later update.
