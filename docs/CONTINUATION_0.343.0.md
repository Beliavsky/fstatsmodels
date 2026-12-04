# Continuation 0.343.0 — Multivariate generalized spectral tests

This independent extension generalizes the existing scalar Gaussian-weighted
`generalized_spectral_test` (v0.328.0), inspired by Escanciano and Velasco
(2006), *Generalized spectral tests for the martingale difference hypothesis*,
Journal of Econometrics 134(1), 151–185, doi:10.1016/j.jeconom.2005.06.019.
It is not a literal translation of a Python statsmodels API, nor a claim that
the new finite-frequency multivariate variant is derived in that paper.

## Statistic and inference

For an n-by-p series, standardize each nonconstant column to population
sample variance one and sample mean zero; constant columns are set to zero.
Use a location-preserving, scaled subtraction to handle large common
locations and very small or very large physical units. For lag j, let
m=n-j, U be the first m standardized observations (conditioning rows),
and R be the last m observations, centered again over these m rows.
Set H=I-11'/m and K_ab=exp(-||U_a-U_b||^2/(2*h^2)), with h=bandwidth.
Then the statistic is

    T = sum_j trace(R' H K H R)/(m*(pi*j)^2).

The trace sums componentwise conditional-mean dependence; all columns
jointly enter the Gaussian kernel at each individual lag. This reduces
to the previous univariate spectral statistic for one nonconstant column,
identical lag limits and bandwidth. The last lag with m=1 contributes zero.
The exact statistic is invariant to shifts and independent nonzero changes
of scale/sign of columns (apart from rounding); this is not full affine
invariance under general nonsingular mixtures of columns.

Under the constant-conditional-mean null, use the same scalar multiplier
at time t across all response dimensions and all lags. For each bootstrap
replicate, replace R by diag(w_{j+1:n})R; the original conditioning data,
standardization and kernel are held fixed. Centering the kernel is equivalent
to re-centering the multiplier residuals. Use Rademacher, Mammen or normal
weights. P-values are (1+# bootstrap statistics at least observed)/(B+1),
with a relative numerical tie allowance of 256 machine epsilons. The
reported Monte Carlo standard error is sqrt(p*(1-p)/(B+1)). As in the
scalar procedure, this is approximate inference requiring the appropriate
martingale null, moment and time-series regularity assumptions; arbitrary
fitted model residuals require refitting or another parameter correction.

## Algorithms

- `method='exact'` (default): streaming Gaussian kernel calculation. For
  each lag, first compute kernel row means, then evaluate the centered
  quadratic form for every draw, using symmetry. Compute K-1 rather than K
  to avoid cancellation for broad kernels. No n-by-n matrix is allocated.
  With L lags, B draws and p response columns, worst-case work is
  O(L*n^2*(p+B+1)); memory O(n*(p+B+1)) for fixed dimensions. This trades
  computation for memory relative to the scalar routine's cached matrix.
- `method='projection'`: Monte Carlo Gaussian characteristic-function
  integration. Draw F p-dimensional standard-normal frequencies omega;
  use cos(omega'U/h) and sin(omega'U/h). Center each feature on the m-row
  prefix, then sum the squared cross-products with multiplier residuals,
  averaged across F frequencies. The expected feature Gram matrix over
  independent Gaussian frequencies is the exact Gaussian kernel. The real
  feature uses cos(z)-1=-2*sin(z/2)^2 for stability. Frequencies are shared
  across all draws and lags and streamed one at a time. Worst-case work
  O(F*n*p*(L*(B+1)+1)); memory O(n*(p+B+1)+p*F). The approximation is
  random and fixed-F tests can miss alternatives; more frequencies improve
  integration accuracy but cannot guarantee a particular error or power.
  Finite-F realizations are not necessarily invariant to sign changes or
  rotations unless the supplied frequencies transform correspondingly.

For high-dimensional data, a larger kernel bandwidth (e.g. sqrt(p_active))
may avoid nearly diagonal kernels; select bandwidth in advance rather than
searching for significance. No automatic bandwidth selection or simultaneous
bandwidth inference is included. Pairwise lags do not detect all joint-lag
interactions; these are not tests of full serial independence or volatility.

## Public API

```fortran
use statsmodels, only: multivariate_spectral_test, multivariate_spectral_results, lmd_success

type(multivariate_spectral_results) :: fit
fit = multivariate_spectral_test(y, max_lag=5, bandwidth=2.0_dp, &
    nboot=199, seed=12345, method='projection', nfreq=64, projection_seed=54321)
if (fit%status == lmd_success) print *, fit%statistic, fit%pvalue
```

Signature: `multivariate_spectral_test(x,max_lag,bandwidth,nboot,seed,wild,
method,nfreq,projection_seed,frequencies)`. All parameters except `x(:,:)`
are optional. `max_lag` defaults to min(10,n-1); `bandwidth` to 1; `nboot`
to 199; `seed` to 12345; `wild` to 'mammen'; `method` to 'exact'. Valid
wild distributions are 'rademacher', 'mammen', 'normal'. For projection,
`nfreq` defaults to 64, `projection_seed` to 54321. The optional finite
matrix `frequencies(p,F)` supplies frequencies before bandwidth division;
if `nfreq` is also provided it must equal F. Exact mode rejects `nfreq` and
`frequencies`. For confirmatory tests, specify any user frequencies before
examining the data; all-zero or otherwise uninformative frequencies yield
no useful test. The two seeds control separate local pseudorandom states;
Fortran's intrinsic global random state is not modified.

Results: `status`, `nobs`, `nvar`, `nactive`, `max_lag`, `nboot`, `seed`,
`wild`, `method`, `bandwidth`, `nfreq`, `projection_seed`, `statistic`,
`pvalue`, `mcse`, `lag_contributions(:)`, `bootstrap_statistics(:)` and,
in projection mode, `frequencies(:,:)` (the unscaled frequencies). For
`nboot=0`, p-value and MCSE are NaNs and bootstrap array is empty. On a
non-success status, do not use other outputs. Input bounds: 3 <= n <=
1,000,000, 1 <= p <= 512, B <= 100,000, F <= 100,000; limits of eight
million elements apply separately to n*p, n*(B+1) and p*F. An approximate
300 million work-unit bound is checked before computation. Budget excess
is `lmd_budget` (invalid frequency dimensions/counts are `lmd_invalid`).
Projection phases above 1e12 radians or frequency magnitudes above 1e100
are rejected as `lmd_numerical`; exact mode is available for tiny bandwidths.
Nonfinite data/arguments are invalid; all-constant data are degenerate.
The routine is exported by `statsmodels_long_memory_diagnostics`,
`statsmodels` and `statsmodels_tsa`; existing APIs are unchanged.

## Verification

`tools/generate_multivariate_spectral_reference.py` independently builds
NumPy dense Gaussian Gram matrices and sine/cosine features. The fixture
contains 120 datasets (60 exact, 60 projection), all three multiplier
laws, supplied/generated frequencies, 1,650 bootstrap draws, p>n,
constant/redundant columns, ties, very broad kernels and extreme scales.
`test/test_multivariate_spectral.f90` also checks scalar equivalence,
frequency replay, invalid arguments, a 100,000-by-2 projection case and a
500-by-64 projection bootstrap. A fixed 20,000-frequency approximation
has 0.319% relative error against the exact statistic in the test example.

GNU Fortran 14.2: checked and optimized (`-O3 -march=native`) new suites
passed 7,189 checks; maximum scaled discrepancy 4.44e-15. The complete
library (247 units) and 711 test/example sources compiled, the integrated
example passed through both umbrella modules, and 25 earlier runtime
regression suites passed. FPM is unavailable in the verification environment.
Existing unrelated executable-stack linker warnings remain.

Run `python tools/verify_multivariate_spectral_gfortran.py --all --regressions --jobs 4`
from the project directory. Reference regeneration requires NumPy and SciPy.

## Suggested next development

Generalized spectral tests of full serial independence, including nonlinear
variance dependence, rather than conditional-mean dependence alone.
