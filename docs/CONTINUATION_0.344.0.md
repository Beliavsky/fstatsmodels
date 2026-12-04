# Continuation 0.344.0 — Generalized spectral serial independence tests

This independent statistical extension is inspired by Yongmiao Hong (1999),
*Hypothesis Testing in Time Series via the Empirical Characteristic Function:
A Generalized Spectral Density Approach*, JASA 94(448), 1201–1220,
doi:10.1080/01621459.1999.10473874. It uses a Gaussian-integrated,
finite-lag statistic and permutation calibration, not Hong's original
asymptotic normal statistic. It is not a direct translation of a statsmodels API.

## Statistic

Let x have n observations (rows) and p variables (columns). Standardize each
nonconstant column by its sample mean and population-denominator sample standard
deviation, using scaled subtraction to avoid numerical overflow. Constant
columns become zero. For lag j, put m=n-j. Let A and C denote the Gaussian
kernel matrices of the first m and final m standardized rows, respectively:

    K_ab = exp(-||u_a-u_b||^2/(2*h^2)), h=bandwidth.
    H = I - 11'/m.
    T_j = sum_ab ((H A H)_ab * (H C H)_ab)/(m*(pi*j)^2).
    T = sum_j T_j.

The numerator divided by m^2 is the integrated squared difference between
the empirical joint characteristic function and the product of marginal
characteristic functions, with independent Gaussian frequency integration.
It is also a biased empirical Gaussian-kernel HSIC statistic. It can capture
nonlinear pairwise dependence, including dependence in conditional variance
or other distributional characteristics even when autocorrelation is zero.
It cannot detect every alternative involving exclusively higher-order joint
lag dependence. It tests selected pairwise lags, not all possible departures
from serial independence. A lag with only one pair has zero contribution.

## Inference

Under the IID null, complete observation rows are exchangeable. Each draw
permutes the entire sequence by Fisher–Yates shuffling with a local seeded
pseudorandom generator and bounded-integer rejection. All lag statistics
in the draw use the same row permutation; independently shuffling overlapping
lagged pairs would not preserve the correct joint null distribution. Whole-row
permutation preserves contemporaneous multivariate dependence. The observed
sequence is included in the reference distribution. P-values use
(1+number of draws >= observed)/(B+1) with a 256-epsilon relative tie allowance.
The Monte Carlo standard error is sqrt(p*(1-p)/(B+1)). Lag-specific p-values
are not adjusted for multiple testing. This tests an exchangeable IID null;
nonstationary independent observations, fitted residuals requiring parameter
correction, or dependent null models need different inference. Preselect lags,
bandwidth, method and frequencies; no search-adjusted inference is included.

## Algorithms and limits

* `exact`: cache one n-by-n symmetric Gaussian kernel matrix for the full series
  and center the two submatrices for each lag and permutation. Computing K-1
  and using compensated summation reduces cancellation for broad kernels.
  Time O(n^2*p + (B+1)*L*n^2), memory O(n^2 + n*(p+B+1)) for L selected lags.
* `projection`: sample F independent pairs of standard normal p-dimensional
  frequencies; use centered cosine and sine features of the two marginal
  samples, sum the squares of the four feature cross-products and average over F.
  Cosine features use cos(z)-1=-2*sin(z/2)^2. Frequency pairs are fixed across
  permutations and lags and streamed, avoiding storage of all n*F features.
  Time O(F*n*(p+(B+1)*L)), memory O(n*(p+B+1)+p*F). This is a finite-frequency
  approximation; its accuracy and power are not guaranteed for every sample.
  Frequencies must be independent of the order tested for permutation validity.
  Constant or zero frequencies may be uninformative.

Exact statistics are invariant to column shifts and nonzero changes of units
(up to rounding). Finite random-frequency approximations need not be exactly
invariant to sign changes unless frequencies transform correspondingly.
For high-dimensional data, consider a prespecified bandwidth proportional to
sqrt(p) to avoid nearly diagonal kernels.

## Public API

```fortran
use statsmodels, only: spectral_independence_test, spectral_independence_results, lmd_success

type(spectral_independence_results) :: fit
fit = spectral_independence_test(y, max_lag=5, nperm=199, seed=12345, &
    method='projection', nfreq=64, projection_seed=54321)
if (fit%status == lmd_success) print *, fit%statistic, fit%pvalue
```

Signature: `spectral_independence_test(x,max_lag,bandwidth,nperm,seed,method,
nfreq,projection_seed,frequencies)`. All arguments except x(:,:) are optional.
Defaults: max_lag=min(10,n-1), bandwidth=1, nperm=199, seed=12345,
method='exact', nfreq=64 (projection only), projection_seed=54321.
Optional `frequencies(p,2,F)` specifies both frequencies per pair before
bandwidth division. If nfreq is supplied as well, it must match F. Exact mode
rejects frequency arguments. Seeds must lie between 1 and 2147483646 inclusive.
The results contain `status`, `nobs`, `nvar`, `nactive`, `max_lag`, `nperm`,
`seed`, `method`, `bandwidth`, `nfreq`, `projection_seed`, `statistic`,
`pvalue`, `mcse`, `lag_contributions`, `lag_pvalue`, `permutation_statistics`,
and projection `frequencies`. For nperm=0, inference outputs are NaN and the
permutation statistics array is empty. All-constant data are degenerate.
Do not use other outputs on a non-success status.

Limits: 3 <= n <= 1000000, 1 <= p <= 512, B <= 100000, F <= 100000;
eight-million-element caps for n*p, n*(B+1), n*n (exact) and 2*p*F (projection).
A 300-million approximate work-unit cap is checked before calculation.
Projection frequencies larger than 1e100 or phases greater than 1e12 radians
are rejected as numerical errors. The routines are exported by
`statsmodels_long_memory_diagnostics`, `statsmodels` and `statsmodels_tsa`.
Existing APIs and dependencies are unchanged.

## Verification

`tools/generate_spectral_independence_reference.py` generates independent
NumPy dense-matrix and Fourier-feature references: 100 datasets, 1,039
permutation draws, tied and extreme-scale inputs, redundant columns,
and supplied/generated frequencies. `test/test_spectral_independence.f90`
also checks invariance, replay, invalid inputs, a 100,000-by-2 projection
sample with no resampling, a 500-by-64 projection permutation test, and a
40,000-frequency approximation with relative error 0.279% on one example.
GNU Fortran 14.2 checked and optimized builds passed 13,247 checks with
maximum scaled discrepancy 1.6653e-16. The integrated build compiled all
247 library and 713 test/example source units (reusing unchanged objects),
and 26 prior runtime suites passed. The integrated example gives lag-one
autocorrelation 0.004 and exact and projection p-values of 0.005. FPM was
unavailable. Existing unrelated executable-stack warnings remain.

Run `python tools/verify_spectral_independence_gfortran.py --all --regressions --jobs 4`.
Reference regeneration requires NumPy and dependencies of the imported
reference helpers.

## Suggested next development

Distance covariance and distance correlation serial independence tests
with automatic lag weighting, following the distance-based time-series
methodology (or joint-lag tests to detect higher-order interactions).
