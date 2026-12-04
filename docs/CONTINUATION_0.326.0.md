# v0.326.0 — Chow–Denning joint variance-ratio tests

Adds `chow_denning_test`, `chow_denning_results`, and `maximum_modulus_sf`
to `statsmodels_long_memory_diagnostics`, exported also by `statsmodels` and
`statsmodels_tsa`. This is an independent extension of statsmodels-inspired
random-walk diagnostics, not a direct translation of an existing Python
statsmodels API. No additional Fortran dependencies are required.

## Usage

```fortran
use statsmodels_tsa, only : chow_denning_test, chow_denning_results, lmd_success
! Declare and initialize returns(:) as real(real64).
type(chow_denning_results) :: fit
fit = chow_denning_test(returns, [2,4,8,16])
fit = chow_denning_test(returns, [2,4,8,16], nboot=999, seed=12345)
fit = chow_denning_test(returns, [2,4,8,16], nboot=999, wild='normal')
fit = chow_denning_test(returns, [2,4,8,16], robust=.false.)
```

See `example/chow_denning_example.f90` for a complete example. Input is a
series of increments/returns in chronological order, not price levels.
There must be at least 3 and at most 1,000,000 finite observations, with
1 to 256 distinct integer horizons in `2:n-1`. The order of the horizons
is preserved. `robust` defaults to true. `nboot` defaults to zero (no
bootstrap), with a maximum of 100,000. `wild` accepts lower-case
`'rademacher'` (default), `'mammen'`, or `'normal'`. `seed` defaults to 12345
and must be in 1:2147483646. Arguments are validated even if no bootstrap
is requested. Check `status==lmd_success` before accessing results.

## Joint test

The null is that the variance ratio at every specified horizon equals one.
For n observations, let u_t denote the demeaned and rescaled returns and
S = sum(u_t**2). For horizon q, the overlapping q-period sums are w_i,
and the finite-sample corrected variance ratio is

    VR(q) = (n-1)*sum(w_i**2) / [S*q*(n-q+1)*(1-q/n)].

The asymptotic homoskedastic variance is

    V(q) = 2*(2*q-1)*(q-1)/(3*q*n).

For heteroskedasticity-robust inference, the variance estimate is

    V(q) = sum_{j=1}^{q-1} [2*(1-j/q)]**2 *
                        sum_{t=j+1}^n (u_t**2*u_{t-j}**2)/S**2.

Both formulas match the single-horizon `variance_ratio_test` introduced in
v0.324.0. Define Z(q) = (VR(q)-1)/sqrt(V(q)). The Chow–Denning statistic is
M = max_q abs(Z(q)). For k tested horizons, the conservative asymptotic
studentized maximum modulus p-value is

    p = 1 - [1 - erfc(M/sqrt(2))]**k.

This is an asymptotic upper bound, not an exact independent-horizon null
law. The individual raw p-values use the two-sided normal tail;
`adjusted_pvalue` uses the same maximum modulus expression on each |Z(q)|.
The helper `maximum_modulus_sf(z,k)` calculates this tail by repeated
union probabilities using exponentiation by squaring, avoiding the loss
of very small probabilities in subtracting nearly equal numbers. Negative
z returns 1, positive infinity returns 0, and NaN or k<1 returns NaN.

The statistic shares the cumulative return sums and squared-return
cross-products across all requested horizons. For k horizons and maximum
horizon Q, one evaluation costs O(n*(k+Q) + sum(q)) for robust inference
or O(n*k) for the homoskedastic case, with O(n+Q+k) working storage. No
FFT or n-by-n matrix is required. The conservative work estimate is
(n*(k+4)+n*(Q-1)+sum(q-1))*(nboot+1) for robust inference, omitting the
last two terms inside parentheses in the homoskedastic case. It must not
exceed 200 million. The work guard is not a wall-clock time guarantee.

## Wild bootstrap

We remove the estimated constant drift before applying Kim-style wild
weights: each synthetic return is u_t multiplied by an independent draw
with mean zero and variance one. Rademacher draws are -1 or +1 with equal
probability, Mammen draws use (1 +/- sqrt(5))/2 with mean-zero probabilities,
and standard normal draws use Box–Muller. Each synthetic series is again
centered and studentized using the selected variance estimator, and the
maximum over exactly the same horizons is retained. The underlying local
Park–Miller generator uses 48271 and modulus 2147483647 in int64 arithmetic;
it does not change the application's intrinsic random_number state.

With B_valid successful draws, all reported bootstrap p-values are
(1+exceedances)/(B_valid+1). A draw is an exceedance if its statistic is at
least the observed statistic, allowing a tolerance of 64*machine epsilon
*max(1,abs(observed statistic)) for roundoff in discrete ties. Individual
bootstrap p-values compare absolute Z at the same horizon; adjusted ones
compare the draw's maximum absolute Z against that horizon's observed Z.
The joint p-value compares maxima. The Monte Carlo standard error is the
rough binomial plug-in sqrt(p*(1-p)/(B_valid+1)), not a confidence interval
or an exact assessment of the bootstrap approximation error.

Invalid draws (e.g., constant synthetic returns in very small discrete
samples) are marked NaN and excluded; counts of valid and failed draws
are returned. If all draws fail, status is `lmd_degenerate`. Inference
with failures is conditional on nondegenerate draws and should be treated
with caution if failures are appreciable. Normal weights can be useful
when discrete draws frequently degenerate. This is not a block bootstrap
or an exact randomization test; it tests serial uncorrelatedness under
appropriate null conditions. The finite-sample bootstrap is not guaranteed
to have exact nominal size in arbitrary dependent series. No step-down
adjustments, finite-df maximum-modulus distribution, or automatic horizon
selection are implemented.

## Results and status

- `status`, `nobs`, `robust`, `lags`, `worst_lag`, `wild`, `seed`, `nboot`.
- `ratio`, `variance`, `zstat`, `individual_pvalue`, `adjusted_pvalue` are
  arrays in the supplied horizon order. `statistic` is max |Z|; `worst_lag`
  is the first maximizing horizon; `pvalue` is the asymptotic joint p-value.
- `bootstrap_pvalue`, `bootstrap_mcse`, `nvalid`, `nfailed`, `bootstrap_max`
  (one value per attempted draw), `bootstrap_individual_pvalue`, and
  `bootstrap_adjusted_pvalue` report bootstrap inference. With `nboot=0`,
  bootstrap scalar probabilities/MCSE are NaN and bootstrap arrays are
  unallocated. `pvalue` remains asymptotic even when bootstrapping.
- Existing status constants: `lmd_success=0`, `lmd_invalid=1`,
  `lmd_degenerate=2`, `lmd_numerical=3`, `lmd_budget=4`.

## References

- Chow, K. V., and Denning, K. C. (1993), A simple multiple variance ratio
  test, Journal of Econometrics 58, 385–401.
- Kim, J. H. (2006), Wild bootstrapping variance ratio tests, Economics
  Letters 92(1), 38–43. DOI: 10.1016/j.econlet.2006.01.007.
- EViews documentation, Variance Ratio Test:
  https://help.eviews.com/content/advtimeser-Variance_Ratio_Test.html

## Verification

The independent Python reference generator uses direct rolling window sums,
independent centered normalization, explicit lag products, and log1p/expm1
for the maximum modulus tail. It independently reproduces the local RNG to
compare every bootstrap maximum and the individual/joint p-values. The 75
reference datasets cover random, autocorrelated and heteroskedastic series,
all three multiplier distributions, both variance formulas, very small and
very large scales, large offsets, and small samples with failed draws.
The Fortran test additionally checks compatibility with the existing single
VR test, horizon-order invariance, global RNG preservation, extreme tails,
and invalid input/work guards.

```sh
python tools/generate_chow_denning_reference.py  # optional; requires NumPy
python tools/verify_chow_denning_gfortran.py --all --regressions --jobs 5
```

The checked standalone and optimized (-O3 -march=native) GNU Fortran 14.2
builds each passed 7,323 checks with maximum scaled error 6.04e-14.

The integrated checked build (`-std=f2018 -Werror=implicit-interface
-fcheck=all`) reused the previous build cache, rebuilding affected modules
and their dependents. It confirmed compilation of all 246 library units
and 677 example/test sources, ran the new example, and passed seven earlier
runtime suites (multiple breaks, long-memory diagnostics, ARFIMA, stability,
breakvar, block jackknife, and Diebold-Mariano). FPM was unavailable in this
environment; pre-existing executable-stack linker warnings from
`glm_power_enet.o` and one block-jackknife test object persisted without
causing failures. The reduced-size archive preserves the earlier reduced
archive's content and adds the new files. Use the incremental update on a
complete source tree to retain all older bulky test fixtures.

## Suggested next development

Implement Wright's rank-based and sign-based variance-ratio tests, including
permutation or simulated-null inference. These provide distribution-robust
alternatives to the Lo–MacKinlay and Chow–Denning tests, especially with
heavy-tailed financial returns. Alternatively, implement Choi's automatic
variance-ratio test with data-driven bandwidth selection.
