# Statsmodels-to-Fortran continuation — v0.132.0

Release date: 2026-11-17. This release extends v0.131.0, preserving the complete portable and original FPM source trees and all earlier algorithms.

## New family: Pesaran–Timmermann directional prediction accuracy test

`src/pesaran_timmermann.f90` implements `statsmodels.stats.diagnostic.pesaran_timmermann`, introduced in Python statsmodels 0.15.0. No Python source code has been copied into the MIT-licensed Fortran module. It uses only the Fortran standard library (`iso_fortran_env`, `ieee_arithmetic`, `erfc`) and introduces no new external dependencies.

This test complements the v0.131.0 Diebold–Mariano equal-predictive-accuracy test. Whereas DM evaluates the mean numerical loss difference, Pesaran–Timmermann tests whether the **sign of a prediction** is associated with the **sign of the actual outcome**. A zero counts as nonpositive, not as an additional category. The test does **not** infer causality and does not measure the magnitude of forecast errors. It uses an asymptotic normal approximation, which can be poor with very small samples.

Given $n$ paired observations, the observed sign accuracy is $p_{hat}$ and the accuracy expected under independence is $p_{ind} = p_y p_z + (1-p_y)(1-p_z)$, where $p_y$ and $p_z$ are the observed positive proportions. The test statistic is

```
PT = (p_hat - p_ind) / sqrt(v_hat - w_hat)
v_hat = p_ind*(1-p_ind)/n
w_hat = ((2*p_y-1)^2 * p_z*(1-p_z) +
         (2*p_z-1)^2 * p_y*(1-p_y))/n
```

The normal-reference p-value uses `erfc` for both tails and one-sided tests. If the variance is nonpositive or nonfinite, the function returns `status=2`, consistent with Python's rejection of undefined configurations; it does not manufacture a p-value.

### Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : pesaran_timmermann, pesaran_timmermann_results
implicit none
integer, parameter :: dp = real64
type(pesaran_timmermann_results) :: fit
real(dp) :: realized(5), predicted(5)
realized = [1.0_dp,-1.0_dp,2.0_dp,-2.0_dp,0.0_dp]
predicted = [1.2_dp,-0.3_dp,0.2_dp,0.3_dp,0.0_dp]
fit = pesaran_timmermann(realized, predicted, alternative='two-sided')
if (fit%status /= 0) error stop 'Directional accuracy test unavailable'
print *, fit%statistic, fit%pvalue, fit%p_hat, fit%p_ind
```

The procedures and result type are exported from both `statsmodels` and `statsmodels_diagnostic`. The alternative entry point `pesaran_timmermann_test` has the same signature. `alternative` is optional with default `'two-sided'`; allowed strings are `'two-sided'`, `'larger'`, and `'smaller'`. `'larger'` tests for *positive* directional dependence (greater accuracy than independence); `'smaller'` tests negative dependence.

`pesaran_timmermann_results` fields: `statistic`, `pvalue`, `p_hat` (sample hit rate), `p_ind` (chance hit rate), `p_y`, `p_z`, `v_hat`, `w_hat`, `variance`, `nobs`, `n_correct`, `n_actual_positive`, `n_predicted_positive`, `alternative`, `status` and `message`.

Status 0 = success; 1 = invalid input (unequal lengths, <2 observations, nonfinite numbers, or invalid alternative); 2 = nonpositive estimated variance. Input arrays are not modified.

### Validation and provenance

- `tools/make_pesaran_timmermann_reference.py` deterministically creates the numerical fixture.
- `test/fixtures/pesaran_timmermann_reference.dat` contains 420 reproducible sign-classification datasets spanning n=3 to 1000, positive and negative association, biased marginal sign rates, and zeros.
- `test/test_pesaran_timmermann.f90` checks nine numerical values per dataset, metadata, counts, symmetry, an alias, and invalid inputs.
- `tools/verify_pesaran_timmermann_gfortran.sh` builds and tests the standalone dependency closure with GNU Fortran.
- `tools/verify_full_pesaran_timmermann_gfortran.py` compiles, links, and executes through the complete `use statsmodels` library. You may pass a build-directory argument to resume source compilations.
- `example/pesaran_timmermann_example.f90` shows the public interface with a numerical forecasting example.

The installed Python statsmodels is 0.14.6, which lacks this new test. Reference values are therefore **independent calculations from the published statsmodels 0.15.0 implementation** using 2x2 classification counts and SciPy `stats.norm` for probabilities—not a direct call to `statsmodels 0.15`. Official implementation: https://www.statsmodels.org/stable/_modules/statsmodels/stats/diagnostic.html#pesaran_timmermann . The Fortran test passes 420 datasets and **4,026** scalar comparisons per variant, with maximum scaled error **1.6653e-16**. The validation suite also checks that zero is counted as nonpositive, perfect and reversed directions give opposite statistics, and constant-direction inputs return status 2.

### Build and regression verification

See `docs/BUILD_VERIFICATION_0.132.0.md`. Native Windows FPM is not available in the build environment, so `fpm build` itself has not been executed. The portable version requires no external LAPACK/BLAS; the original package retains its previous linkage requirements.

### Suggested next distinct algorithm

`statsmodels.tsa.stattools.block_jackknife` (new in Python statsmodels 0.15), providing delete-k block jackknife estimators of bias and standard error for time-series statistics. Another substantial alternative is `statsmodels.tsa.filters.hamilton_filter.hamilton_filter`, a regression-based trend-cycle decomposition algorithm distinct from the existing HP/BK/CF filters. Prefer implementing a new algorithm family rather than revisiting existing interfaces.
