# Statsmodels-to-Fortran continuation — v0.135.0

Release date: 2026-11-17. This update adds the Jonckheere–Terpstra test for ordered k-sample alternatives to **both** complete FPM packages, preserving all previously implemented algorithms, tests, fixtures, and examples from v0.134.0.

## New algorithm: `statsmodels.stats.nonparametric.jonckheere_terpstra`

The new module `src/jonckheere_terpstra.f90` exports:

- `jonckheere_terpstra(values, groups, alternative='larger')`: accepts finite real observations and equal-length integer group labels. **Numeric label order is ascending**, regardless of input observation order, and need not be consecutive.
- `jonckheere_terpstra_samples(samples, alternative='larger')`: uses an array of `ordered_sample` derived types containing allocatable rank-one `values` arrays. This mirrors Python statsmodels' **sequence-of-samples order** and permits unequal sample sizes.
- `jonckheere_terpstra_results`: fields `%statistic`, `%pvalue`, `%zstat`, `%mean_null`, `%var_null`, `%concordant_minus_discordant`, `%tau`, `%nobs`, `%n_groups`, `%counts`, `%labels`, `%distribution`, `%alternative`, `%status`, `%message`.

All interfaces are available through `use statsmodels_jonckheere_terpstra`, `use statsmodels_nonparametric`, or `use statsmodels`. The default alternative is `larger` (later groups tend to take larger values). Other alternatives are `smaller` and `two-sided`. Between-group ties contribute **one half** to the Jonckheere–Terpstra raw statistic J.

The algorithm sorts pooled observations with a stable merge sort (`O(n log n)`) and processes equal-value tie blocks, accumulating counts for lower-ranked groups. It computes Kendall's tau-b and the same tie-corrected asymptotic variance used by the published statsmodels 0.15 implementation. It avoids quadratic pair enumeration. Normal tail probabilities are evaluated through standard Fortran `erfc`.

Specifically, writing B for the number of between-group pairs and S = 2J-B:

- E[J] = B/2, z = S/sqrt(var_s), Var[J] = var_s/4.
- `var_s` uses the tie-corrected Kendall variance terms over group sizes and pooled equal-value blocks, including the third-order and fifth-order tie terms.
- `tau` is Kendall's tau-b based on the ordered group labels and the observations.

`status=0` means success, `1` means invalid inputs (length, empty sample, fewer than two groups, invalid alternative, or nonfinite values), and `2` means the asymptotic variance is nonpositive/undefined (such as complete ties). Errors return result diagnostics rather than terminating the application. The method uses an asymptotic normal p-value, not exact/permutation p-values; very small samples should be interpreted cautiously.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : jonckheere_terpstra, jonckheere_terpstra_results
integer, parameter :: dp = real64
type(jonckheere_terpstra_results) :: fit
real(dp) :: y(8) = [1.0_dp, 2.0_dp, 3.0_dp, 2.0_dp, &
                   3.0_dp, 4.0_dp, 4.0_dp, 5.0_dp]
integer :: groups(8) = [10,10,10,20,20,20,30,30]
fit = jonckheere_terpstra(y, groups, alternative='larger')
if (fit%status /= 0) error stop 'Ordered trend test failed'
print *, fit%statistic, fit%pvalue, fit%tau
```

See `example/jonckheere_terpstra_example.f90` for both flattened and ordered-sample forms.

## Reference verification

- The **published Python statsmodels 0.15** algorithm and API were checked at https://www.statsmodels.org/stable/_modules/statsmodels/stats/nonparametric.html . Its source code was not copied into this MIT-licensed implementation.
- Python statsmodels installed in this environment was **0.14.6**, which does not contain this newer function. Therefore the new function was **not executed directly in Python statsmodels 0.15**.
- `tools/make_jonckheere_terpstra_reference.py` independently enumerates every between-group observation pair for J, checks against SciPy `mannwhitneyu`, checks `tau` against SciPy `kendalltau`, and evaluates the published tie-corrected normal approximation with SciPy `norm`.
- **540** deterministic fixtures with continuous and discrete data, strong or weak trends, ties, 2–10 ordered groups, asymmetric group sizes, and all three alternatives. **12,960** numerical comparisons (three Fortran input order/layout forms and reversed-group symmetry) passed in each variant.
- Maximum scaled difference of the Fortran results against these independent fixtures: **1.1102e-16**.
- Validation checks include all-tied data, single group, inconsistent array lengths, invalid alternatives, nonfinite input, empty and unallocated samples, and a 5,000-observation sorting smoke test.
- The focused test is also run without arguments from the package root as a typical FPM test.

## Building and regression checks

From the root of either package:

```bash
bash tools/verify_jonckheere_terpstra_gfortran.sh
python tools/verify_full_jonckheere_terpstra_gfortran.py [optional-build-directory]
fpm build --flag "-Werror=implicit-interface"
```

The **first two commands passed on Linux with GNU Fortran 14.2**. Clean full-source compilation, linking and `use statsmodels` example execution passed: **104/104** source modules in portable and **105/105** in original, using `-std=f2018 -O0 -fcheck=all -Werror=implicit-interface`. The portable package needs no external BLAS/LAPACK. The original package retains `-llapack -lblas`. Both variants passed all five previous regression suites tested: Hamilton/HP/BK/CF filtering, block jackknife, Pesaran–Timmermann, Diebold–Mariano, and multiple-testing corrections (10 suite runs in total).

**FPM itself and a native Windows build remain unverified.** See `docs/BUILD_VERIFICATION_0.135.0.md`.

## Suggested next distinct statistical algorithm

Consider `statsmodels.stats.nonparametric.rank_compare_2ordinal` or a new nonparametric rank-inference procedure not yet implemented, prioritizing new coverage over extending existing infrastructure. Future small-sample exact or permutation Jonckheere–Terpstra tests are optional and can be deferred.
