# Statsmodels-to-Fortran continuation — v0.136.0

Release date: 2026-11-17. Based on v0.135.0. Both complete FPM packages retain all prior algorithms and tests. This version adds Brunner–Munzel and ordinal rank comparison, a new two-sample nonparametric-inference family.

## New module and public API

`src/rank_compare.f90` exports these functions and types:

- `rank_compare_2indep(x1, x2, use_t=.true.)`: nonparametric comparison of two independent rank-one real samples. The relative effect is `P(X1>X2) + 0.5*P(X1=X2)`, following Python statsmodels' *stochastically larger* convention. Ties contribute half weight.
- `brunner_munzel(x1, x2, use_t=.true.)`: alias for raw-data comparison.
- `rank_compare_2ordinal(count1, count2, ddof=1, use_t=.true.)`: faster comparison of ordered categorical counts, with matching ascending category order and configurable variance degrees-of-freedom correction.
- `rank_compare_results`: `%prob1`, `%prob2`, `%somersd1`, `%somersd2`, `%var1`, `%var2`, `%var_prob`, `%var`, `%df`, `%statistic`, `%pvalue`, `%s1`, `%s2`, `%mean1`, `%mean2`, `%nobs1`, `%nobs2`, `%nobs`, `%status`, and `%message`.
- `%test_prob_superior(value=0.5, alternative='two-sided')` returns `rank_prob_test_results` with test statistic, p-value, degrees of freedom, reference distribution and status. The alternatives are `'two-sided'`, `'larger'`, `'smaller'`.
- `%conf_int(alpha=0.05, value=0.0, alternative='two-sided')` returns two real confidence limits for `prob1-value`. The unused one-sided confidence bound is infinite (IEEE infinities).
- `%somersd_conf_int(alpha=0.05)` returns confidence limits for Somers' D = 2*prob1-1.
- `%tost_prob_superior(low, upp)` returns `rank_tost_results`, applying the two one-sided equivalence tests and returning the larger p-value.

The new procedures and types are exported from `use statsmodels_rank_compare`, `use statsmodels_nonparametric` and `use statsmodels` without modifying the previous Jonckheere–Terpstra implementation or unrelated APIs.

## Statistical and numerical conventions

For raw observations, each sample observation receives a *placement score* equal to the fraction of observations in the other sample that are smaller, plus one half the fraction that are equal. The relative-effect estimate is the mean of the first sample's scores, and its estimated variance is the sum of each sample's placement-score variance divided by its own sample size. The raw-data version uses sample variances with `ddof=1`, a Welch–Satterthwaite reference degrees of freedom, and Student-t or normal tail probabilities. The statistic compares the estimated superiority probability to 0.5.

The ordinal-count version calculates the same effect from category mid-CDF values, without expanding counts into individual observations. **Compatibility detail:** Python statsmodels reports uncorrected *population* placement variances in `%var1`/`%var2` for the ordinal interface, while its raw-data version reports sample (`ddof=1`) variances. The probability variance, degrees of freedom, and tests apply the requested ordinal `ddof` correction. This distinction is deliberately preserved.

The raw-data implementation sorts the two input copies via merge sort and obtains placements by binary search in `O((n1+n2) log(n1+n2))` time and linear memory. The integer-count interface costs `O(number_of_categories)` time. Both reject invalid inputs (nonfinite raw observations, negative/mismatched counts, insufficient sample size, or invalid null or alternative) with a nonzero status. Degenerate data with zero placement variance return `status=2`. Inputs are not altered.

T and normal p-values and critical values are computed by the existing SciFort Student-t and normal modules. No new BLAS/LAPACK dependency is introduced. Small-sample inference is asymptotic; permutation testing is not included.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : rank_compare_2indep, rank_compare_2ordinal, rank_compare_results
integer, parameter :: dp = real64
type(rank_compare_results) :: fit
real(dp) :: ci(2)
fit = rank_compare_2indep([1.0_dp, 2.0_dp, 4.0_dp, 5.0_dp], &
                          [0.0_dp, 2.0_dp, 3.0_dp, 3.0_dp])
if (fit%status /= 0) error stop 'Rank comparison failed'
ci = fit%conf_int(alpha=0.05_dp)
print *, fit%prob1, fit%statistic, fit%pvalue, ci
```

See `example/rank_compare_example.f90` for both input variants.

## Reference verification

The reference generator (`tools/generate_rank_compare_reference.py`) runs the actual `rank_compare_2indep`, `rank_compare_2ordinal`, `RankCompareResult.test_prob_superior`, `RankCompareResult.conf_int`, and `RankCompareResult.tost_prob_superior` APIs in Python statsmodels **0.14.6**. Its fixed-seed fixtures cover continuous observations, ties, discrete values, shifted and unequal-variance samples, ordinal category counts, `ddof=0,1,2`, Student-t/normal reference distributions, one-sided superiority, confidence limits, and equivalence tests. An additional Fortran test directly compares raw samples with equivalent categorical counts and checks invalid and degenerate inputs, one-sided confidence limits, Somers' D intervals, and the alias interface.

- **338** direct Python statsmodels reference datasets.
- **5,995** numerical checks per invocation of the focused Fortran test; maximum scaled numerical discrepancy **4.5271e-15**.
- Both package variants pass focused tests through `bash tools/verify_rank_compare_gfortran.sh`, including test execution without a fixture path as FPM invokes it.
- Both variants compile, link, and execute `example/rank_compare_example.f90` through the full `use statsmodels` umbrella interface.
- The GNU Fortran clean-build module counts are **105 portable** and **106 original**; both used `-std=f2018 -O0 -fcheck=all -Werror=implicit-interface`.

Build from either package root:

```bash
bash tools/verify_rank_compare_gfortran.sh
python3 tools/verify_full_rank_compare_gfortran.py [optional-build-directory]
fpm build --flag "-Werror=implicit-interface"
```

The first two commands have been checked on Linux with GNU Fortran. Native Windows FPM execution was **not** verified because `fpm` is unavailable here. The original variant continues to link against LAPACK/BLAS; the portable variant links without them.

## Next distinct algorithm

Continue expanding `statsmodels.stats.nonparametric` with independent statistical algorithms, rather than altering existing inference engines. Potential next target: rank-based sample-size and power calculations (`samplesize_rank_compare_onetail`) or additional quantile-comparison methods. Avoid further polishing of the two-sample rank inference unless new tests expose a defect.
