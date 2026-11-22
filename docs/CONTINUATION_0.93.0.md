# Statsmodels → Fortran continuation v0.93.0

Date: 2026-11-15. Previous checkpoint: [`CONTINUATION_0.92.0.md`](CONTINUATION_0.92.0.md).

## New family: `statsmodels.stats.robust_compare`

This release adds `src/robust_compare.f90` to both FPM variants,
with explicit Fortran 2008 interfaces for trimmed/Winsorized descriptive
statistics, one-sample robust t-tests, scale transforms and Yuen's two-sample
test. The module is available directly (`use statsmodels_robust_compare`) or
through the public umbrella (`use statsmodels`).

The **one-sample** methods reproduce Python **statsmodels 0.14.6**'s
`TrimmedMean`, `trim_mean`, `trimboth`, and `scale_transform` (`axis=0` for
column-wise descriptive properties). Statsmodels' `robust_compare` module
**does not implement an independent-sample Yuen-Welch test**; the separate
Fortran `yuen_welch_*` routines are tested against
`scipy.stats.ttest_ind(equal_var=False, trim=fraction)` (SciPy 1.17.0).

### Public routines

| Fortran procedure | Purpose |
|---|---|
| `trimmed_mean_stats(data, fraction)` | Means, Winsorized sample variance, standard errors, trimmed and Winsorized sorted arrays |
| `trimmed_mean_matrix(data, fraction)` | Column-wise stats on an `nobs × nvars` matrix (`axis=0` equivalent) |
| `trimboth(sorted_data, fraction)` | Remove `floor(n*fraction)` observations at each end **without sorting** |
| `trim_mean(data, fraction)` | Sort then return trimmed mean |
| `trimmed_mean_test(data, fraction[,value,transform,alternative])` | One-sample trimmed or Winsorized t-test; `transform='trimmed'` by default |
| `trimmed_mean_interval(data, fraction[,alpha,transform,alternative])` | t confidence interval, including one-sided intervals |
| `yuen_welch_test(data1,data2,fraction[,value,alternative])` | Heteroscedastic independent-sample trimmed-mean t test |
| `yuen_welch_interval(data1,data2,fraction[,alpha,alternative])` | Confidence interval for the difference of trimmed means |
| `trimmed_paired_test(data1,data2,fraction[,value,alternative])` | One-sample trimmed test on aligned within-pair differences |
| `scale_transform(data[,center,transform,trim_frac,center_value])` | Absolute, square, or identity transform about mean, median, trimmed, or explicit numeric center |

Allowed alternatives: `'two-sided'`, `'larger'`, and `'smaller'` (also short
aliases). `fraction` lies in `[0,0.5)` and both the trimmed and retained data
must allow the requested variance estimates. All input must be finite; zero
estimated standard errors return a nonzero status. `center_value` is a numeric
center that overrides `center` in `scale_transform`. `alpha` defaults to .05.

Result derived types:
- `trimmed_mean_results`: `%nobs`, `%ntrim`, `%nobs_reduced`, `%mean_trimmed`,
  `%mean_winsorized`, `%var_winsorized`, `%std_mean_trimmed`,
  `%std_mean_winsorized`, `%data_trimmed(:)`, `%data_winsorized(:)`.
- `trimmed_matrix_results`: column arrays for those statistics.
- `robust_test_results`: `%statistic`, `%pvalue`, `%df`, `%estimate`, `%stderr`.
- `robust_interval_results`: `%lower`, `%upper`, `%df`; one-sided bounds
  extend to positive or negative infinity.
- `robust_transform_results`: `%center`, `%values(:)`.

**Check `%status == 0` before using result fields.** Errors include an
explanatory `%message`. `trimboth` returns an empty array for an invalid
fraction; `trim_mean` returns zero for invalid input, so use
`trimmed_mean_stats` when explicit error reporting is required.

### Numerical formulas and distinctions

With `n` sample observations, `g = floor(fraction*n)` observations removed at
each tail, `h = n-2g`, and winsorized sample variance `s_w²` computed with
denominator `n-1`, the one-sample statsmodels standard errors are:

- Trimmed mean: `sqrt(n*s_w²)/h`.
- Winsorized mean: `sqrt(s_w²/n) * (n-1)/(h-1)`.

The one-sample t-test uses `h-1` degrees of freedom. These formulas are
taken from the documented statsmodels behavior, including the Winsorized
standard error correction.

The additional *independent-sample* Yuen–Welch test uses each group's trimmed
mean and `d_i = s_wi²*(n_i-1)/(h_i*(h_i-1))`. Then
`SE = sqrt(d_1+d_2)` and the Satterthwaite degrees of freedom are
`(d_1+d_2)²/(d_1²/(h_1-1)+d_2²/(h_2-1))`. This is the convention used
by SciPy's trimmed unequal-variance independent-sample test; it is
**not** identical to combining the one-sample statsmodels standard errors.
Student-t tails and quantiles reuse the existing `statsmodels_power`
F-distribution implementation. The new module introduces no additional
BLAS, LAPACK, or other external numerical-library dependency.

These procedures provide approximate inference, not protection against
arbitrary dependence or asymmetric distributions. Two-sample Yuen-Welch
requires independent groups; the paired test instead operates on within-pair
differences. Trimming and Winsorizing do not correct confounding, selection
bias, or dependent sampling.

### Independent reference cases and reproducibility

Deterministic fixtures were generated with Python statsmodels **0.14.6** and
SciPy **1.17.0**, seeded with 93026:

| Group | Cases | Reference |
|---|---:|---|
| One-sample trimmed/Winsorized properties, tests, intervals, arrays | 350 | statsmodels TrimmedMean, SciPy t quantiles |
| Multivariate column-wise trimmed and Winsorized properties | 110 | statsmodels TrimmedMean(axis=0) |
| Scale centering/transforms | 310 | statsmodels scale_transform |
| Yuen-Welch independent-sample t-tests and intervals | 280 | SciPy stats.ttest_ind(trim=..., equal_var=False) |
| Paired trimmed-mean tests | 85 | statsmodels TrimmedMean on paired differences |
| **Total** | **1,135** | |

Random Student-t samples, deliberate outliers, discrete ties, varied trimming
fractions, one- and two-sided alternatives, different group sizes, unequal
variances, and out-of-sample null values are represented. Additional
invalid-input tests check invalid fractions, nonfinite input, degenerate
variance, invalid alternatives, confidence levels, and mismatched paired
lengths. The largest normalized discrepancy in the targeted verification in both FPM variants was approximately **2.52e-14**.

Run from either package root:

```bash
bash tools/verify_robust_compare_gfortran.sh
```

This compiles the module and its single numerical dependency under strict
GNU Fortran 2008 with runtime bounds checking, runs the full fixtures,
then compiles an isolated public umbrella and runs the example.
Both variants also pass prior `verify_weightstats_gfortran.sh`,
`verify_oneway_gfortran.sh`, and `verify_power_gfortran.sh` suites
(1,150, 1,110, and 1,891 reference cases respectively). To regenerate
the independent fixtures:

```bash
python tools/generate_robust_compare_fixtures.py
```

See `example/robust_compare_example.f90`. The full `fpm test` suite and clean
whole-library build require further validation; passing targeted checks does
not establish complete FPM compilation.

### Limitations and future work

- Trimmed/Winsorized **2D descriptive statistics** use columns as variables;
  other axes and the general matrix-valued `scale_transform` callback are
  not implemented. The transform currently accepts 1D observations only.
- Trimming uses a simple insertion sort, suitable for small and medium samples.
- One-sample intervals use t approximation, not bootstrap or exact small-sample
  critical values.
- The Fortran Yuen-Welch and paired-test convenience APIs extend beyond
  statsmodels' `robust_compare` submodule; equivalence with SciPy is tested
  for the independent-sample method.
- Full FPM integration and comprehensive legacy regression tests should be
  run after any new release.

**Suggested next distinct statsmodels algorithms:** add diagnostic and
specification tests from `statsmodels.stats.diagnostic`, particularly
`breaks_cusumolsresid`, `breaks_hansen`, and `linear_reset`, rather than
optimizing the robust-statistics implementation before expanding coverage.
