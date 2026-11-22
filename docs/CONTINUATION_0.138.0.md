# Statsmodels-to-Fortran continuation — v0.138.0

**Date:** 2026-11-17. **Base:** v0.137.0. Both independent FPM package variants are retained; all previous statistical algorithms, tests, and reference data remain present.

## New algorithms

Added `src/runs.f90`, an independent implementation of four nonparametric tests documented by Python statsmodels:

1. `runstest_1samp(x, cutoff='mean', correction=.true.)` — Wald–Wolfowitz runs test for whether an ordered sample contains an unexpectedly large/small number of contiguous homogeneous runs after dichotomization. The cutoff may be a character string `'mean'` (default) or `'median'`, or a `real(real64)` value. **Values equal to the cutoff are in the upper category.** The result is `runs_test_results` with `%statistic` (normal z), `%pvalue` (two-sided), `%n_runs`, `%n_positive`, `%n_negative`, `%expected_runs`, `%variance_runs`, `%cutoff`, and status/message fields.
2. `runstest_2samp(x, y, correction=.true.)` — Wald–Wolfowitz comparison of two independent univariate distributions. An overloaded `runstest_2samp(x, groups=integer_array, correction=.true.)` accepts a pooled sample and exactly two arbitrary integer group labels. The algorithm sorts observations in `O(n log n)` and counts the runs of the sample-membership indicator. With any ties, it evaluates two deterministic group orders within each tied block and returns the **larger p-value**, matching the Python statsmodels tie-handling convention on tested inputs. The result type is `runs_test_results`; `%ties` is true when pooled observations include equal values.
3. `median_test_ksample(x, groups)` — k-group median contingency test on pooled values `x(:)` and integer `groups(:)`. Values **equal to the pooled median count in the lower row**, and strictly greater values in the upper row. Returns `median_test_results`, with `%median`, `%table(2,k)`, `%expected(2,k)`, `%group_labels(k)`, `%statistic`, `%pvalue`, `%df`, `%small_expected` and diagnostics. This API deliberately reproduces the *statsmodels sandbox* call to `scipy.stats.chisquare(table.ravel(), expected.ravel(), ddof=1)`, yielding **2k-2 degrees of freedom**, not the k-1 degrees of freedom used in the conventional Pearson 2-by-k independence test. Be careful not to interpret its p-value as that conventional test. The Fortran `%small_expected` flag replaces statsmodels's printed warning when a cell expectation is below five.
4. `sign_test(samp, mu0=0)` — two-sided exact sign test for the population median, using the binomial tail distribution, with `%statistic = (number_above - number_below)/2`. Observations exactly equal to `mu0` are ignored for the p-value and counted in `%n_ties`. Returns `sign_test_results` including exact `%pvalue`, category counts, and diagnostic status. The binomial tail is accumulated from its mode-nearest included point downward using log-gamma/recurrence for stable probabilities.

The new generic functions and result types are re-exported by `statsmodels_runs`, `statsmodels_nonparametric`, and `statsmodels` with **no additional external libraries** beyond the SciFort dependency already provided in the archive. Fortran arguments are keyword-friendly and use `real(real64)` data. Integer group labels are supported for the grouped overload and median test; string/real group identifiers are not currently offered.

### Mathematical and compatibility details

Given `n0` zero indicators, `n1` one indicators, and `R` observed runs, the null moments used in both runs tests are:

```text
E[R] = 1 + 2*n0*n1 / (n0+n1)
Var(R) = 2*n0*n1*(2*n0*n1-(n0+n1)) /
         ((n0+n1)^2 * ((n0+n1)-1))
z = adjusted(R-E[R]) / sqrt(Var(R))
p = 2*NormalSF(abs(z))
```

For samples with `n < 50`, the continuity-correction branches follow Python statsmodels's current `Runs.runs_test` exactly, including its asymmetric comparison `delta < 0.5` (rather than `delta < -0.5`). For `n >= 50` no correction is applied, even if requested. For larger studies, this is an asymptotic normal approximation, **not an exact runs distribution**; for small or tied samples the p-value may be unreliable.

`sign_test` calculates `2 * BinomialCDF(min(npos,nneg); npos+nneg, 0.5)`, capped at 1. It fails gracefully when every observation equals `mu0` instead of passing zero trials to a binomial routine. All procedures reject NaN/infinite input values; degenerate runs tests return nonzero status rather than NaN. If **all** pooled observations in the two-sample test are equal, the Fortran implementation returns status 2 instead of attempting statsmodels' undefined tie-shift calculation.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : runstest_1samp, runstest_2samp, &
    median_test_ksample, sign_test, runs_test_results, &
    median_test_results, sign_test_results
integer, parameter :: dp=real64
type(runs_test_results) :: rr
rr=runstest_1samp([-1.0_dp,2.0_dp,-0.5_dp,0.2_dp,-0.8_dp,1.7_dp], &
                  cutoff=0.0_dp)
if (rr%status /= 0) error stop 'runs test failed'
print *, rr%statistic, rr%pvalue
```

See the complete runnable `example/runs_example.f90` for all four tests and the use of `use statsmodels`.

## How to verify

From either package root:

```bash
python3 tools/generate_runs_reference.py  # optional; requires statsmodels, NumPy and SciPy
python3 tools/verify_runs_gfortran.py
bash tools/verify_rank_samplesize_gfortran.sh
bash tools/verify_rank_compare_gfortran.sh
python3 tools/verify_full_runs_gfortran.py
fpm build --flag "-Werror=implicit-interface"
```

**Measured in this environment (Linux GNU Fortran):** The new suite compares with installed **Python statsmodels 0.14.6** (`statsmodels.sandbox.stats.runs` and `statsmodels.stats.descriptivestats`) on **2,560** deterministic reference datasets, producing **17,276** comparisons/checks per variant and maximum scaled numerical discrepancy **6.7283e-16**. Both portable and original FPM variants pass; 12-module focused compile closures pass with `-std=f2018 -O2 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`. The prior 447-dataset/5,377-check rank sample-size suite and 338-dataset/5,995-check rank-comparison suite pass unchanged in both packages.

Both **clean complete builds** pass on **106 portable** / **107 original** modules (full module closure), with an umbrella-module link and execution of the example. Full flags were `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`. The original variant linked with `-llapack -lblas`. There is a pre-existing executable-stack linker warning associated with `statsmodels_emplike.o`. `fpm` itself and native Windows builds are not available in this environment and remain unverified.

## References and next development

* Official statsmodels `runstest_1samp` API: https://www.statsmodels.org/stable/generated/statsmodels.sandbox.stats.runs.runstest_1samp.html
* Official statsmodels `runstest_2samp` API: https://www.statsmodels.org/stable/generated/statsmodels.sandbox.stats.runs.runstest_2samp.html
* Statsmodels sandbox source: https://www.statsmodels.org/stable/_modules/statsmodels/sandbox/stats/runs.html
* The reference generator evaluates the **installed Python functions**, not a formula reconstructed from the Fortran implementation.

Continue by adding another **distinct algorithm from statsmodels**, with its own independent numerical regression suite, rather than extending the infrastructure of already-implemented estimators. Candidate: `statsmodels.stats.stattools.medcouple`, the robust medcouple skewness statistic (not yet exposed by these packages).
