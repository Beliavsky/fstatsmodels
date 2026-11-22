# Statsmodels-to-Fortran continuation — v0.142.0

**Date:** 2026-11-17. **Base:** v0.141.0. Both portable and original FPM variants retain their preceding implementations. This release adds `statsmodels.stats.diagnostic.het_goldfeldquandt` (Goldfeld–Quandt test of regression heteroskedasticity).

## Implemented algorithm

The Goldfeld–Quandt test fits OLS regressions to two subsets of the observations and tests whether the error variance differs between them. The new `het_goldfeldquandt` function is implemented in `src/diagnostic.f90` and re-exported through `statsmodels`.

1. Optionally sort the observations by a designated design-column value, carrying the dependent variable and all regressors along with the sort. The Fortran `idx` parameter is **one-based**; omission or `idx=0` preserves the supplied observation order. Sorting is stable for tied keys.
2. Split into `1:split` and `split+drop+1:n`. By default, `split=n/2` (integer division), `drop=0`. `split` and `drop` accept **integer observation counts**. The separate optional `split_fraction` and `drop_fraction` parameters accept proportions of total `n` (converted with `int(n*fraction)` as in Python statsmodels). The integer and fractional variants of the same quantity must not be supplied together.
3. Independently fit `OLS(y, exog)` in each retained subset (do not add an intercept automatically). The residual degrees of freedom account for numerical design rank.
4. Form the Goldfeld–Quandt statistic `F = MSE(second) / MSE(first)`, with `MSE=SSR/(n-rank)`. The null hypothesis is equal error variances.
5. Compute the one- or two-sided p-value from the F distribution via the regularized incomplete beta function already present in SciFort. The default alternative `increasing` tests for higher second-group variance. `decreasing` tests the reverse; `two-sided` uses both tails. Python statsmodels 0.14.6's *particular one-sided degree-of-freedom ordering* is reproduced, even though the usual numerator/denominator convention for the F ratio would use the reverse order. Two-sided inference follows statsmodels' conventional ordering.

### Public Fortran interface

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : het_goldfeldquandt, goldfeldquandt_results
real(real64) :: x(64,2), y(64)
type(goldfeldquandt_results) :: result
! Fill x(:,1) with the intercept and x(:,2) with the sorting variable.
! Fill y with the dependent observations.
result = het_goldfeldquandt(y, x, idx=2, split_fraction=0.45_real64, &
    drop_fraction=0.1_real64, alternative='increasing')
if (result%status /= 0) error stop 'Goldfeld-Quandt failed'
print *, result%fvalue, result%pvalue
print *, result%mse_first, result%mse_second
print *, result%df_first, result%df_second
```

The returned type also includes `ordering`, `split`, `drop`, `n_first`, `n_second`, `status`, and `message`. Status 0 indicates success; positive codes indicate invalid input, a failed subsample OLS fit, invalid residual degrees of freedom, or degenerate variance. Regressor rank deficiency is supported if residual degrees of freedom remain positive; a rank-deficient model is fit by the existing SVD-based OLS implementation.

### Implementation notes

- Reuses existing Fortran `statsmodels_regression:ols` and `scifort_incomplete_beta:betainc` modules; no new external dependency.
- Uses a stable bottom-up merge sort, requiring O(n) sorting workspace and O(n log n) sort time. The two OLS models use the existing SVD-based regression implementation.
- This release does not expose Python's `store=True` full regression objects; it retains the final F test and two OLS residual scales/degrees of freedom in a small Fortran result type. To obtain fitted coefficients, call the existing `ols` directly on the retained sample groups.
- Python may report infinite F when the first-group MSE is zero. The Fortran implementation returns a finite `huge(real64)` proxy for an infinite F ratio and an asymptotically equivalent p-value. Both zero-MSE groups return a nonzero diagnostic status.
- A stable sort can choose a different order among tied keys than NumPy's default `argsort` quicksort; this does not affect untied sorting cases and is explicitly documented.

## Numerical references and tests

`tools/generate_goldfeldquandt_reference.py` reproducibly generates **795** test cases using Python statsmodels 0.14.6 (seed 20261117) at `test/fixtures/goldfeldquandt_reference.dat`, including all three test alternatives, sorted/unsorted observations, integer and fractional split/drop parameters, 1–4 regressors, intercept/no-intercept designs, and rank-deficient regressors with positive degrees of freedom. The Fortran test is `test/test_goldfeldquandt.f90`. There are **4,770** reference checks (4 floating-point outputs plus 2 residual DF per case), plus direct parameter/error-path tests. The numerical maximum scaled discrepancy on the portable GNU build was **2.1235e-14**, against a 1e-7 reference-check tolerance.

### Rebuild and test

From either package root:

```bash
python3 tools/generate_goldfeldquandt_reference.py  # optional, requires NumPy and statsmodels
python3 tools/verify_full_goldfeldquandt_gfortran.py
fpm build --flag '-Werror=implicit-interface'
```

The full-library script compiles all modules with GNU Fortran (`-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`), links the runnable umbrella example `example/goldfeldquandt_example.f90`, compares the reference cases, and reruns preexisting `test/test_diagnostics.f90`. The original FPM variant requires system BLAS/LAPACK libraries on this Linux environment; the portable variant does not.

**Windows MinGW/FPM native compilation remains untested.** No old APIs were removed.

## Sources and recommended next work

- Statsmodels v0.14.6 API: https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.diagnostic.het_goldfeldquandt.html
- Statsmodels GitHub implementation: https://github.com/statsmodels/statsmodels/blob/main/statsmodels/stats/diagnostic.py
- Goldfeld, S. M. and Quandt, R. E. (1965), *Some Tests for Homoscedasticity*, JASA 60(310), 539–547.

**Recommended next algorithm:** Implement `statsmodels.stats.diagnostic.compare_j` and `compare_cox`, the J and Cox non-nested regression-model comparison tests, neither of which appears in the current source tree. Both add genuinely new statistical tests and reuse existing OLS components. Prioritize them over further refinements of the Goldfeld–Quandt implementation.
