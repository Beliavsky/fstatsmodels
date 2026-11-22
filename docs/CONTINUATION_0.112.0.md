# Continuation v0.112.0 — Distribution goodness-of-fit and normality tests

Date: 2026-11-16. Complete successor to v0.111.0, with all preceding
algorithms retained in both the original and portable FPM packages.

## New statistical algorithms

The `statsmodels_gof` module adds independent Fortran implementations of:

- `lilliefors(x, dist='norm', pvalmethod='table')`: Lilliefors' two-sided
  Kolmogorov–Smirnov goodness-of-fit statistic for a fitted normal or
  exponential distribution. Equivalent public entry point: `kstest_fit`.
  `kstest_normal(x)` and `kstest_exponential(x)` are specialized aliases.
- Normal fit: samples are standardized with their estimated **sample mean**
  and **sample standard deviation with divisor n-1**. Minimum size is 4.
- Exponential fit: samples are scaled by their estimated mean, and tested
  against the unit-mean exponential CDF. Minimum size is 3. Requires a finite,
  positive fitted mean. Python statsmodels automatically overrides the
  `approx` p-value method with `table` for this distribution; so does Fortran.
- `'table'` p-values use the calibrated finite-sample critical values and
  large-sample polynomial continuation from statsmodels 0.14.6. The 14
  probability levels run from 0.99 to 0.001 right-tail probability. Critical
  values are interpolated linearly between tabulated sample sizes and between
  probability levels, and extrapolated for n>1600 using the published log(n)
  coefficient fit. The tails are bounded at 0.99 and 0.001 as in statsmodels.
- `'approx'` normality p-values use the Dalal–Wilkinson approximation for
  p-values <=0.1; otherwise they fall back to the calibrated table. For n>100,
  the statistic is transformed by `(n/100)**0.49` and the approximation is
  evaluated at n=100, matching statsmodels.
- `normal_ad(x)`: the Anderson–Darling A² statistic for fitted normality,
  followed by the Stephens n-dependent correction and piecewise calibrated
  normality p-value, matching `statsmodels.stats._adnorm.normal_ad`.
- `anderson_statistic_normal(x, mean_value, std_value, status)`: the A²
  statistic alone. When both population parameters are provided, it tests the
  **specified** normal CDF rather than fitting parameters. If both are absent,
  the mean and sample standard deviation are estimated. Unlike the general
  Python `anderson_statistic`, this Fortran procedure is specific to a normal
  CDF; arbitrary callable distributions are not supported.

All public hypothesis-test entry points return `gof_test_results` containing
`statistic`, `pvalue`, `d_plus`, `d_minus`, `nobs`, `distribution`,
`pvalue_method`, `status`, and `message`.

`status=0` means success; 1 means invalid data, method or sample size; 2 means
singular/degenerate sample variance or a nonpositive exponential scale. The
standalone Anderson statistic returns NaN on failure and optionally reports
`status`. For extremely extreme tails where a normal CDF underflows, the A²
statistic is returned as the largest representable real number (rather than
attempting `log(0)`), with essentially zero normality p-value.

All routines use pure Fortran arrays and intrinsic `erfc`, `exp`, `sqrt`, and
`log` with O(n log n) sorting, no external BLAS/LAPACK. Fortran 2008 with
`implicit none`, strict GNU Fortran implicit-interface diagnostics, and
`real(real64)` are supported by the new modules. Inputs are one-dimensional,
real64 arrays; the Python API's vectorized axis-based Anderson tests and
single-column DataFrame conveniences are **not** translated here.

## Usage

```fortran
program normality_example
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : gof_test_results, kstest_normal, normal_ad
    implicit none
    type(gof_test_results) :: ans
    real(real64) :: data(6) = [-1.1_real64, -0.4_real64, 0.1_real64, &
        0.2_real64, 1.0_real64, 1.3_real64]
    ans=kstest_normal(data)
    if (ans%status/=0) error stop 'Lilliefors failed'
    print *, ans%statistic, ans%pvalue
    ans=normal_ad(data)
    if (ans%status/=0) error stop 'Anderson-Darling failed'
    print *, ans%statistic, ans%pvalue
end program normality_example
```

## Source provenance and testing

`gof_tables.f90` contains **BSD-3-Clause** calibrated numerical
critical-value tables and asymptotic coefficients from statsmodels 0.14.6
`statsmodels/stats/_lilliefors_critical_values.py`. The original license is
included in `licenses/statsmodels-BSD-3-Clause.txt` and the provenance is
recorded in `THIRD_PARTY_NOTICES.md`. The optional release-maintainer tool
`tools/generate_gof_tables.py` rebuilds the embedded tables from an installed
statsmodels 0.14.6; the library does **not** need Python at runtime. The hypothesis-test algorithms
(`gof.f90`) were implemented independently in Fortran, using
statsmodels 0.14.6 as a numerical reference.

The reproducible fixture generator `tools/reference_gof.py` supplies:

- 360 normal/exponential Lilliefors cases, both p-value methods, small
  samples, sample sizes between critical-value rows, n=1601 and n>1600;
- 223 fitted-normal Anderson–Darling cases;
- 80 known-normal-parameter Anderson–Darling cases;
- 14 invalid-input, alias, invariance and degeneracy checks in the Fortran
  `test/test_gof.f90` regression program.

The fixture data are shipped so **Python is not needed** to run tests. To
regenerate the fixtures, install Python 3, NumPy, SciPy and statsmodels 0.14.6
and run `python tools/reference_gof.py`.

Run within either package:

```sh
bash tools/verify_gof_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The strict GNU Fortran verifier compiles the table and algorithm modules with
`-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface`, checks
the shipped fixtures, and links/runs the example. The full-library build is
verified separately. A native Windows FPM build remains unverified because
FPM is not available in the development environment.

## Recommended next new algorithm family

Implement **canonical correlation analysis** in
`statsmodels.multivariate.cancorr`, including canonical correlations,
normalized variable scores/coefficient matrices, and the Wilks-lambda
multivariate tests. This expands into another statistical subpackage instead
of refining previously translated algorithms.
