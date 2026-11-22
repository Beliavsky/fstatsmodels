# Continuation v0.105.0 — Distance dependence measures and independence testing

Date: 2026-11-16. This checkpoint extends the two FPM variants from v0.104.0
with `src/dist_dependence.f90`, independently implementing the
`statsmodels.stats.dist_dependence_measures` family from Python statsmodels
0.14.6. It also fixes a callback compilation diagnostic in
`src/count_restricted.f90`.

## New algorithms

1. **`distance_statistics(x,y,x_dist,y_dist)`** — computes the six statistics
   returned by Python's `DistDependStat`. All combinations of rank-1 and
   rank-2 input arrays are accepted. Observations are **rows**; columns are
   components of random vectors. `x_dist` and `y_dist` are separately
   optional, precomputed symmetric Euclidean distance matrices of shape
   `(n,n)`. The implementation uses empirical *biased/V-statistic* double
   centering, matching statsmodels, not an unbiased U-statistic estimator.
2. **`distance_covariance(x,y)`** — square root of the mean product of the
   doubly centered Euclidean distance matrices. In particular, it is **not**
   the un-squared mean centered-distance product.
3. **`distance_correlation(x,y)`** — normalized distance covariance, detecting
   nonlinear and nonmonotonic dependence even when Pearson correlation is
   zero. A constant input has undefined distance correlation (quiet NaN).
4. **`distance_variance(x)`** — square root of the mean squared entries of
   the centered pairwise Euclidean distance matrix of `x`, consistent with
   Python `distance_covariance(x,x)`.
5. **`distance_covariance_test(x,y,b,method,seed)`** — Székely–Rizzo–Bakirov
   distance-covariance test of independence, allowing vector dimensions to
   differ. `method='auto'` selects empirical permutation for `n <= 500`
   and asymptotic approximation otherwise, as in statsmodels. `method='emp'`
   shuffles all rows of `y` **together** (preserving its multivariate
   structure); the p-value is the fraction of simulated statistics at least
   as large as the observed statistic. `method='asym'` uses the usual
   normal approximation. To match the Python convention, empirical p-values
   of 0 or 1 are replaced with the asymptotic p-value, and the result reports
   `%used_asymptotic_fallback=.true.`. If `b` is absent, its default is
   `floor(200 + 5000/n)` for the empirical method.

The **optional Fortran extension** `seed` selects a reproducible Park–Miller
random stream, defaulting to `20261116`, with admissible values 1 to
2147483646. These permutations are *not* bit-for-bit identical to the NumPy
random generator used by Python statsmodels. Permutation computation reuses
both already-centered matrices, avoiding recomputation of Euclidean distances
or row means for every draw. A tiny rounding tolerance treats analytically
identical permutation statistics as ties.

## Public API

All entry points are exported both through `use statsmodels_dist_dependence`
and through the umbrella `use statsmodels`:

```fortran
program demo
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : distance_statistics, distance_covariance_test, &
        distance_dependence_results, distance_independence_test_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(7), y(7)
    type(distance_dependence_results) :: stats
    type(distance_independence_test_results) :: test

    x = [-3.0_dp, -2.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp]
    y = x*x
    stats = distance_statistics(x,y)
    if (stats%status /= 0) error stop 'Distance statistics failed'
    print *, stats%distance_correlation
    test = distance_covariance_test(x,y,method='emp',b=199,seed=20261116)
    if (test%status /= 0) error stop 'Distance independence test failed'
    print *, test%test_statistic, test%pvalue
end program demo
```

`distance_dependence_results` contains `%test_statistic`,
`%distance_correlation`, `%distance_covariance`, `%dvar_x`, `%dvar_y`, `%s`,
`%status` and `%message`. The statistic is `n * (distance covariance)**2`.

`distance_independence_test_results` contains `%statistics` (the complete
six-value summary), `%test_statistic`, `%pvalue`, `%empirical_pvalue`,
`%n_permutations`, `%n_extreme`, `%method`, `%used_asymptotic_fallback`,
`%status` and `%message`. In empirical mode `%test_statistic` is
`n * distance_covariance**2`. In asymptotic mode it is
`sqrt(n * distance_covariance**2 / s)` and `%pvalue` is the upper two-sided
standard-normal tail (`erfc(test_statistic / sqrt(2))`). The `%method`
field identifies the selected test even when empirical p=0 or 1 triggers a
fallback to the asymptotic *p-value*.

## Validation and limitations

- All input values must be finite; both arrays must have the same number
  of observation rows, at least 2 rows and at least 1 variable per array.
- Precomputed distances must be nonnegative, symmetric within numerical
  tolerance, finite, and have a zero diagonal. This adds validation absent
  from Python statsmodels' optional-distance interface.
- `%status=0` is success; `%status=1` is invalid input; `%status=2` is
  degenerate data (at least one zero distance variance). The covariance
  and variance summaries remain valid when a variable is constant;
  correlation and the independence test instead return a quiet NaN with
  diagnostics. This explicitly flags degenerate test inputs.
- The empirical statistic uses the biased distance-covariance estimator;
  **do not** treat it as an unbiased U-statistic. A sample distance
  correlation greater than zero does not alone establish statistical
  significance.
- Memory usage is `O(n^2)` for paired distance matrices and working arrays.
  Computation is `O(n^2 (p+q) + b*n^2)` for empirical testing, where p/q are
  variable counts and b is the number of permutations. The implementation
  is fully dependency-free (Fortran 2008 intrinsics only), but is not a
  replacement for vectorized NumPy/SciPy computation on very large samples.

## Compiler fix for `loglike_data`

In `count_restricted.f90`, the internal subroutine `likelihood`
within `count_parametric_lr_refit` previously invoked the host-associated
`procedure(count_data_loglike_callback)` dummy directly. Some GNU Fortran
releases diagnose this as an implicit-interface call with
`-Werror=implicit-interface` despite the surrounding explicit callback
interface. The callback is now passed to the module-level subroutine
`invoke_count_data_loglike`, which has its own explicit procedure interface
and dispatches the same arguments. The callback contract and numerical
algorithm are unchanged. The fix is present in **both FPM variants**. The portable variant's
`fpm.toml` no longer requests external LAPACK/BLAS libraries: a complete
link of all its objects succeeded using gfortran alone.

## Numerical verification

`tools/generate_dist_dependence_fixtures.py` generates **300** independently
computed numerical examples using Python statsmodels 0.14.6, covering
univariate/univariate, univariate/multivariate and multivariate/multivariate
inputs, sample sizes from 2 to 60, offset/scaled inputs, linear and nonlinear
dependence, and independently precomputed distance matrices. It additionally
generates **26** seeded empirical-permutation reference configurations,
independently recomputing Python statsmodels statistics on every shuffled
sample. The Fortran regression suite tests 4,989 assertions, including
invalid inputs, degeneracy, asymptotic and permutation statistics,
large-sample `auto` selection, tied permutations, deterministic seeded
execution, and nonlinear dependence without Pearson correlation.

Both packages can run:

```bash
bash tools/verify_dist_dependence_gfortran.sh
```

The script compiles with `gfortran -std=f2008 -O2 -fcheck=all -Wall -Wextra
-Werror=implicit-interface`, tests the standalone module against its
Python-generated fixtures, checks the public API example and umbrella exports,
and compiles `count_restricted.f90` under the same strict flag.
The maximum scaled discrepancy `abs(Fortran-Python)/(1+abs(Python))` is
approximately `4.6e-15`. Additionally, a full manual build using a module-dependency order compiled
and linked all 77 portable source modules under GNU Fortran 2008 and all 78
original source modules under GNU Fortran 2018, with the same strict
implicit-interface flag. The original variant requires 2018 mode for an
older, nonconstant `error stop` in its bundled NumPy module. The portable
variant linked **without** external BLAS/LAPACK. The verifier does **not**
replace a full `fpm build` on every platform; fpm itself was unavailable
in the verification environment. To check your FPM install, run:

```bash
fpm build --flag "-Werror=implicit-interface"
```

To regenerate the fixtures using statsmodels and NumPy:

```bash
python tools/generate_dist_dependence_fixtures.py
```

## Attribution

- Python statsmodels 0.14.6, BSD-3-Clause, `statsmodels.stats.dist_dependence_measures`,
  establishes API conventions and supplies independent reference values.
  The Fortran code is an independent MIT-licensed implementation.
- Székely, G. J., Rizzo, M. L. & Bakirov, N. K. (2007),
  *Measuring and testing dependence by correlation of distances*,
  Annals of Statistics 35(6), 2769–2794.

## Recommended next development

Implement `statsmodels.stats.correlation_tools.corr_nearest_factor` and
`cov_nearest_factor_homog` to add low-rank plus diagonal covariance factor
approximations. Alternatively, expand `statsmodels.stats.diagnostic` with
new procedures rather than extending infrastructure for existing estimators.
