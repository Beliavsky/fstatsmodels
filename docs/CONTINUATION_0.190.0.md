# Statsmodels-to-Fortran v0.190.0 — extended numerical descriptive statistics

## New statistical functionality

Added `statsmodels.stats.descriptivestats` to the portable and BLAS/LAPACK
Fortran FPM packages as `src/descriptivestats.f90`.

`describe` and its alias `describe_numeric` compute the **numeric subset** of
Python statsmodels 0.14.6's `statsmodels.stats.descriptivestats.Description`.
The umbrella `statsmodels` module re-exports both generic functions and the
`descriptive_stats_results` type. Both entry points have overloads for a
single real vector or an observation-by-variable real matrix. Missing
observations are represented by IEEE NaN and omitted independently in each
column. Infinities and invalid options return nonzero status codes.

Fields in `descriptive_stats_results` include:

- `nobs`, `missing`, `count` and `mode_count` by variable;
- `mean`, `std`, `std_err`, `lower_ci`, `upper_ci`;
- `median`, `minimum`, `maximum`, `range`;
- `iqr`, `iqr_normal`, `mad`, `mad_normal`, `coef_var`;
- `mode`, `mode_freq`, `skew`, `kurtosis` (non-excess);
- `jarque_bera`, `jarque_bera_pval`;
- `percentile_levels` and `percentile_values` of shape `(npercentiles,nvars)`;
- `alpha`, `use_t`, `status`, `message`, `nrows`, `ncols`.

Numeric statistics follow the Python conventions: sample standard deviation
(`ddof=1`), mean absolute deviation around the arithmetic mean, linear
quantile interpolation (including the median), smallest modal value for
frequency ties, population-moment definitions of skewness and kurtosis, and
Jarque–Bera statistic `n/6 * [skew**2 + (kurtosis-3)**2/4]` with a chi-square
2-DOF asymptotic p-value. Confidence intervals use SciFort normal or Student
`t` quantiles. Defaults are `alpha=0.05`, `use_t=.false.`, and percentile
levels `[1,5,10,25,50,75,90,95,99]` in percent. Requested levels must be
unique and strictly between 0 and 100; they are sorted in the output.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : describe, descriptive_stats_results

type(descriptive_stats_results) :: summary
real(real64) :: observations(4,2)
! Fill observations with rows as observations and columns as variables.
summary = describe(observations, alpha=0.05_real64, use_t=.true., &
                   percentiles=[25.0_real64, 50.0_real64, 75.0_real64])
if (summary%status /= 0) error stop 'Description failed'
print *, summary%mean, summary%std, summary%lower_ci
print *, summary%percentile_values
```

Runnable example: `example/descriptivestats_example.f90`.

## Reference testing and build verification

The independent Python generator, `tools/generate_descriptivestats_reference.py`,
constructs 180 deterministic numeric tables from **statsmodels 0.14.6** with
varying sample sizes, distributions, column counts, missing data, modes,
confidence levels, Student-versus-normal intervals and percentiles. The output
fixture is `test/fixtures/descriptivestats_reference.dat`. The matching
Fortran test is `test/test_descriptivestats.f90`.

- Both variants: 180/180 reference tables, 14,477 checks each.
- Maximum normalized absolute discrepancy `1.45461e-14` each.
- Both variants: 144 portable and 145 BLAS/LAPACK library modules compiled.
- Both variants: 401/401 example/test Fortran sources compiled.
- Both variants: 12 retained runtime test programs passed (regression,
  moment helpers, inter-rater agreement, discretized MLE and distribution,
  Edgeworth, Bernstein, empirical distribution, discrete GOF, power planning,
  Oaxaca and kernel regression). The new example also executes.
- GNU Fortran 14.2.0, `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=bounds -O0`.
- Native `fpm build` on Windows has not been run (`fpm` unavailable here).

Reproduce from either variant root:

```bash
python tools/verify_descriptivestats_gfortran.py --all
```

The optional `--reuse /path/to/verified/module_objects` skips compiling
unchanged modules, as in prior releases.

## Scope and limitations

This release covers **numeric** descriptive statistics. Python's pandas
DataFrame/Series interfaces, categorical columns (including categorical
frequencies/top levels) and tabular formatting are not yet translated.
Columns containing fewer than two valid observations return NaN for their
undefined dispersion and inference statistics; constant columns similarly
return NaN for standardized moments. The implementation uses quicksort for
numeric columns and computes only finite data after dropping NaNs.

Do not infer that any native Windows or FPM build passed from these GNU
Fortran source-level checks.

## Suggested next algorithms

Continue with a new, previously missing family of statsmodels algorithms,
instead of polishing descriptive-statistics report formatting. Potential
candidates include selected multivariate hypothesis tests or time-series
forecast-error evaluation not already exposed in this port.
