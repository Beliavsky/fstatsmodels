# Statsmodels → Fortran continuation v0.87.0

Date: 2026-11-15. Previous release: [`CONTINUATION_0.86.0.md`](CONTINUATION_0.86.0.md).

## New family: `statsmodels.stats.power`

This release adds a **standalone, dependency-free Fortran 2008** module,
`src/power.f90`, exporting the following functions through the
public `statsmodels` module in both FPM package variants.

| Fortran procedure | Python statsmodels counterpart | Method |
|---|---|---|
| `ttest_power(effect_size, nobs, alpha, df, alternative)` | `TTestPower.power` | One-sample/paired noncentral t-test |
| `ttest_ind_power(effect_size, nobs1, alpha, ratio, df, alternative)` | `TTestIndPower.power` | Pooled-variance independent t-test |
| `normal_power(effect_size, nobs, alpha, alternative, sigma)` | `normal_power` | Normal approximation, optional alternative/null SD ratio |
| `normal_ind_power(effect_size, nobs1, alpha, ratio, alternative, ddof)` | `NormalIndPower.power` | Independent normal z-test, including ratio=0 for one-sample |
| `ftest_power(effect_size, df2, df1, alpha, ncc)` | `ftest_power` | Noncentral F-test with denominator/numerator df |
| `ftest_anova_power(effect_size, nobs, alpha, k_groups)` | `FTestAnovaPower.power` | Balanced one-way ANOVA with total sample size `nobs` |
| `gof_chisquare_power(effect_size, nobs, alpha, n_bins, ddof)` | `statsmodels.stats.gof.chisquare_power` | Noncentral chi-square goodness-of-fit power |

All numeric scalars except `k_groups`, `n_bins`, `ncc`, and `ddof` are `real(real64)`;
`ddof` in `normal_ind_power` is `real(real64)`. Valid alternatives are
`'two-sided'`, `'2s'`, `'larger'`, and `'smaller'`. Sign of `effect_size`
matters for one-sided tests. `alpha` must lie strictly in `(0,1)` and sample
sizes/degrees of freedom must be positive. On invalid numeric input, the
power functions return IEEE quiet NaN instead of silently using a different
model or terminating the program. These are pure functions.

### Sample-size solvers

The following procedures return `type(power_result)` with `status=0` on
success, `value` containing the **continuous**, unrounded sample size (or
F-test denominator df), `achieved_power`, `target_power`, `iterations`, and a
human-readable `message`:

- `tt_solve_power(effect_size, target_power, alpha, alternative)` returns one-sample `nobs`.
- `tt_ind_solve_power(effect_size, target_power, alpha, ratio, alternative)` returns first-group `nobs1`; second-group size is `ratio*nobs1`.
- `zt_ind_solve_power(effect_size, target_power, alpha, ratio, alternative, ddof)` returns first-group `nobs1`. `ratio=0` selects the one-sample normal test.
- `ftest_anova_solve_power(effect_size, target_power, alpha, k_groups)` returns **total** observations across all groups.
- `ftest_solve_df2(effect_size, target_power, alpha, df1, ncc)` returns denominator `df2`; implied `nobs=df2+df1+ncc`.
- `gof_chisquare_solve_power(effect_size, target_power, alpha, n_bins, ddof)` returns total observations.

All solvers use adaptive bracketing and bisection, with a hard upper search
bound of about 10 million observations or denominator degrees of freedom.
They reject unachievable target powers below the power at the minimum
admissible sample size, wrong-sign one-sided effects, and invalid group
counts. For whole-person design sizes, round the continuous `value` **up**
and recompute the achieved power at the rounded size. For group allocation
ratios, round both group sizes as appropriate.

The solver signatures above deliberately take a required `target_power`,
in contrast to Python's dynamically overloaded `solve_power` keyword interface
which solves whichever one argument is `None`. The first release solves for
sample size / `df2` only; unknown effect size, alpha, and allocation ratio
are not inverted yet.

### Numerical algorithms

- Normal power uses the standard normal CDF and a rational inverse-normal approximation.
- Student-t critical values are found by inverting the regularized incomplete beta.
- Noncentral t CDF and survival probabilities are computed with two gamma/Poisson-weighted
  regularized-beta series (including the signed odd term); the sign of the
  test statistic and noncentrality are handled with symmetry identities.
- Central F critical values use the regularized-beta CDF, and noncentral F
  survival probabilities use a Poisson mixture of central-beta tails.
- Chi-square critical values use the upper regularized incomplete gamma and
  noncentral chi-square uses a Poisson mixture of gamma tails.
- The Poisson mixture starts close to its mode for larger noncentralities,
  avoiding underflow from always beginning at j=0.

The implementation covers the parameter ranges in the tests, not arbitrary
extreme-precision tails or enormous noncentrality parameters. The numerical
methods do not rely on SciFort, LAPACK, NumPy, or additional external libraries.

**Statsmodels F-test naming:** In Python statsmodels **0.14.6** the low-level
function is `ftest_power(effect_size, df2, df1, alpha, ncc=1)`: **denominator
`df2` before numerator `df1`**, which is not the usual convention for F
tests. The Fortran function matches that order. For `FTestPower.solve_power`,
Python's legacy keyword names are confusing. To solve for denominator df,
its numerical reference is generated with `df_denom=df1` fixed and `df_num`
omitted; supplying `df_num=df1` instead fixes the wrong parameter.

**Chi-square ddof:** `statsmodels.stats.gof.chisquare_power` supports `ddof`;
`GofChisquarePower.power` in 0.14.6 ignores the supplied `ddof` and always
passes zero. The Fortran routine honors `ddof` as `df=n_bins-1-ddof`, matching
the documented low-level implementation. Reference fixtures with nonzero
`ddof` therefore use the low-level Python function.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : tt_ind_solve_power, ttest_power, power_result
implicit none
type(power_result) :: plan
plan=tt_ind_solve_power(0.5_real64,0.8_real64,0.05_real64,ratio=1.0_real64)
if (plan%status /= 0) error stop 'power planning did not converge'
print *, 'Required observations per group:', plan%value
print *, 'One-sample t-test power:', ttest_power(0.5_real64,40.0_real64,0.05_real64)
end
```

The full runnable program is in `example/power_example.f90`.

## Verification

From either FPM package root, run:

```bash
bash tools/verify_power_gfortran.sh
```

This builds the source and regression tests independently with
`gfortran -std=f2008 -O2 -fcheck=all -Werror=implicit-interface`, then builds a
minimal export module and runs the example. Reference fixtures in
`test/fixtures/power_reference.txt` were generated with **Python statsmodels
0.14.6** via `tools/generate_power_fixtures.py`. They compare explicit
Student-t dfs, unequal allocation ratios, variance corrections, one-sided
alternatives, fixed-parameter F/ANOVA/chi-square calculations, and sample-size
inversion. Very large noncentral-t reference configurations for which
statsmodels/SciPy return NaN are explicitly skipped by the fixture generator.

Maximum relative discrepancy for the numerical test fixture is dominated by
Python's root-solving tolerance (around 1.3e-7), not the direct power tests.
The standalone validation script uses a stricter tolerance for direct power
calculations than for root-inverted sample sizes.

This tests the new module and example without the legacy library's large
numerical dependencies. A clean `fpm test` across the entire project should
still be run on a machine with FPM and the required toolchain.

## Next family

Implement the **empirical likelihood** estimators in
`statsmodels.emplike`, or multivariate/repeated-measures procedures in
`statsmodels.stats`, to add another distinct statistical algorithm family.

## References

- https://www.statsmodels.org/v0.14.6/stats.html#power-and-sample-size-calculations
- https://www.statsmodels.org/v0.14.6/_modules/statsmodels/stats/power.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.power.TTestPower.power.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.power.FTestPower.power.html
