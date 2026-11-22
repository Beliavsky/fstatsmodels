# Statsmodels-to-Fortran v0.168.0 — Repeated-measures ANOVA (AnovaRM)

## New statistical algorithm

This version adds an independent Fortran implementation of the balanced
within-subject ANOVA from `statsmodels.stats.anova.AnovaRM`. It introduces a
new algorithm family rather than modifying previously completed estimators.
The implementation is in `src/anovarm.f90` in both source trees,
exported by both `statsmodels_anovarm` and the umbrella `statsmodels` module.

The generic function `anova_rm(y, subject, within, aggregate)` accepts:

- `y(:)` of type `real(real64)`, one observed response per row.
- `subject(:)` of type `integer`, subject identifiers (need not be sorted or consecutive).
- `within(:)` of type `integer` for a single within-subject factor, OR
  `within(:,:)` with shape `(nobs,nfactors)` for multiple factors. Each column
  contains arbitrary integer level identifiers.
- Optional `aggregate` of type `character`, default `'none'`. The value
  `'mean'` averages all observations sharing a subject and factor cell,
  matching Python `AnovaRM(..., aggregate_func='mean')`. Without aggregation,
  duplicate observations within a subject/cell are an error.

At least two subjects, at least two levels per factor, and a **complete**
subject-by-cell factorial design are required. Up to six factors and 4,096
factorial cells are supported, subject to a projection-array memory limit.
Unbalanced replicated raw measurements may be averaged using `'mean'`; every
subject must still have at least one measurement in every cell.

The `anova_rm_results` type contains:

- `status` (0=success, 1=invalid input, 2=zero error variance) and `message`.
- `nobs`, `n_subjects`, `n_cells`, `n_factors`, and `levels(:)`.
- `effect_mask(:)` identifying each main effect or interaction by bitmask.
  Factor 1 corresponds to bit 0, factor 2 to bit 1, etc.; masks are ordered
  from 1 through `2**n_factors-1`.
- `f_value(:)`, `p_value(:)`, `df_num(:)`, `df_den(:)`, `ss_effect(:)`,
  and `ss_error(:)`.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : anova_rm, anova_rm_results
type(anova_rm_results) :: fit
real(real64) :: outcome(24)
integer :: participants(24), factors(24,2)
! Fill outcome, participants and the two factor columns for a complete design.
fit = anova_rm(outcome, participants, factors)
if (fit%status /= 0) error stop 'ANOVA failed'
print *, fit%effect_mask, fit%f_value, fit%p_value
```

For two factors, masks 1, 2, and 3 represent factor A, factor B and A:B.
An actual runnable example is in `example/anovarm_example.f90`.

## Implementation

A multiway *orthogonal contrast decomposition* replaces the large OLS design
matrix of Python `AnovaRM`. For each subject, factorial marginal means are
computed and a Moebius (inclusion-exclusion) transform isolates each subset
of factors. The effect sum of squares is the squared norm of the cross-subject
mean contrast, multiplied by the subject count. The denominator is the
subject-by-effect interaction sum of squares. Degrees of freedom are:

- Numerator: product of `(number_of_levels - 1)` over factors in the effect.
- Denominator: `(number_of_subjects - 1) * numerator_df`.

Upper-tail F probabilities use the existing `statsmodels_power` implementation.
This algebra gives the same ANOVA tests as fully balanced sum-coded OLS and
avoids a new linear-algebra dependency.

## Verification

`tools/generate_anovarm_reference.py` generates
`test/fixtures/anovarm_reference.dat` from **Python statsmodels 0.14.6**,
including randomly ordered, nonconsecutive subject/factor labels, 1-, 2-, and
3-factor designs, main effects, interactions, and repeated measurements
aggregated by mean. `test/test_anovarm.f90` runs 102 reference datasets,
1,370 quantitative and interface comparisons, plus invalid-input tests.

Run from **either** FPM package root:

```sh
python tools/generate_anovarm_reference.py
python tools/verify_anovarm_gfortran.py
```

The verification script compiles the complete source tree with GNU Fortran
14.2.0, `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=bounds -O0`, links and runs the test through the umbrella module,
then runs the example plus existing one-way ANOVA and TSA tests.

Results for both variants:

| Validation | Portable | Original (BLAS/LAPACK) |
|---|---:|---:|
| All source modules compiled | 127/127 | 128/128 |
| New Python reference cases passed | 102/102 | 102/102 |
| New ANOVA checks passed | 1,370 | 1,370 |
| Maximum scaled discrepancy | 1.94e-13 | 1.94e-13 |
| Existing one-way ANOVA suite | passed (1,110 cases) | passed (1,110 cases) |
| Existing TSA suite | passed | passed |
| Retained regression/time-series suites | 20/20 | 20/20 |

These results were measured on Linux. `fpm build` itself and native Windows
compilation were not tested because FPM is unavailable in this environment.

## Scope and limitations

This matches the **balanced within-subject** functionality in Python
`AnovaRM`; it is not a general-purpose mixed-model ANOVA implementation.
Between-subject effects, Greenhouse–Geisser/Huynh–Feldt sphericity
corrections, missing cells, arbitrary missing data, named DataFrame factor
columns, and other aggregators besides the mean are not implemented.
A degenerate zero subject-by-effect residual variance returns status 2.

## Recommended next algorithm

Implement `statsmodels.stats.anova.anova_lm` for general linear models,
starting with Type I/II/III sums of squares and interaction hypotheses.
That would complement `AnovaRM` and existing one-way ANOVA with a distinct
family of between-subject and unbalanced-model algorithms.
