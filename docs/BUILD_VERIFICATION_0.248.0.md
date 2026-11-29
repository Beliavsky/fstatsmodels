# Build verification: v0.248.0

Environment: Linux x86-64, GNU Fortran 14, Python statsmodels 0.14.6,
SciPy 1.17.0. No new external Fortran dependencies.

## Reference generation

`python tools/generate_hurdlep_reference.py` generated 27 datasets (three
for each of the nine independent Poisson/NB1/NB2 gate/count combinations).
All 27 independently optimized likelihoods had interior solutions and
positive-definite observed information. Six shared-design/no-offset cases
agreed directly with the statsmodels hurdle component fits; nine NB1 gate
cases also agreed with an equivalent complementary log-log GLM. For the
remaining cases the independent likelihood, score and moment calculations
provide the references.

## Fortran tests

- Optimized focused test, `-O2 -fcheck=all`: 27/27 cases, 1,018,459
  scalar checks, maximum scaled error 2.71744e-8. This run excluded the
  expensive parametric LR bootstrap, which was included in the integrated
  run below.
- Clean GNU Fortran compilation of all 187 library source units, followed
  by an incremental rebuild of hurdle, count comparison and the public
  statsmodels module after correcting legacy result-object power inference.
- Final `python tools/verify_hurdlep_gfortran.py --all --regressions --jobs 4`
  completed successfully. All 521 test/example sources compiled; the
  integrated hurdle-P test passed 27/27 datasets and 1,018,459 scalar checks
  (maximum scaled error 2.7174337224877831e-8). It also passed the 19-replicate
  NB1/NB1 parametric LR bootstrap, the model-comparison, alias and
  identification checks, and simulations of 100,000 observations in each
  of the four NB1/NB2 configurations. The example ran successfully.
- The modified hurdle module passed optimized `-O3 -march=native -Wall
  -Wextra -Werror` compilation with the established real-comparison,
  integer-division and allocatable-uninitialized warning exceptions.
- All ten selected earlier runtime suites passed in the final integrated
  build: zinbp, zero_inflated, negative_binomial_p, truncated_negbin,
  count_sandwich, count_cluster, count_joint_margins, count_parametric,
  hurdle, and hurdle_zero_nb. The older marginal-effect test initializes
  result objects directly; count power now follows the legacy model name
  and missing NB gate power defaults to NB2 for those objects.

Native Windows FPM and the complete historical runtime suite were not
executed. The existing executable-stack linker warning for the internal
procedure callbacks in count_restricted.o remains. There is no guarantee
of cross-version checkpoint compatibility or global maximum attainment.
