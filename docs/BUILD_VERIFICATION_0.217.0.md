# v0.217.0 — GNU Fortran verification report

## Environment

- GNU Fortran (`gfortran`), Linux, `-std=f2018` and
  `-Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- Reference data from Python statsmodels 0.14.6, NumPy, and SciPy.
- The new module additionally compiled with `-O3 -march=native -Wall -Wextra`
  and `-Werror=implicit-interface` without warnings.
- `fpm` was unavailable; native Windows FPM execution was not attempted.

## New algorithm tests

- 48 of 48 reference datasets passed.
- 12,517 numerical comparisons passed; max scaled discrepancy 4.6332e-8.
- New test and example compile, link and execute through `use statsmodels`.
- Negative/zero dispersion, negative exposure, fractional frequency weights,
  negative analytic variance weights, bad offset shape, invalid iteration
  limits and invalid prediction exposure were rejected.

## Integration checks

- 173 library units compiled (including the new module and umbrella exports).
- 459 test/example sources compiled.
- 15 selected older-release numerical suites compiled, linked and executed:
  `test_bayes_mixed_glm`, `test_bayes_mixed_glm_vb`, `test_glm`,
  `test_glm_power`, `test_generalized_poisson`, `test_truncated_negbin`,
  `test_elastic_net`, `test_nonlinear_ls`, `test_zigp`,
  `test_treatment_effects`, `test_sur`, `test_mnlogit`, `test_gp_exact`,
  `test_gp_projected`, `test_truncated_generalized_poisson`.
- A pre-existing `count_restricted.o` linker warning about an executable
  stack can still appear. This source module does not introduce it.
- The complete historical runtime suite remains unverified.

## Reproduction

```bash
python tools/generate_glm_negative_binomial_reference.py
python tools/verify_glm_negative_binomial_gfortran.py --all
python tools/verify_glm_negative_binomial_regressions.py
```

```bash
fpm build
fpm test --target test_glm_negative_binomial
fpm run --example glm_negative_binomial_example
```
