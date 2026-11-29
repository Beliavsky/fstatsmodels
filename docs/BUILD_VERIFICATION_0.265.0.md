# Build verification for v0.265.0

Environment: GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6,
NumPy and SciPy for independent reference generation. No new Fortran
runtime dependencies.

## Executed checks

- `python tools/generate_gee_bias_reduced_reference.py`: PASS, 205
  observation-space leverage references and statsmodels covariance checks;
  24 of those are complete ordinary GEE fits using statsmodels.
- Focused checked build: PASS, 205 datasets, 8,066 numerical and validation
  checks; maximum scaled error 2.2995e-11.
- Focused optimized build (`-O3 -march=native -fcheck=all
  -ffpe-trap=invalid,zero,overflow`): PASS, the same 205 datasets and
  8,066 checks; maximum scaled error 2.2995e-11.
- Fresh library build using the dependency-ordered verification script:
  all 194 library sources compiled with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`. The initial
  integration invocation reached test linking before the new test file
  had been written; the completed test was then linked and run against
  the clean-built objects with the same flags.
- `python tools/verify_gee_bias_reduced_gfortran.py --all --regressions
  --jobs 4`: PASS, integrated new test, example, all 194 library units,
  all 555 test/example source compilations and nine earlier runtime suites.

Cases by working structure: independence 12; exchangeable 12; AR(1) 60;
nested 49; unstructured 36; stationary 36.

Earlier runtime suites passing: `test_gee_stationary`,
`test_gee_unstructured`, `test_gee_nested`, `test_gee`, `test_gee_ar1`,
`test_gee_regularized`, `test_categorical_gee`, `test_glm`, `test_glm_score`.

The existing executable-stack linker warning (including
`glm_power_enet.o`) remains. No claim is made that the full historical
runtime test suite was executed. FPM is not installed in this environment;
native Windows FPM execution has not been verified.
