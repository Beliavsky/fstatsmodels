# Build verification — fstatsmodels v0.230.0

Date: November 25, 2026. GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- Reused the successful v0.229.0 clean library build for unchanged source
  units and recompiled the modified `kernel_survival.f90` and
  `statsmodels.f90` with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- All **485 test and example source files** were recompiled against the
  updated 185-unit library.
- The updated `kernel_survival.f90` separately compiled without
  diagnostics with `-std=f2018 -O3 -march=native -Wall -Wextra -Werror`.
- The new cumulative-incidence test and example linked and ran. All
  **72 reference datasets (36 Python and 36 independent)** passed
  **74,170 numerical comparisons**, with maximum scaled error
  `1.871085e-9`. The test also checked probability conservation,
  monotonicity, permutation/cause-label invariance, cutoff behavior and
  invalid inputs.
- Seven earlier linked runtime regression suites passed: `test_duration`,
  `test_cumincidence`, `test_kernel_survival`, `test_mle_influence`,
  `test_glm_influence`, `test_armax_gls`, and `test_feasible_gls`.

This was an incremental library build, not a fresh full library rebuild.
The full historical runtime suite and Windows/FPM builds were not run.
The existing unrelated executable-stack linker warning from
`count_restricted.o` remains. For a fresh dependency-ordered GNU Fortran
build and the same selected runtime checks, use the following verifier
with a new build directory:

```sh
python tools/generate_kernel_cumincidence_reference.py
python tools/verify_kernel_cumincidence_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_kernel_cumincidence
fpm run --example kernel_cumincidence_example
```
