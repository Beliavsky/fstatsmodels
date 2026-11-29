# Build verification — fstatsmodels v0.229.0

Date: November 25, 2026. GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- A clean dependency-ordered compilation of all **185 library source units**
  succeeded with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`.
- All **483 test and example source files** compiled against that library.
- `kernel_survival.f90` independently compiled with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror` without diagnostics.
- The new `test_kernel_survival` and `kernel_survival_example` linked and
  executed with runtime checking. The reference test passed **36 upstream
  continuous-time datasets and 12 independent grouped-tie datasets**,
  **13,358 comparisons**, maximum scaled discrepancy `7.889800e-10`.
- Six earlier runtime regression suites also passed: `test_duration`,
  `test_cumincidence`, `test_mle_influence`, `test_glm_influence`,
  `test_armax_gls`, and `test_feasible_gls`.

The linker reports an existing executable-stack warning from
`count_restricted.o`; this is unrelated to the new module. The entire
historical runtime test suite was not run. FPM and native Windows were
not available in this environment; the GNU Fortran verifier is provided
as a reproducible substitute for the selected checks.

```sh
python tools/generate_kernel_survival_reference.py
python tools/verify_kernel_survival_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_kernel_survival
fpm run --example kernel_survival_example
```
