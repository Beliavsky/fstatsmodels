# Build verification — fstatsmodels v0.232.0

November 25, 2026; GNU Fortran 14.2.0 on Linux, statsmodels 0.14.6.

- Clean dependency-ordered build of all **185 library source units** using
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`.
- All **489 test and example sources** compiled against the clean build.
- `test_survdiff` and `survdiff_example` linked and executed. All **96 cases**
  (44 also directly compared with statsmodels) and **3,187 scalar comparisons**
  passed, with maximum scaled error `3.95745e-15` on the clean build.
- `src/duration.f90` separately compiled with `-std=f2018 -O3 -march=native
  -ffree-line-length-none -Wall -Wextra -Wno-compare-reals -Werror` without
  diagnostics. The focused optimized test passed all 96 cases, with maximum
  scaled error `1.79884e-15`. Exact real equality intentionally groups tied
  observation times.
- Nine earlier runtime regression suites passed: `test_phreg_regularized`,
  `test_duration`, `test_cumincidence`, `test_kernel_survival`,
  `test_kernel_cumincidence`, `test_mle_influence`, `test_glm_influence`,
  `test_armax_gls` and `test_feasible_gls`.
- Both updated focused shell scripts (`verify_duration_gfortran.sh` and
  `verify_duration_gee_gfortran.sh`) passed, including their examples and
  GEE regression checks.

Native Windows/FPM and the complete historical runtime suite were not run.
FPM was not installed in this environment. The existing unrelated linker
warning about the executable stack in `count_restricted.o` remains.

To reproduce:

```sh
python tools/generate_survdiff_reference.py
python tools/verify_survdiff_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_survdiff
fpm run --example survdiff_example
```
