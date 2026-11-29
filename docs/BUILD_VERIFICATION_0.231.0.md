# Build verification — fstatsmodels v0.231.0

Date: November 25, 2026. GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- Clean dependency-ordered build of all **185 library source units** with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`.
- All **487 test and example sources** compiled against the clean build.
- `src/duration.f90` compiled separately with `-std=f2018 -O3 -march=native
  -ffree-line-length-none -Wall -Wextra -Wno-compare-reals -Werror`, without
  diagnostics (real equality comparisons are used intentionally for event times
  and exact zeros, including preexisting comparisons).
- `test_phreg_regularized` and `phreg_regularized_example` linked and ran.
  **48 datasets (24 direct statsmodels and 24 independent optimization
  references) and 10,018 scalar comparisons** passed; maximum scaled error
  `1.65153e-8`. Tests also cover convergence, selected-model inference,
  rank-deficient ridge, p>n designs, and preservation after refit failure.

- Eight earlier runtime regression suites passed: `test_duration`,
  `test_cumincidence`, `test_kernel_survival`, `test_kernel_cumincidence`,
  `test_mle_influence`, `test_glm_influence`, `test_armax_gls`,
  and `test_feasible_gls`.

The full historical runtime suite and native Windows/FPM builds were not
run. FPM was not installed in the verification environment. The existing
unrelated linker warning about executable stack in `count_restricted.o`
remains. To reproduce the clean build, use a new build directory:

```sh
python tools/generate_phreg_regularized_reference.py
python tools/verify_phreg_regularized_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_phreg_regularized
fpm run --example phreg_regularized_example
```
