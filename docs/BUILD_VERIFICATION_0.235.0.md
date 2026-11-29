# Build verification — fstatsmodels v0.235.0

November 25, 2026; GNU Fortran 14.2.0 on Linux, statsmodels 0.14.6.

- Clean dependency-ordered compilation of all **185 library source units**
  with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`.
- All **495 test and example sources** compiled.
- `test_emplike_shape` and `emplike_shape_example` linked and ran with the
  full library. All **96 reference cases** and **4,979 scalar comparisons**
  passed, with maximum scaled numerical discrepancy `8.5810e-8`.
- Focused `src/emplike.f90`, test and example compiled with `-std=f2018 -O3
  -march=native -Wall -Wextra -Werror -ffpe-trap=invalid,zero,overflow
  -fcheck=all` and the test and example ran successfully; the same 4,979
  comparisons passed.
- Independent references use constrained SLSQP in probability coordinates;
  94 cases also agree with statsmodels on positively rescaled input.
  The remaining two use the independent reference. The reference generator
  reports the upstream comparison results. All 90 previous empirical
  likelihood reference cases also passed.
- Thirteen earlier runtime regression suites passed: `test_emplike`,
  `test_survival_inference`, `test_phreg_diagnostics`, `test_survdiff`,
  `test_phreg_regularized`, `test_duration`, `test_cumincidence`,
  `test_kernel_survival`, `test_kernel_cumincidence`, `test_mle_influence`,
  `test_glm_influence`, `test_armax_gls`, `test_feasible_gls`.

FPM was not installed. Native Windows/FPM execution and the entire
historical runtime suite were not verified. The existing executable-stack
linker warnings for `emplike.o` (internal procedure callbacks) and
`count_restricted.o` remain. Multistart profiling does not guarantee a
global optimum for every possible sample; see the continuation notes.

Reproduction:

```sh
python tools/generate_emplike_shape_reference.py
python tools/verify_emplike_shape_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_shape
fpm run --example emplike_shape_example
```
