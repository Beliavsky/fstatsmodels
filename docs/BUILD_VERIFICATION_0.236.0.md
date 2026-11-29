# Build verification — fstatsmodels v0.236.0

November 25, 2026; GNU Fortran 14.2.0 on Linux, statsmodels 0.14.6,
SciPy 1.17.0.

- All **81 reference cases** and **6,479 scalar comparisons** passed in
  both the full-library runtime-checked build and a focused optimized build.
  Maximum scaled numerical discrepancy over all scalar comparisons:
  `1.7156e-6`; all interval endpoints passed the stricter `2e-7` scaled
  tolerance. The tests check endpoint probabilities, moment reconstruction,
  likelihood-ratio feasibility, affine/order invariance, nested intervals,
  small scales, invalid inputs and the interior maximum for binary variance.
- The focused module, test and example passed strict compilation with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror
  -ffpe-trap=invalid,zero,overflow -fcheck=all`.
- All **185 library units** and **497 test/example sources** compiled
  with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. The library was built from a clean directory
  and the final two-point-support fix was recompiled incrementally.
- The reference generator computes independent endpoints using SLSQP,
  primal KKT refinement, and a trust-constr fallback, testing 16 samples
  across five functionals and a separate binary-support variance case.
  **57 of the 80 regular cases** also agree with direct statsmodels
  confidence intervals (maximum scaled endpoint discrepancy `8.75845e-8`).
  Two upstream skew intervals fail with NaN; one other skew, four kurtosis,
  and all sixteen correlation intervals differ numerically. These upstream
  comparisons are not used as the sole numerical reference. The binary
  case uses the independent and analytic checks.

- Fourteen earlier runtime regression suites passed: `test_emplike_shape`,
  `test_emplike`, `test_survival_inference`, `test_phreg_diagnostics`,
  `test_survdiff`, `test_phreg_regularized`, `test_duration`,
  `test_cumincidence`, `test_kernel_survival`, `test_kernel_cumincidence`,
  `test_mle_influence`, `test_glm_influence`, `test_armax_gls`, and
  `test_feasible_gls`.

The multistart nonlinear solver does not prove global optimality. FPM
was not installed; native Windows FPM execution and the entire historical
runtime suite were not verified. The executable-stack linker warnings
for internal callbacks in `emplike.o` and `count_restricted.o` remain.

```sh
python tools/generate_emplike_ci_reference.py
python tools/verify_emplike_ci_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_ci
fpm run --example emplike_ci_example
```
