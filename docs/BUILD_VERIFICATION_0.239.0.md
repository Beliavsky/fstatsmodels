# Build verification — v0.239.0

Environment: GNU Fortran 14.2.0 on Linux, Python statsmodels 0.14.6.
No additional package dependencies. FPM is not installed in the verification
container; native Windows execution was not tested.

## Verification completed

- Regenerated the independent primal reference fixtures: 36 fits, 46 slope
  tests and 12 confidence intervals (94 total). Python comparisons: 18
  stochastic fits, 34 upstream-convention tests, and six stochastic intervals.
- Optimized isolated module/test build with `-std=f2018 -O3 -march=native
  -Wall -Wextra -Werror -fcheck=all -ffree-line-length-none`.
  All 94 cases and 7,553 numerical/validation checks passed; maximum
  scaled error 1.4492e-7.
- Clean full dependency-ordered gfortran build with `-std=f2018 -O0
  -fcheck=all -fbacktrace -Werror=implicit-interface
  -ffree-line-length-none`: all 185 library units and all 503 test/example
  sources compiled. The integrated origin test passed 7,553 checks
  (maximum scaled error 1.3548e-7), and the example ran successfully.
- Ran all 17 selected earlier runtime suites: empirical likelihood AFT,
  ANOVA, CI, shape and base; survival inference; PHReg diagnostics,
  survdiff, PHReg regularized, duration, cumincidence, kernel survival,
  kernel cumulative incidence; MLE influence, GLM influence, ARMAX GLS,
  feasible GLS. All passed.

Reproduction:

```sh
python tools/generate_emplike_origin_reference.py
python tools/verify_emplike_origin_gfortran.py --all --regressions --jobs 4
```

For routine FPM use (not executed here):

```sh
fpm build
fpm test --target test_emplike_origin
fpm run --example emplike_origin_example
```

The full historical runtime suite was not executed. The pre-existing
executable-stack linker warning from internal-procedure callbacks remains
(`count_restricted.o` in the full build, `emplike.o` in the isolated build).
The nonlinear profile optimization is multistart, not globally certified.
