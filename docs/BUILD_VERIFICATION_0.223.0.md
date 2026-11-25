# Build verification — fstatsmodels v0.223.0

Environment: GNU Fortran on Linux, Python statsmodels 0.14.6 and SciPy for
reference fixture generation. Native Windows FPM execution has not been run.

## Focused numerical verification

- `test/test_extreme_value_copula.f90`: **72/72** reference copula models;
  3,744 bivariate points and **30,035** scaled numerical comparisons passed.
- Maximum relative-scaled discrepancy (`abs(got-ref)/(1+abs(ref))`):
  **9.2128e-15**.
- Six pseudo-MLE benchmark datasets passed against SciPy's independent
  parameter optimization to 2e-3 in log likelihood.
- Constructor validation and independence limiting cases passed.
- `example/extreme_value_copula_example.f90` compiled, linked and executed.
- New module compiles with `-std=f2018 -O3 -march=native -Wall -Wextra
  -Werror=implicit-interface -fcheck=all` with no warnings.

## Whole-project integration

- `python tools/verify_extreme_value_copula_gfortran.py --all --jobs 8`:
  **PASS: all 179 library units and 471 test/example sources compiled from source**
  in GNU Fortran 2018 mode with runtime checks and implicit-interface errors.
- `python tools/verify_extreme_value_copula_regressions.py`:
  **PASS: 14 previous runtime test suites** (AR moment estimators, Burg AR,
  PACF Burg, kernel regression, conditional KDE, fixed-alpha NB GLM,
  power-variance GLMs, SUR, MNLogit, Student-t regression, generalized Poisson,
  elastic net, GLM influence, and robust scale).
- The new source was independently compiled with strict optimized warnings
  (`-O3 -march=native -Wall -Wextra -Werror=implicit-interface`) without
  compiler warnings.
- Whole-library linking emits an existing executable-stack warning from
  `count_restricted.o`, unrelated to the new copula module. It does not cause
  compilation or runtime test failure.

The complete historical runtime suite and native Windows FPM execution remain
unverified, as for earlier releases. No additional external Fortran numerical
libraries were required.
