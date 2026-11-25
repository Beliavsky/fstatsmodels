# Build verification — fstatsmodels v0.225.0

Environment: Linux, GNU Fortran with Fortran 2018 mode,
Python statsmodels 0.14.6, NumPy. Windows FPM was not available.

## New model checks

- The deterministic Python reference suite contains **48** simulated systems.
- `test_sem2sls` passed **94,932** scaled numerical comparisons against the
  Python `statsmodels.sandbox.sysreg.Sem2SLS` coefficients and independently
  calculated first-stage, prediction, and covariance metrics.
- Maximum scaled numerical error: **6.4837e-14** (tolerance 1e-7).
- Invalid argument dimensions, non-finite instruments, rank-deficient
  instruments, and mismatched prediction dimensions are rejected.
- `example/sem2sls_example.f90` compiled, linked and ran successfully.
- The new module also compiled under `-std=f2018 -O3 -march=native -Wall
  -Wextra -Werror=implicit-interface -Werror`, with no warnings.

## Complete package checks

- `python tools/verify_sem2sls_gfortran.py --all --jobs 8`:
  **181 library source units and 475 test/example sources compiled** with
  `-fcheck=all` and `-Werror=implicit-interface`.
- `python tools/verify_sem2sls_regressions.py`:
  **15 selected earlier-release runtime suites passed**, including GEE,
  AR moment estimators, Burg, kernel regression, conditional KDE, GLMs,
  SUR, MNLogit, Student-t regression, generalized Poisson, elastic net,
  GLM influence, and robust-scale regression.
- Existing linked library emits a pre-existing executable-stack warning
  from `count_restricted.o`.
- No new external numerical dependencies.

## Not verified

- Native Windows `fpm build` / `fpm test` (FPM not installed here).
- The complete historical runtime suite (all sources compiled, but only
  selected existing test executables were run).
- Cross-equation efficient 3SLS or heteroskedasticity-robust IV inference.
