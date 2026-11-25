# v0.221.0 — Build and numerical verification

**Environment:** Linux GNU Fortran (`gfortran`), Python statsmodels 0.14.6,
NumPy and SciPy. This report describes checks actually run for v0.221.0.

## New robust-scale algorithms

- Python reference generator: `tools/generate_robust_scale_reference.py`.
  **80** deterministic reference cases with varied contamination, sample sizes,
  scale, fixed/estimated Huber location, tuning constants, and residual degrees
  of freedom, generated from statsmodels 0.14.6.
- Fortran test: `test/test_robust_scale.f90` against
  `test/fixtures/robust_scale_reference.dat`. **80/80** cases and **641**
  scalar comparisons passed, including explicit invalid-input tests.
- Maximum scaled discrepancy
  `abs(Fortran-Python)/(1+abs(Python))`:
  **2.7663e-16**.
- Example `example/robust_scale_example.f90` compiled, linked, executed and
  printed location/scale for the outlier-heavy chemistry example.

## Clean compilation and regression checks

- `python tools/verify_robust_scale_gfortran.py --all --jobs 8`:
  **177/177** library source units compiled from scratch using
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. All **467/467** test/example source files
  passed separate compilation checks. The new test and example were linked
  and executed successfully against the complete library.
- `python tools/verify_robust_scale_regressions.py`:
  **12/12** older numerical suites passed: Durbin–Levinson/Yule–Walker,
  Burg AR and Burg PACF, kernel regression and conditional KDE, fixed-dispersion
  NB GLM, power-variance GLMs, SUR, MNLogit, Student-t regression,
  generalized Poisson regression, and elastic-net regression.
- `src/robust_scale.f90` also compiled cleanly with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror=implicit-interface`.
- No additional runtime dependencies were introduced.

## Remaining unverified checks and warnings

- Native Windows `fpm build` and `fpm test` were not run because FPM was
  unavailable on the Linux runner.
- This checks compilation of all historical test/example sources, not the
  execution of the entire historical runtime suite.
- The linker emitted an existing `count_restricted.o` executable-stack
  warning from unchanged code; it did not prevent tests or examples from running.
