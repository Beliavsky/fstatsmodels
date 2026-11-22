# Build and regression verification — v0.111.0 (2026-11-16)

## New inter-rater regression suite

Both package variants passed the strict standalone GNU Fortran build of
`src/inter_rater.f90`, the direct Python statsmodels 0.14.6
reference fixtures, validation cases, and example.

* Cohen's kappa: 381 fixtures, maximum scaled error 4.9189e-14.
* Fleiss / Randolph: 144 fixtures, maximum absolute error 1.2212e-15.
* Raw conversion: 100 fixtures, exact integer table and category matching.
* Explicit category counts, malformed inputs, degenerate estimates, and
  invalid weights: passed.
* Standalone flags: `-std=f2008 -O2 -fcheck=all -Wall -Wextra
  -Werror=implicit-interface`.

## Full library compilation / linking

Used `build_all_modules.py` to compile all source `.f90` modules in dependency
order with GNU Fortran, `-fcheck=all` and `-Werror=implicit-interface`, and
linked and executed examples using the complete `use statsmodels` umbrella.

* Portable: **82/82** source modules compiled; full-library distance,
  correlation-factor and inter-rater examples linked and ran, without
  BLAS/LAPACK. Uses `-std=f2008`.
* Original: **83/83** source modules compiled; the same three examples
  linked and ran with system BLAS/LAPACK. Uses `-std=f2018` because of
  existing NumPy-compatibility source (not required by the new module).

## Previous algorithms regression

All seven targeted shell verification suites passed in each package, **14/14**
combined: inter-rater, regularized SIR, classical SIR/PHD/SAVE, CORE,
regularized inverse covariance, correlation factors, and distance dependence.

**Limitations:** Actual `fpm build` on Windows was not executed; `fpm` is not
installed in this environment. The above tests demonstrate GNU Fortran
compilation and linking, not that the user's Windows toolchain is identical.
