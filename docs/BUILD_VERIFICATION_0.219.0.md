# v0.219.0 — Build and numerical verification

**Environment:** Linux GNU Fortran 14.2.0, Python statsmodels 0.14.6.

- `tools/generate_ar_moment_reference.py`: generated **160** deterministic
  AR time-series reference datasets, verifying Python Durbin–Levinson
  against its independent Yule–Walker solver interface.
- Focused Fortran numerical checks: **160/160 datasets, 35,971 scalar
  comparisons**, maximum scaled discrepancy **2.5408e-13**.
- `tools/verify_ar_moment_estimators_gfortran.py --all --jobs 5`:
  **175/175 library source units**, including the umbrella `statsmodels`
  module, and **463/463 test/example source files** compiled under
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0` from a new build directory; the initial
  command reached unit 143 before an execution limit, and subsequent
  invocations resumed from the compiled objects.
- `test_ar_moment_estimators` and `ar_moment_estimators_example` each
  compiled, linked, and executed against the fully built library.
- `tools/verify_ar_moment_regressions.py`: **13/13** previous runtime
  suites passed: PACF Burg, existing Levinson–Durbin, ARIMA,
  Hannan–Rissanen, ARMA order selection, NB GLM, Bayesian mixed GLM VB,
  power GLMs, SUR, MNLogit, Student-t regression, generalized Poisson,
  elastic net.
- The new source compiles at `-O3 -march=native -Wall -Wextra`
  with `-Werror=implicit-interface`, without warnings.
- Linker emits an existing executable-stack warning for
  `count_restricted.o`; this source is unchanged by v0.219.0.

No native Windows `fpm build` / `fpm test` was run: FPM was not installed.
The complete legacy runtime suite was **not** run; compilation of every
legacy test/example source and the 13 selected runtime suites did pass.
