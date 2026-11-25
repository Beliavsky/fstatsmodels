# v0.218.0 Build and numerical verification

Environment: Linux, GNU Fortran, Python statsmodels 0.14.6.

- Ran `tools/generate_burg_ar_reference.py`: **96** reference datasets.
- Ran `tools/verify_burg_ar_gfortran.py --all` with previously compiled and
  unchanged source objects from v0.217.0 and freshly compiled changed units:
  **174/174 library source units** and **461/461 test/example sources**
  present and compile; changed umbrella modules, the new Burg source,
  new test and example were built against the updated module interfaces.
- Standalone `test_burg_ar` compiled, linked, and ran:
  **19,500 comparisons**, maximum scaled difference **5.0104e-14**.
- Standalone `burg_ar_example` compiled, linked, and executed.
- Ran `tools/verify_burg_ar_regressions.py`: **13/13** representative previous
  runtime suites passed (PACF Burg, Levinson–Durbin, ARIMA, Hannan–Rissanen,
  ARMA order selection, negative-binomial GLM, Bayesian mixed GLM VB,
  power GLMs, SUR, multinomial logit, Student-t regression,
  generalized Poisson, elastic net).
- New source compiled with `-O3 -march=native -Wall -Wextra`
  and `-Werror=implicit-interface` without warnings.

The build check reused compiled unchanged units from the preceding clean
v0.217.0 build. A fully from-scratch compilation for v0.218.0 has not yet
been claimed here. FPM is not installed in the testing environment, so
native Windows `fpm build`, `fpm test`, and the complete historical runtime
suite were not run.
