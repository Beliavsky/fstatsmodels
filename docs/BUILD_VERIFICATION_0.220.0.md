# v0.220.0 — Build and numerical verification

**Environment:** Linux GNU Fortran, Python statsmodels 0.14.6.

- Python fixture generator: **48** deterministic two- and three-predictor
  reference cases with censoring weights, local-linear means, slopes,
  and cross-validated objectives.
- Standalone module test: **48/48** reference cases passed and **4,763**
  scalar numerical comparisons passed; maximum relative scaled discrepancy
  **5.0933e-13**. Single-predictor, local-constant and invalid-input cases
  also passed.
- The FPM package uses existing numerical routines without new external
  BLAS, LAPACK, or optimization library dependencies.

- `python tools/verify_censored_kernel_gfortran.py --all --jobs 6`:
  **176/176 library source units**, including `statsmodels` and
  `statsmodels_nonparametric`, and **465/465 test/example source files**
  compiled from a new build directory under
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`. The new test and example both linked and executed.
- `python tools/verify_censored_kernel_regressions.py`:
  **12/12** selected older runtime suites passed (Durbin-Levinson and
  Yule-Walker, Burg AR, Burg PACF, kernel regression, conditional KDE,
  fixed-dispersion NB GLM, power-variance GLMs, SUR, MNLogit, Student-t,
  generalized Poisson, and elastic-net regression).
- The new kernel module also compiled with
  `-O3 -march=native -Wall -Wextra -Wno-compare-reals
  -Werror=implicit-interface`. `-Wno-compare-reals` is appropriate because
  exact equality with an explicitly supplied censoring code is intentional.
- The linker reported an existing executable-stack warning originating
  in unchanged `count_restricted.o`.

Native Windows `fpm build` and `fpm test` were not run: FPM is not available
in this environment. The complete historical runtime suite has not been
run unless expressly stated otherwise.
