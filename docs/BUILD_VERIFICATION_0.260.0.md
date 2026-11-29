# Build verification: v0.260.0

Verified on GNU Fortran 14.2.0, Linux x86-64.

- All 193 library source units compiled in a fresh build directory with
  `-std=f2018 -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
  The modified square-root LASSO unit was rebuilt for the final checks.
- All 545 test and example sources compiled via the public umbrella module.
- The new test and example linked and ran successfully.
- 48 independent reference fits; 10,876 scalar comparisons; maximum scaled
  discrepancy 1.2747e-8 (abs(actual-reference)/(1+abs(reference))).
  Six exact-interpolation cases verified using linear programming; six
  additional wide designs with nonzero residual norm. All independent
  references have primal-dual certificates. Selected-model covariance was
  compared with statsmodels OLS. CVXOPT was unavailable, so no direct
  statsmodels square-root LASSO fits were run.
- Additional checks cover alternate initial conditions and ADMM penalties,
  30,000 observations, response scaling by 1e±40, predictor scaling by
  1e±30, duplicate unpenalized columns, failed refits, zero response,
  zero design, iteration limits and invalid input.
- The new module compiled with `-O3 -march=native -Wall -Wextra -Werror`;
  the optimized test linked against the checked library and ran with
  `-fcheck=all -ffpe-trap=invalid,zero,overflow`, with the same 48 cases,
  10,876 comparisons and maximum discrepancy.
- Earlier runtime suites passed: quantile regression, elastic net
  (36 cases, 5,640 comparisons), power-GLM regularization (48 cases,
  18,143 checks), OLS/WLS regression, constrained GLM (64 cases,
  42,026 checks).

Reproduce using:

```
python tools/generate_sqrt_lasso_reference.py
python tools/verify_sqrt_lasso_gfortran.py --all --regressions --jobs 4
```

The full historical runtime suite was not run. FPM itself and native
Windows execution were not available here. The existing executable-stack
linker warnings from internal callbacks remain; they were not introduced
by the new square-root LASSO implementation.
