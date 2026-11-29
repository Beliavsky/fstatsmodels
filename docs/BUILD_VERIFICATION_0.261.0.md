# Build verification: v0.261.0

Verified on GNU Fortran 14.2.0, Linux x86-64.

- All 194 library source units compiled in a fresh build directory with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`. The new module and public umbrella module were rebuilt
  after the final active-face polishing changes. The verification script now
  also checks dependency object timestamps for incremental builds.
- All 547 test and example source units compiled; the new test and example
  linked and ran through the public `statsmodels` interface.
- 54 independent reference fits, 7,899 scalar comparisons, maximum scaled
  discrepancy 1.5789e-7 (`abs(actual-reference)/(1+abs(reference))`). References
  were computed by HiGHS linear programming and SLSQP with active-face
  polishing, and independently verified by dual certificates. Six L1 fits
  also agree with scikit-learn QuantileRegressor. There is no corresponding
  regularized QuantReg estimator in statsmodels 0.14.6 for direct comparison.
- Reference and analytical tests cover L1, ridge, elastic net, coefficient-
  specific penalties, selected refits, 12 wide designs, exact interpolation,
  alternative starting values, rho changes, a 30,000-observation exact-fit
  case, quantiles 0.001 and 0.999, extreme predictor and response scaling,
  duplicate unpenalized columns, zero response/design, empty selection,
  invalid arguments and iteration limits. Two additional fixtures cover a
  slow unpenalized quantile fit and its use as a selected-model refit.
- The final new module compiled with `-O3 -march=native -Wall -Wextra -Werror`
  and the direct-module optimized test passed with `-fcheck=all
  -ffpe-trap=invalid,zero,overflow`, the same 54 cases, 7,899 comparisons
  and maximum discrepancy. The optimized example also ran successfully.
- Six earlier runtime suites passed: square-root LASSO (48 cases, 10,876
  checks), quantile regression, elastic net (36 cases, 5,640 checks),
  regularized power GLMs (48 cases, 18,143 checks), linear regression and
  constrained GLMs (64 cases, 42,026 checks).

Reproduction:

```
python tools/generate_quantile_regularized_reference.py
python tools/verify_quantile_regularized_gfortran.py --all --regressions --jobs 4
```

FPM itself and native Windows execution were unavailable. The full historical
runtime suite was not run. Existing executable-stack linker warnings from
internal procedure callbacks remain (e.g. `glm_power_enet.o`).
