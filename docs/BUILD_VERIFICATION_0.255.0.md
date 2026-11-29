# Build verification: v0.255.0

GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- Dependency-ordered compilation of all 189 library source units in a fresh
  build directory, with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. The discrete module was rebuilt after a final
  change allowing predictions from a retained penalized fit after refit failure.
- All 535 test and example source files compiled; the new public-interface test
  and example ran successfully.
- 48 fitted-model references and 44 high-precision tail references passed,
  with 62,148 numerical and validation checks and maximum scaled error
  5.114570e-9 (abs(actual-reference)/(1+abs(reference))).
- All 48 independent Python likelihood, score and information comparisons with
  statsmodels passed; 14 of 14 direct statsmodels LASSO fits matched.
- Recompiled the shared elastic-net solver, binary margins and discrete modules
  with `-O3 -march=native -fcheck=all -Werror=implicit-interface`, linked the
  test to the remaining previously compiled library units, and reran all new
  checks: 62,148 passed, max scaled error 5.114570e-9.
- Five earlier runtime suites passed: discrete, binary_marginal_effects,
  conditional_regularized, mnlogit_regularized, glm.

The native Windows FPM build and the complete historical runtime suite were
not run. The existing GNU Fortran executable-stack warning for procedure
callbacks remains. No global separation diagnostic or selection-adjusted
inference has been added.
