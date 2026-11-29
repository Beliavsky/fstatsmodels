# Build verification: v0.257.0

GNU Fortran 14.2.0 on Linux; statsmodels 0.14.6, SciPy 1.17.0.

- Clean dependency-ordered compilation of all 191 library source units:
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`.
- All 539 test and example source files compiled. The new test and example
  ran successfully via the public `statsmodels` module.
- Independent reference generation completed for 80 datasets, including
  112 direct statsmodels statistic/p-value/df cross-checks (56 fitted
  datasets, two covariance conventions per dataset).
- The final test, including a 30,000-observation analytical example and
  separated alternative, passed 25,360 numerical/validation checks in
  both checked and optimized builds. Maximum scaled error was
  1.041267e-12, measured as abs(actual-reference)/(1+abs(reference)).
  Before adding the large analytical cases, the 25,351 checks had maximum
  scaled error 1.248387e-13.
- The new module and final test compiled with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror -Wno-compare-reals
  -Wno-maybe-uninitialized -fcheck=all`; unchanged dependency objects
  were from the checked build. The optimized test passed the same suite.
- All six selected previous runtime suites passed: glm, discrete,
  binary_marginal_effects, probit_regularized, glm_influence, glm_constrained.
- No new external dependencies. Native Windows FPM execution and the full
  historical runtime suite were not run. The existing GNU Fortran linker
  warning for executable stacks in internal-procedure callbacks remains.
