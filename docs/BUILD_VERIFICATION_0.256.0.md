# Build verification: v0.256.0

GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6 and SciPy 1.17.0.

- Clean dependency-ordered build of all 190 library source units, with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`.
- All 537 test and example source files compiled. The new reference test
  and example executed via the public `statsmodels` module.
- 64 independent reference fits and 42,026 numerical/validation checks
  passed, with maximum scaled error 8.5885e-13, measured as
  `abs(actual-reference)/(1+abs(reference))`.
- 32 direct statsmodels constrained-fit comparisons passed against the
  independent SciPy SVD/root-solving references. The cases not compared
  directly include fully fixed, unrestricted, and redundant restrictions.
- Focused recompilation of the GLM and constrained GLM modules with
  `-O3 -march=native -Wall -Wextra -Werror -Wno-compare-reals
  -Wno-maybe-uninitialized -fcheck=all` succeeded. The direct-module test
  linked to previously compiled unchanged dependency objects and passed
  all 42,026 checks, with the same reported scaled error.
- All five selected earlier runtime suites passed: glm, discrete,
  binary_marginal_effects, probit_regularized, glm_influence.

The native Windows FPM build and complete historical runtime test suite were
not run. The existing GNU Fortran executable-stack warning for internal
procedure callbacks remains. The constrained fitter supports the two
canonical GLMs only and inherits their documented numerical limitations.
