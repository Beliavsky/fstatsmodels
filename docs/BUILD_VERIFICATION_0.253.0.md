# Build verification: v0.253.0

GNU Fortran 14.2.0 on Linux, November 26, 2026. Python statsmodels 0.14.6.

- Clean dependency-ordered build of all 189 library source units using
  `-std=f2018 -fcheck=all -fbacktrace -Werror=implicit-interface`.
- All 531 test and example sources compiled. The new integrated test and
  example executed successfully through the public statsmodels umbrella.
- 480 cases across 12 fitted models passed, with 257,966 numerical and
  validation checks. Maximum scaled error using Fortran-fitted coefficients
  and covariance (including fitter error): 1.56606e-7. Maximum scaled error
  when using identical reference coefficients and covariance: 2.46656e-15.
  Scale is 1+abs(reference). Zero-variance effects were checked for NaN z/p.
- Independent complex-step reference generation: 456 direct statsmodels
  comparisons matched, 24 custom evaluation designs; all 480 have independent
  effect and derivative references. Additional checks: extreme probit
  log-probability derivatives at eta=-1000, relative upper-tail logit contrast
  accuracy at eta=40, nonunit constants, permutation invariance, absent
  covariance and invalid input handling.
- The new binary_margins module was also compiled with `-O3 -march=native
  -Wall -Wextra -Werror -fcheck=all`, suppressing compare-reals and
  uninitialized/maybe-uninitialized warnings. The optimized module test
  passed all 257,966 checks; exact-coefficient error 3.51411e-15, fitted/general
  error 1.56606e-7.
- Seven earlier runtime suites passed: glm, discrete, glm_influence, mnlogit,
  mnlogit_regularized, mnlogit_marginal_effects, and inflation_probit.

Native Windows FPM execution and the complete historical runtime suite were
not performed. The existing GNU Fortran executable-stack callback warnings
remain. The old fixed-order verification script has the new dependency
inserted but was not otherwise revalidated; use the dependency-ordered Python
verification script or FPM. The probit fit's coefficient covariance still
uses its existing finite-difference information calculation. Weighted effects,
observation-specific covariance, and automatic interaction effects are not
implemented.
