# Build verification: v0.252.0

GNU Fortran 14.2.0 on Linux, November 26, 2026.

- Clean compilation of all 188 library units using `-std=f2018`, `-fcheck=all`,
  `-fbacktrace`, and implicit-interface warnings treated as errors.
- 529/529 test/example sources compiled. The new test and example executed
  successfully through the top-level `statsmodels` module.
- All 480 marginal-effect cases on 12 fitted-model datasets passed, totaling
  913,329 numerical and validation checks (including independent Jacobian,
  covariance, inference, and edge-case checks). Maximum scaled numerical
  discrepancy: 1.37264e-9 (scale = 1+abs(reference)).
- Independent complex-step reference generation with Python statsmodels 0.14.6,
  NumPy and SciPy: 208 full direct statsmodels matches, 24 discrepant upstream
  results, 224 upstream exceptions, and 24 custom-evaluation cases. All 480
  cases have independently calculated reference effects and derivatives.
- The modified multinomial module compiled with `-O3 -march=native -Wall
  -Wextra -Werror -Werror=implicit-interface -fcheck=all`, suppressing the
  existing compare-reals and uninitialized/maybe-uninitialized warning classes.
  The focused optimized runtime test passed the same 913,329 checks with the
  same reported maximum scaled error.
- Seven earlier runtime regression suites passed: `mnlogit`,
  `mnlogit_regularized`, `conditional_regularized`, `conditional`,
  `conditional_mnlogit`, `conditional_mnlogit_four`, and `phreg_regularized`.

Native Windows FPM execution and the full historical runtime suite were not
performed. The existing GNU Fortran executable-stack linker warning from the
multinomial internal solver callback remains. No observation-specific delta
covariance, weighted marginal effects, or selection-adjusted inference is
implemented. The full marginal-effects covariance calculation is dense.
