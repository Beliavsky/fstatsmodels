# Build verification: v0.258.0

GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- Clean dependency-ordered compilation of all 191 library source units
  with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. All 541 test/example source files compiled.
  The new test and example ran through the public `statsmodels` module.
- Reference generator: 410 cases across ten independently fitted datasets
  (Poisson, legacy NB2, NB-P1, NB-P2, fixed-alpha NB2 GLM). It checks the
  conditional-mean transformations and contrasts, with complex-step
  derivatives and covariance references. 228 direct statsmodels
  marginal-effect comparisons agree, including covariance where available.
  Thirty cases use custom evaluation designs. Models with offsets or
  exposure use independent calculations because upstream does not expose
  these marginal effects.
- Runtime-checked test: 410/410 cases and 380,197 numerical/validation
  checks. Maximum scaled error with identical input coefficients and
  covariance 1.97291e-14; with independent Fortran fits and general checks
  2.92924e-6. Scaled error is abs(actual-reference)/(1+abs(reference)). The
  larger fitted error includes legacy NB2 estimation, which used explicit
  score tolerance 5e-5 and max_iter=1000 in these tests. Ancillary
  derivatives are zero, and point-only inference, permutation invariance,
  invalid offsets/exposure, small discrete contrasts, and large log means
  are checked explicitly.
- The shared binary/log-mean marginal-effects module also compiled with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror -Wno-compare-reals
  -Wno-maybe-uninitialized`; the optimized new test (with unchanged checked
  dependency objects) passed the same 380,197 checks and error bounds.
- All nine selected prior runtime suites passed: glm, discrete,
  binary_marginal_effects, probit_regularized, glm_constrained, glm_score,
  negative_binomial_p, glm_negative_binomial, truncated_negbin. The binary
  test was updated to check the newly supported Poisson dispatch rather
  than expecting it to be rejected.
- Native Windows FPM execution and the complete historical runtime suite
  were not verified. Existing executable-stack linker warnings from
  internal callbacks remain. No new external dependencies.
