# Build verification: v0.259.0

GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6.

- All 192 library source units were built in a new dependency-ordered
  build directory with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`. The new module
  was recompiled in that directory after improving the saturated Gamma
  likelihood constant, before compiling the public umbrella module and
  running the new test. All 543 test/example sources compiled. The new
  example and reference test ran through the public `statsmodels` module.
- The reference generator produced 48 independent fits (16 per family),
  using split-variable L-BFGS-B and active-equation polishing with two
  initial values, and cross-checked fixed-scale score calculations for
  all 48 against statsmodels. All 21 attempted direct regularized
  statsmodels fits matched. The direct comparisons used unit scale and
  positive L1 fraction; independent references also cover ridge and
  non-unit scale. The direct upstream fitting calls used separate
  copies of offset/exposure data to avoid upstream in-place offset
  mutation when both arguments are present.
- All 48 reference cases and 18,143 scalar numerical checks passed.
  Maximum scaled discrepancy was 2.60118e-8, where the denominator is
  1+abs(reference). Additional assertions cover independent KKT
  residuals, exact selection, successful and failed refits, prediction,
  missing inference and invalid inputs. Cases include six high-dimensional
  fits, duplicate columns, alternative starting points, fixed-scale
  penalty rescaling, a nearly exact fit, a high-precision small-scale
  Gamma saturated likelihood, and an empty selected model.
- The new module also compiled with `-std=f2018 -O3 -march=native
  -Wall -Wextra -Werror -Wno-compare-reals -Wno-maybe-uninitialized`.
  The optimized test linked against the other checked dependency objects
  passed the same 18,143 checks and error bound.
- Seven earlier runtime suites passed: glm_power (54 data sets),
  elastic_net (36 cases), glm, conditional_regularized,
  probit_regularized, mnlogit_regularized and count_mean_marginal_effects.
- Native Windows FPM execution and the complete historical runtime suite
  were not verified. GNU Fortran reports the existing executable-stack
  linker warning for internal procedure callbacks, including the new
  module. No new external dependencies.
