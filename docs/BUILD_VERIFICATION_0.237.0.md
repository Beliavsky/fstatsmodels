# Build verification — fstatsmodels v0.237.0

November 25, 2026. GNU Fortran 14.2.0 on Linux; statsmodels 0.14.6.

- All 88 reference cases and 6,748 scalar comparisons passed with maximum
  scaled numerical discrepancy 7.9583e-10, in both a focused optimized
  build and the full-library runtime-checked build.
- The generator uses independent convex primal optimization (SLSQP and
  KKT refinement) for 80 cases, and analytic two-support-value probabilities
  for 8 additional cases. Of the 80 cases, 79 also agree directly with
  statsmodels at a 2e-6 scaled tolerance, using the upstream degrees of
  freedom for the fixed-mean cases and recalculating upstream weights at the
  fitted mean. The maximum scaled difference among those 79 was 8.77372e-7.
  One comparison did not meet the tolerance.
- Tests cover arbitrary shuffled group labels, 2–7 groups, different group
  sizes and variances, tied observations, near-touching supports, exactly
  equal means, infeasible nulls, invalid inputs, affine invariance, group
  mass and moment constraints, likelihood decomposition, the upstream
  degrees-of-freedom convention, and a 20,000-observation stress case.
  The stress case was also tested after scaling by 1e-150 and 1e150.
- Focused module, test and example compilation used `-std=f2018 -O3
  -march=native -Wall -Wextra -Werror -ffpe-trap=invalid,zero,overflow
  -fcheck=all`; all passed. Focused tests imported the implementation
  module directly; full-library tests imported the public facade.
- All 185 library units and 499 test/example sources compiled using
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`. The library was compiled from a clean directory and
  the facade was rebuilt after adding the public exports.
- Fifteen earlier runtime regression suites passed: `test_emplike_ci`,
  `test_emplike_shape`, `test_emplike`, `test_survival_inference`,
  `test_phreg_diagnostics`, `test_survdiff`, `test_phreg_regularized`,
  `test_duration`, `test_cumincidence`, `test_kernel_survival`,
  `test_kernel_cumincidence`, `test_mle_influence`, `test_glm_influence`,
  `test_armax_gls`, and `test_feasible_gls`.
- Existing executable-stack linker warnings from `count_restricted.o`
  (full library) and `emplike.o` (focused build) remain. Native Windows FPM
  execution and the entire historical runtime suite were not verified.
  Constant and singleton groups are intentionally unsupported. Regular
  asymptotic inference is not guaranteed for small or nonregular samples.
