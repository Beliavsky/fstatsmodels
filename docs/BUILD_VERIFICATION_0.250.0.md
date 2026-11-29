# Build verification: v0.250.0

GNU Fortran on Linux, November 26, 2026.

- Clean library build: 188/188 source units. The build directory was initially
  empty; the changed modules were subsequently recompiled for the final run.
- 525/525 test/example sources compiled with `-std=f2018`, runtime checking,
  and implicit-interface warnings treated as errors.
- `test_inflation_probit`: 30/30 fitted datasets (20 probit, 10 logit) and
  30/30 high-precision cases, 333,954 scalar numerical checks including the
  100,000-observation simulation check. Independent mixture likelihood
  optimization and 30 statsmodels likelihood/fit cross-checks, initialized
  at the independent optima.
- Focused optimized run using `-O3 -march=native` for the three changed
  statistical modules: maximum scaled deterministic discrepancy
  7.98063e-9, where the scale is 1+abs(reference). The simulation discrepancy
  was 1.53562e-4 (scaled); sampling variation is not deterministic numerical error.
- The three changed statistical modules (`count_margins`, `zero_inflated`,
  `zero_inflated_generalized_poisson`) also compiled with `-Wall -Wextra -Werror`
  with compare-reals and uninitialized/maybe-uninitialized diagnostics disabled.
- The probit inflation example ran successfully.
- Nine selected previous runtime suites passed: `zero_inflated`, `zinbp`,
  `zigp`, `generalized_poisson`, `count_sandwich`, `count_cluster`,
  `count_joint_margins`, `count_parametric`, and `hurdlep`.
  These included 417,774 legacy ZINB-P checks, 108,879 legacy ZIGP comparisons,
  89,437 ordinary GP comparisons, and 1,018,459 hurdle-P checks.

The complete historical runtime suite and native Windows FPM execution were
not performed. GNU Fortran's existing executable-stack linker warning for
internal procedure callbacks remains. New probit checkpoint resume, clustered
GP covariance, and a GP bootstrap suite were not verified or implemented as
applicable. The existing dispersion and predictor search bounds remain.
