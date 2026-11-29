# Build verification: v0.251.0

GNU Fortran on Linux, November 26, 2026.

- Independent clean library build: 188/188 source units, with `-std=f2018`,
  `-fcheck=all`, and implicit-interface warnings treated as errors.
- 527/527 test/example sources compiled. The new reference test and example
  executed through the top-level `statsmodels` module.
- 48/48 independent softmax/split-variable optimization datasets passed, plus
  balanced binary intercept edge cases and invalid-input tests. The final
  runtime-checked suite passed 71,063 numerical and validation checks;
  maximum scaled discrepancy 2.071283e-8 (scale = 1+abs(reference)).
- Python statsmodels 0.14.6 likelihood, score and Hessian cross-checks passed on
  all 48 datasets. All 14 direct pure-LASSO fit comparisons passed.
- Focused optimized run with `-O3 -march=native -fcheck=all` passed the same
  71,063 checks, with maximum scaled discrepancy 2.071282e-8.
- The two modified computational modules (`mnlogit`, `conditional_enet`)
  compiled with `-Wall -Wextra -Werror` with compare-reals and
  uninitialized/maybe-uninitialized warnings disabled.
- Six earlier runtime regression suites passed against the final clean build:
  `mnlogit` (60 datasets, 104,163 comparisons), `conditional_regularized`
  (48 cases, 11,221 checks), `conditional`, `conditional_mnlogit`,
  `conditional_mnlogit_four`, and `phreg_regularized` (48 datasets, 10,018
  comparisons).

Native Windows FPM execution and the full historical runtime suite were not
performed. GNU Fortran reports an executable-stack linker warning due to the
internal callback used by the shared solver (similar warnings already exist
in other modules). Selection-adjusted inference, sparse optimization, and
cross-validation are not implemented. The existing solver is dense, and an
unpenalized refit may be unidentified or fail to have a finite MLE.
