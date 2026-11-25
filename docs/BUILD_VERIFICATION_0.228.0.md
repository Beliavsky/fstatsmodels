# Build verification — fstatsmodels v0.228.0

Date: November 24, 2026. GNU Fortran on Linux.

- The `mle_influence` module compiles at `-O2 -Wall -Wextra -Werror` without
  diagnostics and links through the public `statsmodels` umbrella module.
- The new `test_mle_influence` and `mle_influence_example` programs compile,
  link, and execute with runtime checks enabled.
- **48 deterministic Python statsmodels 0.14.6 reference datasets pass**:
  **61,696 numerical comparisons**, maximum scaled discrepancy `1.201e-15`.
- The test includes direct and derivative-computed generalized leverage,
  custom coefficient covariance, influence and score summaries, full
  parameter changes, predicted-mean effects, and invalid-input handling.

- A **clean, dependency-ordered** GNU Fortran build successfully compiled all
  **184 library source units** with `-std=f2018`, `-Werror=implicit-interface`,
  and runtime array checking (`-fcheck=all`).
- All **481 test and example source files** compiled against the clean library.
- The new module also compiled at `-O3 -march=native -Wall -Wextra -Werror`
  without diagnostics.
- **Fifteen previously implemented numerical runtime suites passed:**
  `test_glm_influence`, `test_armax_gls`, `test_feasible_gls`, `test_sem2sls`,
  `test_gee_ar1`, `test_mnlogit`, `test_tmodel`, `test_robust_scale`,
  `test_elastic_net`, `test_glm_negative_binomial`,
  `test_extreme_value_copula`, `test_gls`, `test_nonlinear_ls`,
  `test_burg_ar`, and `test_ar_moment_estimators`.

The selected prior suites are not the full historical runtime test suite.
Native Windows FPM execution has not been verified; FPM was unavailable
in this GNU Fortran Linux environment.

```sh
python tools/generate_mle_influence_reference.py
python tools/verify_mle_influence_gfortran.py --all --jobs 8
fpm build
fpm test --target test_mle_influence
fpm run --example mle_influence_example
```
