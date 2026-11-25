# Build verification — fstatsmodels v0.226.0

Date: November 24, 2026. GNU Fortran on Linux, `-std=f2018
-ffree-line-length-none -Werror=implicit-interface -fcheck=all -O0`.

- All 182 dependency-ordered Fortran library units compile.
- All 477 test and example source files compile using the completed library.
- `test_feasible_gls` links and executes: 48 reference datasets, 12,080
  comparisons, maximum scaled discrepancy `1.5758e-13` against Python
  statsmodels 0.14.6.
- `feasible_gls_example` links and runs, including conditional-mean and
  conditional-variance prediction.
- Runtime regression checks pass for the existing tests: `test_sem2sls`,
  `test_gls`, `test_gee_ar1`, `test_glm_influence`, `test_robust_scale`,
  `test_burg_ar`, `test_mnlogit`, `test_glm_negative_binomial`,
  `test_elastic_net`, and `test_generalized_poisson`.
- The new source validates invalid dimensions, nonfinite data, invalid
  links, nonpositive initial weights, and invalid iteration counts.

A run of the complete historic runtime test suite and a native Windows
`fpm build` / `fpm test` have **not** been performed. These were GNU Fortran
compilation and selected runtime checks, not a claim that all historical tests
were executed. The runtime tests use reference files in `test/fixtures`.

To reproduce:

```bash
python tools/generate_feasible_gls_reference.py
python tools/verify_feasible_gls_gfortran.py --all --jobs 6
fpm build
fpm test --target test_feasible_gls
fpm run --example feasible_gls_example
```
