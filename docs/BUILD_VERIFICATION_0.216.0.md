# v0.216.0 — GNU Fortran verification report

## Environment

- GNU Fortran (`gfortran`), Linux, Fortran 2018 language mode.
- Python statsmodels 0.14.6, NumPy 2.3.5 and SciPy 1.17.0 for reference data.
- Main compiler flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- New variational module additionally compiled with `-O3 -march=native -Wall -Wextra -Werror=implicit-interface`, without warnings.
- FPM was not available in this environment. Native Windows `fpm build`
  and `fpm test` have **not** been run.

## New algorithm tests

- **12 of 12 deterministic reference cases passed**: 6 binomial and 6 Poisson.
- Largest fitted posterior mean/SD absolute difference: **1.7857e-6**.
- ELBO/gradient differences at common parameter points: less than 2e-13.
- Independent finite-difference gradients: passed at 1e-5 absolute tolerance.
- Both families converged and their examples executed successfully.
- Predictive values, out-of-sample single-row behavior, invalid priors,
  invalid outcome values, invalid class labels, offsets, and nonpositive
  starting posterior SDs were checked.
- For Poisson reference fixtures an exact independent analytic expectation
  was used, rather than statsmodels 0.14.6's quadrature approximation.

## Integration checks

- **172 library source units** compiled with the complete `statsmodels`
  umbrella interface, including `src/bayes_mixed_glm_vb.f90`.
- **457 test and example source files** compiled.
- **11 earlier-release test suites** were compiled, linked, and executed:
  `test_bayes_mixed_glm` (existing Laplace/MAP implementation), `test_glm`,
  `test_elastic_net`, `test_nonlinear_ls`, `test_zigp`,
  `test_treatment_effects`, `test_sur`, `test_mnlogit`, `test_gp_exact`,
  `test_gp_projected`, and `test_truncated_generalized_poisson`.
- The previously present `count_restricted.o` linker warning about an
  executable stack was seen; it was not introduced by this module.
- The **complete historical runtime suite** remains unverified.

## Reproduction

```bash
python tools/generate_bayes_mixed_glm_vb_reference.py
python tools/verify_bayes_mixed_glm_vb_gfortran.py --all
python tools/verify_bayes_mixed_glm_vb_regressions.py
```

FPM, when installed:

```bash
fpm build
fpm test --target test_bayes_mixed_glm_vb
fpm run --example bayes_mixed_glm_vb_example
```
