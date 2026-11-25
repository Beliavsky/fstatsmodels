# v0.215.0 — GNU Fortran build and numerical verification

## Environment and limitations

- GNU Fortran (`gfortran`) on Linux, Fortran 2018 language mode.
- Python statsmodels 0.14.6, NumPy 2.3.5 and SciPy 1.17.0 for reference fixtures.
- Fortran flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- This environment did **not** provide FPM. Native Windows `fpm build` and
  `fpm test`, plus execution of the entire historical runtime suite, remain
  unverified. The project is not claimed to be fully tested on Windows.

## New algorithm verification

- `tools/generate_glm_power_reference.py` produced 54 deterministic fixtures
  (18 Gamma, 18 inverse Gaussian, 18 compound-Poisson Tweedie).
- `test/test_glm_power.f90` passed **25,266 scalar comparisons** against Python
  statsmodels 0.14.6.
- Largest scaled error, with definition `abs(got-expected)/(1+abs(expected))`:
  **1.7783e-7**. The test tolerance was `2e-5`.
- Checked regression coefficients, covariance matrices, standard errors,
  mean predictions, conditional variance, scale, Pearson chi-square,
  deviance, Gamma/inverse-Gaussian likelihood and information criteria,
  model intercept insertion, and one-row predictions.
- Additional invalid-input tests reject zero Gamma/inverse-Gaussian
  observations, unsupported Tweedie powers, and nonpositive exposure.
- `example/glm_power_example.f90` compiled, linked, and executed successfully
  for all three families.

## Integration verification

- **171 library source units** compiled in dependency order, including
  `src/glm_power.f90` and the updated umbrella module `src/statsmodels.f90`.
- **455 standalone test/example source files** compiled with the same flags.
- **10 existing numerical regression suites** were compiled, linked and
  executed successfully against the updated library:
  `test_glm`, `test_elastic_net`, `test_nonlinear_ls`, `test_zigp`,
  `test_treatment_effects`, `test_sur`, `test_mnlogit`, `test_gp_exact`,
  `test_gp_projected`, `test_truncated_generalized_poisson`.
- The existing `count_restricted.o` component emits a GNU linker warning
  about an executable-stack request; this is not a new GLM build error.

## Reproduction

```bash
python tools/generate_glm_power_reference.py
python tools/verify_glm_power_gfortran.py --all
python tools/verify_glm_power_regressions.py
```

The tests were run from the root of the extracted FPM package. If FPM is
available, the following targets are provided:

```bash
fpm build
fpm test --target test_glm_power
fpm run --example glm_power_example
```
