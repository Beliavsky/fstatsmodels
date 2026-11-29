# Build verification for 0.246.0

## New generalized negative binomial regression

- 48 fitted-model reference datasets, all cross-checked against statsmodels 0.14.6; 20 additional high-precision stress cases generated with mpmath at 70 decimal digits.
- 85,277 numerical and validation checks passed. Maximum scaled numerical discrepancy in the optimized focused build: 1.850839071541466e-7. The clean integrated build gave 1.850839080396586e-7.
- The reference suite tests NB1 and NB2 parameter estimates, covariance, likelihood, fitted means and variances, count probabilities, observation-level and aggregate scores, observed information, offsets/exposures, explicit starting values, intercept insertion, invalid inputs, large counts (up to 200 million) and near-Poisson dispersion.

## Build and regressions

GNU Fortran 14.2.0 on Linux. All 187 library source units and 517 test/example sources compiled from a clean build directory using `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace -O0`. The new test and example executed through the public `statsmodels` module. A focused optimized build also passed.

Nine existing runtime suites passed:

- `test_truncated_negbin` (36 datasets, 99,387 comparisons)
- `test_discrete`
- `test_discrete_distributions`
- `test_generalized_poisson`
- `test_truncated_generalized_poisson`
- `test_glm_negative_binomial`
- `test_poisson_diagnostics`
- `test_count_specification`
- `test_kernel_covariance`

Reproduce the integrated build using:

```sh
python tools/verify_negative_binomial_p_gfortran.py --all --regressions --jobs 4
```

FPM was unavailable in the build environment. Native Windows FPM execution and the entire historical runtime suite were not verified. The existing executable-stack linker warning from `count_restricted.o` remains. See the continuation document for the numerical domain and positive-dispersion fitting restrictions.
