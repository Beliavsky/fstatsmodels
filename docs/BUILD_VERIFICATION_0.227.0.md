# Build verification — fstatsmodels v0.227.0

Date: November 24, 2026. Tested on Linux with GNU Fortran 14.2.0.

## New ARMAX algorithm tests

The deterministic reference generator `tools/generate_armax_gls_reference.py`
uses Python statsmodels **0.14.6** for all feasible GLS coefficient and ARMA
parameter iterations and NumPy / SciPy for an independent dense-GLS covariance
calculation. Verification passed:

- **58 reference systems** spanning AR(1), AR(2), MA(1), ARMA(1,1), and white
  errors; 1, 2, or 3 feasible GLS iterations; explicit or automatically
  inserted intercepts; 0, 1, and 2 nonconstant regressors.
- **6,661 numerical comparisons** of initial OLS and successive GLS
  coefficients, AR and MA parameters, innovation variances, fitted values,
  residuals, the full GLS parameter covariance matrix, and single-row
  predictions.
- Maximum scaled discrepancy `1.0742e-7`, relative to `1+abs(reference)`;
  the CDF-free reference tolerance is `5e-6` for method-of-moments and
  `1e-3` for independent innovations-MLE optimization.
- Negative tests exercise invalid sample size, invalid AR order, unsuitable
  estimator / ARMA order combinations, unknown method, negative tolerance,
  and negative iteration count. A zero-iteration OLS result is also tested.
- The example `armax_gls_example` compiles, links, and runs.

## Compilation and regression

- **183 dependency-ordered Fortran library source units compiled from
  scratch**, with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- **479 test and example source files compiled** with these flags against the
  clean library build.
- The new module separately compiles at `-O3 -march=native -Wall -Wextra
  -Werror` with no warnings.
- **12 earlier-release runtime suites passed:** `test_gls`,
  `test_feasible_gls`, `test_burg_ar`, `test_ar_moment_estimators`,
  `test_hannan_rissanen`, `test_innovations_mle`,
  `test_innovations_estimator`, `test_arma_process`, `test_gee_ar1`,
  `test_sem2sls`, `test_mnlogit`, and `test_generalized_poisson`.

The test environment does not have FPM, and native Windows `fpm build` /
`fpm test` have **not** been run. The entire historical runtime test suite
has not been run; only the selected 12 earlier suites were executed.

To reproduce:

```bash
python tools/generate_armax_gls_reference.py
python tools/verify_armax_gls_gfortran.py --all --jobs 6
fpm build
fpm test --target test_armax_gls
fpm run --example armax_gls_example
```

The last three FPM commands are provided for users with FPM installed; they
were not executed in this Linux environment.
