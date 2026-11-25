# v0.206.0 compilation and numerical verification

Validation environment: Linux GNU Fortran (`gfortran`), Python statsmodels
0.14.6, NumPy and SciPy. FPM was not installed here.

Compiler flags used by `tools/verify_truncated_poisson_gfortran.py`:

```text
-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0
```

## New model reference cases

```text
python tools/generate_truncated_poisson_reference.py
  Wrote 48 TruncatedLFPoisson reference datasets
python tools/verify_truncated_poisson_gfortran.py --build ../check-build
  PASS truncated Poisson reference datasets=48, numerical comparisons=87372,
       largest scaled discrepancy=2.17670e-8
  New example compiled, linked and executed successfully.
```

The fixture covers integer truncation thresholds 0, 1, 2 and 3, offsets,
exposures, intercept insertion, and 2–4 design columns. It compares
trial-parameter log likelihood, score, exact analytic information, fitted
parameters, standard errors, coefficient covariance, fitted conditional mean,
base Poisson mean, conditional variance and probabilities, log likelihood,
AIC, BIC and out-of-sample predictions. Its reference information matrix is
calculated from SciPy conditional moments and independently checked by finite
differentiation of the Python statsmodels score. A dedicated test verifies
that `exposure` is exactly equivalent to an additive `log(exposure)` offset.

## Entire Fortran source compilation

```text
python tools/verify_truncated_poisson_gfortran.py --all --build ../check-build
  PASS: 162 library source units and 437 test/example sources compile
```

The `--all` run reuses previously compiled unchanged `.o` and `.mod` files;
new or modified modules, tests, and examples are compiled and new tests run.
This is a complete *source compilation check*, not execution of the full
legacy test suite, and not a clean from-scratch rebuild. The build directory
is outside the archived source tree. `gfortran` reports the existing
`count_restricted.o` executable-stack linker warning, which predates this
release and is unrelated to the new truncated-Poisson model.

## Existing model regression tests

All of the following Python-reference numerical suites completed successfully
using the same cached build directory:

```text
python tools/verify_mnlogit_gfortran.py --build ../check-build
  PASS MNLogit cases=60, comparisons=104163
python tools/verify_tmodel_gfortran.py --build ../check-build
  PASS Student-t cases=60, comparisons=17805
python tools/verify_betareg_gfortran.py --build ../check-build
  PASS BetaModel cases=80, comparisons=50742
python tools/verify_gls_gfortran.py --build ../check-build
  PASS GLS cases=220, comparisons=24016
python tools/verify_process_regression_gfortran.py --build ../check-build
  PASS ProcessMLE comparisons=5719 and fit cases=5
  PASS exact GP cases=65, comparisons=2024
  PASS sparse GP cases=126, comparisons=5837
```

The native Windows `fpm build` and `fpm test` commands remain **unverified**.
Run those on your target Windows compiler toolchain before treating this as a
portable binary release.
