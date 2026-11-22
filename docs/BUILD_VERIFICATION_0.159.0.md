# Statsmodels-to-Fortran v0.159.0 — build and regression verification

## New implementations

`statsmodels.tsa.arima_process.arma_acovf` and `arma_acf` in
`src/arma_process.f90`; direct array and diagnostic result-type
interfaces, exported through `statsmodels_tsa` and `statsmodels`.

## Toolchain / build

- GNU Fortran 14.2.0, with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=bounds -O0`.
- **Portable:** clean full-source build compiled and linked **120/120**
  modules, including `test_arma_process` and `arma_process_example`.
- **Original:** clean full-source build compiled and linked **121/121**
  modules, using system `-llapack -lblas`; both new programs run.
- No compiler or runtime regression failures. Linker printed the pre-existing
  GNU executable-stack warning for `statsmodels_count_restricted.o`.
- Native Windows FPM builds were not performed.

## Python statsmodels numerical comparisons

- Python statsmodels **0.14.6**, NumPy **2.3.5**, SciPy **1.17.0**.
- Generator `tools/generate_arma_process_reference.py` with deterministic seed.
- Fixture `test/fixtures/arma_process_reference.dat`.
- **1,209 direct reference cases** with **79,874 checks** per variant.
- **Maximum scaled discrepancy 9.67131e-12** per variant.
- Includes analytic AR(1) and MA(1) checks, near-unit-root AR components,
  long lag sequences, noninvertible MA components, zero-variance, and error
  handling checks.

## Retained time-series / regression checks

All **14 retained suites** passed in **both packages**:

1. `test_coint`
2. `test_arma_order`
3. `test_innovations`
4. `test_levinson_durbin`
5. `test_pacf_ols`
6. `test_pacf_burg`
7. `test_pccf`
8. `test_crosscorr`
9. `test_breakvar`
10. `test_tsa`
11. `test_vuong`
12. `test_nonnested`
13. `test_linear_lm`
14. `test_encompassing`

These suites are a retained regression subset rather than an exhaustive run
of all historical package tests.

## Reproduction

From either FPM package directory, run:

```sh
python tools/generate_arma_process_reference.py
python tools/verify_arma_process_gfortran.py
```

The verifier compiles all dependency-ordered modules and runs the focused
regression test plus the umbrella example. Source-only archives do not
contain the temporary compilation objects.
