# Statsmodels-to-Fortran v0.162.0 — build and regression verification

## New algorithms

The module `lag_polynomials.f90` provides fractional-integration
lag polynomials `lpol_fima` and `lpol_fiar`, seasonal differencing polynomial
`lpol_sdiff`, and the sparse converters `lpol2index` and `index2lpol`.
The fractional functions use the corrected statsmodels 0.15.1 binomial
recurrence, which handles zero and negative exponents.

## Environment and build

- GNU Fortran (Debian) 14.2.0.
- Compilation flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds -O0`.
- Portable package: **122/122 complete source modules compiled**.
- Original package: **123/123 complete source modules compiled**, with `-llapack -lblas`.
- The test and example link through the umbrella module `statsmodels`.
- Strict implicit-interface checking passed in both variants.
- Native Windows FPM compilation was not performed.

## Numerical tests

- Fixed-seed Python fixture generator `tools/generate_lag_polynomials_reference.py`.
- **1,508** fractional datasets (`lpol_fima` and `lpol_fiar`).
- **212** seasonal differencing datasets.
- **230** sparse polynomial conversion datasets.
- Total **1,950 reference datasets**, with **352,811 numerical/interface checks** passed in each variant.
- **454** positive-fractional-exponent reference samples were additionally
  checked directly against the installed Python statsmodels 0.14.6 library.
- Remaining fractional datasets were generated with the binomial recurrence
  adopted by Python statsmodels 0.15.1, and seasonal/sparse outputs were
  checked with Python statsmodels 0.14.6 functions.
- Coefficient comparisons use scaled absolute differences with tolerance 1e-12.
- The suite also checks finite-order inverse convolution, default output
  length, empty outputs, exact sparse conversion, repeated sparse indices,
  invalid periods, mismatched lengths, nonfinite coefficients and exponents,
  and overflowing recurrence steps.

## Retained regression suites

**17/17** passed in each variant:

1. `test_arma_simulation`
2. `test_arma_expansions`
3. `test_arma_process`
4. `test_coint`
5. `test_arma_order`
6. `test_innovations`
7. `test_levinson_durbin`
8. `test_pacf_ols`
9. `test_pacf_burg`
10. `test_pccf`
11. `test_crosscorr`
12. `test_breakvar`
13. `test_tsa`
14. `test_vuong`
15. `test_nonnested`
16. `test_linear_lm`
17. `test_encompassing`

These suites constitute retained algorithm coverage but do not rerun every
historical library estimator test. The GNU linker printed a pre-existing
executable-stack warning for `statsmodels_count_restricted.o`; it did not
prevent tests or linkage.

## Reproduction

From the root of either FPM variant:

```shell
python tools/generate_lag_polynomials_reference.py
python tools/verify_lag_polynomials_gfortran.py
```

The verifier performs a complete source-module recompilation in dependency
order, then executes the new test, new example, and 17 retained suites.
