# v0.200.0 build and numerical verification (2026-11-23)

The package was verified from the extracted `fstatsmodels-main.zip` v0.199.0
baseline, updated with the new ProcessMLE and exact-GP modules.

- Compiler: GNU Fortran available in the execution environment, with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`.
- All **156** library module sources compile in module dependency order.
- All **425** test and example program sources compile with the same flags.
- `test_process_regression`: **5,719** comparisons against Python
  statsmodels 0.14.6 and finite-difference gradients pass. Largest
  relative-scaled discrepancy: **2.87e-8**.
- `test_process_regression_fit`: **5/5** reference optimization cases pass,
  including models with and without independent observation noise.
- `test_gp_exact`: **2,024** comparisons in **65** NumPy dense GP reference
  cases pass. Largest relative-scaled discrepancy: **1.32e-14**.
- `process_gp_example` links and runs successfully with outputs:
  `Grouped ProcessMLE loglike: 2.3811881`, `Exact GP posterior mean: 2.4000000`,
  `Latent posterior variance: 0.8000000`, and
  `Noisy posterior variance: 1.3000000`.
- Generator scripts and checked-in fixtures allow independent reproduction.
- The focused tests and build checker can be run with:

  ```text
  python tools/verify_process_regression_gfortran.py
  python tools/verify_process_regression_gfortran.py --all
  ```

Note: No `fpm` executable or native Windows compiler was available here;
`fpm build`/`fpm test` must be run by a downstream Windows user. `--all`
compiles but does not link and run all **legacy** test and example sources.
The new three numerical test programs and the new example were linked and
executed. GNU Fortran warns that a retained preexisting
`count_restricted.o` requires an executable stack when linking the full
project; this does not originate in either newly added module.
