# Build verification — v0.240.0

Environment: GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6,
SciPy 1.17.0, NumPy and mpmath for reference generation only. FPM is not
installed in the verification environment. No new Fortran dependencies.

## Results

- Generated 850 quantile confidence interval and tolerance interval
  references, including 799 direct statsmodels matches, 45 independently
  resolved upstream differences, and six independent extreme-exposure cases.
- Isolated optimized build of `rates.f90` and the new test with
  `-std=f2018 -O3 -march=native -Wall -Wextra -Werror -fcheck=all
  -ffpe-trap=invalid,zero,overflow`, using a small public-interface module
  for the isolated test. All 850 cases and 3,423 status, exact integer
  endpoint and validation checks passed. No invalid, divide-by-zero, or
  overflow exception was triggered. Extreme-tail probabilities can underflow
  benignly to zero.
- Clean full dependency-ordered build with `-std=f2018 -O0 -fcheck=all
  -fbacktrace -Werror=implicit-interface -ffree-line-length-none`: all 185
  library units and 505 test/example sources compiled. Integrated test:
  all 850 cases and 3,423 checks passed. The new example ran successfully.
- All 20 selected regression suites passed: rates, rate equivalence,
  empirical likelihood origin, AFT, ANOVA, CI, shape and base; survival
  inference, PHReg diagnostics, survdiff, PHReg regularized, duration,
  cumincidence, kernel survival, kernel cumulative incidence, MLE influence,
  GLM influence, ARMAX GLS and feasible GLS.
- The existing 11,230-case rates suite passed with maximum scaled error
  4.6217e-9. The existing 1,200-case rate equivalence suite passed with
  14,402 comparisons and maximum scaled error 4.4409e-15.

## Reproduce

```sh
python tools/generate_poisson_intervals_reference.py
python tools/verify_poisson_intervals_gfortran.py --all --regressions --jobs 4
```

The full build verifier defaults to a build directory outside the source
root. Use a fresh directory via `--build` for a clean run.

For standard FPM usage (not executed here):

```sh
fpm build
fpm test --target test_poisson_intervals
fpm run --example poisson_intervals_example
```

Native Windows FPM execution and the full historical runtime suite were
not tested. The existing executable-stack linker warning from
`count_restricted.o` remains. The new interval routines deliberately
limit observed counts and predicted mean limits to 100,000,000, and
require alpha >= 1e-12. Exact floating-point CDF jump boundaries may be
ambiguous by one count. See the continuation document for details.
