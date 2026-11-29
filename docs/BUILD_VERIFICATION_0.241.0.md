# Build verification — v0.241.0

Environment: GNU Fortran 14.2.0 on Linux, Python statsmodels 0.14.6,
NumPy 2.3.5 and SciPy 1.17.0 for reference generation only. FPM is not
installed in this environment. No new Fortran dependencies.

## Results

- Generated 96 fitted Poisson reference datasets. All seven dispersion
  results (with the corrected NB1 reference), both JH score tests, the
  regression-adjusted zero-count test, and 84 applicable van den Broek tests
  were compared with statsmodels. The independently evaluated variance and
  Schur-complement score formulas matched statsmodels. The corrected NB1
  statistic differs from the duplicated upstream NB2 in 84 datasets.
- Focused optimized module and test build with `-std=f2018 -O3 -Wall
  -Wextra -Werror -Wno-compare-reals -Werror=implicit-interface -fcheck=all
  -ffpe-trap=invalid,zero,overflow`: 96 datasets and 3,909 scalar comparisons
  passed; maximum scaled error 1.6667e-12. This used the same module API
  directly without the umbrella module. No invalid, divide-by-zero or
  overflow exceptions occurred. Benign underflow is allowed.
- Clean full dependency-ordered build with `-std=f2018 -O0 -fcheck=all
  -fbacktrace -Werror=implicit-interface -ffree-line-length-none`: all 186
  library units and 507 test/example sources compiled. The integrated new
  test passed all 96 datasets and 3,909 comparisons, maximum scaled error
  1.6667e-12, and the example ran successfully.
- All 21 selected earlier runtime regression suites passed: Poisson
  intervals, rates, rate equivalence, empirical likelihood origin, AFT,
  ANOVA, CI, shape and base; survival inference, PHReg diagnostics,
  survdiff, PHReg regularized, duration, cumincidence, kernel survival,
  kernel cumulative incidence, MLE influence, GLM influence, ARMAX GLS and
  feasible GLS. This includes the 850-case Poisson intervals test, the
  11,230-case rate inference suite, and 1,200 rate-equivalence datasets.
- The new module passes redundant count/inflation design and extreme
  column scaling tests, the 1e-12 and 600 fitted-mean arithmetic stresses,
  and a 30,000-observation test. The small-mean example tests arithmetic,
  not the statistical calibration of the asymptotic tests.

Native Windows/FPM execution and the complete historical runtime suite
were not tested. The existing `count_restricted.o` executable-stack linker
warning remains. The diagnostic routines assume independently distributed
observations and ordinary unweighted fitted Poisson means; their p-values
are asymptotic. Broek and JH require fitted means no larger than 600.

## Reproduce

```sh
python tools/generate_poisson_diagnostics_reference.py
python tools/verify_poisson_diagnostics_gfortran.py --all --regressions --jobs 4
```

Use `--build` with a fresh directory for a clean build. The verifier keeps
build artifacts outside the source root. For FPM, use:

```sh
fpm build
fpm test --target test_poisson_diagnostics
fpm run --example poisson_diagnostics_example
```
