# Build verification — v0.242.0

Environment: GNU Fortran 14.2.0 on Linux; Python statsmodels 0.14.6,
NumPy and SciPy for reference generation. No new Fortran dependencies.
FPM was not installed in this environment.

- All 60 reference datasets (48 Poisson and 12 NB2 fitted models) passed.
  The 240 count-probability tests include 120 direct statsmodels comparisons;
  the 480 generalized Poisson variance tests include 192 direct statsmodels
  comparisons. Independent SVD projections and auxiliary OLS/covariance
  calculations supply reference values for all 720 cases.
- The focused optimized module and test build passed 9,127 scalar
  comparisons, maximum scaled error 1.4290e-11, using `-std=f2018 -O3
  -Wall -Wextra -Werror -Wno-compare-reals -fcheck=all
  -ffpe-trap=invalid,zero,overflow` (direct module API, linked to the
  previously compiled unchanged distribution/math modules).
- Clean full dependency-ordered build with `-std=f2018 -O0 -fcheck=all
  -fbacktrace -Werror=implicit-interface -ffree-line-length-none`:
  all 186 library units and 509 test/example sources compiled. The public
  API test passed all 720 cases and 9,127 comparisons with maximum scaled
  error 1.4290e-11, and the new example ran successfully.
- All 22 selected earlier runtime regression suites passed: Poisson
  diagnostics, Poisson intervals, rates, rate equivalence, empirical
  likelihood origin/AFT/ANOVA/CI/shape/base, survival inference, PHReg
  diagnostics, survdiff, PHReg regularized, duration, cumincidence, kernel
  survival, kernel cumulative incidence, MLE influence, GLM influence,
  ARMAX GLS and feasible GLS. The rates tests include 11,230 rate cases
  and 1,200 rate-equivalence datasets; the preceding Poisson diagnostics
  include 96 fitted datasets and 3,909 comparisons.
- Stress and validation tests include a 30,000-observation case,
  column scaling from 1e-150 to 1e150, duplicated score and test columns,
  confounding with controls, row reversal, invalid binning and covariance
  options, and a known-probability analytical case.

Native Windows/FPM execution and the complete historical runtime suite
were not tested. The preexisting executable-stack linker warning from
`count_restricted.o` remains. Weighted, clustered and HAC covariance
variants of the new diagnostics are not implemented; their reference
p-values are asymptotic and may be unreliable with sparse bins or
misspecified or unconverged fitted models. See the continuation notes.

## Reproduce

```sh
python tools/generate_count_specification_reference.py
python tools/verify_count_specification_gfortran.py --all --regressions --jobs 4
```

Use a fresh `--build` directory for a clean build. For FPM:

```sh
fpm build
fpm test --target test_count_specification
fpm run --example count_specification_example
```
