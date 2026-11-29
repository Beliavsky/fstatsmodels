# Build verification: v0.264.0

GNU Fortran 14.2.0 on Linux x86-64; Python statsmodels 0.14.6.

- Independent dense reference generator: 36 datasets, including 23 direct
  statsmodels comparisons (coefficients, lag correlations, model-based and
  robust covariance). Seven cases required shrinkage, and 22 had incomplete
  lag support.
- Checked integrated build: all 194 library units and 553 test/example source
  units compiled with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`. The new test and
  example linked and ran through the public `statsmodels` module.
- All 36 stationary GEE reference cases passed, with 18,752 numerical and
  validation checks. Maximum scaled error 1.5637e-12, measured as
  abs(actual-reference)/(1+abs(reference)).
- Optimized direct-module build (`-O3 -march=native -fcheck=all
  -ffpe-trap=invalid,zero,overflow`) passed the same 36 cases and 18,752
  checks, maximum scaled error 1.5637e-12. Strict compilation used `-Wall
  -Wextra -Werror -Wno-compare-reals -Wno-error=unused-variable`, with the
  previously existing unused local `sc` in the SCAD fitter remaining.
- Stress and edge cases: two clusters of 30,000 observations each, analytical
  minimum eigenvalue and shrinkage for a tridiagonal Toeplitz correlation,
  extreme signed integer times, short grids, absent lags, forced independence,
  exact Gaussian fits, one-cluster covariance handling, missing/duplicate
  measurement times, and invalid lag input.

- Eight prior runtime suites passed: unstructured, nested, ordinary, AR(1),
  SCAD-regularized and categorical GEE, GLM and GLM score tests.

Reproduce with:

```text
python tools/generate_gee_stationary_reference.py
python tools/verify_gee_stationary_gfortran.py --all --regressions --jobs 4
```

Native Windows FPM execution was not available. The full historical runtime
suite was not run. The existing executable-stack linker warning from
`glm_power_enet.o` remains. No new Fortran dependencies were added.
