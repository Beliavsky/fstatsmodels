# Build verification: v0.262.0

GNU Fortran 14.2.0, Linux x86-64, Python statsmodels 0.14.6.

- Clean build from the v0.262.0 source tree: all 194 library source units
  compiled with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. All 549 test/example source units compiled.
  The new test and example linked and ran through the public `statsmodels`
  module.
- 49 independent dense-reference datasets; 31,919 numerical and validation
  checks; maximum scaled numerical error 9.2253e-13 in the checked integrated
  build (abs(actual-reference)/(1+abs(reference))). The reference generator
  verified 24 direct statsmodels fits including coefficient estimates, both
  covariance matrices and working variance components. The other cases use
  independent explicit pair-enumeration and dense Cholesky references.
- Tests cover Gaussian, Bernoulli-logit and Poisson-log families, one to four
  grouping levels, unequal subgroup sizes, local labels, missing pair classes,
  offsets, row and label invariance, positive-definiteness safeguard, exact
  Gaussian fits, singular designs, invalid data and single-cluster inference
  suppression. A 70,000-observation one-cluster example counts 2,449,965,000
  pairs without allocating a dense pair/correlation matrix.
- The direct-module optimized test with `-O3 -march=native -fcheck=all
  -ffpe-trap=invalid,zero,overflow` also passed all 49 cases and 31,919 checks.
  With strict warnings, `gee.f90` has a preexisting unused local `sc` in the
  SCAD fitter. The optimized module was built with `-Wall -Wextra -Werror
  -Wno-compare-reals -Wno-error=unused-variable`, allowing that warning.
- Six selected earlier runtime regression suites passed: ordinary GEE,
  AR(1) GEE (60 models, 15,396 comparisons), SCAD GEE (120 models, 2,562
  checks), categorical GEE (80 datasets, 49,013 comparisons), GLM, and GLM
  score tests (80 datasets, 25,360 checks).

Reproduction:

```
python tools/generate_gee_nested_reference.py
python tools/verify_gee_nested_gfortran.py --all --regressions --jobs 4
```

FPM and native Windows execution were unavailable. The entire historical
runtime suite was not run. The existing linker warning about executable
stack in `glm_power_enet.o` remains. No new Fortran dependencies.
