# Build verification: v0.263.0

GNU Fortran 14.2.0, Linux x86-64, Python statsmodels 0.14.6.

- Clean build: all 194 library source units compiled with `-std=f2018
  -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace
  -O0`. All 551 test/example source units compiled. The new test and example
  linked and ran through the public `statsmodels` module.
- 36 independent dense-reference datasets; 23,307 numerical and validation
  checks; maximum scaled error 6.7518e-12 (abs(actual-reference)/(1+abs(reference))).
  Reference generation verified 15 direct statsmodels fits including coefficients,
  both covariance matrices, and working correlations. All 36 cases were checked
  against independent dense GEE calculations with eigenvalue-based shrinkage.
  Seven cases require projection; 18 have sparse off-diagonal occasion pairs.
- Tests cover Gaussian, Bernoulli-logit and Poisson-log families, incomplete
  observation schedules, sparse and absent pairs, arbitrary labels, observation
  order invariance, zero residual variance, duplicate occasion rejection,
  single-cluster inference handling, exact Gaussian fits, and forced independence.
  A separate 60,000-observation test also passed.
- Optimized direct-module build with `-O3 -march=native -fcheck=all
  -ffpe-trap=invalid,zero,overflow` passed the same 36 cases and 23,307 checks.
  Strict warnings used `-Wall -Wextra -Werror -Wno-compare-reals
  -Wno-error=unused-variable`; the existing unused local `sc` in the SCAD
  fitter remains.
- Seven selected previous runtime suites passed: nested GEE (49 datasets,
  31,919 checks), ordinary GEE, AR(1) GEE (60 models, 15,396 comparisons),
  SCAD GEE (120 models, 2,562 checks), categorical GEE (80 datasets, 49,013
  comparisons), GLM, and GLM score tests (80 datasets, 25,360 checks).

Reproduction:

```
python tools/generate_gee_unstructured_reference.py
python tools/verify_gee_unstructured_gfortran.py --all --regressions --jobs 4
```

Native Windows and FPM execution were unavailable. The full historical
runtime suite was not run. The existing executable-stack linker warning in
`glm_power_enet.o` remains. No new Fortran dependencies.
