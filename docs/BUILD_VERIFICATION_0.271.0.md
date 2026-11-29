# Build verification v0.271.0

Verified 2026-11-26 using GNU Fortran on Linux, Python statsmodels 0.14.6,
NumPy 2.3.5 and SciPy 1.17.0.

- Independent dense reference generator: 45 cases, six statsmodels
  fixed-association AR(1) coefficient comparisons, passed.
- Focused runtime-checked build: all 45 cases, 19,992 comparisons, maximum
  scaled discrepancy 1.3563e-11.
- Optimized build of gee.f90 and gee_ar1.f90 with `-O3 -march=native`,
  floating-point exception traps, strict warning checks except existing
  unused-variable and exact-real-comparison warnings: same 45 cases,
  19,992 comparisons, maximum scaled discrepancy 1.3563e-11.
- Clean full-library GNU Fortran build: 196 source units; flags
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`.
- New integrated test through public statsmodels module: passed all 45 cases.
- Integrated example: passed (final example uses min_eigen=0.18).
- All 567 test/example sources compiled.
- Sixteen earlier runtime suites passed: weighted GEE, constrained GEE,
  global odds GEE, constrained GLM, categorical GEE, ordinary GEE, AR(1),
  nested, unstructured, stationary, bias-reduced GEE, QIC, GEE score,
  regularized GEE, GLM and GLM score.
- Long-cluster tests: 60,000 observations with nonconstant weights, using
  AR(1), nested and stationary structured solvers; passed analytical
  coefficient, conventional and bias-reduced covariance checks.

Reproduce:

```
python tools/generate_gee_structured_weights_reference.py
python tools/verify_gee_structured_weights_gfortran.py --all --regressions --jobs 4
```

The existing executable-stack linker warning remains. Native Windows FPM
execution and the complete historical runtime test suite were not checked.
