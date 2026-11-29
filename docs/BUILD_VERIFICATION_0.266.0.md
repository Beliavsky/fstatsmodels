# Build verification for v0.266.0

Verified on Linux with GNU Fortran 14.2.0, 26 November 2026.

- Reference generator: 205 datasets spanning all six ordinary GEE working correlation structures (12 independence, 12 exchangeable, 60 AR(1), 49 nested, 36 unstructured, 36 stationary). All 615 direct statsmodels 0.14.6 QIC comparisons passed.
- Focused runtime-checked build: 205 datasets, 24,016 scalar comparisons and validation checks, maximum scaled discrepancy 2.9975e-12.
- Focused optimized `-O3 -march=native` build with floating-point exception checks: 205 datasets and 24,016 checks, maximum scaled discrepancy 2.9971e-12.
- Integrated clean dependency-ordered compilation: all 194 library source units and all 557 test/example sources compiled.
- Integrated QIC test passed through the public statsmodels module (24,016 checks, maximum scaled discrepancy 2.9975e-12). The example executed successfully.
- Ten earlier runtime regression suites passed: bias-reduced GEE, stationary GEE, unstructured GEE, nested GEE, ordinary GEE, AR(1) GEE, SCAD GEE, categorical GEE, GLM and GLM score tests.
- The 60,000-observation analytical QIC test, near-saturation tests, common-scale and coefficient-unit invariance checks passed.

Reproduce the integrated build and selected regressions with:

```
python tools/generate_gee_qic_reference.py
python tools/verify_gee_qic_gfortran.py --all --regressions --jobs 4
```

Native Windows FPM execution and the complete historical runtime test suite were not verified. The existing GNU linker executable-stack warning for internal procedure callbacks remains. QIC for weighted, categorical or regularized GEE is outside this checkpoint's scope.
