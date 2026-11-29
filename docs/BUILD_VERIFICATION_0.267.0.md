# Build verification for v0.267.0

Verified on Linux with GNU Fortran 14.2.0, 26 November 2026.

- Reference generator: 205 independent dense-matrix datasets, including 205 direct statsmodels 0.14.6 `GEE.compare_score_test` comparisons with fixed working correlations at the null fit (12 independence, 12 exchangeable, 60 AR(1), 49 nested, 36 unstructured, 36 stationary).
- Focused runtime-checked and optimized score-module tests: all 205 datasets passed, including redundant and rescaled designs, singular covariance, and the 60,000-observation analytical case. 2,257 numerical and validation checks; maximum scaled discrepancy 3.53595e-12.
- Integrated clean dependency-ordered compilation: all 195 library units and 559 test/example sources compiled. The integrated score test passed with the same error, and the new example executed successfully.
- Eleven selected earlier runtime regression suites passed: GEE QIC, bias-reduced GEE, stationary GEE, unstructured GEE, nested GEE, ordinary GEE, AR(1) GEE, SCAD GEE, categorical GEE, GLM, and GLM score tests.

Reproduce with:

```
python tools/generate_gee_score_reference.py
python tools/verify_gee_score_gfortran.py --all --regressions --jobs 4
```

Native Windows FPM execution and the entire historical runtime suite were not verified. The existing GNU linker executable-stack warning remains. Weighted, regularized, and categorical GEE score tests, and automatic restriction parameterization, are outside the scope of this checkpoint.
