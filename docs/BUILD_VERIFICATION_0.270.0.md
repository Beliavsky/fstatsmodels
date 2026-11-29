# Build verification v0.270.0

Environment: Linux, GNU Fortran 14.2.0, Python statsmodels 0.14.6,
SciPy 1.17.0. Commands:

```
python tools/generate_gee_weighted_reference.py
python tools/verify_gee_weighted_gfortran.py --all --regressions --jobs 4
```

- 54 independent dense reference fits; 45 fixed-association statsmodels
  coefficient comparisons, including 27 cases with matching conventional
  and robust covariance matrices.
- Final integrated checked test: 54 datasets, 17326 checks, maximum scaled
  error 8.1139e-13. Focused optimized test (`-O3 -march=native`, floating-point
  exception traps) also passed, maximum scaled error 8.1138e-13; the focused
  test omits the unweighted-score post-estimation rejection check, which is
  exercised by the integrated test.
- Initial clean library compilation: 196 units. After the centered
  cross-product improvement, dependent modules were rebuilt and the final
  integrated test, example and affected test/example sources recompiled.
  All 565 test/example sources compiled across the clean and final builds.
- All 15 selected earlier runtime suites passed again on the final sources:
  gee_constrained, gee_global_odds, glm_constrained, categorical_gee, gee,
  gee_ar1, gee_nested, gee_unstructured, gee_stationary, gee_bias_reduced,
  gee_qic, gee_score, gee_regularized, glm and glm_score.
- Tests include two 30000-observation clusters, rho=0.999999,
  observation-order and weight-unit invariance, unit-weight equivalence,
  singular-design detection and single-cluster inference guards.
- The existing executable-stack linker warning remains. Native Windows and
  FPM execution, and the complete historical runtime suite, were not tested.
