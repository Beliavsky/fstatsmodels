# Build verification v0.269.0

Environment: Linux, GNU Fortran 14.2.0, Python statsmodels 0.14.6,
NumPy/SciPy. Direct build command:
`python tools/verify_gee_constrained_gfortran.py --all --regressions --jobs 4`.

- Independent reference generator: 205 transformed constrained fits and
  205 explicit statsmodels constraint comparisons, with fixed reference
  working correlation matrices in the Python comparisons.
- New checked and optimized tests: 205 datasets, 103371 checks, maximum
  scaled numerical error 9.239267562175686e-12. Tests cover all six ordinary
  working correlation structures, transformed covariance and robust score
  tests, redundant and inconsistent restrictions, QIC, and a 60000-row
  analytical stress case.
- Clean library compilation: 196/196 Fortran source units.
- All 563 test/example sources compiled; integrated new test and example passed.
- All 14 selected earlier runtime regression suites passed: gee_global_odds,
  glm_constrained, categorical_gee, gee, gee_ar1, gee_nested, gee_unstructured,
  gee_stationary, gee_bias_reduced, gee_qic, gee_score, gee_regularized, glm,
  and glm_score.
- Existing executable-stack linker warning remains. Native Windows and
  FPM execution, and the complete historical runtime suite, were not tested.
