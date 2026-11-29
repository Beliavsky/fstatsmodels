# Build verification v0.268.0

Environment: Linux, GNU Fortran 14.2.0, Python statsmodels 0.14.6,
NumPy/SciPy. The full project was compiled directly with gfortran, using
`tools/verify_gee_global_odds_gfortran.py --all --regressions --jobs 4`.
No native Windows or FPM executable was available in this environment.

## Results

- Python independent reference generation: 45 converged estimating-equation
  solutions; 27 direct statsmodels matches; 4 cases requiring shrinkage.
- New checked and optimized tests: 45 datasets, 43,885 numerical and
  validation checks, maximum scaled numerical error 6.4418e-10, five exact
  independence special cases. The optimized standalone module and test
  were compiled with `-O3 -march=native -ffpe-trap=invalid,zero,overflow`;
  the module additionally passed `-Wall -Wextra -Werror`.
- Clean library compilation: 195/195 Fortran source units. All 561
  test/example sources compiled. Checked flags: `-std=f2018`,
  `-ffree-line-length-none`, `-Werror=implicit-interface`, `-fcheck=all`,
  `-fbacktrace`, `-O0`.
- New integrated public-module test and example: PASS.
- Twelve earlier runtime regression suites: PASS. The suites are
  categorical_gee (80 datasets), gee, gee_ar1, gee_nested, gee_unstructured,
  gee_stationary, gee_bias_reduced, gee_qic, gee_score, gee_regularized,
  glm, and glm_score.
- Existing GNU linker warning: glm_power_enet.o requires an executable
  stack; this predates the change. The complete historical runtime suite
  and native Windows FPM builds were not run.

The 27 upstream comparisons cover the unprojected compatible estimated
and fixed-association cases. Symmetric pooling and the continuous
positive-definite safeguard intentionally differ from upstream behavior;
all 45 datasets were independently checked against dense covariance,
SciPy root solving, and generalized-eigenvalue shrinkage calculations.

The sparse-table analytical check recovered OR=5329, and tests cover
fixed odds ratios from 1e-6 to 1e6, singleton clusters and invalid ratios.
