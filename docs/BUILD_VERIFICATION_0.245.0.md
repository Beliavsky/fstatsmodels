# Build verification for 0.245.0

Grouped kernel covariance passed the following checks on Linux using
GNU Fortran 14.2.0, Python statsmodels 0.14.6, SciPy 1.17.0 and NumPy 2.3.5.

- 96 reference datasets, 672 location-pair evaluations, and 39,016 numerical
  and validation checks passed. Maximum scaled error: 3.4781e-12.
- All reference values were obtained by independent ordered-pair enumeration;
  312 query pairs were additionally checked directly against statsmodels.
- The tests include unequal group sizes, additive and product kernels,
  bandwidth modes, distant queries, symmetry, row and label invariance,
  degeneracy, and 50,000-observation stress cases (one group or 50,000 groups).
- The focused optimized build passed with `-O3 -march=native -Wall -Wextra
  -Werror -fcheck=all -ffpe-trap=invalid,zero,overflow` on the new module.
- All 187 library units and 515 test/example sources compiled with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`. The new test and example ran through the
  public `statsmodels` module.
- All 30 selected earlier runtime regression suites passed, including
  the three correlation-tool/factor suites, proportion tests, count
  diagnostics, empirical likelihood, survival, influence diagnostics,
  ARMAX GLS and feasible GLS.

The preexisting executable-stack linker warning from count_restricted.o
remains. FPM was not installed; native Windows/FPM execution and the full
historical runtime suite were not tested. The estimator requires centered
process values to estimate covariance and does not guarantee positive
semidefiniteness of an assembled covariance matrix across multiple
locations. No user-defined kernel callbacks, automatic mean estimation,
confidence intervals or cross-validated bandwidths are implemented.

## Reproduction

```sh
python tools/generate_kernel_covariance_reference.py
python tools/verify_kernel_covariance_gfortran.py --all --regressions --jobs 4
```
