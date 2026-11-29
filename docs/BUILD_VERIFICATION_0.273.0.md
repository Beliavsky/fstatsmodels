# Build verification — v0.273.0

2026-11-26, GNU Fortran 14 on Linux. Python statsmodels 0.14.6.

- Independent reference generator: 52 fits; 18 explicit upstream CUE objective
  minimizations, four direct `fit(maxiter='cue')` comparisons, six LIML eigenvalue checks.
- Clean checked build (`-std=f2018 -O0 -fcheck=all -Werror=implicit-interface`):
  197 library source units; 571 test/example source units compiled.
- Integrated CUE test: 52 reference fits, 11,699 numerical/validation comparisons;
  maximum scaled error 5.99422e-9, maximum off-optimum gradient error 3.37543e-11.
- Focused optimized build (`-std=f2018 -O3 -march=native -Wall -Wextra -Werror
  -ffpe-trap=invalid,zero,overflow`): same 52 fits and 11,699 comparisons passed;
  maximum scaled error 5.99422e-9, gradient error 3.28688e-11.
- Example passed in both builds; demonstrates differing two-step and CUE estimates.
- Earlier runtime suites: IV/GMM (21 reference cases), GLM score (80 datasets),
  constrained GLM (64 fits), all passed.
- GNU linker emits executable-stack warnings for internal-procedure callbacks and the existing
  GLM power elastic-net object. Native Windows FPM and the full historical runtime suite
  have not been executed.

Reproduce with `python tools/generate_ivgmm_cue_reference.py` and
`python tools/verify_ivgmm_cue_gfortran.py --all --regressions --jobs 4`.
