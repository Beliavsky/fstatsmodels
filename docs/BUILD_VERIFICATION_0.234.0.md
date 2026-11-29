# Build verification — fstatsmodels v0.234.0

November 25, 2026; GNU Fortran 14.2.0 on Linux, statsmodels 0.14.6.

- Clean dependency-ordered compilation of all **185 library source units**
  with `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
  -fcheck=all -fbacktrace -O0`.
- All **493 test and example sources** compiled.
- `test_survival_inference` and `survival_inference_example` linked and ran
  with the full library. All **56 datasets** and **26,368 scalar comparisons**
  passed. Maximum scaled error `3.3307e-16`. The count includes 26,366
  frozen scalar references and two extreme near-one band limits.
- The fixtures include 54 datasets checked against statsmodels (quantiles
  close to floating-point equality use the independent product limit) and
  two additional independent edge cases. Among the quantile intervals,
  1,287 have no accepted event times and 1,276 have infinite upper limits.
- Focused `src/duration.f90` compilation succeeded with `-std=f2018 -O3
  -march=native -ffree-line-length-none -Wall -Wextra -Wno-compare-reals
  -Werror`. Focused test linked with the optimized duration and SciFort
  objects and ran using `-ffpe-trap=invalid,zero,overflow -fcheck=all`;
  maximum scaled error `5.5511e-16`, all 26,368 comparisons passed.
- Eleven prior runtime regression suites passed: `test_phreg_diagnostics`,
  `test_survdiff`, `test_phreg_regularized`, `test_duration`,
  `test_cumincidence`, `test_kernel_survival`, `test_kernel_cumincidence`,
  `test_mle_influence`, `test_glm_influence`, `test_armax_gls`,
  `test_feasible_gls`.

FPM was not installed. Native Windows/FPM execution and the complete
historical runtime suite were not verified. The existing unrelated
executable-stack linker warning for `count_restricted.o` remains.

Reproduction:

```sh
python tools/generate_survival_inference_reference.py
python tools/verify_survival_inference_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_survival_inference
fpm run --example survival_inference_example
```
