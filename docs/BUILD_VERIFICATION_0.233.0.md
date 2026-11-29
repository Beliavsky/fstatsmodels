# Build verification — fstatsmodels v0.233.0

November 25, 2026; GNU Fortran 14.2.0 on Linux, statsmodels 0.14.6.

- Clean dependency-ordered build of all **185 library source units** with
  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
  -fbacktrace -O0`. The first invocation finished library compilation before
  the new test source had been written; rerunning used the resulting library
  objects and successfully linked and executed both new programs.
- All **491 test and example sources** compiled against that library.
- `test_phreg_diagnostics` and `phreg_diagnostics_example` ran successfully.
  All **48 datasets** and **67,425 scalar comparisons** passed; maximum
  scaled numerical error `8.6517e-10`. 32 of the reference datasets also
  match upstream diagnostics and covariance after recoding strata for
  the upstream martingale lookup.
- Focused `src/duration.f90` build passed with `-std=f2018 -O3 -march=native
  -ffree-line-length-none -Wall -Wextra -Wno-compare-reals -Werror`.
  The focused optimized test passed all 48 cases with maximum scaled error
  `8.6517e-10`. Equality of real event times intentionally defines ties.
- Ten previous runtime suites passed: `test_survdiff`,
  `test_phreg_regularized`, `test_duration`, `test_cumincidence`,
  `test_kernel_survival`, `test_kernel_cumincidence`, `test_mle_influence`,
  `test_glm_influence`, `test_armax_gls`, `test_feasible_gls`.

FPM was not installed in this environment. Native Windows/FPM and the
complete historical runtime suite were not run. The existing unrelated
executable-stack warning for `count_restricted.o` remains.

Reproduce with:

```sh
python tools/generate_phreg_diagnostics_reference.py
python tools/verify_phreg_diagnostics_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_phreg_diagnostics
fpm run --example phreg_diagnostics_example
```
