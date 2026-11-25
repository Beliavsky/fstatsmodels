# Build and numerical verification — v0.212.0

## Environment and flags

- Linux, GNU Fortran (Fortran 2018); Python statsmodels 0.14.6, NumPy and
  SciPy for **reference generation only**.
- Compilation flags: `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- Fortran runtime has no new external dependencies. Native Windows FPM
  execution was not tested.

## New algorithm test

```bash
python tools/generate_nonlinear_ls_reference.py
python tools/verify_nonlinear_ls_gfortran.py --all \
    --build /mnt/data/work_0211/build_cache
```

**PASS:** All 48 deterministic reference datasets, 9,432 scalar
comparisons; maximum scaled discrepancy `8.1823e-9`.
These include weighted/unweighted nonlinear least squares, optional analytic
or automatically differentiated model Jacobians, four nonlinear model
families, parameter/covariance estimates and statistical diagnostics,
new-row predictions, and invalid input rejection.

## Integration compilation

**PASS:** 168 library source units and 449 standalone test/example source
files compiled. The new test and example were linked and executed against
the compiled library. The build reused cached objects for unchanged sources
from v0.211.0; this is **not** a separate clean compilation of every source.

## Existing regression tests

**PASS:** 10 selected prior-release numerical suites executed against the
updated code: treatment effects, SUR, GLS, multinomial logit, beta
regression, Student-t regression, truncated Poisson regression,
truncated negative-binomial regression, exact GP and projected GP.

**Not verified:** native Windows FPM, and the complete historical runtime
test suite. The complete test/example source compilation is not equivalent
to executing all 449 programs.
