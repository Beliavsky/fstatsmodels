# v0.207.0 — Compilation and numerical verification

Validation environment: Linux GNU Fortran (`gfortran`), Python statsmodels
0.14.6, NumPy and SciPy. FPM was not installed in the test environment.

The verification runner `tools/verify_truncated_negbin_gfortran.py` uses

```text
-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0
```

## Numerical verification

```text
python tools/generate_truncated_negbin_reference.py
  Wrote 36 deterministic NB-P reference datasets (p=1,2; t=0..3)
python tools/verify_truncated_negbin_gfortran.py
  PASS truncated NB-P datasets=36, comparisons=99387,
       maximum scaled discrepancy=2.40902e-7
```

The reference verifies fitted parameters (including raw dispersion alpha),
standard errors, covariance, log likelihood, AIC/BIC, analytical scores,
observed Hessians, truncated conditional means and variances, base means,
and count probabilities. Invalid-input and exposure-offset equivalence tests
also pass. An example compiles, links and runs with fitted dispersion around
0.475358. The previously implemented truncated-Poisson code is unchanged.

## Entire Fortran project

The FPM source tree has 163 library source files and 439 test/example files.
The full `--all` verification passes:

```text
PASS: 163 library source units and 439 test/example sources compile
```

The build was initialized in a new directory and completed across multiple
resumed invocations (to respect per-command execution limits). The final
invocation reused previously compiled modules and objects. All library and
test/example source units compiled successfully at least once. This checks
source compilation but does **not** run the full legacy test suite. The
new target-linked test and example were executed successfully.

## Previously added model regression tests

Additional numerical checks completed using the same build directory:

```text
PASS truncated Poisson datasets=48, comparisons=87372
PASS MNLogit datasets=60, comparisons=104163
PASS Student-t regression datasets=60, comparisons=17805
PASS BetaModel datasets=80, comparisons=50742
PASS GLS datasets=220, comparisons=24016
PASS ProcessMLE fitted reference cases=5
PASS exact GP datasets=65, comparisons=2024
PASS projected GP datasets=126, comparisons=5837
```

## Limitations

The native Windows `fpm build`/`fpm test` commands remain **unverified**.
Further regression tests for older model families may be run using the
existing `tools/verify_*_gfortran.py` scripts. For consistency with the
previous release's methodology, the compiler emits the existing
`count_restricted.o` executable-stack linker warning; it is unrelated to
this new module.
