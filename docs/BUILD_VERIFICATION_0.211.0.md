# Build and numerical verification — v0.211.0

## Environment and scope

- GNU Fortran on Linux, Fortran 2018 mode; Python statsmodels 0.14.6,
  NumPy and SciPy for **reference generation only**.
- Fortran compile flags:

  `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace -O0`
- No new runtime library dependencies. Native Windows FPM was **not** run.

## New numerical tests

Commands executed:

```bash
python tools/generate_truncated_generalized_poisson_reference.py
python tools/verify_truncated_generalized_poisson_gfortran.py --all \
    --build /mnt/data/work_0211/build_cache
```

**PASS:** 24 deterministic reference datasets (GP-1 and GP-2, truncation 0–3,
positive and negative admissible dispersion) generated. The new Fortran test
passed **73,743 scalar comparisons**, maximum scaled discrepancy
`5.298e-8`. This includes likelihoods, scores, Hessians, full MLE parameters
and covariance, predictions, AIC/BIC, single-observation prediction, and
invalid-input checks. Selected gradients additionally agree with fourth-order
finite differences of statsmodels log likelihood to within `1e-9` relative.

The legacy statsmodels 0.14.6 GP-2 gradient is known to be wrong and **was not
used as the reference**; it was fixed in statsmodels 0.15.1. The 0.14.6 log
likelihood was cross-checked against the independent mathematical likelihood.

## Compilation of the entire project

**PASS:** 167 library source units and **447 test/example source files** compile
under the flags above, including the umbrella `statsmodels` module, all new
functions, the test and the standalone example. The new test and example
linked and executed.

The build reused previously compiled, unchanged v0.210.0 objects from a
verified full clean build and recompiled the changed sources; this run does
not claim a separate clean build of every source in v0.211.0.

## Earlier algorithm regression tests

**PASS:** 10 prior numerical suites compiled/linked and executed against the
updated source tree, covering treatment effects, SUR, GLS, MNLogit,
beta regression, Student-t regression, truncated Poisson and NB-P,
exact Gaussian processes, and projected Gaussian processes.

The entire historical runtime test suite and native Windows FPM run remain
unverified.
