# v0.202.0 build and numerical verification

Environment: GNU Fortran via `/usr/bin/gfortran`, Python statsmodels 0.14.6,
NumPy; FPM executable not installed. The tests were executed on Linux with
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
-fbacktrace -O0`.

Command:

```
python tools/verify_gls_gfortran.py --all --build ../process-build
```

Results:

```
PASS GLS cases=220, numerical comparisons=24016, maximum scaled error=3.736E-13
GLS intercept and slope:    1.524322    2.181349
GLS standard errors:        0.096563    0.136561
Gaussian log likelihood:      4.091839
Predictions:                 0.433647    1.524322    2.614996
PASS: 158 library source units and 429 tests/examples compile
```

These checks used a build cache from the previous release. Unchanged sources
were not recompiled, but the changed source modules and new test and example
were compiled and linked. This is a compilation check of all test/example
sources, **not** execution of all 429 programs. Direct `fpm build` and `fpm
test` on Windows remain unverified.
