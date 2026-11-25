# v0.205.0 compilation and numerical checks

Linux GNU Fortran, Python statsmodels 0.14.6, NumPy and SciPy were used.
FPM is not installed in the Linux verification environment.

Compiler flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0`.

```text
python tools/generate_mnlogit_reference.py
  Wrote 60 multinomial-logit reference datasets
python tools/verify_mnlogit_gfortran.py --all --build ../process-build
  PASS: 161 library source units and 435 test/example sources compile
python tools/verify_mnlogit_gfortran.py --build ../process-build
  PASS MNLogit reference cases=60, comparisons=104163,
       maximum scaled discrepancy=4.9178e-8
python tools/verify_tmodel_gfortran.py --build ../process-build
  PASS Student-t regression cases=60 and comparisons=17805
python tools/verify_betareg_gfortran.py --build ../process-build
  PASS beta-regression cases=80 and comparisons=50742
python tools/verify_gls_gfortran.py --build ../process-build
  PASS GLS cases=220 and comparisons=24016
python tools/verify_process_regression_gfortran.py --build ../process-build
  PASS ProcessMLE, exact Gaussian process, and sparse Gaussian process
```

The full `--all` compilation uses a cache of unchanged `.o`/`.mod` files.
Only the newly changed modules are recompiled automatically; these modules,
new tests and the example are compiled, linked and executed. The 435 legacy
and new test/example sources are **compiled**, not all executed.

A separate clean build was also run in `../build205_clean` with no existing
object or module cache. All **161** library source units compiled from scratch;
then all **435** test/example sources compiled in the same build directory.
The new MNLogit reference test and example were linked and run against these
clean objects, with identical results. The two clean invocations were resumed
after execution time limits; no compilation errors were encountered.

An existing `count_restricted.o` object requests an executable stack at link
time. This warning predates this release. Native Windows `fpm build` and
`fpm test` have **not** been verified here.
