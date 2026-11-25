# v0.204.0 compilation and numerical tests

Tested on Linux with `/usr/bin/gfortran`, NumPy, SciPy and Python statsmodels
0.14.6. The Fortran Package Manager (`fpm`) executable is not installed here.

Flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0`.

```text
python tools/generate_tmodel_reference.py
  Wrote 60 cases, 14 direct Python TLinearModel likelihood crosschecks

python tools/verify_tmodel_gfortran.py --all --build ../process-build
  PASS Student-t model reference cases=60, comparisons=17805,
       maximum scaled discrepancy=4.4297E-05
  PASS example/both free and fixed df
  PASS: 160 library source units and 433 test/example sources compile

python tools/verify_betareg_gfortran.py --build ../process-build
  PASS BetaModel cases=80, numerical comparisons=50742,
       maximum scaled error=1.642E-07

python tools/verify_gls_gfortran.py --build ../process-build
  PASS GLS cases=220, numerical comparisons=24016,
       maximum scaled error=3.736E-13

python tools/verify_process_regression_gfortran.py --build ../process-build
  PASS ProcessMLE fitting cases=5 and 5719 prior comparisons
  PASS exact GP cases=65, comparisons=2024
  PASS projected GP cases=126, comparisons=5837
```

The `--all` build uses cached unchanged object files. It **compiles** all
433 test/example files, but it does not **execute** the entire legacy suite.

A second build used a fresh `../build204_clean` directory. The first
`--all` invocation hit the execution time limit after compiling 136 of
160 library units without errors; the remaining dependency units were
then compiled using the same fresh build directory with
`python tools/verify_tmodel_gfortran.py --build ../build204_clean`.
**All 160 source objects now exist from this clean build**, and the new test
and example both compiled, linked and executed successfully with the clean
library objects. The 433 test/example source compilation check above was
performed separately using the existing cache, not from scratch.

An existing `count_restricted.o` linker warning requests an executable
stack. Native Windows FPM builds and tests remain unverified.
