# v0.203.0 build and numerical verification

Environment: GNU Fortran (`/usr/bin/gfortran`) on Linux; Python statsmodels
0.14.6, NumPy, SciPy. FPM executable not installed. Fortran compilation used
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
-fbacktrace -O0`.

Commands (run from project root):

```text
python tools/generate_betareg_reference.py
python tools/verify_betareg_gfortran.py --all --build ../process-build
python tools/verify_gls_gfortran.py --build ../process-build
python tools/verify_process_regression_gfortran.py --build ../process-build
```

Recorded output:

```text
PASS BetaModel cases=80, numerical comparisons=50742, maximum scaled error=1.642E-07
Mean coefficients:          0.304173    -0.529280
Log precision coefficients:     3.522595     0.470848
Log likelihood:    26.040108
Predicted means:           0.687691     0.678141     0.668439
Predicted variances:       0.009338     0.009140     0.008939
PASS: 159 library source units and 431 tests/examples compile
PASS GLS cases=220, numerical comparisons=24016, maximum scaled error=3.736E-13
PASS ProcessMLE numerical comparisons=5719, maximum relative scaled discrepancy=2.8705E-08
PASS ProcessMLE fit reference cases=5
PASS GP cases=65, maximum scaled discrepancy=1.3212E-14
PASS GP numerical comparisons=2024
PASS projected GP cases=126, maximum scaled discrepancy=6.3926E-11
PASS projected GP numerical comparisons=5837
```

Additionally, a **separate clean build** used `--build ../build203_clean`
and compiled all 159 library sources from scratch, then compiled and ran
`test_betareg` and `betareg_example`, and compiled all 431 test/example
sources from scratch. It finished with exit status 0.

Warnings from linking `count_restricted.o` about an executable
stack are inherited from an existing module. No new compilation or execution
errors were reported. The `--all` check compiles all source units and all
standalone tests/examples (with reused unchanged object files); it **does not
run the entire legacy test suite**. Native Windows `fpm build`/`fpm test` have
not been executed.
