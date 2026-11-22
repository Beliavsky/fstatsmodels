# Build verification — v0.187.0

**New API:** `statsmodels.distributions.edgeworth` normal Edgeworth expansion
and `cumulant_from_moments` translated to Fortran and exported through umbrella
`statsmodels` module in both variants.

**Toolchains:** GNU Fortran 14.2.0, Python 3.13, statsmodels 0.14.6.
Fortran flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=bounds -O0`. The standard variant linked with BLAS/LAPACK.

| Check | Portable | BLAS/LAPACK |
| --- | ---: | ---: |
| Library files compiled/reused | 141/141 | 142/142 |
| Source files rebuilt | 2 | 2 |
| Example/test sources checked | 395/395 | 395/395 |
| Python Edgeworth reference cases | 700/700 | 700/700 |
| Python moment-to-cumulant reference cases | 700/700 | 700/700 |
| Numerical and validation checks | 70,712 | 70,712 |
| Maximum scaled discrepancy | 3.35758e-13 | 3.35758e-13 |
| New example compiled and run | PASS | PASS |
| Existing Bernstein, asymmetric-kernel, empirical, discrete, proportion/power, moment, GOF, rates, and regression checks | PASS | PASS |

Both builds reused verified v0.186.0 unchanged `.o` and `.mod` files while
recompiling `edgeworth.f90` and `statsmodels.f90`. The two new
example/test files were compiled. Existing example/test objects were reused
and all 395 source files were checked for presence of a verified object.
This is an **incremental source verification**, not a clean Windows FPM build.

Reproduce from either package directory:

```sh
python tools/verify_edgeworth_gfortran.py --all
```

Pass `--reuse /path/to/v0.186.0/object-cache` for the incremental workflow.
See `docs/CONTINUATION_0.187.0.md` for formulas, usage, and limitations.
