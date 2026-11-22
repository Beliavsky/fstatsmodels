# Build verification — 0.186.0

**Target:** `statsmodels.distributions.bernstein` univariate and bivariate
Bernstein-polynomial distribution constructors, densities, cumulative
probabilities, and marginal distributions.

**Toolchain:** GNU Fortran 14.2.0; Python 3.13; statsmodels 0.14.6;
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds -O0`.
The standard variant linked with BLAS/LAPACK.

| Verification | Portable | BLAS/LAPACK |
| --- | ---: | ---: |
| Source modules compiled/reused | 140/140 | 141/141 |
| Example and test files compiled/reused | 393/393 | 393/393 |
| Python statsmodels datasets | 740/740 | 740/740 |
| Numerical and validation assertions | 53,214 | 53,214 |
| Maximum scaled difference | 8.88178e-15 | 8.88178e-15 |
| New test and new example compiled, linked, run | pass | pass |
| Nine retained statistical tests/examples | pass | pass |

The new `bernstein.f90` and changed `statsmodels.f90` were built;
unchanged sources were satisfied by objects from the v0.185.0 verified build.
All 393 test/example sources were checked; 391 unchanged objects were reused,
with the two new files recompiled. This is an incremental verification,
not a fresh clean FPM build. No native Windows FPM invocation was performed.

From either package root:

```sh
python tools/verify_bernstein_gfortran.py --all
```

For details, see `docs/CONTINUATION_0.186.0.md`.
