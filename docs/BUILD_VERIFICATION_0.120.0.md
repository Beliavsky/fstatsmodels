# GNU Fortran build verification — v0.120.0

Source: v0.119.0 dual-package archive, extended with incremental rolling
normal-equation updates in both `src/rolling.f90` files.

| Check | Portable | Original |
|---|---|---|
| Complete GNU Fortran compilation | 91 / 91 | 92 / 92 |
| `-Werror=implicit-interface`, `-std=f2018`, `-fcheck=all` | Passed | Passed |
| Link and run `example/rolling_regression.f90` through umbrella module | Passed | Passed |
| Existing full-refit rolling fixture test (200 reference cases) | Passed | Passed |
| New incremental fixture/stress test | Passed | Passed |
| ARDL/UECM regression suite | Passed | Passed |
| BDS regression suite | Passed | Passed |
| Optimized rolling benchmark (coefficient agreement and speedup) | Passed | Passed |

Incremental expanded tests: 396,567 comparisons; 0 failures; max scaled
error 5.31714e-12 portable, 6.25106e-12 original. Benchmarks and caveats
are detailed in `CONTINUATION_0.120.0.md`.

The original package links with external LAPACK/BLAS libraries; the portable
one uses its own Fortran numerical implementations. FPM and Windows-native
compilation were not executed.
