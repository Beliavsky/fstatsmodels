# GNU Fortran build verification — v0.121.0

Source: v0.120.0 dual-package archive, extended with `src/recursive_ls.f90` and tests in both variants.

| Check | Portable | Original |
|---|---|---|
| Complete strict source compilation | 92 / 92 | 93 / 93 |
| `-std=f2018 -fcheck=all -Werror=implicit-interface` | Passed | Passed |
| Link/run `example/recursive_ls_example.f90` through `use statsmodels` | Passed | Passed |
| New RecursiveLS reference fixtures: 160 datasets, 308,094 comparisons | Passed | Passed |
| Existing incremental RollingOLS/WLS regression | Passed | Passed |
| Existing ARDL/UECM regression | Passed | Passed |
| Existing BDS regression | Passed | Passed |
| Existing structural stability regression | Passed | Passed |

The maximum scaled difference from statsmodels 0.14.6 was 6.16e-10 for well-conditioned cases, with one deliberately ill-conditioned case at 1.79e-6 (independent QR computation agrees more closely with Fortran than statsmodels). GNU Fortran complete-library compilation/linking succeeded in both variants. The original links with system LAPACK/BLAS, portable without external libraries. Native Windows FPM was not installed or executed.
