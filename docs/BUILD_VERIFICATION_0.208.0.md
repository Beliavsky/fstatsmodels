# v0.208.0 — Build and numerical verification

Validation environment: Linux GNU Fortran (`gfortran`) using
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all
-fbacktrace -O0`; Python statsmodels 0.14.6 with NumPy 2.3.5. FPM is
not installed in this verification environment.

## New SUR algorithm

```text
python tools/generate_sur_reference.py
Wrote 42 SUR reference datasets

python tools/verify_sur_gfortran.py
PASS SUR datasets=42, comparisons=12889,
     maximum scaled discrepancy=5.1903E-15
SUR example converges in 4 FGLS iterations
```

The generator checks nine stacked-system reference cases against Python
statsmodels.GLS and all 42 cases against independent dense NumPy GLS normal
equations. Tests cover known sigma, OLS-initialized two-step FGLS, iterative
FGLS, varying active regressor counts, inference, joint likelihood,
heterogeneous equation variances, common-design equivalence to OLS,
first-row predictions and invalid inputs.

## Full compilation

The command `python tools/verify_sur_gfortran.py --all` also checks every
module-providing `.f90` library source and compiles every `.f90` file in the
`test/` and `example/` directories. Because clean compilation of this large
project takes more than a single execution window, successive invocations
reuse compiled objects.

The complete dependency-ordered verification finished successfully:

```text
PASS: 164 library source units and 441 test/example sources compile
```

This mode **compiles** the complete test/example suite but **executes only**
the new SUR test and example. It is not equivalent to running `fpm test`
over all historical tests.

## Regression tests of previous releases

All ten previous-release suites compiled, linked, and ran successfully against
the v0.208.0 library:

```text
GLS: 220 datasets, 24,016 comparisons
MNLogit: 60 datasets, 104,163 comparisons
Student-t regression: 60 datasets, 17,805 comparisons
Beta regression: 80 datasets, 50,742 comparisons
Truncated Poisson: 48 datasets, 87,372 comparisons
Truncated negative binomial: 36 datasets, 99,387 comparisons
Exact Gaussian process: 65 datasets, 2,024 comparisons
Projected Gaussian process: 126 datasets, 5,837 comparisons
ProcessMLE: 5,719 numerical comparisons
ProcessMLE fitting: 5 cases
PASS: 10 previous-release regression suites executed
```

This checks selected regressions, not the full legacy test suite.

Native Windows FPM build and test commands remain unverified.
