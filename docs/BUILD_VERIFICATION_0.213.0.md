# v0.213.0 — Build and numerical verification

## Numerical reference suite

`python tools/generate_elastic_net_reference.py` creates the 36 deterministic
Python statsmodels/SciPy comparisons used by `test/test_elastic_net.f90`.
The current reference and focused Fortran test passed:

```
PASS elastic-net: 36 cases, 5640 comparisons, max scaled discrepancy 1.08060E-08
```

The suite verifies per-coefficient KKT conditions, model coefficients,
fitted means and predictions, unpenalized likelihoods and penalized objectives.
Invalid-argument cases are also exercised. Python statsmodels version: 0.14.6.

## Build status

The full dependency-ordered GNU Fortran compilation passed using GNU
Fortran 12.2.0 on Linux with `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=all -fbacktrace -O0`:

```
PASS: 169 library source units and 451 test/example sources compile
PASS elastic-net: 36 cases, 5640 comparisons, max scaled discrepancy 1.08060E-08
```

The standalone `elastic_net_example` also compiled, linked, and ran through
the `statsmodels` umbrella module. Its Gaussian and Poisson cases converged.

The regression check script `tools/check_regression_0_213_0.py` compiled,
linked and successfully ran 13 earlier-release numerical test suites:
`test_nonlinear_ls`, `test_truncated_generalized_poisson`,
`test_generalized_poisson`, `test_treatment_effects`, `test_sur`, `test_gls`,
`test_mnlogit`, `test_betareg`, `test_gp_exact`, `test_gp_projected`,
`test_tmodel`, `test_truncated_poisson` and `test_truncated_negbin`.

```
PASS: 13 previous numerical regression suites
```

Native Windows `fpm build` and `fpm test` have not been run in this environment
because FPM is unavailable. All legacy runtime tests are not automatically
run by the new verification script; the `--all` option compiles all existing
test/example sources, but executes only the new test and example.
