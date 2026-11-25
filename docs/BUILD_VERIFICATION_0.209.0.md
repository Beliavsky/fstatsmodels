# v0.209.0 — Build and numerical verification

Environment: Linux GNU Fortran, `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=all -fbacktrace -O0`;
Python statsmodels 0.14.6, NumPy and SciPy. FPM is not installed here.

## New treatment-effect implementation

```text
python tools/generate_treatment_effects_reference.py
Wrote 36 reference datasets

python tools/verify_treatment_effects_gfortran.py --all
PASS treatment effects datasets=36, comparisons=4607,
     maximum scaled discrepancy=8.3267E-15
AIPW average treatment effect: 1.766651
Potential-outcome means: 1.424461 3.191112
PASS: 165 library source units and 443 test/example sources compile
```

The reference generator uses Python `statsmodels.treatment.treatment_effects`
with `return_results=False` for all 11 available method/target combinations:
normalized IPW (ATE, ATT, ATU), regression adjustment (ATE, ATT, ATU), AIPW,
AIPW-WLS, and IPW-RA (ATE, ATT, ATU). The test additionally verifies
control/treated OLS coefficients, the Fortran-fitted logistic selection model
against statsmodels Logit, metadata, invariants, and invalid inputs.

The `--all` check compiles every module-providing `.f90` under `src/` and
every `.f90` test/example source, but it **executes only** the new treatment
effects test and example. This is not a complete historical FPM test run.

## Selected earlier-release numerical regression suites

Command: `python tools/verify_treatment_effects_regressions.py` (after building
with `--all`). All nine selected suites compiled, linked, and ran against the
v0.209.0 library:

```text
sur: PASS, 42 datasets, 12889 comparisons
gls: PASS, 220 cases, 24016 comparisons
mnlogit: PASS, 60 cases, 104163 comparisons
betareg: PASS, 80 cases, 50742 comparisons
tmodel: PASS, 60 cases, 17805 comparisons
truncated_poisson: PASS, 48 datasets, 87372 comparisons
truncated_negbin: PASS, 36 datasets, 99387 comparisons
gp_exact: PASS, 2024 comparisons
gp_projected: PASS, 5837 comparisons
PASS: 9 earlier-release numerical suites executed
```

The Fortran linker printed an executable-stack warning for the **existing**
`count_restricted.o`, but linking and execution completed. This new module
does not introduce that warning.

## Remaining verification limitations

- Native Windows `fpm build`/`fpm test` were not performed here because FPM is
  not installed in this environment.
- The full legacy test suite was compiled but not executed as a whole.
- The statistical comparison covers point estimates; joint nuisance-adjusted
  GMM covariance and inference are not part of this release.
