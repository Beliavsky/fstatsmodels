# Build and numerical verification — v0.210.0

## Environment

- Linux with GNU Fortran (`gfortran`) and Fortran 2018 syntax.
- Reference generation: Python statsmodels 0.14.6, NumPy and SciPy.
- No external BLAS/LAPACK, NLopt or other native numerical library.
- Native Windows FPM tests are **not** run in this environment.

## New generalized-Poisson numerical suite

Executed:

```bash
python tools/generate_generalized_poisson_reference.py
python tools/verify_generalized_poisson_gfortran.py
```

The source compiles with:

```text
-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0
```

**Result: PASS** — 40 deterministic reference datasets, 89,437 scalar
comparisons, maximum normalized/scaled absolute discrepancy `2.28508e-8`.

These include 32 fitted regression datasets (both GP-1 and GP-2) and eight
valid negative-dispersion **fixed-parameter** datasets. Compared quantities
are log likelihood, complete analytic score, observed negative Hessian,
maximum-likelihood coefficients and raw dispersion, observed-information
covariance and standard errors, fitted conditional count means and variances,
count probability masses, AIC/BIC and new-data predictions. Underdispersion
fit convergence is not claimed by the test suite; only fixed-parameter
likelihood, derivative and mass calculations are verified in that regime.

Additional checks cover malformed designs, invalid powers, count and offset
validation, nonpositive exposures, rank deficiency, invalid starting vectors,
single-observation prediction, and exposure/log-offset equivalence.

## Full library and test/example compilation

Reproduction command (our actual fresh build used a different scratch path):

```bash
python tools/verify_generalized_poisson_gfortran.py --all \
    --build /tmp/fstatsmodels-0210-clean-build
```

**Result: PASS** — 166 library source units and 445 test/example sources
compiled, including the umbrella `statsmodels` module and the newly added
`generalized_poisson` module. The new numerical suite and deterministic
example both linked and executed using these newly compiled objects.

## Earlier-release regression checks

**PASS:** 10 previous-release numerical suites executed and matched their
existing reference fixtures against the newly compiled v0.210.0 library:

1. Treatment effects (IPW, RA, AIPW, AIPW-WLS, IPW-RA)
2. Seemingly unrelated regression (SUR)
3. Full-covariance GLS
4. Multinomial logistic regression (MNLogit)
5. Beta regression
6. Student-t regression
7. Left-truncated Poisson regression
8. Left-truncated negative-binomial (NB-P) regression
9. Exact Gaussian-process regression
10. DTC/FITC projected Gaussian-process regression

These are **targeted suites**, not the entire legacy test suite.

## Known verification limits

- Native Windows FPM compilation and the complete legacy test suite were not
  executed; no claim of Windows FPM parity is made.
- Algorithm coverage is a subset of Python statsmodels. This release focuses
  on GP-1/GP-2 rather than the separate zero-inflated or truncated GP
  regression estimators.
