# Build verification: v0.249.0

Environment: Linux x86-64, GNU Fortran 14, Python statsmodels 0.14.6,
SciPy 1.17.0. No new external Fortran dependencies.

## Reference generation

`python tools/generate_conditional_regularized_reference.py` generated
48 datasets (16 each for conditional logit, Poisson and multinomial logit).
All 48 independently optimized penalized likelihoods were checked against
statsmodels likelihoods and scores. Twenty-four binary and Poisson cases
also matched statsmodels' regularized coefficients directly. The upstream
multinomial regularization dimensionality failure was reproduced. The
independent reference optimizer uses split nonnegative coefficients, with
explicit enumeration of the multinomial conditional likelihood.

## Fortran verification

- Focused optimized, runtime-checked test: 48/48 reference cases, 11,221
  checks, maximum scaled error 2.629728e-9.
- `python tools/verify_conditional_regularized_gfortran.py --all --regressions
  --jobs 4` passed from a clean build. All 188 library units and 523 test/example
  sources compiled. The integrated new test and all three example models ran
  successfully. The integrated test passed all 48 cases and 11,221 checks,
  with maximum scaled error 2.629728e-9.
- All seven selected earlier runtime suites passed: conditional,
  conditional_mnlogit, conditional_mnlogit_four, mixedlm, mixedlm_slopes,
  phreg_regularized, and hurdlep.
- Native Windows FPM execution and the complete historical runtime suite
  remain unverified. GNU Fortran reports an executable-stack linker warning
  for the internal procedure callbacks in conditional.o.

Penalty selection, automatic standardization, cross-validation, and sparse
large-scale information matrices are not implemented. Selected-model standard
errors are conventional conditional on the chosen model, not generally valid
post-selection inference.
