# v0.407.0 — GLM linear-contrast and joint Wald inference

## Public API

All three ordinary GLM result types (covering all seven families) and
`glm_general_constrained_results` now expose `t_test`, `wald_test`, `f_test`.
These methods use the fitted coefficient estimates and covariance without
refitting. They inherit `use_t` and `df_resid_inference` from the fitted model;
`use_t` can be explicitly overridden for individual contrasts and `use_f` for
joint tests. If the reference df is unset (legacy inherited result types),
residual df is used. `f_test` always uses F inference. `wald_test` defaults to
F when `use_t` is true and chi-square otherwise, matching statsmodels.

```fortran
contrast = fit%t_test([0.0_dp,1.0_dp,-1.0_dp], q=0.05_dp)
contrasts = fit%t_test(r, q, use_t=.true., alpha=0.10_dp)
joint = fit%wald_test(r, q, use_f=.false.)
fstat = fit%f_test(r, q)
```

A vector restriction with a scalar target returns a one-element
`glm_contrast_results`, and a matrix of m restrictions with a length-m target
returns vectors of length m. Omitted targets are zero. Results contain
`effect` (= R beta, not the discrepancy), `sd`, `statistic`, two-sided
`pvalue`, `conf_int(m,2)`, `defined`, `distribution`, `df_denom` and `status`.
Confidence intervals are individual, not simultaneous. The scalar
`glm_wald_results` stores `statistic`, `pvalue`, `df_num`, `df_denom`,
`n_restrictions`, `distribution` and `status`. Denominator df is real, including
fractional residual df; it is -1 for distributions not requiring it.

Standalone `glm_t_test(params,cov,r,q,use_t,df,alpha)` and
`glm_wald_test(params,cov,r,q,use_f,df)` are also exported. Both accept an
optional `basis` with covariance in its free coordinates. They default to
normal and chi-square inference respectively. The three ordinary result types
include inherited methods on derived regularized results, but only results with
valid covariance can be used; no selection-adjusted inference is claimed.

## Numerical conventions

The individual statistic is `(R beta - q)/sqrt(diag(R C R^T))`.
The joint statistic uses the quadratic form with the pseudoinverse of
`R C R^T`; F inference divides by the numerical rank and uses that rank
and the fitted reference df. Restriction rows are normalized before computing
covariance, then the positive-variance rows are standardized before a symmetric
eigendecomposition. The relative rank cutoff is 1e-12. Consistent redundant
restrictions reduce numerator df. Materially indefinite restriction covariance,
nonzero discrepancies outside the estimable restriction space, and wholly
deterministic hypotheses return nonzero status, rather than silently ignoring
an untestable hypothesis. This is deliberately stricter than upstream's
pseudoinverse-only behavior for inconsistent singular restrictions.

Generalized constrained fits use `R*null_basis` and `free_cov_params`, so
fixed directions do not acquire artificial variance from full-coordinate
covariance cancellation. A zero-variance individual contrast has a point
confidence interval but undefined statistic and p-value (NaN); a negative
variance has undefined standard error and inference. A consistent fixed row
can be omitted from an otherwise stochastic joint test. These rules also
handle fully fixed models. This is numerical boundary handling, not new
statistical algorithm coverage.

All finite-sample reference distributions are approximate when applied to
non-Gaussian GLMs or robust covariance, just as in upstream statsmodels.
This release does not add formula parsing, automatic term grouping,
multiple-testing adjustments or post-selection inference.

## Verification

`tools/generate_glm_wald_reference.py` generates direct statsmodels 0.14.6
references for 102 deterministic datasets across 34 family/link combinations
and seven covariance/inference configurations (ordinary, HC0, HAC, one-way
and nested two-way clustering). Both individual reference distributions and
joint reference distributions are verified, with nonzero targets and redundant
restrictions. The 34 partially constrained datasets use direct upstream fits
of equivalent reduced designs with the fixed coefficient contribution added
to the offset and removed from the hypothesis target.

`test/test_glm_wald.f90` passed all 714 ordinary and 34 partially constrained
configurations, with 35,022 numerical comparisons and maximum scaled error
1.0873082541359098e-7. All 748 configurations also check the rank-one vector
interface, duplicated joint restrictions and row rescaling by 1e150 and
1e-150. The 34 additional fully fixed-model checks passed; partially
constrained tests check that consistent fixed rows are accepted and
inconsistent fixed targets rejected. Standalone edge cases include fractional
df, more restrictions than coefficients, rank deficiency, inconsistent
redundant targets, indefinite covariance, invalid shapes, invalid df/alpha,
and unfitted results. The prior 55 regression programs and 35 examples also
passed, as did the new example.

The clean GNU Fortran 14.2 build compiled all 255 source units with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
The final fully fixed-model additions were compiled and rerun against the same
checked static library. Run `python tools/verify_glm_wald_gfortran.py` for
a reproducible clean build and targeted regression verification. FPM,
optimized builds, Windows and the complete historical runtime suite were not
tested. The existing executable-stack linker warning and omitted historical
QIF fixture remain.
