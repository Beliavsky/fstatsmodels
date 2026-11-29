# Continuation v0.269.0: Equality-constrained GEE

The new `statsmodels_gee_constrained` module implements the `constraint`
functionality of `statsmodels.genmod.generalized_estimating_equations.GEE`.
It is an independently written Fortran implementation built on the existing
GEE and GLM null-space infrastructure.

## API

```fortran
use statsmodels, only: gee_fit_constrained, gee_constrained_results
! X includes any desired intercept.
! R beta = q, with size(R,2) == size(X,2).
fit = gee_fit_constrained(y, x, groups, r, q, &
    family='gaussian', cov_struct='exchangeable', cov_type='bias_reduced')
```

`family`: gaussian (default), binomial (Bernoulli logit), poisson (log).
`cov_struct`: independence (default), exchangeable, autoregressive (alias
ar1), nested, unstructured, stationary. Optional `offset`, `tol`, `max_iter`,
and `cov_type` are forwarded to the chosen solver. Nested requires
`dep_data(n,levels)` and accepts `min_residual`. Unstructured requires integer
`time(n)` and accepts `min_eigen`, `ddof`, `relaxation`. Stationary accepts
`time`, `max_lag`, `grid`, `min_eigen`, `relaxation`. AR(1) continues to use
within-cluster observation order. The inherited limits and conventions for
these solvers are unchanged. `score_test=.false.` disables the default robust
score test. Supply all original design columns, including an intercept if
wanted, to the fitter, predictor and QIC method.

`gee_constrained_results` extends `gee_results`. Its `params`, `bse`,
`cov_robust`, `cov_naive`, and (if requested) `cov_robust_bc` are in original
coefficient coordinates. `fixed_params` marks individually fixed coordinates;
these have zero standard errors and undefined (NaN) z and p values. `free_params`,
`constraint_rank`, `constraint_error`, `particular_params`, and `null_basis`
report the restriction parameterization. The polymorphic allocatable
`reduced_fit` preserves the dynamic type and dependence diagnostics of the
underlying solver; use `select type` to inspect the nested, unstructured or
stationary fields. The inherited `score_inf_norm` is in reduced coordinates.
`fit%predict(xnew,offset=...)` uses full coefficients. `fit%qic(y,x,scale=...)`
uses the original X and computes QIC/QICu with the reduced design, including
only the free parameter count. For Gaussian model comparisons specify a common
scale as before.

`restriction_test` is a `gee_score_test_result`: statistic, df, pvalue, and
status. Only interpret it if `status==0`. Its df is the number of additional
independent directions in the full design, not necessarily the row rank of R
when the full design is itself rank deficient. If restrictions are redundant
at the mean-model level, the score test reports no added directions. If
cluster scores are singular or too few clusters are present it reports an
unavailable test, while preserving the valid constrained fit. To test further
predictors, pass `fit%reduced_fit`, `matmul(x,fit%null_basis)` and the extra
predictors to `gee_compare_score_test` with the original schedule information.
Do not pass the constrained result's full coefficient representation as the
null of that standalone routine.

## Method

Normalize each nonzero row of R, construct a particular solution beta0 and an
orthonormal null-space basis Z using the existing GLM constraint helper.
Fit on X Z with offset increased by X beta0. Recover beta=beta0+Z theta and
C=Z C_reduced Z'. The restriction score test uses the full design as an
alternative basis, projects out the reduced mean directions and calculates
an efficient cluster-score sandwich test. Covariance transformation works
for the ordinary robust, naive and bias-reduced estimates. Scale and default
association degrees-of-freedom corrections use the free parameter count.

Unlike statsmodels' SVD parameterization assuming independent restriction rows,
the rank-revealing helper accepts consistent redundant restrictions, zero rows,
and detects inconsistent ones. Row scales in tests differ by 160 orders of
magnitude. No changes to ordinary fit APIs or algorithms are required.

## Verification

Run `python tools/generate_gee_constrained_reference.py` with numpy, scipy,
statsmodels 0.14.6, threadpoolctl. The generator transforms 205 existing
independent GEE references into affine restricted full designs. It constructs
full designs [X+W A, W], R=[A,I] and q=c, and adjusts the offset by -W c, so
the original null model and independently obtained working correlation remain
exactly the same. It transforms reference coefficients and covariances and
calculates the score statistic using dense observation-space solves. For all
205 cases it checks against Python's explicit `GEE(constraint=(R,q))` with
fixed independently determined working correlation matrices, rotating the
selected covariance type. The Python routine modifies an offset supplied to
it in place; the generator passes a copy. The Fortran API does not modify
caller data. The Fortran fits re-estimate working correlations.

```text
fpm build
fpm test --target test_gee_constrained
fpm run --example gee_constrained_example
```

For direct GNU Fortran compilation, see
`tools/verify_gee_constrained_gfortran.py --all --regressions --jobs 4` and
`docs/BUILD_VERIFICATION_0.269.0.md`.

## Limitations

At least one free parameter is required; fully fixed GEE is unsupported.
The reduced design must be identifiable and have fewer columns than
observations. All existing solver numerical limits apply. Very ill-conditioned
restrictions below the relative rank tolerance 1e-12 are treated as redundant
or inconsistent. Constraints for ordinal/nominal and regularized GEE,
inequalities, observation weights and small-sample reference distributions
are not implemented. The constrained fit does not calculate likelihood-ratio
statistics: ordinary GEE is not a full likelihood model.

## Suggested next development

Implement observation-weighted GEE (frequency or analytic weights with clearly
specified semantics), beginning with independence and exchangeable working
correlation, then extending to the other structures after verifying association
updates and covariance formulas.
