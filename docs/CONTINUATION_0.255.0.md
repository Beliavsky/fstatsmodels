# v0.255.0: Regularized binary probit regression

This checkpoint extends statsmodels.discrete.discrete_model.Probit.fit_regularized
with LASSO, ridge and elastic-net penalties. It retains the existing `probit_fit`
and `negative_binomial_fit` APIs. The implementation reuses the library's shared
proximal Newton/coordinate descent optimizer (`statsmodels_conditional_enet`)
and stable binary-link derivatives (`statsmodels_binary_margins`).

## API

```fortran
use statsmodels, only: probit_fit_regularized, discrete_results, &
    probit_loglike_score_info
! y is a real(dp) vector of zeros and ones; x is real(dp), shape (n,k).
type(discrete_results) :: fit
fit = probit_fit_regularized(y, x, alpha=0.05_dp, l1_wt=0.8_dp, &
    add_intercept=.true., refit=.true.)
```

The optional arguments are `alpha`, `l1_wt`, `alpha_vector`, `add_intercept`,
`start_params`, `refit`, `max_iter`, `max_cd_iter`, and `tol`. They use the
same conventions as `mnlogit_fit_regularized`. The minimized objective is

```
-loglike(beta)/n + sum_i(alpha_i*(rho*abs(beta_i) + (1-rho)*beta_i**2/2))
```

where rho is `l1_wt` (default 1). The default penalty is zero; specify either
scalar `alpha` or `alpha_vector`, not both. All penalties must be nonnegative.
Penalty weights and starting values follow the design's coefficient order,
including a leading constant if one was inserted. All coefficients, including
an intercept, are penalized unless given a zero penalty weight. To reproduce
statsmodels' pure LASSO objective use `alpha_python=n*alpha_fortran`.
Fortran additionally supports ridge and elastic-net penalties. `refit` defaults
to false, `max_iter` to 100, `max_cd_iter` to 3000 and `tol` to 1e-9 (normalized
KKT tolerance). Both binary outcomes must be present for fitting. Positive
ridge penalties can handle rank-deficient and high-dimensional designs.

`fit%regularization` provides the penalty weights, penalized estimates,
selected (1-based) indices, penalized log likelihood, objective, KKT infinity
norm, convergence, and refit status. `fit%params` contains the final estimates,
refitted if requested and successful. Zero coefficients with no L1 penalty
remain eligible for refitting. If an unpenalized refit fails or its information
is singular, status 4 is returned with the original penalized estimates and
no covariance. Prediction and marginal effects remain usable for that retained
fit. A successful penalized fit without a refit also has no covariance.
Refit covariance is the inverse observed information of the selected model,
embedded in the full coefficient space. Excluded coefficients have zero
standard errors and undefined (NaN) z-statistics and p-values. AIC, BIC and
residual degrees of freedom use the number of selected coefficients, not
penalized effective degrees of freedom. These descriptive measures and the
selected-model covariance are not selection-adjusted inference.

`fit%predict(new_exog)`, `fit%variance(new_exog)`, and `fit%get_margeff(...)`
use the existing APIs, including automatically inserted intercepts.

## Likelihood and numerical changes

`call probit_loglike_score_info(y,x,beta,ll,score,info,valid)` evaluates the total
log likelihood, score, and observed information (negative Hessian). `info` is
optional (`valid=valid` is required when omitting it). The design is explicit,
including any intercept; outputs must be preallocated or fixed-size arrays
of shape (k) and (k,k). Unlike the fit routine, this evaluator accepts any
nonempty binary response vector including only zeros or only ones.

For s=2*y-1, t=s*x'beta and r=phi(t)/Phi(t), the contributions are
log Phi(t), s*r*x, and r*(t+r)*x*x'. A stable log-CDF and scaled erfc/Mills
expansions evaluate these quantities without probability clipping or subtracting
nearly equal tail terms. The evaluator rejects nonfinite inputs or absolute
linear predictors above 1e6. The ordinary probit fitter reuses the analytic
score and observed information, replacing its former clipped-probability
likelihood, eight-unit predictor limit, and finite-difference information.
The original BFGS algorithm and its public controls are unchanged; NB2 uses
its existing finite-difference information.

## Verification

`tools/generate_probit_regularized_reference.py` independently solves the
elastic-net problem with split-variable L-BFGS-B (or BFGS for ridge) and
selected-score root polishing. All 48 dataset likelihood, score, and Hessian
comparisons with statsmodels 0.14.6 pass, as do 14/14 direct LASSO comparisons.
44 individual likelihood/score/information cases use mpmath at 90 digits,
including standardized predictors of magnitude 10,000. Tests also cover
rank deficiency, six high-dimensional designs, all-zero LASSO support,
zero-valued unpenalized intercepts, row-order and start-value invariance,
ordinary-MLE equivalence, prediction and absence of unsupported inference.

```text
fpm build
fpm test --target test_probit_regularized
fpm run --example probit_regularized_example
python tools/verify_probit_regularized_gfortran.py --all --jobs 4 --regressions
```

See `docs/BUILD_VERIFICATION_0.255.0.md` for the observed build and test results.

## Limitations

No automatic penalty selection, cross-validation, sparse solver, weighted
likelihood, or selection-adjusted inference. The shared solver uses dense
information matrices. Unpenalized or partially penalized models with complete
or quasi separation may have no finite optimum; a small numerical score
alone is not a certificate that an unpenalized MLE exists. Separation detection
is not implemented. Scale predictors appropriately, and inspect status,
convergence and KKT diagnostics. Native Windows FPM execution is unverified.

## Possible next development

Implement regularized Poisson and negative binomial regression for the
ordinary count models, or another missing statistical algorithm, rather than
penalty-selection infrastructure. A distinct candidate is generalized linear
model constrained fitting (`GLM.fit_constrained`) for linear equality
constraints, if inspection confirms it is not already implemented.
