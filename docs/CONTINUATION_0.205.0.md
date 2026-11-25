# v0.205.0 — Multinomial logistic regression (`MNLogit`)

This version introduces **unconditional baseline-category multinomial logistic
regression**, corresponding to
`statsmodels.discrete.discrete_model.MNLogit` in Python statsmodels 0.14.6.
Unlike binary logit, this supports *J >= 2* unordered response categories.
Unlike the package's `conditional_mnlogit_fit`, it does not condition out
within-group intercepts. It also differs from nominal GEE, which estimates
population-averaged models with clustered covariance.

## Mathematical model

For observations `i=1,...,n`, regressors `x_i` of length `k`, and categorical
response `y_i` in `{0,1,...,J-1}`, the base category is `0`, so its linear
predictor is fixed at zero. For other categories,

```text
eta_i,j = x_i^T beta_j        j = 1,...,J-1
P(y_i=0) = 1 / (1 + sum_j exp(eta_i,j))
P(y_i=j) = exp(eta_i,j) * P(y_i=0)
```

The implementation uses a shifted log-sum-exp evaluation to avoid overflow
when predictors are large. The log likelihood is the sum of log probabilities
for the observed categories. Its score for coefficient `beta_j` is
`sum_i x_i*(1[y_i=j]-p_i,j)`; expected Fisher information and the negative
observed Hessian coincide, with blocks
`I_ab=sum_i p_i,a*(delta_ab-p_i,b)*x_i*x_i^T` for nonreference categories.

A damped Newton algorithm with a sufficient-increase line search maximizes
the likelihood. A Cholesky solver in the bundled SciFort kernels performs
Newton steps and inverts the observed information; there is no new BLAS,
LAPACK, or runtime Python dependency. Coefficients and standard errors use
the inverse information matrix and asymptotic normal Wald inference.

## Fortran interfaces

The new module is `src/mnlogit.f90` (`statsmodels_mnlogit`), re-exported by
`use statsmodels`:

```fortran
use statsmodels, only : mnlogit_fit, multinomial_logit_fit, mnlogit_results, &
    mnlogit_loglike_score, mnlogit_information, mnlogit_probabilities

type(mnlogit_results) :: fit
fit = mnlogit_fit(y, X, add_intercept=.true.)
fit = multinomial_logit_fit(y, X, max_iter=250, tol=1.0e-9_dp)
fit = mnlogit_fit(y, X, start_params=beta_start)
if (fit%status == 0) then
    print *, fit%params, fit%bse, fit%pvalues, fit%zvalues
    print *, fit%cov_params, fit%fittedvalues
    print *, fit%llf, fit%llnull, fit%llr, fit%prsquared
    print *, fit%aic, fit%bic, fit%df_model, fit%df_resid
    print *, fit%predict(Xnew)
end if

call mnlogit_loglike_score(y, X, beta_trial, ll, score, valid)
call mnlogit_information(X, beta_trial, information, valid)
probabilities = mnlogit_probabilities(X, beta_trial, valid)
```

The category labels are **integers 0 to J-1**, including every category;
string labels and arbitrary integer labels must be encoded by the caller.
The public `params`, `bse`, `pvalues`, and `zvalues` arrays are `(k,J-1)`:
column `j` gives coefficients for `j` relative to baseline category zero.
The full covariance and information matrices have `(k*(J-1),k*(J-1))`
shape with the coefficients stacked by category (Fortran column-major order).
`fit%fittedvalues` and `fit%predict` return `(n,J)` probabilities, including
baseline category 0 in the **first** column.

Set `add_intercept=.true.` to insert a constant when the input design has
none. Prediction allows either the original covariate columns (when the
intercept was inserted) or the augmented design, including a single row.
`start_params` must have shape `(k,J-1)` **after** any intercept is added.

Status 0 indicates convergence and a nonsingular information matrix; status
1 indicates invalid inputs/rank, 2 optimizer nonconvergence, and 3 singular
or nonpositive information. `message`, `iterations`, `converged`, and
`gradient_inf_norm` provide additional diagnostic information.

## Verification and provenance

Reference data were computed with Python statsmodels 0.14.6 on 60 deterministic
data sets having three, four, or five classes and two to four regressors,
including an intercept. Cases compare the analytic likelihood and derivatives
at trial coefficients, fitted coefficients, standard errors, covariance
matrices, Wald p-values, predictions, null log likelihood, LR test,
McFadden pseudo-R-squared, AIC and BIC. The Fortran test also covers invalid
inputs, starting parameters, automatic intercepts, single-row prediction and
softmax normalization for very large predictors.

- `tools/generate_mnlogit_reference.py` recreates the reference fixture.
- `test/fixtures/mnlogit_reference.dat` contains all 60 reference cases.
- `test/test_mnlogit.f90` performs numerical comparisons and negative tests.
- `example/mnlogit_example.f90` fits a three-category model.
- `tools/verify_mnlogit_gfortran.py` compiles and runs the tests without FPM;
  `--all` additionally *compiles*, but does not run, all other tests/examples.

```text
python tools/generate_mnlogit_reference.py
python tools/verify_mnlogit_gfortran.py --all
fpm build
fpm test --target test_mnlogit
fpm run --example mnlogit_example
```

The implementation is independent and does not copy source code from Python
statsmodels or any other project; no third-party license additions are needed.

## Limitations and further work

- Requires independent categorical observations, full-rank design, and a
  nonsingular fitted Fisher information matrix. Perfect or near-perfect
  prediction can make maximum likelihood nonfinite or poorly identified; such
  problems return a nonzero status rather than misleading standard errors.
- Baseline category is fixed at zero and all labels must be consecutive.
- Implemented interfaces are a subset of statsmodels MNLogit: no formula API,
  missing-value policy, observation/cluster weights, regularization,
  robust/clustered standard errors, or marginal-effects estimator.
- The positive-information Cholesky factor is computed without external
  libraries; dense information matrices scale quadratically in parameter
  count. Up to 100 response categories are accepted for input validation.

Next development should continue with an entirely new missing statsmodels
algorithm or model, not only refinements of this one.
