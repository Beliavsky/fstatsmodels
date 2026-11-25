# v0.204.0 — Student-t maximum-likelihood linear regression

This release extends v0.203.0 with a **new statsmodels model family**:
`statsmodels.miscmodels.tmodel.TLinearModel`, a linear regression with
independent Student-t distributed errors. Unlike ordinary least squares,
heavy-tailed Student-t likelihoods downweight large residuals. The model is
especially useful for continuous outcomes with heavier-than-Gaussian tails.
This is an independent Fortran implementation of the publicly documented
likelihood, not a copy of Python source code.

## Model and statistical definitions

For an `n x k` predictor matrix `X`, the model assumes

```text
    y_i = X_i beta + epsilon_i
    epsilon_i / scale ~ Student_t(df)
    df > 0, scale > 0
```

The location is `X_i beta`; it equals the conditional mean **only for df>1**.
The error variance exists only when `df>2`, and then equals
`scale**2 * df/(df-2)`. **Scale is not the residual standard deviation.**

With `u_i = (y_i - X_i beta) / scale`, the per-observation likelihood is

```text
    log f_i = log_gamma((df+1)/2) - log_gamma(df/2)
              - log(scale) - 0.5*log(df*pi)
              - 0.5*(df+1)*log(1+u_i**2/df)
```

The module implements **analytic gradients and the analytic observed negative
Hessian** for the regression coefficients, degrees of freedom, and scale.
Maximum-likelihood fitting uses BFGS followed by a damped Newton refinement.
The positive parameters are optimized on the logarithmic scale; the reported
coefficients, scale, and df remain on the natural parameter scale. Inference
uses the inverse observed information matrix and large-sample normal Wald
statistics. There are no new nonstandard numerical dependencies, BLAS/LAPACK
requirements, or runtime Python calls.

## Public Fortran API

New file: `src/tmodel.f90`, module `statsmodels_tmodel`. All four public
symbols are also exported from the umbrella `statsmodels` module.

```fortran
use statsmodels, only : student_t_regression_fit, student_t_regression_results, &
    student_t_regression_loglike_score, student_t_regression_information

type(student_t_regression_results) :: fit

fit = student_t_regression_fit(y, x)               ! estimate beta, df and scale
fit = student_t_regression_fit(y, x, fixed_df=4.0_dp) ! estimate beta and scale
fit = student_t_regression_fit(y, x, add_intercept=.true.)
fit = student_t_regression_fit(y, x, start_params=start, max_iter=800)

if (fit%status == 0) then
    print *, fit%params, fit%df, fit%scale
    print *, fit%bse, fit%cov_params, fit%zvalues, fit%pvalues
    print *, fit%llf, fit%aic, fit%bic, fit%fittedvalues
    print *, fit%resid, fit%weights
    print *, fit%predict(xnew)
end if
```

The `params` vector contains `[beta(1:k), df, scale]` when df is estimated;
with `fixed_df`, it contains `[beta(1:k), scale]`. Starting values use the
same natural parameterization. A constant is not inserted unless
`add_intercept=.true.` is requested; an existing nonzero constant column is
not duplicated. `fit%predict` computes the location at new design rows.
When the fit inserted an intercept, new predictors may omit it.

For direct evaluation without fitting:

```fortran
call student_t_regression_loglike_score(y, x, params, llf, score, valid)
call student_t_regression_information(y, x, params, neg_hessian, valid)
call student_t_regression_loglike_score(y, x, params_fixed, llf, score, &
                                        valid, fixed_df=4.0_dp)
call student_t_regression_information(y, x, params_fixed, neg_hessian, &
                                      valid, fixed_df=4.0_dp)
```

The score and information are in **original parameter coordinates**;
`information` returns the negative Hessian, not the expected information.
The fitted `weights` are `(df+1)/(df+(resid/scale)**2)` and are a useful
robustness diagnostic; they are not inverse residual variances. A zero
`status` indicates success, 1 invalid inputs/rank, 2 nonconvergence, and
3 singular/nonpositive observed information. `message` describes failures.

## Reproducible verification

- `tools/generate_tmodel_reference.py`: creates 60 deterministic reference
  datasets using SciPy likelihoods, derivatives, and optimization. The
  generated trial likelihoods for 14 datasets were also checked directly
  against the Python statsmodels 0.14.6 `TLinearModel.loglike` method.
- `test/fixtures/tmodel_reference.dat`: retains responses, design matrices,
  direct likelihood/score/information, MLE estimates, observed-information
  covariance, AIC/BIC, predictions, and robustness weights.
- `test/test_tmodel.f90`: checks free and fixed df, analytic derivatives,
  coefficient inference, fitted values, prediction, automatic intercept,
  starting parameters, and invalid-input handling.
- `example/tmodel_example.f90`: fits heavy-tailed data with estimated and
  fixed degrees of freedom and predicts new locations.
- **60 reference cases; 17,805 numerical comparisons pass.** The maximum
  scaled discrepancy is **4.430e-5**, including differences in numerically
  optimized parameters and their estimated standard errors. Tighter tolerances
  of 1e-10, 8e-10, and 2e-7 check likelihood, score, and observed information.
- **160 library source units and 433 tests/examples compile** on GNU Fortran
  with `-Werror=implicit-interface -fcheck=all` in the cached verification.
  Existing beta regression (80 cases), GLS (220 cases), ProcessMLE, exact GP,
  and sparse GP focused regression checks also still pass. A separate clean
  compilation produced all 160 library object files, and the new test and
  example both linked and executed using the clean objects.

Reproduce from the project root:

```text
python tools/generate_tmodel_reference.py
python tools/verify_tmodel_gfortran.py --all
fpm build
fpm test --target test_tmodel
fpm run --example tmodel_example
```

The `--all` script compiles all test and example source files but executes
**only** the new Student-t test and example; it is not a complete run of the
legacy FPM test suite. FPM is not installed in the Linux test environment;
native Windows `fpm build` and `fpm test` are not verified.

## Scope and numerical limitations

- Errors are independent with one shared df and scale; heteroskedastic
  Student-t regression, multivariate t distributions, and random effects
  are separate extensions.
- A full-column-rank design with `n > number of free parameters` is required.
- Estimated df is constrained during optimization to approximately
  `0.05 <= df <= 500` to prevent degenerate/unbounded searches; scale is
  optimized with `exp(log_scale)` and a bounded log scale.
- Normal errors represent the limit `df -> infinity`. Nearly Gaussian data
  may have a df estimate pressed against the upper numerical boundary;
  such a fit should not be interpreted as a reliable finite-df estimate.
- Formula parsing, missing-value imputation, observation weights, robust or
  clustered covariance estimators, and custom optimization algorithms are
  not implemented.
- This model returns the positive scale whereas Python's demonstration
  `TLinearModel` currently accepts both scale signs internally using `abs`.
- The module implements established statistical formulas independently and
  **copies no code** from statsmodels or other external Fortran repositories;
  no third-party license notices were added.

The next release should target another missing statsmodels algorithm, not
further infrastructure work on the models added in v0.200.0–v0.204.0.
