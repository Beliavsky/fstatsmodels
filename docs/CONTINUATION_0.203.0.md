# v0.203.0 — beta regression with mean and precision predictors

This release extends v0.202.0 with a **new statsmodels model family**, the
`statsmodels.othermod.betareg.BetaModel` estimator (Python statsmodels 0.14.6).
Unlike earlier Gaussian regression, count models, and GLMs, beta regression is
appropriate for continuously distributed responses **strictly between zero and
one**, where conditional variance can vary independently of the mean.

## Statistical model

For observation `i` and designs `X` and `Z` (observations in rows):

```
    logit(mu_i) = X_i beta               0 < mu_i < 1
    log(phi_i)  = Z_i gamma              phi_i > 0
    Y_i ~ Beta(a_i, b_i)
    a_i = mu_i * phi_i
    b_i = (1 - mu_i) * phi_i
    E[Y_i] = mu_i
    Var[Y_i] = mu_i * (1-mu_i) / (1+phi_i)
```

`phi` is **precision**, not variance or log precision. The full log likelihood
uses the beta-function gamma factors, not a Gaussian quasi-likelihood:

```
    logL = sum_i [logGamma(phi_i) - logGamma(a_i) - logGamma(b_i)
                  + (a_i-1)*log(y_i) + (b_i-1)*log(1-y_i)]
```

A stable analytic score and **analytic observed and expected information**
are used for fitting and inference. The positive-argument digamma and trigamma
functions use recurrence plus Bernoulli asymptotic expansions. Optimization
uses an Armijo-backtracked BFGS method, followed when necessary by damped
Newton refinement based on the exact negative Hessian. Coefficient covariance
is the inverse **observed** information, obtained from Cholesky factorizations.
No BLAS, LAPACK, external special-function package or Python runtime is needed.

## Fortran API

New file: `src/betareg.f90` (module `statsmodels_betareg`). Public symbols
from the umbrella `statsmodels` module:

```fortran
use statsmodels, only : beta_regression_fit, beta_regression_results, &
    beta_regression_loglike_score, beta_regression_information

fit = beta_regression_fit(y, x)                     ! constant log precision, inferred
fit = beta_regression_fit(y, x, z)                  ! precision predictors Z(n,q)
fit = beta_regression_fit(y, x, z, add_intercept=.true.)
fit = beta_regression_fit(y, x, z, add_precision_intercept=.true.)
fit = beta_regression_fit(y, x, z, start_params=theta0, max_iter=800)

! Results when fit%status == 0:
! fit%params(1:fit%nmean)              mean-link coefficients
! fit%params(fit%nmean+1:)             log-precision-link coefficients
! fit%bse, %cov_params, %zvalues, %pvalues, %llf, %aic, %bic
! fit%fittedvalues, %precision, %variance, %resid_response
predicted_means = fit%predict(xnew, znew)
predicted_phi = fit%predict(xnew, znew, 'precision')
predicted_var = fit%predict(xnew, znew, 'var')
```

By default no intercept is added to `X`, consistent with statsmodels. If `Z`
is omitted, an all-ones log-precision column is supplied **automatically**;
this means `fit%params` has one precision parameter. If `Z` is supplied, it
must have its own intercept where desired, unless
`add_precision_intercept=.true.` is passed. Regression coefficients are in
original link scales; the precision coefficients are **log** precision
coefficients and are not exponentiated in `%params`.

`fit%predict` additionally accepts `which='linear'` (mean linear predictor)
and `'linear-precision'`; the latter is **not** exponentiated. For fitted
models with automatically inserted constants, the prediction function accepts
new data with the corresponding omitted constant column. If precision
predictors were fitted explicitly, they must also be supplied at prediction
time. `fit%status` is 0 on success, 1 for invalid inputs, 2 for non-convergence,
and 3 for singular observed information; `fit%message` provides details.

Direct evaluation without fitting is also available:

```fortran
call beta_regression_loglike_score(y,x,theta,z,llf,score,valid)
call beta_regression_information(y,x,theta,z,information,valid)
call beta_regression_information(y,x,theta,z,information,valid,observed=.false.)
```

For these direct calculations, `X` and `Z` must already contain any wanted
intercept. The information matrix is the **negative Hessian**, rather than the
Hessian itself; `observed=.false.` requests expected Fisher information.

## Verification

- `tools/generate_betareg_reference.py` deterministically creates 80 data sets
  with mean and precision predictors, different parameter counts, variable
  precision and implicit/explicit constant precision.
- `test/fixtures/betareg_reference.dat` retains their Python statsmodels
  0.14.6 reference values, including scores and observed Hessians; expected
  Fisher information has a separate SciPy crosscheck.
- `test/test_betareg.f90` compares likelihoods, scores, expected/observed
  information, fitted parameters, standard errors, coefficient covariance,
  AIC/BIC, predictions, and variance, plus invalid inputs and intercepts.
- `example/betareg_example.f90` demonstrates fitting and predicting.
- **80 reference cases and 50,742 comparisons passed**, maximum scaled
  discrepancy **1.642e-7** (most likelihood/derivative checks much closer;
  the maximum includes fitted-parameter optimization differences).
- **159** library source units and **431** test/example sources compile on
  GNU Fortran with `-Werror=implicit-interface -fcheck=all`.
- The previous GLS, ProcessMLE, exact GP, and projected GP regression suites
  still pass. Full `fpm test` was not run in the Linux verification environment.

From the project root:

```text
python tools/verify_betareg_gfortran.py --all
fpm build
fpm test --target test_betareg
fpm run --example betareg_example
```

The `--all` verification script recompiles changed modules, compiles *all*
test and example source files, and **executes only** the new beta regression
test/example. It is not an execution of all 431 existing programs. The
`gfortran` build uses object caching by default, but a second verification was performed
from a clean build directory and compiled all 159 modules and 431 test/example
sources from scratch. Native Windows FPM execution remains unverified.

## Scope and next work

The initial implementation matches the Python default **logit** mean and
**log** precision links; arbitrary custom link functions and formula parsing
are not implemented. The implementation rejects exact zeros/ones rather than
silently adjusting the data; zero-one-inflated beta regression is a separate
model family. Observation weights, missing-value handling, robust/clustered
standard errors, and formula-based interfaces are not included. A safety
bound of `|X beta| <= 20` and `|Z gamma| <= 16` is imposed during likelihood
optimization to avoid numerical overflow or saturation. Standard inference
assumes the beta likelihood is correctly specified and observations are
independent.

The implementation is independent, using publicly documented beta regression
mathematics. No third-party source has been copied or new license notices
are required. For the next development, prefer a **different missing
statsmodels algorithm** over extended optimizer and infrastructure work here.
