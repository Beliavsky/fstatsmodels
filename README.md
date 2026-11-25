# fstatsmodels

**New in v0.228.0:** `mle_influence` translates the general score-based
one-step diagnostics in `statsmodels.stats.outliers_influence.MLEInfluence`,
using observation-level scores and an observed information matrix. It
provides approximate deleted-observation coefficient changes, DFBETAS,
Cook's distance, generalized leverage, studentized and score residuals,
and fitted-mean influence. The Fortran numerical test passed **48 datasets
and 61,696 comparisons** against Python statsmodels 0.14.6, including
Logit, Probit, Poisson and binomial GLM models. See
`docs/CONTINUATION_0.228.0.md` and `docs/BUILD_VERIFICATION_0.228.0.md`.


**New in v0.227.0:** `armax_gls_fit` implements iterative feasible GLS for
regression with stationary ARMA errors (`statsmodels.tsa.arima.estimators.gls`).
It alternates ARMA estimation and GLS using the full stationary Toeplitz
covariance, with five ARMA estimator choices, coefficient histories,
innovation variances and out-of-sample regression-mean prediction. Its
58 deterministic statsmodels 0.14.6 reference systems passed 6,661 scalar
comparisons before the final build. See `docs/CONTINUATION_0.227.0.md`.

**New in v0.226.0:** `feasible_gls_fit` implements heteroskedasticity-modelled
feasible GLS from `statsmodels.regression.feasible_gls.GLSHet`. It estimates
observation variances through a separate auxiliary regression and iterates
weighted least squares. Supports identity/log links, initial observation
weights, one-step or multi-step FGLS, prediction and parameter histories.
The 48 deterministic Python statsmodels reference cases pass 12,080 numerical
comparisons. See `docs/CONTINUATION_0.226.0.md` and
`docs/BUILD_VERIFICATION_0.226.0.md`.

**New in v0.225.0:** `sem2sls_fit` translates the simultaneous-equations
**two-stage least-squares** algorithm in `statsmodels.sandbox.sysreg.Sem2SLS`.
Each equation can have its own active regressors and designated endogenous
columns, with a common instrument matrix. It reports projected first stages,
structural fitted values, residuals, equation coefficients, and carefully
separated second-stage and conventional IV covariance estimates. The 48
reproducible Python statsmodels reference systems pass 94,932 numerical
comparisons. See `docs/CONTINUATION_0.225.0.md` and
`docs/BUILD_VERIFICATION_0.225.0.md`.

**New in v0.224.0:** `gee_ar1_fit` estimates Gaussian, binomial-logit, and
Poisson-log generalized estimating equations using a **grid-based AR(1)
working correlation**. It computes autoregressive dependence from Pearson
residuals, uses an O(n) tridiagonal precision matrix within each cluster, and
reports robust sandwich as well as model-based covariance, fitted means, and
predictions. The 60 deterministic Python statsmodels 0.14.6 reference datasets
include negative association, offsets, and interleaved clusters. See
`docs/CONTINUATION_0.224.0.md` and `docs/BUILD_VERIFICATION_0.224.0.md`.


**New in v0.223.0:** Bivariate extreme-value copulas: Tawn's asymmetric
logistic, Huesler-Reiss, and Tawn's asymmetric mixed models. The independent
Fortran module supplies Pickands dependence functions and their analytic
first/second derivatives, CDF/PDF/log-PDF, conditional distributions,
upper-tail dependence, and pseudo-maximum-likelihood estimation for
asymmetric logistic and Huesler-Reiss models. It passes 72 deterministic
reference-model cases (30,035 numerical comparisons) and six pseudo-MLE
cases. See `docs/CONTINUATION_0.223.0.md` and
`docs/BUILD_VERIFICATION_0.223.0.md`.

**New in v0.222.0:** `glm_influence` implements GLM case-deletion
diagnostics for Gaussian, binomial-logit, Poisson-log, Gamma-log,
inverse-Gaussian-log, and Tweedie-log models. Includes leverage, studentized
residuals, Cook distance, parameter changes, DFBETAS, and scaled mean
prediction changes. It passes 72 Python statsmodels 0.14.6 reference
datasets. See `docs/CONTINUATION_0.222.0.md` and
`docs/BUILD_VERIFICATION_0.222.0.md`.

**New in v0.221.0:** Standalone robust scale estimation from
`statsmodels.robust.scale`: `robust_mad`, `robust_iqr`, `qn_scale`,
`huber_proposal2` (joint location and scale) and `huber_scale_fit`
(residual scale for IRLS). The 80 deterministic reference datasets
match statsmodels 0.14.6, including fixed-location Huber fits and
variable tuning constants. See `docs/CONTINUATION_0.221.0.md` and
`docs/BUILD_VERIFICATION_0.221.0.md`.

**New in v0.220.0:** `censored_kernel_fit` implements Kaplan-Meier
reweighted local-linear and local-constant kernel regression for censored
responses, with Gaussian-product kernels, one or more continuous regressors,
local slopes, leave-one-out CV, and automatic cross-validated bandwidths.
The multidimensional local-linear model matches `KernelCensoredReg` in
statsmodels 0.14.6 across 48 reference datasets. The legacy Python class
has a one-predictor shape issue; the Fortran interface supports one-dimensional
inputs. See `docs/CONTINUATION_0.220.0.md` and
`docs/BUILD_VERIFICATION_0.220.0.md`.

**New in v0.219.0:** `durbin_levinson_ar_fit` adds AR coefficient and
innovation-variance estimates for every order from zero to p; the associated
`yule_walker_ar_fit` exposes standalone moment-based AR(p) estimation.
Both support adjusted/unadjusted autocovariances, optional demeaning,
intermediate coefficients and forecasts. The new methods pass 160
statsmodels reference cases. See `docs/CONTINUATION_0.219.0.md` and
`docs/BUILD_VERIFICATION_0.219.0.md`.

**New in v0.218.0:** `burg_ar_fit` and `burg_ar` add Burg's AR(p)
parameter estimation, converting the already supported Burg partial
autocorrelations into autoregressive coefficients. Includes innovation
variance, mean treatment, fitted values, conditional forecasts, and numerical
reference tests against statsmodels 0.14.6. See
`docs/CONTINUATION_0.218.0.md` and `docs/BUILD_VERIFICATION_0.218.0.md`.

**New in v0.217.0:** `glm_negative_binomial_log` adds a fixed-alpha NB2
negative-binomial generalized linear model, with log link, offsets, exposures,
frequency/analytic weights, Fisher-scoring/IRLS, coefficient inference,
likelihood, deviance and mean/zero-count predictions. This differs from
maximum-likelihood discrete NB regression that estimates alpha. See
`docs/CONTINUATION_0.217.0.md` and `docs/BUILD_VERIFICATION_0.217.0.md`.

**New in v0.216.0:** Mean-field variational Bayes (`fit_vb`) for
binomial and Poisson Bayesian generalized linear mixed models, with fixed
and random effects, multiple log-variance classes, posterior means and SDs,
ELBO optimization, analytic gradients, and posterior predictions. See
`docs/CONTINUATION_0.216.0.md` and `docs/BUILD_VERIFICATION_0.216.0.md`.

**New in v0.215.0:** `glm_gamma_log`, `glm_inverse_gaussian_log` and
`glm_tweedie_log` add three power-variance GLM families with log links,
IRLS estimation, Pearson dispersion, standard errors, offsets/exposures,
and mean/variance predictions. `glm_tweedie_log` fits quasi-likelihood
models with `1 < var_power < 2` and exact-zero responses. See
`docs/CONTINUATION_0.215.0.md` and `docs/BUILD_VERIFICATION_0.215.0.md`.


**New in v0.214.0:** `zero_inflated_generalized_poisson_fit`
implements maximum-likelihood ZIGP-1/ZIGP-2 regression with logit zero
inflation, analytic score and information, offsets, exposures, standard errors
and count probability predictions. See `docs/CONTINUATION_0.214.0.md`
and `docs/BUILD_VERIFICATION_0.214.0.md`.

**New in v0.213.0:** `elastic_net_fit` translates the
`statsmodels.base.elastic_net.fit_elasticnet` penalized likelihood for
Gaussian, binomial and Poisson regression, including per-coefficient penalties,
LASSO/ridge mixtures, offsets and exposures. See
`docs/CONTINUATION_0.213.0.md` for examples and verification.

**fstatsmodels** implements selected statistical and econometric methods from
Python [statsmodels](https://www.statsmodels.org/) in Fortran. It provides
array-based routines for estimation, inference, diagnostics and forecasting.
This is an independent project with partial coverage of statsmodels; it is not
endorsed by the statsmodels authors. Code was written by ChatGPT with
Extra High thinking effort.

The library uses portable Fortran numerical routines, including bundled
[SciFort](https://github.com/Beliavsky/scifort) components. It requires no
external BLAS or LAPACK libraries and does not call Python at runtime.

## Earlier algorithm addition (v0.212.0)

`statsmodels_nonlinear_ls` introduces **callback-driven nonlinear
least-squares regression**, translating the optimization method in
`statsmodels.miscmodels.nonlinls.NonlinearLS`. It supports optional analytic
Jacobians or five-point finite differences, precision-weighted fitting,
Levenberg–Marquardt optimization, parameter standard errors and predictions.

```fortran
use statsmodels, only : nonlinear_ls_fit, nonlinear_ls_results
type(nonlinear_ls_results) :: fit
! prediction is a user-supplied procedure: prediction(X,theta,fitted)
fit = nonlinear_ls_fit(y, X, prediction, [1.0_dp, 0.5_dp, 0.0_dp])
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse
```

The 48 numerical reference cases pass 9,432 scalar comparisons against
SciPy; unweighted parameter estimates are also checked against the legacy
statsmodels nonlinear least-squares optimizer. See
[v0.212.0 continuation notes](docs/CONTINUATION_0.212.0.md) and
[build verification](docs/BUILD_VERIFICATION_0.212.0.md).

## Previous algorithm addition (v0.211.0)

`statsmodels_truncated_generalized_poisson` translates **left-truncated
GP-1/GP-2 regression** (`statsmodels.discrete.truncated_model.TruncatedLFGeneralizedPoisson`).
It fits log-mean coefficients and the raw generalized-Poisson dispersion by
maximum likelihood conditional on a count exceeding an integer truncation
threshold. It also provides analytic scores, observed Hessians, standard
errors, offsets/exposures, conditional means, variances and count probabilities.

```fortran
use statsmodels, only : truncated_generalized_poisson_fit, &
    truncated_generalized_poisson_results
type(truncated_generalized_poisson_results) :: fit
! y(n)>truncation, X(n,k) includes an intercept if wanted.
fit = truncated_generalized_poisson_fit(y, X, p=2, truncation=0)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%predict(X)
```

In statsmodels 0.14.6 the truncated GP-2 gradient is incorrect; verification
therefore uses the statsmodels log likelihood and independent derivatives,
including finite-difference cross-checks. This was fixed in statsmodels 0.15.1.
See [v0.211.0 continuation notes](docs/CONTINUATION_0.211.0.md) and
[build verification](docs/BUILD_VERIFICATION_0.211.0.md).

## Earlier algorithm addition (v0.210.0)

`statsmodels_generalized_poisson` adds **GP-1 and GP-2 generalized-Poisson
regression** (`statsmodels.discrete.discrete_model.GeneralizedPoisson`),
with jointly estimated log-mean coefficients and dispersion, analytic score
and observed information, maximum-likelihood standard errors, offsets,
exposures, and mean/variance/count-PMF prediction. Both overdispersed and
admissible underdispersed likelihoods are supported.

```fortran
use statsmodels, only : generalized_poisson_fit, generalized_poisson_results
type(generalized_poisson_results) :: fit
! y(n) is nonnegative integer; X(n,k) includes an intercept if desired.
fit = generalized_poisson_fit(y, X, p=2)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse
```

See [v0.210.0 continuation notes](docs/CONTINUATION_0.210.0.md) for the
likelihood, public API, limits, tests, and reproduction commands.

## Previous algorithm addition (v0.209.0)

`statsmodels_treatment_effects` translates five **binary-treatment causal
point estimators** from `statsmodels.treatment.treatment_effects`:
normalized inverse-probability weighting (IPW), regression adjustment (RA),
augmented IPW (AIPW), AIPW with weighted outcome regressions, and IPW-weighted
regression adjustment. Use provided propensity scores or fit a binomial-logit
propensity model with the existing Fortran GLM implementation. Where supported,
request ATE, ATT, or ATU.

```fortran
use statsmodels, only : teffects_fit, treatment_effects_results
type(treatment_effects_results) :: fit
! y(n), X(n,k), binary treatment(n), Z(n,q) include intercepts as needed
fit = teffects_fit(y, X, treatment, 'aipw', propensity_exog=Z)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%ate, fit%pom0, fit%pom1
```

The current translation returns **point estimates only**; it does not yet
implement statsmodels' joint-GMM inference or demonstrate that causal
identification assumptions hold. See
[v0.209.0 continuation notes](docs/CONTINUATION_0.209.0.md) for estimator
formulas, API, verification, and limitations.

## Previous algorithm addition (v0.208.0)

`statsmodels_sur` implements **seemingly unrelated regression (SUR)**,
corresponding to `statsmodels.sandbox.sysreg.SUR`. It jointly estimates
multiple linear regression equations with correlated errors, even when the
equations have different regressors. Known-covariance GLS, two-step feasible
GLS, and iterated feasible GLS are supported with coefficient covariance,
likelihood and prediction.

```fortran
use statsmodels, only : sur_fit, sur_results
type(sur_results) :: fit
! y(n,m), X(n,kmax,m); active design counts for the m equations
fit = sur_fit(y, X, [2,3], iterative=.true.)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%sigma
print *, fit%predict(Xnew)
```

See [v0.208.0 continuation notes](docs/CONTINUATION_0.208.0.md) for the
input layout, derivation, numerical reference tests and limitations.

## Previous algorithm addition (v0.207.0)


`statsmodels_truncated_negbin` implements the regression model
`statsmodels.discrete.truncated_model.TruncatedLFNegativeBinomialP` for
**overdispersed integer counts observed above a truncation cutoff**.
It supports both NB-1 (`p=1`) and NB-2 (`p=2`), jointly estimates regression
coefficients and positive dispersion, and reports observed-information MLE
uncertainty. It includes optional offsets/exposures, intercept insertion,
conditional means, variances and count probabilities. No new external
library or runtime dependency is required.

```fortran
use statsmodels, only : truncated_negbin_fit, truncated_negbin_results
type(truncated_negbin_results) :: fit
! Integer y(:), real(dp) X(:,:), y(i) > truncation.
fit = truncated_negbin_fit(y, X, p=2, truncation=1, &
                           exposure=exposure, add_intercept=.true.)
if (fit%status /= 0) error stop 'Truncated NB-P estimation failed'
print *, fit%params, fit%bse, fit%alpha, fit%llf
print *, fit%predict(Xnew)
```

See [v0.207.0 continuation notes](docs/CONTINUATION_0.207.0.md) for
parameterization, verification, API details and limitations.

## Previous algorithm addition (v0.206.0)

`statsmodels_truncated_poisson` implements
`statsmodels.discrete.truncated_model.TruncatedLFPoisson`: log-link Poisson
regression for count outcomes observed only above an integer truncation
threshold. The independently implemented likelihood supports optional offsets,
positive exposures, an automatic intercept, analytic score and information,
maximum-likelihood estimation, coefficient inference, and conditional
mean/variance/probability prediction.

```fortran
use statsmodels, only : truncated_poisson_fit, truncated_poisson_results
type(truncated_poisson_results) :: fit
! y(n) is integer and each y(i) is greater than truncation.
fit = truncated_poisson_fit(y, X, truncation=1, exposure=exposure, &
                            add_intercept=.true.)
if (fit%status /= 0) error stop 'Truncated Poisson fit failed'
print *, fit%params, fit%bse, fit%llf, fit%aic
print *, fit%predict(Xnew)
```

See [v0.206.0 continuation notes](docs/CONTINUATION_0.206.0.md) for
model equations, the full API, reference tests, and current limitations.

## Most recent algorithm addition (v0.205.0)

`statsmodels_mnlogit` implements the unconditional multinomial logistic
regression model `statsmodels.discrete.discrete_model.MNLogit` with an unordered
categorical response. The model uses stable softmax probabilities, a damped
Newton maximum-likelihood optimizer, analytic score/Fisher information,
coefficient inference, and out-of-sample category probabilities.
It complements the existing **conditional** multinomial logit and nominal GEE
estimators; it is not a replacement for either one.

The response labels must be integers `0, 1, ..., J-1`, with every category
represented; category 0 is the reference. Model coefficients have shape
`(nregressors, J-1)`, matching statsmodels conventions. For example:

```fortran
use statsmodels, only : mnlogit_fit, mnlogit_results
type(mnlogit_results) :: fit
! y(n) holds integer outcome labels; X(n,k) contains numeric regressors
fit = mnlogit_fit(y, X, add_intercept=.true.)
if (fit%status /= 0) error stop 'Multinomial MLE failed'
print *, fit%params, fit%bse, fit%llf, fit%aic
print *, fit%predict(Xnew)
```

See [v0.205.0 continuation notes](docs/CONTINUATION_0.205.0.md) for the
public API, comparison fixtures, numerical limitations, and verification.

## Build and run

Install a Fortran 2008 compiler (GNU Fortran has been used for verification),
a C compiler for the test helper, and the Fortran Package Manager (`fpm`).
Ensure they are available on your PATH.

From CMD on Windows, or a terminal on other systems:

```text
git clone https://github.com/Beliavsky/fstatsmodels.git
cd fstatsmodels
fpm build
fpm test
fpm run --example demo
```

Run these commands from the repository root so tests can find their reference
data. The bundled numerical dependencies are included in the repository.
Python is needed only if you choose to regenerate reference data or run Python
comparison scripts.

The tests include a [Windows GNU runtime helper](test/windows_locale.c) that
keeps locale strings valid during fixture input, preventing intermittent
crashes with a static GNU Fortran runtime. It is linked into the tests by fpm.

## Example: ordinary least squares

```fortran
program example_ols
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : ols, regression_results
    implicit none
    integer, parameter :: dp = real64
    real(dp) :: x(5,1), y(5)
    type(regression_results) :: fit

    x(:,1) = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]
    y = [3.1_dp, 5.0_dp, 7.3_dp, 8.9_dp, 11.2_dp]
    fit = ols(y, x, add_intercept=.true., cov_type='HC3')
    if (fit%status /= 0) then
        print *, fit%message
        error stop 'OLS failed'
    end if
    print *, 'intercept, slope:', fit%params
    print *, 'HC3 standard errors:', fit%bse
    print *, 'p-values:', fit%pvalues
    print *, 'R-squared:', fit%rsquared
end program example_ols
```

Observations occupy rows of `x`, and predictors occupy columns. OLS does not
add an intercept by default; use `add_intercept=.true.` or supply a constant
column yourself. The [demo](example/demo.f90) also shows autocorrelation and
autoregressive forecasting.

## New in 0.202.0: full-covariance generalized least squares

The `statsmodels` umbrella module now exports `gls_fit`, `gls`, and `gls_results`.
Unlike weighted least squares, GLS accepts a **full symmetric positive definite
observation covariance matrix**, including off-diagonal covariances. Variances
can also be passed as a diagonal vector or scalar; omitting the covariance
uses the identity matrix. Standard errors, t/F inference, and the concentrated
Gaussian log likelihood follow Python statsmodels 0.14.6.

```fortran
use statsmodels, only : gls_fit, gls_results
type(gls_results) :: fit
! y(n), x(n,k), sigma(n,n) with n>k
fit = gls_fit(y, x, sigma, add_intercept=.true.)
if (fit%status /= 0) error stop 'GLS fit failed'
print *, fit%params, fit%bse, fit%llf
```

The implementation is dependency-free beyond the existing bundled numerical
modules and was checked against 220 Python statsmodels reference cases.
Run `fpm test --target test_gls` and `fpm run --example gls_example`.
See [v0.202.0 notes](docs/CONTINUATION_0.202.0.md) for details.

## New in 0.201.0: sparse Gaussian-process algorithms

The `statsmodels` module exports `gp_projected_fit` and `gp_projected_results`.
The DTC (`method='dtc'`) and FITC (`method='fitc'`) approximate Gaussian
processes use a small set of inducing points to avoid a dense `n x n` training
covariance. The new module supports multiple input dimensions, value/derivative
observations, nonuniform positive diagonal measurement-noise variances, normalized
log marginal likelihoods and posterior full covariance matrices. These are
**supplementary GP algorithms**, not direct methods of Python statsmodels.

Run `fpm run --example gp_projected_example`. For a complete explanation,
mathematical formulas, limitations and numerical tests, see
[`docs/CONTINUATION_0.201.0.md`](docs/CONTINUATION_0.201.0.md). The DTC
implementation adapts the projected-process approach from `ots22/gpf`
(Apache-2.0), and FITC extends it; required notices are retained.

## Available methods

Coverage includes the following areas. Individual routines implement selected
options, rather than every feature of their Python counterparts.

| Area | Selected methods |
| --- | --- |
| Regression | OLS/WLS, robust and quantile regression, GLMs, discrete and count models, instrumental variables and GMM |
| Grouped and longitudinal data | Mixed models, GEE, conditional regression, survival and competing risks |
| Time series | ARMA/ARIMA/SARIMAX, VAR/VECM, exponential smoothing, Theta, state-space models, seasonal decomposition and filters |
| Statistical inference | Hypothesis tests, robust covariance, bootstrap inference, multiple testing, power and sample-size calculations |
| Multivariate analysis | PCA, factor analysis and rotation, MANOVA, canonical correlation and dimension reduction |
| Nonparametric and distribution methods | LOWESS, kernel regression and density estimation, empirical distributions, copulas and censored-data imputation |

Browse the [examples](example/) for runnable usage and the [source](src/) for
public interfaces and argument conventions. For example:

```text
fpm run --example diagnostics_glm
fpm run --example theta_forecast
fpm run --example correlation_factor_approximation
```

## Use in another fpm project

The repository is named `fstatsmodels`; the package name in
[fpm.toml](fpm.toml) remains `statsmodels-fortran`. Add this dependency to your
project's `fpm.toml`:

```toml
[dependencies]
statsmodels-fortran = { git = "https://github.com/Beliavsky/fstatsmodels.git", branch = "main" }
```

For a local checkout, replace the Git dependency with a relative path:

```toml
[dependencies]
statsmodels-fortran = { path = "../fstatsmodels" }
```

Import the umbrella module with `use statsmodels`, or import a specific module
such as `statsmodels_regression`. Source filenames omit the package prefix:
[`src/theta.f90`](src/theta.f90) declares `module statsmodels_theta`.
[`src/statsmodels.f90`](src/statsmodels.f90) is the umbrella module.

## Tests and development notes

The [test suite](test/) includes numerical reference fixtures generated with
Python statsmodels and SciPy, as well as validation and regression checks.
The [tools directory](tools/) contains additional comparison and verification
scripts; their Python dependencies depend on the script being run.

The library uses numeric arrays rather than Python's DataFrame, formula or
plotting interfaces. Supported options, missing-data behavior, error handling
and convergence diagnostics vary by routine; consult its source and examples.

The previous README is preserved in [historical development notes](DEVELOPMENT_HISTORY.md).
Its numbered labels refer to local development archive snapshots, not published
releases. Those archives are not required to use this repository.

## License and attribution

The project is MIT-licensed; see [LICENSE](LICENSE). Bundled components and
adapted algorithms or numerical tables retain their own attribution and license
notices. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[licenses](licenses/) for details.

## New in v0.200.0: grouped ProcessMLE and exact Gaussian processes

The statsmodels-like `ProcessMLE` model is available through
`process_mle_fit`, `process_mle_loglike`, `process_mle_score`, and
`process_gaussian_covariance`. It jointly fits linear mean parameters and
covariate-dependent, log-linked scale/smoothness and optional measurement-noise
parameters with nonstationary Gaussian within-group covariance. Independent
groups can be presented in arbitrary observation order. The analytic score,
BFGS estimation, and observed-information standard errors are included.

Also provided is `gp_exact_fit` / `gp_exact_results%predict`, a fixed-parameter
exact Gaussian-process utility with a squared-exponential kernel,
multidimensional coordinates, optional derivative observations, arbitrary
symmetric positive-semidefinite observation-noise covariance, posterior mean,
and joint latent and noisy predictive covariances. This utility implements a
model beyond Python statsmodels' `ProcessMLE` and does not substitute for its
nonstationary grouped model. Its kernel and coordinate-derivative formulas
were adapted from the Apache-2.0-licensed [gpf](https://github.com/ots22/gpf),
with attribution and license retained; see `THIRD_PARTY_NOTICES.md`. The
[fortgp](https://github.com/lazy-fortran/fortgp) project informed the API,
without copying its source or adding its dependencies.

Use `fpm run --example process_gp_example` for a small runnable demonstration.
For independent reference verification with GNU Fortran (without fpm), run:

```text
python tools/verify_process_regression_gfortran.py
```

Detailed coverage, numerical tests, and limitations are in
`docs/CONTINUATION_0.200.0.md`.

The main project is MIT-licensed, except where identified third-party source
components retain their own licenses. In particular, the adapted RBF covariance
algorithms in `src/gp_exact.f90` retain Apache-2.0 attribution and license.
