# fstatsmodels

**fstatsmodels** implements selected statistical and econometric methods from
Python [statsmodels](https://www.statsmodels.org/) in Fortran. It provides
array-based routines for estimation, inference, diagnostics and forecasting.
This is an independent project with partial coverage of statsmodels; it is not
endorsed by the statsmodels authors. Code was written by ChatGPT with
Extra High thinking effort.

The library uses portable Fortran numerical routines, including bundled
[SciFort](https://github.com/Beliavsky/scifort) components. It requires no
external BLAS or LAPACK libraries and does not call Python at runtime.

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

## Available methods

Coverage includes the following areas. Individual routines implement selected
options, rather than every feature of their Python counterparts.

| Area | Selected methods |
| --- | --- |
| Regression | OLS/WLS, GLS and feasible GLS, robust and quantile regression, elastic net, nonlinear least squares, beta regression, GLMs, discrete and count models, instrumental variables, GMM, SUR and simultaneous equations |
| Grouped and longitudinal data | Mixed models, variational Bayes mixed GLMs, GEE with independent, exchangeable or AR(1) correlation, conditional regression, survival and competing risks |
| Time series | AR moment estimators, ARMAX GLS, ARMA/ARIMA/SARIMAX, VAR/VECM, exponential smoothing, Theta, state-space models, seasonal decomposition and filters |
| Statistical inference | Hypothesis tests, robust covariance and scale, GLM/MLE influence diagnostics, treatment effects, bootstrap inference, multiple testing, power and sample-size calculations |
| Multivariate analysis | PCA, factor analysis and rotation, MANOVA, canonical correlation and dimension reduction |
| Nonparametric and distribution methods | LOWESS, kernel regression and density estimation, censored kernel regression, empirical distributions, copulas including extreme-value families, and censored-data imputation |
| Gaussian processes | Exact and inducing-point approximations, and grouped process regression |

Browse the [examples](example/) for runnable usage and the [source](src/) for
public interfaces and argument conventions. For example:

```text
fpm run --example diagnostics_glm
fpm run --example theta_forecast
fpm run --example correlation_factor_approximation
fpm run --example gls_example
fpm run --example mle_influence_example
fpm run --example gp_projected_example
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

Algorithm additions, numerical comparison results and implementation details
are recorded in the [development history](DEVELOPMENT_HISTORY.md). Its numbered
labels refer to local development archive snapshots, not published releases.
Those archives are not required to use this repository.

## License and attribution

The project is MIT-licensed; see [LICENSE](LICENSE). Bundled components and
adapted algorithms or numerical tables retain their own attribution and license
notices. See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[licenses](licenses/) for details.
