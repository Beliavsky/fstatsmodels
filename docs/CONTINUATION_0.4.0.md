# v0.4.0: Automatic ADF lag selection and conditional ARIMA

This release extends the v0.3.0 FPM library. Both variants share the same new
`arima.f90` implementation and `tsa.f90` changes.

## 1. ADF automatic lag selection

Call `adfuller(y, maxlag, regression, autolag)` with
`autolag='aic'`, `'bic'`, `'t-stat'`, or `'none'` (case-insensitive for
these specific lowercase/uppercase spellings). The default remains `'none'`
so preexisting Fortran calls that provide `maxlag` retain fixed-lag semantics.

- Fit augmented regressions for all lag counts `0:maxlag` on the *same* sample
  of length `size(y)-maxlag-1`.
- For AIC/BIC, select the minimum OLS information criterion, breaking ties
  in favor of the shorter lag. For t-stat selection, scan from maxlag downward
  and choose the largest lag whose *last augmented difference* coefficient
  satisfies `abs(t) >= 1.6448536269514722`; select zero if none qualifies.
- Refit at the selected lag on the maximum available sample and return the
  statistic, MacKinnon approximate p-value, critical values, chosen `usedlag`,
  final `nobs` and selection `icbest` in `stationarity_results`.
- The supported regression choices remain `'n'`, `'c'`, and `'ct'`.
  Quadratic trend (`'ctt'`) and optional default `maxlag` are not implemented.

## 2. ARIMA conditional sum of squares

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: arima_results, arima_css
real(real64), allocatable :: future(:)
type(arima_results) :: fit
fit = arima_css(y, p=1, d=1, q=1, include_intercept=.false.)
if (fit%status /= 0) error stop trim(fit%message)
future = fit%forecast(5)
```

The differenced series `z = diff(y, n=d)` obeys the convention

`z[t] = c + sum(phi[j] * z[t-j]) + e[t] + sum(theta[j] * e[t-j])`.

The MA coefficients have the *plus-sign* convention used by statsmodels.
Pre-sample lagged observations and innovations are initialized at zero;
innovation residuals from the beginning of the differenced sample are
recursively propagated. The conditional objective excludes the first
`max(p,q)` observations and minimizes the remaining residual sum of squares.
The fitted Gaussian log likelihood uses `sigma2 = SSR / n_eff`, with
`n_eff = n - d - max(p,q)`, and AIC/BIC count an extra innovation-variance
parameter.

For `d=0`, `include_intercept` defaults to true; for `d=1,2` it defaults to
false. When explicitly enabled for `d>0`, the constant is a **drift in the
differenced equation**, not a constant in the undifferenced series. This is
not a drop-in equivalent of statsmodels' default ARIMA trend parameterization.

The estimator initializes AR parameters using OLS and estimates AR and MA
coefficients through damped Gauss-Newton/Levenberg iterations with the
analytic residual Jacobian. It uses the existing portable SciFort SVD (or
NumPy/LAPACK) linear regression solver and does not introduce another
external library. The Schur recursion rejects nonstationary AR and
noninvertible MA trial parameters.

**Scope and limitations:** real64, univariate nonseasonal p/q >=0 with
`p+q<=12`, `d=0..2`; finite, complete observations only. No exogenous
regressors, missing observations, seasonal terms, exact diffuse likelihood,
Kalman filter, optimizer uncertainty covariance, coefficient standard errors,
confidence intervals, or forecast intervals. Fits can fail to converge,
particularly near parameter boundaries or with weakly identified ARMA terms.
Always inspect `fit%status` and `fit%message`. The conditional AIC/BIC should
not be mixed blindly with exact-likelihood AIC/BIC from statsmodels ARIMA.

## 3. Numerical verification

New `test/test_adf_autolag.f90` compares nine ADF lag-selection cases (three
regression specifications by three selection methods), including the selected
lag, final sample size, test statistic, p-value, critical values and
selection criterion, with statsmodels 0.14.6. It also tests invalid and
legacy fixed-lag calls. Regenerate it with
`python tools/reference_adf_autolag.py`.

New `test/test_arima.f90` compares conditional ARIMA results with an
independent conditional-residual objective solved using SciPy's
`least_squares`, including zero-, first- and second-order differencing,
AR, MA and mixed ARMA models, coefficient estimates, innovation variance and
three-step forecasts. The AR-only conditional OLS case agrees with Python
statsmodels `AutoReg`. Regenerate the test using
`python tools/reference_arima_css.py`. This is a CSS reference, not a claim
that the default state-space statsmodels ARIMA gives identical estimates.

Both portable and NumPy/LAPACK builds are exercised by `bash
tools/verify_gfortran.sh`, which now runs seven test programs and three
examples with GNU Fortran runtime checking.

## 4. Good next additions

1. Exact Gaussian ARMA likelihood via innovations/Kalman recursion, starting
   with low-order univariate models, and uncertainty estimates.
2. ADF quadratic-trend option and default maximum lag selection.
3. ARIMA forecast intervals and standardized residual diagnostics.
4. Vector autoregression (VAR) and Granger-causality tests.

## 5. Compiler compatibility

The **portable** source compiled and passed all checks with GNU Fortran using
`-O3 -std=f2008 -pedantic -fcheck=all -ffree-line-length-none`.
The **NumPy** source compiled and passed with
`-O0 -std=f2018 -pedantic -fcheck=all -ffree-line-length-none`
plus `-llapack -lblas`; the supplied NumPy module contains `error stop`
inside PURE procedures, a language feature not permitted in strict Fortran
2008 mode. Optimizing the whole large NumPy module under strict Fortran 2018
was not completed in this build environment. Direct runtime-checked NumPy
builds passed separately, but `fpm` itself was unavailable.
