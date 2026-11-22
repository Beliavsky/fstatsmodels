# Statsmodels-to-Fortran continuation — v0.123.0

Release date: 2026-11-17. Base: complete v0.122.0 dual-package archive. Both FPM package variants and all earlier algorithms are retained.

## New estimator: GLSAR (generalized least squares with AR(p) errors)

`src/glsar.f90` implements the iterative feasible-GLS estimator in `statsmodels.regression.linear_model.GLSAR` (Python statsmodels 0.14.6). The following interfaces are exported by both `use statsmodels_glsar` and `use statsmodels`:

- `glsar_fit(y, x, order=1, maxiter=3, rtol=1.0e-4_dp, rho_init=...)`: iterate between GLS fitting and demeaned **adjusted Yule–Walker** estimates of the regression-error autoregressive coefficients. The initial AR coefficient vector defaults to zero; optional `rho_init` has length `order`.
- `glsar(y, x, ...)`: alias of `glsar_fit`.
- `glsar_fit_given_rho(y, x, rho)`: perform **one** GLS fit with fixed, supplied AR coefficients, without Yule–Walker updates.
- `glsar_whiten_vector(y, rho)`: return `y(t) - sum_j rho(j)*y(t-j)` for `t = p+1,...,n`, dropping the first `p` observations.
- `glsar_whiten_matrix(x, rho)`: apply the same lag polynomial to each regressor column.
- `glsar_yule_walker(residual, order, rho, sigma, status, method)`: explicitly estimate Yule–Walker autoregression coefficients with either `method='adjusted'` (default) or `'mle'`. Full-sample residual mean is subtracted in both modes. Singular Toeplitz systems are handled through a numerical pseudoinverse.

As in statsmodels, **no intercept is inserted by default**. Supply a ones column in `x` or call the existing `add_constant` routine. AR order `p=0` reduces to OLS; otherwise the fitted sample has `n-p` observations. Inputs must be finite and satisfy `n-p>k`. The iterative algorithm checks a coefficient-relative stopping criterion and preserves statsmodels' final repeated fit after convergence.

The `glsar_results` type contains `%params`, `%rho`, `%bse`, `%pvalues`, `%cov_params`, `%resid` (original-data residuals), `%wresid` (AR-whitened residuals), `%fittedvalues`, `%ssr`, `%scale`, `%llf`, `%aic`, `%bic`, `%nobs`, `%nobs_effective`, `%df_resid`, `%iterations`, `%n_fits`, `%converged`, `%params_history`, `%rho_history`, `%ar_sigma`, `%status`, `%message`, and `%regression` (the complete `regression_results` of the final whitened OLS fit). `%predict(xnew)` evaluates the fitted conditional mean on the original regressor scale.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: glsar_fit, glsar_results
real(dp) :: y(n), x(n,3)
type(glsar_results) :: fit
! Populate y and x, with x(:,1)=1.0_dp if an intercept is desired.
fit = glsar_fit(y,x,order=2,maxiter=8,rtol=1.0e-7_dp)
if (fit%status /= 0) error stop 'GLSAR fitting failed'
print *, fit%params, fit%rho
```

See `example/glsar_example.f90` for a complete runnable program.

## Numerical verification

The deterministic Python reference generator is `tools/make_glsar_reference.py`; its committed reference fixture is `test/fixtures/glsar_statsmodels_reference.dat` (so running the Fortran verification does not require Python). It uses Python statsmodels **0.14.6** and 170 datasets, spanning AR orders 0–4, one to five regressors, several initial AR vectors, and iteration limits between 1 and 12. The Fortran tests compare estimated regression and AR coefficients, coefficient standard errors, t statistics, p-values, parameter covariance, whitened and unwhitened residuals, SSR, scale, likelihood, AIC/BIC, residual degrees of freedom, convergence, and iteration count.

- **Portable:** 170/170 cases and 55,746 numerical comparisons passed; maximum scaled error **5.51508e-14**.
- **Original:** 170/170 cases and 55,746 numerical comparisons passed; maximum scaled error **1.36130e-14**.
- Additional checks cover invalid AR orders and iteration counts, malformed starting coefficients, nonfinite observations, rank-deficient regressors, predictions, AR(0)-OLS equivalence, single-fit equivalence with explicitly whitened OLS, and Yule–Walker method validation.

Run from either package root:

```bash
bash tools/verify_glsar_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

The first command directly compiles the required SciFort modules and GLSAR/OLS modules using GNU Fortran 14 with `-std=f2018 -fcheck=all -Werror=implicit-interface`; the original variant also builds its existing NumPy compatibility module and links LAPACK/BLAS.

## Complete-library regression and build checks

All source files are compiled in module-dependency order with strict GNU Fortran 2018 checking. A complete-library link and execution test runs `example/glsar_example.f90` through `use statsmodels` in both packages. Both clean builds passed: portable **94/94** modules and original **95/95** modules; full-library linking and execution succeeded. All **eight selected prior regression-suite runs** passed across both variants. See `docs/BUILD_VERIFICATION_0.123.0.md` for details. The portable variant continues to link without BLAS/LAPACK. The original retains the LAPACK/BLAS link dependency of its bundled NumPy module.

The provided test suite does **not** establish native Windows FPM build compatibility: FPM is not installed in this environment. Please verify `fpm build --flag '-Werror=implicit-interface'` on Windows if using that environment.

## Limitations

- This is **iterative feasible GLS**, not joint maximum-likelihood optimization over AR and regression coefficients.
- The whitened fit conditions on the first `p` observations, following statsmodels, and does not include an explicit stationary initial-state likelihood correction.
- The adjusted Yule–Walker method may yield unstable or nonstationary AR estimates with short, nearly deterministic, or strongly correlated samples. There is no automatic stationarity projection; inspect `%rho` and `%converged`.
- Current input validation requires complete finite data and full numerical rank of the whitened regressors. Data with missing values should be imputed or otherwise handled before calling. No implicit intercept is added.
- Nonconvergence at the iteration limit is returned with `%status=0` and `%converged=.false.`; this matches the distinction between a completed numerical fit and algorithmic convergence.
- No plotting is included.

## Recommended next new algorithm family

Implement Quadratic Inference Functions (`statsmodels.genmod.qif`), providing a moment-based alternative to GEE for longitudinal correlated responses. This introduces a distinct estimating-equation algorithm family rather than further refining GLSAR.
