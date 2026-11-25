# v0.215.0 — Gamma, inverse-Gaussian and Tweedie generalized linear models

## New algorithm families

`src/glm_power.f90` implements three additional statsmodels-style GLM families with
log links:

| Fortran procedure | Python statsmodels analogue | Domain | Variance function |
|---|---|---|---|
| `glm_gamma_log` | `GLM(..., family=Gamma(link=Log()))` | strictly positive | `phi*mu**2` |
| `glm_inverse_gaussian_log` | `GLM(..., family=InverseGaussian(link=Log()))` | strictly positive | `phi*mu**3` |
| `glm_tweedie_log` | `GLM(..., family=Tweedie(var_power=p, link=Log()))` | nonnegative, with positive observations | `phi*mu**p`, `1<p<2` |

All three models use `mu=exp(X*beta+offset+log(exposure))`. The new
implementation uses Fisher scoring / iteratively reweighted least squares
(IRLS), with working response `z=eta+(y-mu)/mu` and diagonal working weights
`mu**(2-p)`. It applies a safeguarded deviance-decreasing line search and
uses the bundled rank-aware weighted least-squares solver. The rank-aware
least-squares implementation avoids explicit matrix inversion while fitting.
It introduces **no new third-party source or external libraries**.

The dispersion estimate is statsmodels' default Pearson estimate,
`phi=sum((y-mu)**2/mu**p)/(n-k)`. Coefficient covariance is
`phi*inv(X' diag(mu**(2-p)) X)`; fitted standard errors, normal-Wald z and
p-values, fitted means, response residuals, unscaled deviance, Pearson
chi-square and conditional variance estimates are available.

For Gamma and inverse Gaussian the `llf`, `aic`, and `bic_llf` fields use the
corresponding full distributions and the estimated Pearson scale. For the
Tweedie family, **no exact compound-Poisson log likelihood is calculated**;
`llf`, `aic`, and `bic_llf` are quiet NaNs to prevent invalid likelihood-based
comparisons. This agrees with statsmodels' default Tweedie quasi-likelihood
behavior (`eql=False`) for variance powers strictly between 1 and 2.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : glm_gamma_log, glm_inverse_gaussian_log, &
    glm_tweedie_log, glm_power_results
real(dp) :: y(n), x(n,k), exposure(n), offset(n)
type(glm_power_results) :: fit

fit = glm_gamma_log(y,x,add_intercept=.true., offset=offset, exposure=exposure)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%scale
print *, fit%predict(x, offset=offset, exposure=exposure)

fit = glm_inverse_gaussian_log(y,x,add_intercept=.true.)
fit = glm_tweedie_log(y,x,var_power=1.5_dp,add_intercept=.true.)
```

The first `x` dimension is the observation index. `add_intercept=.true.`
prepends a column of ones only if there is not already a nonzero constant
column. Unlike some Python interfaces, an intercept is **not** implicit by
default. Offsets are additive in the linear predictor; exposures must be
strictly positive and enter the predictor through their logarithms. The
optional `max_iter` and `tol` control convergence (defaults 200 and 1e-10).

Returned `glm_power_results` contains `params`, `bse`, `cov_params`,
`zvalues`, `pvalues`, `scale`, `fittedvalues`, `fitted_variance`, `deviance`,
`pearson_chi2`, `llf`, `aic`, `bic_llf`, `df_resid`, `status`, `converged`,
`iterations`, and `message`. Its type-bound `predict` and `variance`
methods accept new rows and optional matching offsets and exposures. Both
support the optional output `valid` flag, and invalid predictions produce
NaNs rather than silently accepting inconsistent shapes.

## Numerical verification

`tools/generate_glm_power_reference.py` generates
`test/fixtures/glm_power_reference.dat` using Python statsmodels 0.14.6.
There are 54 deterministic simulated samples (18 per family), with variable
numbers of regressors, offset and exposure values, added or preexisting
intercepts, and multiple Tweedie variance powers: 1.2, 1.45, 1.7, and 1.9.
The Tweedie examples use simulated compound-Poisson-gamma random variables,
including exact zeros. The Gamma and inverse-Gaussian samples are drawn from
the respective positive distributions.

`test/test_glm_power.f90` compares coefficient estimates, covariance
matrices, coefficient standard errors, fitted means and variances, Pearson
scale and chi-square, deviance, likelihood and information criteria where
available, plus out-of-sample single-row prediction behavior. Tests also
reject zero responses for Gamma and inverse-Gaussian, unsupported Tweedie
powers, and nonpositive exposure.

**Verified: 54 reference samples, 25,266 scalar numerical comparisons, with a
maximum scaled error of about 1.78e-7**, using `abs(actual-expected)/(1+abs(expected))`.
The tests require an error below `2e-5` to accommodate model optimizer
convergence differences.

Build and run:

```bash
fpm build
fpm test --target test_glm_power
fpm run --example glm_power_example
```

On a platform with GNU Fortran and Python, without FPM:

```bash
python tools/verify_glm_power_gfortran.py --all
```

## Known limitations and potential next steps

- Gamma and inverse-Gaussian support the **log link** only, not the
  statsmodels alternative inverse, identity, or inverse-square links.
- `glm_tweedie_log` supports strictly `1<p<2`, not the boundary values 1
  (Poisson) or 2 (Gamma), or powers above 2.
- No frequency/analytic weights, robust sandwich covariance, Tweedie extended
  quasi-likelihood, or automatic Tweedie variance-power selection yet.
- The dispersion estimate is Pearson, not a joint likelihood estimate.
- Native Windows FPM execution has not yet been verified. See the build
  verification record for the checks performed here.

**Suggested next new statsmodels algorithm family:** consider
`statsmodels.tsa.forecasting.stl.STLForecast` enhancements or a distinct
statistical family still unimplemented, such as richer GLM links or a new
resampling/inference method. Favor new algorithms over optimizer tuning.
