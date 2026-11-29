# Continuation v0.272.0: Tweedie variance-power estimation

The unweighted Pearson estimating equation from statsmodels
`GLM.estimate_tweedie_power` is now available in Fortran. A separate alternating
Tweedie log-link GLM fitter estimates the variance exponent jointly with the
conditional mean by successive estimating-equation updates. The existing
fixed-power Gamma, inverse Gaussian and Tweedie interfaces are unchanged.
There are no new external numerical dependencies.

## Public API

```fortran
use statsmodels, only: estimate_tweedie_power, tweedie_power_result, &
    glm_tweedie_fit_power, tweedie_power_fit_result
! Means must be strictly positive. df_resid is an integer in [1,n].
power = estimate_tweedie_power(y,mu,df_resid,low=1.01_dp,high=5.0_dp)
! A fitted intercept may be inserted by the existing GLM fitter.
fit = glm_tweedie_fit_power(y,x,start_power=1.5_dp, &
    add_intercept=.true.,offset=offset,exposure=exposure)
```

`estimate_tweedie_power(y,mu,df_resid,low,high,tol,max_iter)` returns
`tweedie_power_result`. The data must be finite, with nonnegative responses,
positive fitted means, and at least two distinct log means among observations
with nonzero residuals. Defaults: low=1.01, high=5, tol=1e-10 (relative bracket
width, with an absolute floor of tol), max_iter=200. For this standalone
estimator finite bounds between -1000 and 1000 are accepted; it solves an
estimating equation, not a density model. Estimated scale must be representable
as a positive normal double-precision number for status=0. Power, scale,
log_scale, score, score_derivative, score_low, score_high, iterations,
converged, status and message are returned. The two bracket scores refer to the
supplied bounds. Endpoint roots are accepted within floating-point rounding.

Fixed-mean status codes:

| Status | Meaning |
| --- | --- |
| 0 | Converged; finite representable dispersion |
| 1 | Invalid arguments |
| 2 | Unidentified or numerically flat estimating equation |
| 3 | No sign-changing root (including infeasible moment target) |
| 4 | Power found, but dispersion outside the normal floating-point range; inspect power and log_scale |
| 5 | Iteration limit reached |

The standalone equation uses the supplied residual degrees of freedom, not
an automatically estimated model rank. It is the unweighted statsmodels
convention; frequency and variance weights are not implemented.

## Pearson equation and stable evaluation

For residuals `r_i=y_i-mu_i` and residual degrees of freedom `d`, the dispersion
at a trial variance power `p` is

```
phi(p) = sum(r_i**2 * mu_i**(-p)) / d
psi(p) = sum((r_i**2 * mu_i**(-p) / phi(p) - 1) * log(mu_i)) / n
```

Direct squaring or exponentiation can overflow. Define `l_i=log(mu_i)` and
`a_i(p)=2*log(abs(r_i))-p*l_i` for nonzero residuals. Let `v_i` be the normalized
exponential weights from `a_i(p)`. Exact algebra gives

```
psi(p)  = (d/n)*sum(v_i*l_i) - mean(l_i)
psi'(p) = -(d/n)*sum(v_i*(l_i-sum(v_j*l_j))**2)
log(phi(p)) = logsumexp(a_i(p)) - log(d)
```

Zero-residual observations are excluded from the exponential sum but retained
in the ordinary mean of `l_i`. The implementation centers log means, shifts
log residual magnitudes and normalizes the weights by their largest exponent.
The score is monotone nonincreasing; with nonconstant active log means it is
strictly decreasing in exact arithmetic. A bracketed bisection search is
therefore sufficient without differentiating the fitted model. The weighted
mean target must lie strictly between the smallest and largest active log
means for a finite unique root. There is no automatic clipping to an interval
boundary. The derivative is available for assessing local sensitivity, not
as a sampling standard error.

The degrees-of-freedom correction follows statsmodels: when `d<n`, the score
need not be invariant to multiplying responses and means by a common unit
conversion factor. Use the actual residual degrees of freedom to reproduce
statsmodels; this is not a modified scale-invariant estimating equation.

## Alternating regression fit

`glm_tweedie_fit_power(y,x,start_power,low,high,add_intercept,offset,exposure,
max_iter,tol,relaxation,glm_max_iter,glm_tol)` returns
`tweedie_power_fit_result`. Defaults: start_power=1.5, low=1.01, high=1.99,
max_iter=100, tol=1e-7, relaxation=1. The starting power must lie in the bracket,
and the entire bracket must be strictly within (1,2), as required by the
existing compound-Poisson Tweedie log-link GLM. `glm_max_iter` and `glm_tol`
are optional controls for each conditional IRLS fit.

At each iteration fit the existing `glm_tweedie_log` with the current power,
then estimate power using its fitted means and residual degrees of freedom.
Update the power by `relaxation*(new_power-current_power)`, where relaxation is
in (0,1]. Convergence requires the absolute power change to be at most
`tol*max(1,abs(current_power))`. The reported `power` is the exponent actually
used in `fit`, ensuring the returned coefficients, fitted means, variance,
and conditional covariance correspond to the same exponent. `power_estimate`
is the last standalone estimate using those means and `power_change` is their
difference. Very tight outer tolerances may be limited by the accuracy of the
inner power and GLM solves. `fit%fit%predict(...)` and `fit%fit%variance(...)`
use the existing prediction interface.

Outer statuses: 0 converged; 1 invalid controls; 2 conditional GLM failed;
3 conditional power equation failed; 4 outer iteration limit. For failed
outer estimation, the last conditional fit and power result remain accessible
for diagnostics when available. The algorithm does not guarantee convergence
from every starting point, and does not search for an alternative initial power
if the conditional estimating equation lacks a root. Relaxation may help with
oscillating power updates. No likelihood maximization over the variance power
is attempted.

Coefficient covariance is conditional on the final estimated power, not a
joint covariance including power-estimation uncertainty. There is no standard
error or confidence interval for the estimated power. The underlying GLM
retains its existing predictor bounds and requires nonnegative responses with
at least one positive value. Exact compound-Poisson likelihood evaluation,
weighted GLMs, and joint inference for regression coefficients and power are
not implemented.

## Reproducible verification

```text
python tools/generate_tweedie_power_reference.py
python tools/verify_tweedie_power_gfortran.py --all --regressions --jobs 4
fpm test --target test_tweedie_power
fpm run --example tweedie_power_example
```

The reference generator checks 64 fixed-mean cases against statsmodels and an
independent log-sum-exp equation solved by SciPy Brent's method. It also
produces 18 alternating GLM references using statsmodels fits with Pearson
scale, offset/exposure copies and the same outer convergence rule. Fixtures
are stored for Fortran-only testing. Additional tests cover observation-order
invariance, bracket endpoints, infeasible roots, zero and constant residual
information, invalid inputs, iteration limits, overflowed dispersion, and
60,000 observations spanning approximately 304 orders of magnitude in the
fitted means.
