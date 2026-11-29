# Version 0.253.0: Binary logit and probit marginal effects

Implements the marginal-effect functionality of `LogitResults.get_margeff`
and `ProbitResults.get_margeff` in statsmodels 0.14.6. The existing Bernoulli
logit `glm_binomial` and `probit_fit` now save the training design (including
any inserted constant) and have type-bound `get_margeff` methods. Their
fitting algorithms, coefficient covariance conventions and prediction APIs
are unchanged. Nonbinary result objects reject this method.

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: glm_binomial, glm_results, probit_fit, discrete_results, &
    binary_marginal_effects, binary_marginal_effects_results
integer, parameter :: dp=real64
type(glm_results) :: logit
type(discrete_results) :: probit
type(binary_marginal_effects_results) :: me
logit=glm_binomial(y,x,add_intercept=.true.)
me=logit%get_margeff(dummy=.true.,count=.true.)
if (me%status/=0) error stop me%message
print *, me%margeff, me%margeff_se
probit=probit_fit(y,x,add_intercept=.true.)
me=probit%get_margeff(at='mean',method='eydx')
! Point estimates from externally supplied coefficients and reference design:
me=binary_marginal_effects(beta,design,'probit')
```

The standalone function takes `params,x,link,cov_params,inserted_intercept,
at,method,dummy,count,atexog,alpha`. Only the first three are required.
`link` is `logit` or `probit`. The bound methods take `x,at,method,dummy,count,
atexog,alpha`, all optional. `x` replaces the original reference design for
classifying variables; `atexog` specifies the evaluation design. Matrices may
omit the leading ones column if `inserted_intercept` is true (or if the fit
inserted it). A varying reference column is required for a reported effect.

## Effects and inference

Let t=x'b, P=F(t) be the probability of Y=1, f=F', and h=log(F).
For continuous predictor j the effects are:

- `dydx` (default): b_j f(t).
- `eydx`: b_j h'(t), the derivative of log P.
- `dyex`: x_j b_j f(t).
- `eyex`: x_j b_j h'(t).

Log-x interpretations require positive x_j, but the multiplication is
performed even at nonpositive x as in statsmodels. The result concerns
probability of outcome one; the probability effects on outcome zero have
opposite sign. No automated interaction-term or joint-dummy adjustment is
performed. The continuous-effect Jacobian is analytic: for parameter a,
`b_j F''(t) x_a + indicator(a=j) F'(t)`, with F replaced by log F for
log-probability effects and multiplication by x_j for log-x effects.

`at` supports `overall` (default, average individual effects and gradients),
`mean`, `median`, `zero` (preserves actual constant-column values rather than
forcing them to one), and `all` (one row per evaluation observation, without
inference). `dummy=.true.` requests exact 0-to-1 contrasts for varying binary
columns. `count=.true.` uses a centered half-difference of predictions at
x_j+1 and x_j-1 for varying nonnegative integer nonbinary columns. This is the
actual statsmodels centered-difference convention; at count zero it uses a
prediction at -1. Discrete modes permit `dydx` and `eydx`, and `overall`,
`mean`, or `all`. Log-probability contrasts use differences of log probabilities.
Upper-tail probability contrasts subtract complementary tails directly.

The analytic gradient of a discrete contrast is the corresponding contrast of
`F'(t) x` (or `h'(t) x`). The covariance is G V G' for the average or
representative effect, not an average of individual covariance matrices.
`regressor_index` contains 1-based nonconstant column indices and
`regressor_type` is 0 continuous, 1 binary, 2 count. `margeff`, `margeff_se`,
`zvalues`, `pvalues`, `lower`, and `upper` are length r; `jacobian` is r by k
and `margeff_cov` r by r. At `all`, `margeff_obs` has shape (n_eval,r).
`alpha` defaults to 0.05. An absent coefficient covariance gives point
estimates and a Jacobian without inference. A zero SE gives NaN z and p
values. Check status, message, and has_inference before using results.

Stable logistic tails, scaled erfc and an asymptotic inverse Mills ratio
and derivative for the extreme lower probit tail avoid division by an
underflowed probability and cancellation in the log-CDF curvature. The
existing probit fitting covariance still uses its central-difference observed
information; the *marginal-effect* Jacobian is analytic. Weighted effects,
observation-level covariance, inference accounting for covariate distribution
estimation, and automatic marginal effects for interactions are not included.

## Verification

`tools/generate_binary_marginal_effects_reference.py` constructs 480 cases
from 12 fitted Python models and computes independent complex-step Jacobians.
456 standard-design cases match statsmodels; 24 use explicit custom designs.
The Fortran suite compares both externally supplied reference coefficients and
covariance, and models fitted through the existing Fortran MLE routines.

```text
fpm build
fpm test --target test_binary_marginal_effects
fpm run --example binary_marginal_effects_example
python tools/verify_binary_marginal_effects_gfortran.py --all --jobs 4 --regressions
```

See `docs/BUILD_VERIFICATION_0.253.0.md` for observed test results.

## Possible next development

Implement ordered logit/probit category-probability marginal effects using the
existing ordered regression likelihood and coefficient/cutpoint covariance.
