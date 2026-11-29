# v0.258.0: Ordinary count regression marginal effects

Added continuous derivatives, discrete contrasts, elasticities and analytic
normal delta-method inference corresponding to `CountResults.get_margeff`
in statsmodels. The target is the conditional mean of an ordinary count
regression with a log link. This is distinct from the existing
`count_marginal_effects` type for two-component hurdle and zero-inflated
models, which remains unchanged.

## Public interface

```fortran
use statsmodels, only: glm_poisson, glm_results, &
    count_mean_marginal_effects_results

type(glm_results) :: fit
type(count_mean_marginal_effects_results) :: me
fit=glm_poisson(y,x,add_intercept=.true.,offset=log(exposure))
me=fit%get_margeff(at='overall',dummy=.true.)
if (me%status/=0) error stop me%message
print *, me%margeff,me%margeff_se
```

`get_margeff` now works on results from `glm_poisson`, `negative_binomial_fit`
(legacy NB2), `negative_binomial_p_fit` (NB1 or NB2), and
`glm_negative_binomial_log` (fixed alpha NB2). It is also inherited by
Poisson constrained GLM results, which store their original design and
coefficient covariance. Binary logit and probit methods keep their previous
behavior. The type name `count_mean_marginal_effects_results` is a public
alias of `binary_marginal_effects_results`; the shared type permits backward
compatible dispatch from the existing GLM and discrete result types. Its
`link` field is `log` for count margins.

The standalone function is useful for externally fitted log-mean models,
including models with robust coefficient covariance:

```fortran
me=count_mean_marginal_effects(params,x,cov_params=cov, &
    n_exog=size(x,2),offset=off,exposure=expo,method='dydx')
```

`params` contains mean coefficients followed by optional ancillary
parameters. By default every parameter is a mean coefficient. Set `n_exog`
to the number of mean coefficients, including any intercept, to exclude
trailing ancillary parameters such as estimated NB dispersion. The full
coefficient covariance, if supplied, has dimensions `size(params)` squared.
The result Jacobian has one column per supplied parameter, with zeros in
all ancillary columns. Without a covariance, point estimates and the
aggregate Jacobian are available, but not standard errors. Set
`inserted_intercept=.true.` if the coefficient vector includes a leading
intercept not present in the supplied reference or evaluation design.

## Methods and evaluation modes

Let eta = X*beta + offset + log(exposure), mu = exp(eta). For continuous
regressor j the four transformations are:

- `dydx`: mu*beta(j), the derivative of expected count.
- `eydx`: beta(j), the derivative of log expected count.
- `dyex`: x(j)*mu*beta(j), the semi-elasticity of expected count.
- `eyex`: x(j)*beta(j), the elasticity of expected count.

`dummy=.true.` replaces the continuous effect of binary 0/1 regressors
with the difference between predictions at 1 and 0. `count=.true.` replaces
the continuous effect of other nonnegative integer regressors with half of
the difference between predictions at x+1 and x-1. This centered difference
follows statsmodels and can evaluate x-1=-1 for a regressor observed at 0.
It is not a forward increment. With `method='eydx'`, these contrasts use
log predictions, not percentage changes; both reduce to beta(j). Discrete
contrasts are supported for `dydx` and `eydx` at `overall`, `mean` and `all`.
Columns constant in the reference design are excluded. Reference data,
not the custom evaluation rows, determine which variables are binary or
counts.

`at='overall'` averages the effects over the evaluation rows (default).
`at='mean'` and `at='median'` evaluate at column means and medians.
`at='zero'` sets nonconstant regressors to zero while keeping the reference
constants. `at='all'` returns `margeff_obs(n_eval,n_effects)` instead of an
aggregate; no observation-specific covariance is computed. Optional
`atexog` provides an alternative evaluation design. The optional `x`
argument on fitted-result methods replaces the reference design; it may
contain the original or full design when the fitter inserted a constant.

## Offsets and exposure

Offsets and log exposures are fixed in derivatives and in each contrast.
Use positive exposure values. The standalone engine's `offset` and
`exposure` arguments refer to the evaluation rows (`atexog` when supplied,
otherwise `x`), **before** reduction to representative rows. At mean and
median the combined offset `offset+log(exposure)` is reduced by mean or
median respectively. At zero it is reduced by mean. Thus a mean-mode
exposure is geometric rather than arithmetic in the absence of other
fixed terms. This choice is explicit because statsmodels 0.14.6 does not
support offsets/exposure in its `get_margeff` implementation.

Poisson, NB-P and fixed-alpha NB GLM fitters retain their training design
and combined fixed linear predictor. When calling their result methods
without `x` or `atexog` and without explicit offset/exposure overrides,
these training fixed terms are used. For custom designs or explicit `x`,
the fixed term defaults to zero unless explicitly supplied. Providing
`offset` and/or `exposure` replaces the stored combined offset rather than
adding to it. The Poisson fitter takes offset only: supply log exposure as
part of that offset at fit time. The older `negative_binomial_fit` does
not accept offsets or exposure; use `negative_binomial_p_fit` or the
standalone engine for such models.

## Inference and numerical details

The covariance is J*C*J' for the analytic Jacobian J of the aggregate
marginal effects and supplied coefficient covariance C. Fields include
`margeff`, `jacobian`, `margeff_cov`, `margeff_se`, `zvalues`, `pvalues`,
`lower`, `upper`, `has_inference`, `regressor_index`, `regressor_type`,
`n_eval`, `status` and `message`. Confidence intervals are normal Wald
intervals (`alpha=.05` by default). Zero variance yields zero standard
error and undefined z and p values. The delta method treats the evaluation
covariates and fixed offsets as fixed.

The count calculations share the existing binary marginal-effects
infrastructure, but use exact derivatives of the log mean. Exponential
contrasts use expm1 and the known change in linear predictor rather than
subtracting nearly equal means. Log-mean effects remain available even
if the mean itself would overflow or underflow. For `dydx` and `dyex`,
nonrepresentable predictions are rejected. The older NB2 optimizer was
not changed: its two reference fits required explicit `tol=5e-5` and
`max_iter=1000` because its unscaled BFGS score tolerance can be difficult
to attain. NB-P is the preferred fitted-NB interface for such cases.

Limitations: unweighted averages (including fixed-alpha weighted GLM
fits), no automatic treatment of interactions or transformed covariates,
no observation-specific covariance, no new selection-adjusted inference,
no changes to zero-inflated or hurdle marginal effects. Existing FPM and
runtime interfaces remain source-compatible. Additional storage of the
original designs is intentional. No new external dependency is needed.

## Verification and build

See `docs/BUILD_VERIFICATION_0.258.0.md`. Run:

```text
fpm build
fpm test --target test_count_mean_marginal_effects
fpm run --example count_mean_marginal_effects_example
python tools/verify_count_mean_marginal_effects_gfortran.py --all --regressions
```

The reference generator is `tools/generate_count_mean_marginal_effects_reference.py`.
