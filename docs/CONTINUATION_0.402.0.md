# v0.402.0 — prediction and marginal effects for generalized constrained GLMs

## Public interface

Successful `glm_general_constrained_results` objects now provide `predict`,
`get_prediction`, and `get_margeff` type-bound methods. All seven families and
all previously translated links are supported, including signed Gaussian
inverse predictors, canonical negative-binomial links, general power links,
and fully fixed coefficients. No fitting argument positions have changed.

```fortran
fit = glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true.)
pred = fit%get_prediction(newx,alpha=0.10_dp)
print *, pred%mean, pred%mean_se, pred%lower, pred%upper
margins = fit%get_margeff(at='overall',method='dydx')
```

- `fit%predict(x,offset,exposure,valid,linear)` returns conditional means,
  or the linear predictor when `linear=.true.`. Invalid input returns an
  empty vector and, when supplied, `valid=.false.`.
- `fit%get_prediction(x,offset,exposure,alpha)` returns the new public type
  `glm_constrained_prediction_results`. `status=0` indicates success.
  Fields `linear`, `linear_se`, `linear_lower`, `linear_upper`, `mean`,
  `mean_se`, `delta_lower`, `delta_upper`, `lower`, `upper` contain linear
  and mean predictions, their normal-theory standard errors and two kinds
  of confidence interval. `lower` and `upper` transform the linear interval
  through the inverse link; the endpoints are sorted for decreasing links.
  `endpoint_valid` is false (with NaN endpoint bounds) if the transformed
  interval leaves the supported domain or crosses the signed inverse-link
  pole. The valid mean and delta interval remain available. This is inference
  for the conditional mean, not prediction intervals for individual outcomes.
  Default `alpha=0.05`. Invalid designs, numerical domains or materially
  negative covariance quadratic forms return nonzero status.
- `fit%get_margeff(x,at,method,dummy,count,atexog,alpha,offset,exposure)` returns
  the existing `binary_marginal_effects_results` type. The shared derivative
  engine supports overall, mean, median, zero and observation-level effects,
  continuous and discrete changes, and the four existing transformations
  (subject to the existing link/domain restrictions). Delta-method covariance
  is computed for aggregated effects, not `at='all'`. The estimand uses the
  original regressors, holding other coordinates and the offset fixed.
  The restriction applies to uncertainty in the estimated coefficients,
  not to variation of the covariates themselves. Aggregation is unweighted.

When `x` is omitted, prediction uses the stored training design. A new
regressor matrix may contain the full design or omit an automatically
inserted leading intercept. The combined stored offset (including any
log-exposure) is used for the original design only when both `offset` and
`exposure` are omitted. Explicit offset/exposure values replace the stored
combined term; new designs default to a zero offset and unit exposure.
Exposure is positive and permitted only for non-binomial log links. For
marginal effects the stored offset is used only with the original design
and no alternate evaluation design. The methods reject invalid inverse-link
predictions rather than clip them; extreme tails with numerically undefined
link derivatives are not supported.

## Numerical conventions

The fitter retains `free_cov_params` in the reduced coordinates, plus the
normalized `link`, the fitted `link_power` and `nb_alpha`, and the variance
power for power-family models. If `Z` is the null-space basis and `C` is
free-coordinate covariance, the covariance of an estimand with full-coordinate
Jacobian `J` is `(J*Z)*C*transpose(J*Z)`. Linear-predictor Jacobians are design
rows, while mean-prediction standard errors multiply the linear-prediction
standard errors by the absolute inverse-link derivative. This uses the chosen
model-based or robust covariance, and avoids loss of accuracy from subtracting
nearly equal terms in a covariance matrix with exact constraints. Projected
Jacobian entries that cancel at floating-point roundoff are set to zero.
Prediction uses one scalar quadratic form per row, rather than an n-by-n
prediction covariance. Fully fixed models produce zero standard errors and
collapsed intervals, with undefined Wald tests of fixed marginal effects.

Ordinary GLM prediction and delta-method inference are existing upstream
statsmodels functionality. This release extends their use to the generalized
restricted result type. The use of stored offsets in marginal effects is an
existing Fortran extension (upstream `get_margeff` omits offset support).
Support for fully fixed prediction/inference continues the zero-free-parameter
boundary-case extension from v0.401.0. No new separate algorithm coverage is
claimed for these supplementary features.

## Reproduction and verification

```sh
python tools/generate_glm_constrained_prediction_reference.py
python tools/verify_glm_constrained_prediction_gfortran.py
```

The generator consumes the independent existing general and fully constrained
fit fixtures. It constructs statsmodels 0.14.6 GLMResults at the reference
coefficients and covariance and compares prediction calculations directly;
link calculus supplies the offset-aware marginal-effect references. The
238 datasets (102 partially and 136 fully constrained) span 34 family/link
configurations, including HC0, fractional weights, grouped binomial trials,
signed inverse means and both positive and negative power exponents. The
238 direct upstream prediction references include new designs and offsets,
linear and mean standard errors, normal delta and sorted endpoint intervals.
There are 272 direct upstream marginal-effect checks without offset, and
946 marginal-effect configurations in the Fortran suite (plus observation-level
checks for each). All 1,190 endpoint interval rows, 42 exposure equivalence
checks, fixed contrasts, fully fixed standard errors, dummy/count effects,
and invalid input/domain/interval checks passed. The 62,719 numerical
comparisons have maximum scaled discrepancy 3.32022e-8.

The clean GNU Fortran 14.2 build with runtime checks compiled all 252
library source units and passed all 51 targeted regression programs and
31 examples. No external BLAS/LAPACK was required.

Constrained influence, clustered Student-t inference, uncertainty for
prediction aggregates, weighted marginal-effect aggregation and individual
response prediction intervals are not implemented by the new methods.
The complete historical runtime suite, FPM, Windows and optimized builds
remain untested; the reduced archive retains earlier omitted fixtures.
