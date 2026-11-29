# Version 0.254.0: Ordered logit and probit marginal effects

Extends the existing ordered regression models, which implement the
`statsmodels.miscmodels.ordinal_model.OrderedModel` likelihood. In Python
statsmodels 0.14.6 `OrderedResults` has no `get_margeff` method. This is an
independent extension based on its probability model and the conventions
of the preceding binary and multinomial marginal-effects implementations.
The existing maximum-likelihood fitting and prediction algorithms are unchanged;
successful fits now retain the original no-intercept training design.

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: ordered_logit_fit, ordered_probit_fit, ordered_results, &
    ordered_marginal_effects, ordered_marginal_effects_results
integer, parameter :: dp=real64
type(ordered_results) :: fit
type(ordered_marginal_effects_results) :: me
fit=ordered_logit_fit(y,x) ! y coded 0,...,J-1; x has NO intercept
if (fit%status/=0) error stop fit%message
me=fit%get_margeff(at='overall',dummy=.true.)
if (me%status/=0) error stop me%message
print *, me%margeff, me%margeff_se
fit=ordered_probit_fit(y,x)
me=fit%get_margeff(at='mean',method='eydx')
! Point effects from externally fitted coefficients and thresholds:
me=ordered_marginal_effects(theta,x,'probit')
```

The standalone routine takes `params,x,link,cov_params,at,method,dummy,count,
atexog,alpha`. The first three are required. `params` has the same ordering
as statsmodels: all slopes, first finite cutpoint, logarithms of subsequent
positive cutpoint gaps. The covariance must be in these same coordinates.
The standalone interface also accepts two-category parameters; the existing
ordered MLE itself requires at least three categories.

The type-bound method takes `x,at,method,dummy,count,atexog,alpha` (optional).
`x` replaces the reference design used to classify predictor columns.
`atexog` specifies a separate evaluation design. Neither includes an intercept.

## Probability effects and covariance

For category c with lower and upper standardized bounds l and u, let
`eta=x'beta`, `P_c=F(u)-F(l)`, and `g_c=f(l)-f(u)`; here f is the derivative
of the link CDF F. Outer bounds are infinite and their density is zero.
For a continuous regressor v the `dydx` effect is `beta_v*g_c`.
`eydx` divides by `P_c`; `dyex` multiplies `dydx` by x_v, and `eyex`
multiplies `eydx` by x_v. Log-x interpretations require positive x_v,
but multiplication is performed even for nonpositive values, as in the
previous implementations.

`at` supports `overall` (default), `mean`, `median`, `zero`, and `all`.
The first averages individual effects and gradients; the last returns
observation-specific estimates only. Constant reference columns are excluded
from the reported effects; at `zero` their values are preserved.

`dummy=.true.` uses the exact change in predicted category probability from
setting a varying 0/1 column to zero and one. `count=.true.` uses half of the
probability difference between x_v+1 and x_v-1 for varying nonnegative
integer nonbinary columns, matching the centered-difference convention of
the other marginal-effects routines (including evaluation at -1 if the
count is zero). For `eydx`, the contrasts are differences in log probability.
Discrete modes allow only `dydx` and `eydx`, and `overall`, `mean`, or `all`.
No automatic interaction or joint-dummy adjustment is performed.

For a finite standardized boundary z=c_j-x'beta, its gradient in slope
coordinates is -x. Its threshold gradient is one for the first cutpoint
parameter, exp(log_gap_h) for subsequent gaps h up to j, and zero after j.
Consequently the analytic parameter derivative of P is
`f(u)*grad(u)-f(l)*grad(l)` and that of g is
`f'(l)*grad(l)-f'(u)*grad(u)`. For log-probability derivatives, the quotient
rule is applied to g/P. Discrete contrast gradients are differences of
the corresponding probability (or log probability) gradients.

The effect covariance is `G*V*transpose(G)`, including the entire slope and
cutpoint covariance V. Its rows/columns and the rows of G are category-major:
index `(category-1)*r+regressor` for category numbered from 1 internally.
The columns of G follow the parameter ordering above. `regressor_index`
contains 1-based design indices; `regressor_type` is 0 for continuous,
1 for binary, 2 for count. `margeff`, `margeff_se`, `zvalues`, `pvalues`,
`lower` and `upper` have shape (r,J); `margeff_obs` has shape (n_eval,r,J).
`alpha` defaults to 0.05. Missing covariance returns point estimates and
Jacobian, not standard errors. Zero standard errors yield NaN z/p values.
Check `status`, `message`, and `has_inference` before using inference.

## Numerical stability and limitations

Logistic category probabilities are calculated using a factored CDF
interval formula. The exact logistic log-probability eta derivative is
F(l)-S(u), so its Jacobian does not subtract nearly equal density ratios.
Normal log tails use scaled erfc, a factored normal density-ratio difference,
and the asymptotic inverse Mills ratio for remote tails. This avoids losing
small category probabilities, and stable exponential differences preserve
small probability contrasts even when probabilities round to one.
The routine rejects nonfinite inputs, collapsed cutpoints, and standardized
cutpoints with absolute magnitude above 1e6. Extremely narrow normal
intervals can still lose precision when the endpoints cannot be resolved in
floating point. Covariance inputs must be valid; the routine checks shape,
finiteness and the resulting effect variances, not positive semidefiniteness
of the full supplied covariance. Weighted effects, per-observation
covariance, sampling uncertainty in covariate distributions, and automatic
interaction effects are not implemented. The underlying ordered MLE still
uses finite-difference observed information; only the new effect Jacobian
is analytic.

## Verification

`tools/generate_ordered_marginal_effects_reference.py` fits eight models in
statsmodels 0.14.6 and generates 336 reference cases. Independent SciPy
probability and density calculations agree with 344 OrderedModel prediction
comparisons. Complex-step parameter differentiation supplies the reference
Jacobian for all summary effects, including derivatives of log threshold gaps.
The Fortran test also independently fits all eight models, checks category
probability effects sum to zero, and checks remote normal tails, nearly
coincident logistic cutpoints, absence of covariance, and invalid inputs.

```text
fpm build
fpm test --target test_ordered_marginal_effects
fpm run --example ordered_marginal_effects_example
python tools/verify_ordered_marginal_effects_gfortran.py --all --jobs 4 --regressions
```

See `docs/BUILD_VERIFICATION_0.254.0.md` for observed test results.

## Possible next development

Implement elastic-net regularized probit regression (`Probit.fit_regularized`),
reusing the conditional elastic-net optimizer, stable normal likelihood
derivatives, and the binary marginal-effects engine.
