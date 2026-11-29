# v0.320.0 — Additive regression and local-scoring GAM

This release independently implements the weighted backfitting and local-scoring
algorithms of the experimental `statsmodels.sandbox.gam` `AdditiveModel` and
`Model` designs, using the natural cubic smoothing splines added in v0.319.0.
The upstream implementation in statsmodels 0.14.6 has unfinished centering,
iteration and smoothing logic. This is a corrected mathematical implementation,
not an attempt to reproduce its erroneous intermediate results. The existing
finite-basis `glm_gam_fit` interface is unchanged.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : additive_model_fit, gam_backfit_fit, &
    additive_backfit_results, additive_backfit_prediction, backfit_success
! x(n,p), y(n), w(n), lambda(p), newx(m,p) are populated by the caller.
type(additive_backfit_results) :: fit
type(additive_backfit_prediction) :: pred
fit=additive_model_fit(x,y,lambda,weights=w)
fit=gam_backfit_fit(x,y,lambda,family='binomial',weights=w)
if (fit%status/=backfit_success) error stop 'Check convergence'
pred=fit%predict(newx)
```

The supported families and links are `gaussian`/identity, `binomial`/logit,
and `poisson`/log. All arrays must be finite, with at least two distinct
positive-weight values of each predictor. Weights are finite and nonnegative;
zero-weight observations are retained for predictions but excluded from the
fit. Binomial responses are in [0,1] (grouped proportions use trial weights);
Poisson responses are nonnegative (integer counts give the ordinary likelihood).
An all-zero positive-weight count response or all-zero/all-one positive-weight
binomial response has no finite intercept-only estimate and is rejected.

Supply a nonnegative physical penalty for each predictor. Positive infinity
selects a linear component, and zero selects interpolation on the active
knots; a zero penalty with several flexible components can produce a
nonidentifiable fit. The units of the penalty are `weight*x**3` as in the
univariate smoothing spline. Multiplying all penalties and weights by the
same positive factor leaves the estimator unchanged (up to rounding).

## Objective and algorithm

The model is `eta = intercept + sum_j f_j(x_j)` with `mu = inverse_link(eta)`.
The fitted objective is half the weighted family deviance plus half
`sum_j lambda_j * integral (f_j''(t))**2 dt`. Infinite penalties constrain
the corresponding component to be linear instead of contributing an infinite
penalty term. Every component has zero mean under the original observation
weights, and the intercept absorbs changes in centering. Each component uses
natural boundary conditions with linear extrapolation.

Gaussian weighted backfitting updates a component using a natural smoothing
spline of its partial residual, then subtracts the working-weighted mean.
The same inner algorithm solves the penalized weighted least-squares problem
at each binomial or Poisson local-scoring iteration. Working responses are
`z=eta+(y-mu)/v`, with `v=dmu/deta`; working weights are `w*v`. A floor of
1e-12 on `v` makes the Newton step conservative near saturated probabilities
or tiny means. The deviance itself and score residuals are not clipped.

To protect against large Newton steps, the outer loop tries successive
halvings of the change in all components and the intercept. Curvature of a
natural cubic spline is piecewise linear. The exact integral of the squared
curvature over each knot interval of length h, with endpoint curvatures a,b,
is `h*(a*a+a*b+b*b)/3`. A linear vector representation of this quadratic
penalty makes the damped objective inexpensive to evaluate. Accepted objective
values are nonincreasing up to a small floating-point allowance. Warm starts
reuse the preceding component functions. Final accepted curves are recovered
by natural interpolation of their active knot values, which also preserves
the damped curves. Each sweep calls the banded univariate fitter once per
component; storage is linear in the number of observations times the number of
components, excluding transients. The current implementation repeats sorting
and factorization at each component update.

## Outputs and diagnostics

- `intercept`, `components`, `linear_predictor`, `fittedvalues`, `resid`.
- `deviance`, `roughness_penalty`, `penalized_objective`, `objective_history`
  (includes the initial intercept-only objective).
- `iterations` (accepted outer steps), `sweeps` (total inner sweeps), `halvings`,
  `converged` and `status`.
- `component_df`: individual smoother traces minus one at final working weights.
  `approx_df=1+sum(component_df)` is an approximation to the joint effective
  degrees of freedom, not the exact additive hat-matrix trace. It is exact
  for a single component. `approx_df_resid=nobs-approx_df`, and the Gaussian
  dispersion estimate is deviance divided by this approximate residual df
  (NaN if not positive); binomial and Poisson dispersion are fixed at one.
  `nobs` counts positive-weight rows, not the sum of frequency weights.
- `fit%predict(newx)` returns centered components, linear predictor, mean,
  link-scale derivatives and response-scale marginal effects computed by the
  chain rule. With no argument it predicts the training observations.
- `fit%partial_residuals()` returns the component plus the current working
  residual, using the same derivative floor for non-Gaussian families.

Optional controls in `gam_backfit_fit` are `tol` (outer change, default 1e-8),
`backfit_tol` (inner change, default 1e-10), `max_iter` (100 outer iterations),
and `max_sweeps` (500 inner iterations per outer step). `additive_model_fit`
is the Gaussian convenience interface, with `tol` and `max_iter` controlling
the inner loop. `backfit_success=0`, `backfit_invalid=1`, `backfit_numerical=2`,
`backfit_budget=3`. The budget status retains the accepted fit and supports
prediction. A successful convergence flag is a numerical stopping criterion,
not proof of uniqueness or existence of a finite optimum.

## Limitations

Only the three stated families and univariate additive terms are supported.
Penalties must be supplied; there is no automatic joint smoothing-parameter
selection yet. Strongly correlated predictors (concurvity) can slow backfitting
or make component functions nonunique; there is no rank/concurvity or
separation detection. Complete separation and degenerate data may have no
finite optimum even with roughness penalties, because linear components are
unpenalized. No offsets, exposures, exact joint effective degrees of freedom,
confidence intervals or smoothing-bias corrections are implemented. Extreme
scales or knot spacings inherit the numerical limits of the spline solver.

## Verification

`tools/generate_additive_backfit_reference.py` generates the included fixture
using SciPy natural cubic cardinal bases, exact integrated roughness matrices,
and independent dense linear solves or penalized Newton iteration. 48 fits
passed (16 per family), with 13,397 numerical comparisons including edge
cases. Maximum scaled reference errors were 2.93372e-11 (Gaussian),
9.82170e-9 (binomial), and 4.48231e-11 (Poisson). All 48 reference fits met
convergence tolerances. Extra tests cover weight-and-penalty rescaling, row
permutation, interpolation, repeated knots, linear nullspace reproduction,
one-smoother equivalence, invalid inputs, budget status, and a Poisson example
requiring three step halvings. The new example demonstrates Gaussian fitting,
binomial local scoring, prediction and marginal effects.

Run `python tools/verify_additive_backfit_gfortran.py --all --jobs 4 --regressions`
with GNU Fortran. GNU Fortran 14.2.0 (`-std=f2018`, `-fcheck=all`) compiled
all 241 library units and 665 test/example sources; the three earlier runtime
regression suites (smoothing splines, finite-basis GAM, and regression) passed.
FPM was not installed. The linker emitted the existing executable-stack warning.

## Suggested next development

Implement rank-based multiple comparisons, extending
`statsmodels.sandbox.stats.multicomp.MultiComparison.kruskal`: Kruskal–Wallis
omnibus tests, Dunn pairwise comparisons with tie correction, Conover and
Nemenyi procedures, adjusted p-values and compact group labels. The upstream
experimental method returns only the first pair, and its tie correction is
inverted. This would be a distinct nonparametric testing family rather than
further refining the GAM implementation.
