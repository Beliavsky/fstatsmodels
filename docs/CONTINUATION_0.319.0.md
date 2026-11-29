# v0.319.0 — Natural cubic smoothing splines

This release adds an independent implementation of the natural cubic
smoothing-spline designs commented out in statsmodels 0.14.6,
`sandbox.nonparametric.smoothers` (`SmoothingSpline`,
`SmoothingSplineFixedDF`, `SmoothingSplineGCV`). Those upstream classes are
not executable. The new solver does not depend on the discontinued upstream
`_hbspline` extension. Existing GAM and polynomial smoothing APIs are unchanged.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : smoothing_spline_fit, smoothing_spline_results, &
    smoothing_spline_prediction, spline_success, spline_budget
! ... declare and populate x(:), y(:), w(:), q(:) ...
type(smoothing_spline_results) :: fit
type(smoothing_spline_prediction) :: pred
fit = smoothing_spline_fit(x,y,weights=w)                 ! GCV
fit = smoothing_spline_fit(x,y,weights=w,penalty=0.001_dp) ! fixed penalty
fit = smoothing_spline_fit(x,y,weights=w,target_df=6.0_dp)
if (fit%status /= spline_success .and. fit%status /= spline_budget) &
    error stop 'Spline fitting failed'
pred = fit%predict(q,alpha=0.05_dp)
```

The objective is

```
sum_i w_i (y_i - f(x_i))**2 + penalty * integral f''(x)**2 dx.
```

Weights are relative inverse error variances, not frequency weights. The
penalty has the units of `weight * x**3`. Inputs must be finite, with at
least two distinct positive-weight predictor values. Zero-weight observations
are excluded from fitting but receive predictions. Repeated predictor values
are collapsed into weighted means with summed weights; their within-knot
residual sum of squares remains in GCV and residual-variance calculations.
The input order is arbitrary. `nobs` counts positive-weight observations,
whereas `nknots` counts distinct positive-weight predictor values.

- `penalty=0` returns the natural cubic interpolant through the pooled knot
  means; `penalty=+infinity` returns the weighted straight-line fit.
- `target_df` must be in `[2,nknots]`, with endpoints selecting the straight
  line and interpolant. Interior values use bounded log-penalty bisection.
- If neither selector is supplied, the algorithm searches 81 log-penalty
  grid points and refines every bracketed local GCV minimum by golden-section
  search, also considering the exact linear and interpolation endpoints
  (GCV is undefined at saturated interpolation). The conventional criterion
  is `weighted_rss*nobs/(nobs-effective_df)**2`, not the incomplete upstream
  expression with just one power of the denominator.
- `tol` (default 1e-7) controls relative target-df error or the log-penalty
  bracket width. `max_iter` (default 100) limits each refinement or bisection.
  `log_penalty_bounds(2)` optionally sets the log bounds on the **normalized**
  penalty, not the physical penalty. Normalization divides the physical
  penalty by `range(x_active)**3 * max(weights)`. By default, bounds are
  derived from the diagonal scale of the band matrices. GCV is a finite-grid
  search, not a proof of global optimality. A minimum at a finite search
  boundary returns `spline_budget` with a usable fit.

Results expose `penalty`, `normalized_penalty`, `selection`, `evaluations`,
`effective_df`, `trace_s2`, `df_resid`, `weighted_rss`, `gcv`, `sigma2`,
`knots`, `knot_values`, `fittedvalues`, `resid` and `leverage`. Leverages and
fitted values follow the original observation order. Their leverages sum to
`effective_df` up to numerical precision. `fit%predict()` without an x array
uses the original observations; `inference=.false.` requests only values
and derivatives. Outside the active knot range, the natural spline is
extended by the tangent line. Derivatives are with respect to the original
predictor units.

## Algorithms and inference

For normalized distinct knots with spacings h, Q has three entries per
column, `[1/h_i, -1/h_i-1/h_(i+1), 1/h_(i+1)]`. R has diagonal
`(h_i+h_(i+1))/3` and neighboring off-diagonal `h_(i+1)/6`. Given pooled
weights W, solve the symmetric pentadiagonal system

```
(R + lambda * Q^T W^-1 Q) c = Q^T y
f = y - lambda * W^-1 Q c.
```

The interior second derivatives are c; endpoint second derivatives vanish.
The system is scaled by `max(1,lambda)`. Q^T y is formed by differencing
slopes. Banded Cholesky solves and selected-inverse recurrences require
linear work and memory in the number of knots. With `A=R+lambda B`,
`B=Q^T W^-1 Q`, the trace of the hat matrix is `2+trace(A^-1 R)`.
Selected inverse differentiation supplies `trace(S^2)` and the exact
residual noise degrees of freedom `nobs-2*trace(S)+trace(S^2)` without
forming dense S. For small penalties the calculation instead differentiates
with respect to the B term, avoiding cancellation in the residual trace.
The GCV denominator near interpolation is computed directly as
`nobs-nknots+lambda*trace(A^-1 B)`.

`fit%sigma2 = weighted_rss/df_resid`. This is a residual-based estimate of
the noise scale and may be biased by smoothing. Pointwise uncertainty uses
the exact linear prediction weights at the requested location and the
conditional-on-penalty variance model `Var(y_i)=sigma2/w_i`. The caller can
supply `noise_variance=` to `predict` when the noise scale is known, including
at exact interpolation. Saturated fits with unknown variance return NaN
confidence bounds. Normal pointwise confidence limits are for the estimated
mean, not prediction intervals. They do not account for smoothing bias,
penalty-selection uncertainty or simultaneous coverage.

Sorting costs O(n log n); each penalty evaluation and all training leverages
cost O(n). Prediction of values and derivatives costs O(log nknots) per
query. Exact pointwise variance requires a band solve per query, so evaluating
variance at every training point is quadratic. Use `inference=.false.` for
large prediction grids when intervals are not needed.

## Status and limitations

- `spline_success` (0): fit completed, including a converged selector.
- `spline_invalid` (1): invalid inputs, unsupported scaling or inadequate knots.
- `spline_numerical` (2): factorization or final numerical diagnostic failed.
- `spline_budget` (3): best available fit returned but target or search
  tolerance was not met; inspect `converged`, `effective_df`, and `gcv`.

Only univariate predictors, independent errors and natural cubic boundary
conditions are supported. Very uneven knot spacings, extreme weight ratios,
large finite penalties and large knot sets may make the banded normal system
ill-conditioned; use the explicit linear limit if appropriate. No guaranteed
accuracy is claimed for arbitrary ill-conditioned inputs. The physical
penalty and weighted diagnostic scalars may overflow or underflow when
converting from normalized units. The normalized penalty is retained.
Automatic selection cannot guarantee the global optimum; the default
bounds can be changed. No dense hat matrix is stored.

## Verification

`tools/generate_smoothing_spline_reference.py` creates the included fixture
using NumPy, SciPy's SVD, natural cubic cardinal basis and independent
scalar optimization. 99 fixed, 80 target-df and 17 GCV reference cases pass;
20 direct comparisons with SciPy `make_smoothing_spline` in the generator.
27,873 scalar numerical comparisons, maximum scaled fixed discrepancy
1.15423e-11, target-df discrepancy 8.75521e-09, and positive GCV objective
excess 3.12250e-17. All 17 GCV benchmark fits met the search tolerance.
The GCV cases compare the optimized objective rather than the minimizer
when the objective is nearly flat. Additional tests cover interpolation,
linear extrapolation, nullspace reproduction, invalid inputs, target-budget
status, tiny positive penalties and a 100,000-knot banded fit.

GNU Fortran 14.2.0 (`-std=f2018`, `-fcheck=all`) verified the integrated
source tree: all 240 library units and 663 test/example sources compiled
or were reused, and six earlier runtime regression suites passed. The two
older reference fixtures required by these suites were restored temporarily
and are excluded from the reduced archive. FPM was unavailable. The linker
emitted the existing executable-stack warning.

Run the test and example with
`python tools/verify_smoothing_spline_gfortran.py --all --jobs 4`.
Use `--regressions` with older omitted fixtures restored as needed.

## Suggested next development

Translate the experimental additive-model algorithms in
`statsmodels.sandbox.gam` using the new smoothing spline as a component
smoother: weighted backfitting, centered additive components, partial
residuals, effective degrees of freedom, and generalized additive models
with local smoothing rather than a fixed global spline basis. This would
extend the existing finite-basis GAM estimator, not replace it.
