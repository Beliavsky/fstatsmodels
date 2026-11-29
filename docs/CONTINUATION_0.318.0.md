# Continuation 0.318.0: Polynomial and kernel smoothers

Adds weighted polynomial regression and univariate local polynomial smoothing,
inspired by `statsmodels.sandbox.nonparametric.smoothers.PolySmoother` and
`KernelSmoother`. The local polynomial extension, cross-validation and
finite-sample pointwise variance calculations are independent implementations.
No new numerical dependencies are required.

## Global polynomial regression

```fortran
use statsmodels, only : poly_smoother_fit, poly_smoother_results, smoother_prediction
! ... declare fit, pred, x, y, w, q ...
fit = poly_smoother_fit(x,y,degree=4,weights=w)
if (fit%status /= 0) error stop 'Polynomial fit failed'
pred = fit%predict(q,alpha=0.05_dp)
```

`x`, `y` and optional `weights` are finite, one-dimensional real(dp) arrays.
Weights are nonnegative; zero weights remove observations from estimation.
The supported degrees are 0 through 32 inclusive. The fit uses a weighted
Chebyshev Vandermonde matrix and economy SVD, not the normal equations. The
columns are T_j((x-center)/scale), j=0,...,degree, with center the midpoint
of the positive-weight data range and scale the largest absolute deviation
from center. A constant predictor uses scale 1. The result's `coef` contains
Chebyshev coefficients, NOT raw-power coefficients. The `center` and `scale`
fields are needed for interpretation. The WLS model treats the weights as
relative error precisions. `covariance` is in the Chebyshev parameterization;
`sigma2` is the weighted residual sum of squares divided by the residual
DF (the error variance at weight 1 in the supplied weight units). With
positive residual degrees of freedom, covariance and Student-t mean confidence
intervals use the usual independent Gaussian WLS model. Exactly determined
fits return valid coefficients and predictions, but variance estimates and
confidence intervals are NaN. Rank-deficient fits return a failure status
rather than silently reducing the degree.

`fit%predict(q,alpha)` evaluates the mean, first derivative with respect to
x, variance of the fitted mean, standard error, lower and upper pointwise
confidence limits, noise variance, numerical rank, and point status. `q`
can be omitted to predict on training data. `alpha` defaults to 0.05. The
intervals are for the mean, not new observations. Extrapolation is allowed,
but high-degree polynomial extrapolation can be unreliable or overflow.

## Local polynomial smoothing

```fortran
use statsmodels, only : kernel_smoother_fit, kernel_smoother_results, smoother_prediction
! ... declare fit, pred, x, y, w, q ...
fit = kernel_smoother_fit(x,y,degree=2,kernel='gaussian', &
    weights=w,bandwidths=[0.1_dp,0.2_dp,0.4_dp,0.8_dp])
if (fit%status /= 0) error stop 'Local fit failed'
pred = fit%predict(q)
```

At evaluation point q, fit a degree-d weighted polynomial using combined
weights `weights(i)*K((x(i)-q)/h)`. Chebyshev arguments are centered at q and
scaled by the largest distance among positive-weight points. Each prediction
uses an SVD. The Gaussian weights are calculated in the log domain and
rescaled by their maximum. The compact kernels use support [-1,1], with
uniform including the endpoints. Kernel normalization constants cancel.
Accepted kernel names are `gaussian` (default), `uniform`, `triangular`,
`epanechnikov`, `biweight`, `triweight`, `tricube`. A custom nonnegative
finite kernel can be passed using `custom=callback`, where callback accepts
one real(dp) argument u and returns one real(dp) weight. Custom kernels
override the built-in kernel name. The callback target must remain valid for
as long as a returned fitted object refers to it; a module or external
procedure is recommended.

`degree=0` (default) is Nadaraya-Watson smoothing; `degree=1` is local-linear,
and higher degrees are supported through 32. The reported derivative is
that of the *local fitted polynomial* at q, not the derivative of the
entire smoothing procedure as q moves. It is therefore zero for degree 0.
The `weights` argument specifies relative influence, not inverse variances.

A fixed bandwidth is specified with `bandwidth=h`. Alternatively provide
`bandwidths` (positive candidates); the minimum weighted leave-one-out squared
prediction error is selected, breaking ties by candidate order. If neither
is supplied, the default seven-point grid is based on the half-range times
n_positive**(-1/(2*degree+5)), multiplied by [1/8,1/4,1/2,1,2,4,8]. For a
constant positive-weight predictor the half-range is replaced by 1. Each
leave-one-out calculation removes the observation completely and refits; an
invalid candidate receives `huge(1.0_dp)`. If all candidates fail, the fit
returns a nonzero status. CV is a finite grid search, not continuous or
global optimization. The results expose `cv_bandwidths`, `cv_scores`, and
`cv_score`; for fixed bandwidth the latter is NaN.

`local_polynomial_predict(x,y,points,bandwidth,degree,kernel,weights,alpha,robust,custom)`
provides direct stateless prediction. `local_polynomial_cv` provides the
same deletion score as the tuner. All optional arguments can be passed by
keyword. `kernel_smoother_results` retains training data, fitted values,
residuals and per-training-point statuses; its predict method can still be
used if only some training points fail.

### Pointwise uncertainty

For a fixed query, write D=diag(w), A for the local polynomial design,
P for the orthogonal projector onto the columns of sqrt(D)*A, and l for
the vector of linear smoothing weights at the query. With locally constant
independent error variance, the noise estimate is

    sigma^2 = sum(w*r^2) / sum(w*(1-diag(P)))
    Var(fhat) = sigma^2 * sum(l^2)

The denominator follows from E[r'Dr]=sigma^2*trace(D*(I-P)). Optional
`robust=.true.` uses HC0-style `sum(l^2*r^2)` instead of the homoskedastic
variance formula. Residuals r are from the query's local fit. The noise
estimate remains the same. Normal pointwise intervals are constructed
with the requested alpha; they are approximate and do not account for
smoothing bias, bandwidth selection, or simultaneous coverage. They are not
prediction intervals. For local fits with no usable residual degrees of
freedom, variance and confidence limits are NaN even when the fitted mean
is valid. These uncertainty formulas intentionally differ from upstream
`KernelSmoother.var` and `conf`, which smooth residuals and use an asymptotic
kernel-width expression.

### Status codes

- `smoother_success` (0): fit or requested prediction succeeded.
- `smoother_invalid` (1): invalid dimensions, parameters or kernel value.
- `smoother_rank_deficient` (2): too few effective observations, singular
  polynomial design, or no viable CV candidate.
- `smoother_no_support` (3): no positive kernel weights at the evaluation point.
- `smoother_numerical` (4): numerical failure or nonfinite fitted value/slope.

For valid prediction requests, each query has its own `point_status` and
`rank`. Overall status is the maximum of the point statuses. An invalid
request may return no allocated arrays. Test for allocation and status before
use. Confidence estimates can be NaN even for successful predictions.
Current scope: scalar predictor/response, finite inputs, independent errors,
no bias correction or bandwidth uncertainty. Local fitting is dense, with
roughly O(n*d^2) work per prediction and O(n^2*d^2) per CV candidate for
fixed low degree (Jacobi SVD sweeps can add cost). Extreme differences or
extrapolation beyond floating-point range can fail. Zero weights exclude
training rows but their fitted predictions are still evaluated.

## Verification

- `tools/generate_polynomial_smoothers_reference.py` generates the included
  fixture with independent NumPy SVD, explicit dense smoothing matrices,
  SciPy confidence limits and upstream statsmodels 0.14.6 cross-checks.
- 48 global, 112 local and 16 CV reference cases, plus edge tests; 18,082
  scalar comparisons; maximum scaled discrepancy 1.3686e-13.
- 18 upstream polynomial fit cross-checks and 182 upstream kernel prediction
  cross-checks in the Python generator. Both homoskedastic and robust variance
  formulas tested across all kernel families.
- Degree-20 Chebyshev reproduction, predictor rescaling by 1e+/-140,
  singularity, no-support, exact interpolation and log-domain Gaussian tests.
- GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface -fcheck=all`.
  All 239 library source units and 661 test/example units compiled or reused.
  Six earlier regression suites passed: regression, kernel regression, kernel
  significance, kernel ridge, semiparametric regression, mixed logit.
  FPM was unavailable. Procedure callbacks can generate executable-stack
  linker warnings with gfortran. Two older reference fixtures were restored
  temporarily for regression testing; they are not in the reduced archive.
- `python tools/verify_polynomial_smoothers_gfortran.py --all --jobs 4`
  builds and runs the new fixture and example. Add `--regressions` with the
  earlier fixtures restored to run the older suites. See
  `OMITTED_PREVIOUS_FIXTURES.txt` for the reduced archive's omissions.

## Suggested next development

Natural cubic smoothing splines, inspired by the commented-out
`SmoothingSpline`, `SmoothingSplineFixedDF` and `SmoothingSplineGCV` designs in
`sandbox.nonparametric.smoothers`, with an efficient banded algorithm,
weighted observations, GCV and target effective degrees-of-freedom selection.
This differs from the existing finite-basis penalized B-spline GAM routine.
