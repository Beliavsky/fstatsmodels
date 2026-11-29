# Continuation 0.281.0 — maximum product-of-spacings estimation

Date: 2026-11-27. Base: complete v0.280.0 archive.

## Public interface

`statsmodels_maximum_spacing`, re-exported from `statsmodels`, implements
maximum product-of-spacings (MPS) estimation for a univariate continuous
probability distribution with user-defined parameters. It follows the
objective of `statsmodels.sandbox.distributions.estimators.logmps` and
`fit_mps` (statsmodels 0.14.6), and adds stable tail calculations, optional
analytic derivatives, grouped ties, covariance and goodness-of-fit.

```fortran
use statsmodels, only : mps_fit, fit_mps, logmps, mps_criterion, mps_results
! x and start are real(real64) rank-one arrays.
! Callbacks are subroutines supplied by the caller (see example/mps_example.f90).
fit = mps_fit(x,start,cdf=my_cdf,jacobian=my_cdf_jacobian)
fit = fit_mps(x,start,logtails=my_tails,logtails_jacobian=my_tail_jacobian)
call mps_criterion(start,x,objective,gradient,status,logtails=my_tails)
objective = logmps(start,x,logtails=my_tails)
```

The `mps_fit` and `fit_mps` names are aliases, with the following signature:

```
mps_fit(x,start[,cdf,logtails,jacobian,logtails_jacobian,ties,maxiter,tol,parameter_scale])
```

Require exactly one of `cdf` and `logtails`, and use the associated
optional derivative interface only. All real arrays use `real(real64)`.
Callback inputs are `beta(:)` and sorted distinct observations `x(:)`;
outputs must be filled by the caller, in the same order:

| Callback interface | Output(s) |
| --- | --- |
| `dist_cdf_callback` | `cdf(:)` |
| `dist_cdf_jacobian_callback` | `jacobian(:,:)`, derivative of CDF |
| `mps_logtails_callback` | `lcdf(:), lsf(:)`, logarithms of CDF and survival |
| `mps_logtails_jacobian_callback` | `jcdf(:,:), jsf(:,:)`, derivatives of the log tails |

The derivative matrices have shape `(size(x),size(beta))`. Invalid
parameters should produce invalid callback outputs (e.g. IEEE quiet NaN)
rather than terminating the program. Log tails must be nonpositive,
monotone and complementary (to numerical tolerance); negative infinity
is allowed in an unused tail, but every required spacing must be positive
and its logarithm finite. Implement numerically stable distribution-specific
log tails if the ordinary CDF saturates. No built-in distribution is required.
The supplied example uses a logistic distribution in location/log-scale
coordinates. The upstream statsmodels interface takes a SciPy distribution
object; the Fortran interface uses callbacks instead.

## Objective, tails and ties

Sort the sample of n observations once, define `F_0=0`, `F_(n+1)=1` and
`D_i=F_i-F_(i-1)`. The objective (as in statsmodels) is

    Q(beta) = -sum_i log(D_i)/(n+1).

Maximizing the product of spacings is equivalent to minimizing Q. Both
endpoint spacings are retained. A zero or negative spacing is invalid;
there is no arbitrary positive floor or penalty that silently changes the
objective. The ordinary CDF path subtracts adjacent CDF values directly.
The log-tail path evaluates each internal difference via the numerically
smaller tail and uses `log(exp(a)-exp(b)) = a + log(1-exp(b-a))`, with a
Taylor expansion near zero for the final difference. Analytic derivatives
use the derivative of the same log difference. Log tails avoid underflow
of small probabilities and cancellation at the upper endpoint, but cannot
recover two distinct probabilities if the supplied log-tail values coincide.

The default `ties='error'` rejects exact duplicate observations. Set
`ties='grouped'` to collapse duplicates into ordered unique observations
with multiplicities `w_i`. Assign the upper endpoint a multiplicity of one,
and use the generalized product-spacing criterion

    Q(beta) = -sum_i w_i log(D_i/w_i)/(n+1).

This follows the grouped-spacing convention used by SciPy's continuous
product-spacing estimator, with both endpoint spacings required here.
It is not the density-substitution method, a rounding likelihood, or
an exact likelihood for interval-censored data. Only exact equality is
used for grouping; distinct observations must still have distinct fitted
probabilities. There must be more distinct observations than parameters
for fitting. In grouped mode the ordinary inference flags are false if
there are any actual ties; estimates and the criterion are still returned.

`logmps(beta,x[,cdf,logtails,ties])` returns the mean objective and sorts
its input. On invalid input it returns `huge(1.0_real64)`. `mps_criterion`
returns the mean objective and its gradient, with status 0 on success,
1 on invalid interface/sample, and 2 on failed spacings/derivatives. The
caller allocates the gradient with `size(beta)` elements.

## Optimization and inference

The estimator uses local unconstrained inverse-BFGS with a backtracking
Armijo line search, positive-curvature checks and direction resets. Near
an optimum, a roundoff allowance is accepted only when the gradient norm
also decreases. With no analytic derivative callback it uses a fourth-order
centered finite difference, shrinking the perturbation if necessary to
keep the stencil valid. `maxiter=500` and `tol=1e-8` are defaults;
convergence is assessed with the maximum absolute scaled gradient.
`parameter_scale` is a positive finite array of length `size(start)`,
defaulting to `max(1,abs(start))`. Use log transforms for positive scale and
shape parameters. This is not a constrained or global optimizer: a feasible
start and locally identifiable parameters are necessary. It may fail on
irregular support-dependent or poorly scaled models. No automatic
starting-value selection is provided. The callback must be deterministic.

The `mps_results` object contains `status` (0 converged, 1 invalid input,
2 invalid start, 3 iteration/line-search failure), `message`, `converged`,
`iterations`, `nobs`, `n_unique`, `k_params`, `has_ties`, `params`, `gradient`,
`objective`, `x_unique`, `log_spacings`, `multiplicity`, `moran_stat`,
`hessian`, `cov_params`, `bse`, `covariance_valid`, `gof_stat`, `gof_pvalue`
and `gof_valid`. After unsuccessful optimization the last valid iterate
is returned if available. `moran_stat=(n+1)*objective`; with grouped ties
this is the generalized objective sum, not ordinary Moran's statistic.
`log_spacings` contains unweighted log spacings with both endpoints;
`multiplicity` is aligned with them, including the final count of one.

For a converged untied fit, compute the symmetric finite-difference
Hessian of the **sum**, not mean, negative log spacings, using the
objective gradient. If it is numerically positive definite, its inverse
is the asymptotic parameter covariance and the square roots of its diagonal
are standard errors. These are in the supplied parameter coordinates.
The covariance validity flag indicates numerical availability, not that
regularity conditions have been verified. Inference assumes a regular
identifiable model with independent continuous observations. Neither
nonregular support estimation nor small-sample coverage is guaranteed.
Use the delta method for transformations to natural parameter coordinates.

For the approximate fitted-parameter Moran test, use the exact moments
under the fully specified continuous-distribution null, with `m=n+1`:

    mu = m * (psi(m)-psi(1)) = m * H_(m-1)
    var = m*pi^2/6 - m^2*trigamma(m)
    T = n + (M + k/2 - mu)/sqrt(var/(2*n))

Here `M=m*Q`, `k=size(start)`, and `T` is compared with a chi-square
reference distribution with n degrees of freedom, following the
Cheng–Stephens approximation with fitted-parameter correction. For
negative T return p=1 (up to numerical approximation); above n=100000
use a Wilson–Hilferty normal approximation to the chi-square tail.
This is approximate even for regular models, not an exact finite-sample
test, nor a valid default test for grouped ties or arbitrary nonregular
models. See R. C. H. Cheng and M. A. Stephens, *Biometrika* 76 (1989),
385–392, https://doi.org/10.1093/biomet/76.2.385.

## Verification

- `tools/generate_mps_reference.py` creates 72 independently optimized
  SciPy reference fits (normal, logistic, exponential, Weibull; 24 tied and
  48 untied samples). It uses stable log differences, fourth-order numerical
  gradients, independent Hessians and SciPy chi-square probabilities. It also
  verifies 48 objective values against upstream statsmodels 0.14.6.
- `test/fixtures/mps_reference.dat` stores the fixtures and three extreme-tail
  objective/gradient references.
- `test/test_mps.f90` exercises four combinations of CDF/log-tail and
  analytic/numerical gradient: 288 fits, 4163 scalar comparisons, maximum
  scaled error 2.43431e-7, including covariance and goodness-of-fit.
  Tests cover order invariance, duplicate rejection, grouped counts,
  normalization of spacings, extreme tails, invalid input and iteration
  limits. Scaled error = abs(actual-reference)/(1+abs(reference)).
- `example/mps_example.f90` demonstrates an analytic log-tail callback.
- `tools/verify_mps_gfortran.py --all --regressions --jobs 4` compiles
  the library and example/test sources, and runs selected earlier tests.

GNU Fortran 14.2 verification with `-std=f2018 -Werror=implicit-interface`
and `-fcheck=all -O0` passed. Reused 200 unchanged library objects from the
v0.280.0 verification build after comparing the source bytes. The two new or
changed library units compiled, and all 587 test/example sources compiled.
Five earlier runtime suites passed: orthogonal-series density, quantile GMM,
kernel ridge, discretized MLE, and general GMM. This was not a full runtime
regression run. GNU ld emitted executable-stack warnings for callback code.
FPM was unavailable during this verification.

```sh
fpm test --target test_mps
fpm run --example mps_example
```

## Recommended next development

Implement binned continuous-distribution parameter estimation, based on
`fitbinned` and `fitbinnedgmm` from
`statsmodels.sandbox.distributions.estimators`, with multinomial maximum
likelihood, covariance-weighted GMM, stable CDF bin probabilities and
Pearson/deviance goodness-of-fit. This would introduce a distinct estimator
for grouped or histogram data and reuse the stable log-spacing machinery.
