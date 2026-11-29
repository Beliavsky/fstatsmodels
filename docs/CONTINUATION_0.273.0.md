# Continuation 0.273.0 — continuously updated IV/GMM

Date: 2026-11-26. Base: complete v0.272.0 archive.

## Functionality

`statsmodels_iv_gmm` and the umbrella `statsmodels` module export:

* `linear_ivgmm_cue_fit(y,x,z,weight_method,hac_lags,centered,start_params,max_iter,tol)`.
* `ivgmm_cue_fit(y,x,z,start_params,predictor,weight_method,hac_lags,centered,max_iter,tol)`.
* `ivgmm_cue_criterion(y,x,z,params,objective,gradient,status,weight_method,hac_lags,centered,predictor)`.
  The last routine evaluates the **unmultiplied** objective and its total gradient at a supplied parameter vector.
  Omit the callback for a linear regression; otherwise pass a procedure conforming to the existing
  `iv_prediction_callback` interface. The caller allocates the gradient with length `size(params)`.

All fits return the existing `iv_gmm_results` type. The design includes all regressors, including
any desired intercept; the instrument matrix includes exogenous regressors and excluded instruments.
There must be at least as many linearly independent instruments as estimated coefficients, and
more observations than instruments. In nonlinear regression the number of prediction covariate
columns need not equal the number of parameters.

```fortran
use statsmodels, only: linear_ivgmm_cue_fit, iv_gmm_results
! ... declarations and data setup ...
type(iv_gmm_results) :: fit
fit = linear_ivgmm_cue_fit(y,x,z,weight_method='HAC',hac_lags=3,centered=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%j_stat, fit%j_pvalue, fit%j_test_valid
print *, fit%cue_grad_norm
```

The default is HC0, uncentered, with up to 300 optimization iterations and scaled gradient tolerance
`1e-8`. The linear fitter starts at the one-step IV estimate unless explicit starting parameters
are supplied. The nonlinear fitter starts at the supplied vector; a converged one- or two-step
`ivgmm_fit` is a useful source of starting values.

## Criterion and derivatives

For observation moments `m_i = z_i*(y_i-f_i(beta))`, let `g=mean(m_i)` and `S(beta)` be their
estimated covariance (or long-run covariance). The continuously updated criterion is

    Q(beta) = g(beta)' inv(S(beta)) g(beta).

The final `objective` and `j_stat` fields are `n*Q`. The criterion routine and `cue_gradient`
use `Q`, without the `n` factor. The optimizer recomputes `S` and its inverse at every candidate,
not merely between optimization stages. For `v=inv(S)*g` the total derivative is

    dQ/db_j = 2*(dg/db_j)'*v - v'*(dS/db_j)*v.

Projected observation moments compute the second term without forming a full instrument covariance
matrix derivative per coefficient. Linear prediction derivatives are analytic; nonlinear prediction
derivatives use central differences with step `epsilon(real64)**(1/3)*max(1,abs(beta_j))`.
The inverse-BFGS matrix starts at the inverse of twice the usual moment-gradient information.
Armijo backtracking, curvature checks and near-optimum roundoff safeguards are applied.
`cue_grad_norm` is the infinity norm of the gradient scaled by the square roots of the diagonal
of the initial inverse information. `continuously_updated` is true, and `nstep=0` indicates no
fixed-weight stages. `iterations` counts attempted optimization iterations. As usual, the fitted
result contains the final fitted values, residuals, moments, weight, moment covariance, covariance
of coefficients, normal tests and the overidentification statistic. Linear prediction uses
`predict`, nonlinear prediction requires `predict_nonlinear(xnew,predictor)`.

## Weighting and inference

* `HC0`: uncentered or column-centered moments divided by n.
* `HC1`: HC0 multiplied by n/(n-k); hence its objective differs by a constant factor and the
  minimizer is unchanged relative to HC0 for the same centering choice.
* `HAC`: Bartlett long-run covariance, with `hac_lags` between zero and n-1, respecting the
  supplied observation order. The derivative includes the lagged cross-products.
* `iid`: mean squared regression residual multiplied by the instrument Gram matrix divided by n.
  As in existing Fortran IV/GMM, `centered` has no effect on this method.

At convergence the standard efficient-GMM asymptotic covariance is
`inv(D' inv(S) D)/n`, where `D=-dg/dbeta`; the implementation reuses the existing sandwich
calculation with the final `W=inv(S)`. The Hansen J statistic is `n*Q` with `l-k` degrees of
freedom under the appropriate identification and moment-covariance assumptions. J inference is
not marked valid for a just-identified model or an unconverged optimizer. HC1 uses the same
finite-sample correction as the existing GMM functions. The IID option requires homoscedastic,
independent errors for its usual inference; HAC requires correctly ordered data and suitable lags.

## Compatibility and limitations

Statsmodels 0.14.6 `GMM.fit(maxiter='cue')` does not pass the requested weighting method and
arguments to `fitgmm_cu`, and its default centered covariance subtracts the overall scalar
moment mean rather than the column means. This implementation explicitly honors requested
weighting choices throughout CUE and follows the existing Fortran column-centering convention.
The uncentered HC0/HC1/HAC objectives match explicitly configured upstream `gmmobjective_cu`.
Existing IV2SLS, fixed-weight and iterated IV/GMM interfaces have not changed.

The CUE objective is generally nonconvex, even for linear regression; convergence certifies a
small first derivative, **not a global minimum**, and different starting points may lead to
different stationary points. Weak identification, near-singular moments and exact zero residuals
can make CUE ill-conditioned or undefined. Singular covariance and rank-deficient moment-gradient
information are rejected, not pseudoinverted. The fitter returns status 1 for invalid input,
2 for invalid initial or final numerical information, and 3 for an optimizer not meeting its
stopping tolerance (retaining fitted diagnostics if available). Nonlinear callback evaluations
must be finite in the relevant neighborhood and are the caller's responsibility; in particular,
callbacks should avoid overflow. No generic non-IV moment callbacks, observation weights,
clustered weighting, continuously updated regularization or weak-IV-robust inference are included.

## Tests and example

* `tools/generate_ivgmm_cue_reference.py`: independent NumPy/SciPy implementation with explicit
  covariance derivatives, complex-step derivative checks, BFGS and Nelder–Mead agreement;
  48 overidentified and four just-identified cases. There are 18 minimizations of explicitly
  configured upstream CUE objectives and four direct statsmodels `fit(maxiter='cue')` comparisons.
  Six homoscedastic linear CUE fits also match the independent LIML generalized-eigenvalue solution.
* `test/fixtures/ivgmm_cue_reference.dat`: reproducible fixture.
* `test/test_ivgmm_cue.f90`: 52 fits, off-optimum objective/gradient, covariance, prediction,
  moment and Hansen J checks; instrument transformation, invalid options, singular covariance,
  iteration-limit handling and 60,000-observation balanced design checks.
* `example/ivgmm_cue_example.f90`: compare two-step and CUE linear IV estimates.
* `tools/verify_ivgmm_cue_gfortran.py --all --regressions --jobs 4`: integrated build and tests.

Run `fpm test --target test_ivgmm_cue` or `fpm run --example ivgmm_cue_example`.

## Next development

Add clustered moment covariance and cluster-robust GMM weighting for instrumental-variable
regression, including both fixed-weight and continuously updated estimation. Alternatively, extend
CUE to user-defined general moment-condition callbacks beyond instrument-times-residual moments.
