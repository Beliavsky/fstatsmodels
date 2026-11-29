# Continuation 0.276.0 — distribution fitting by quantile GMM

Date: 2026-11-26. Base: complete v0.275.0 archive.

## Public API

New interfaces in `statsmodels_iv_gmm`, re-exported from `statsmodels`:

```fortran
use statsmodels, only : dist_quantiles_gmm_fit, dist_quantiles_gmm_results, &
    dist_cdf_callback, dist_cdf_jacobian_callback

type(dist_quantiles_gmm_results) :: fit
fit = dist_quantiles_gmm_fit(y, start_params, cdf_func, pquant, &
    weight_method='optimal', jacobian=cdf_jac)
```

`y` is an unsorted real(dp) sample of length n; `start_params` is a real(dp)
vector of length k. Require n>k>=1. Optional `pquant` is a strictly increasing
vector of l>=k finite probabilities in (0,1); defaults to the same eight
probabilities as upstream DistQuantilesGMM:

    [0.01, 0.05, 0.10, 0.40, 0.60, 0.90, 0.95, 0.99]

No regressors or instruments are required. The CDF and optional Jacobian have
interfaces:

```fortran
subroutine cdf_func(beta,x,cdf)
    real(dp), intent(in) :: beta(:)
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: cdf(:)
end subroutine cdf_func

subroutine cdf_jac(beta,x,jacobian)
    real(dp), intent(in) :: beta(:)
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: jacobian(:,:) ! l by k
end subroutine cdf_jac
```

`x` contains the fixed empirical quantiles in increasing probability order.
Fill every output element; CDF values must be finite, within [0,1], and
nondecreasing (up to rounding tolerance). The Jacobian is the actual
parameter derivative of the CDF at fixed x, not a derivative of the quantile
function. Omit `jacobian` for central finite differences, with step
`epsilon(dp)**(1/3)*max(1,abs(beta(j)))`. Both perturbations must have valid
CDFs. For invalid parameter trial values, return nonfinite CDF/derivative
values rather than aborting. Use unconstrained parameters such as log scale
and log shape where possible; the routine is a local unconstrained optimizer.

### Weighting and optimization

* `weight_method='optimal'` (default): inverse analytic quantile-probability
  covariance. `weight_method='identity'` reproduces the upstream unweighted
  CDF-matching objective. `weight_method='custom'` uses a supplied symmetric
  positive-definite `weight_matrix(:,:)` of shape (l,l); providing the matrix
  without a method also selects custom weighting. The matrix is W itself,
  not the inverse of W. Incompatible method/matrix combinations are errors.
* `max_iter`: maximum number of accepted optimizer steps (default 300).
  `tol`: positive finite scaled gradient tolerance (default 1e-9).
* The sample is sorted once with an O(n log n) merge sort. Quantiles use linear
  interpolation at zero-based positions `(n-1)*p`, matching NumPy's default
  linear quantile and SciPy `scoreatpercentile` (the upstream convention).
* Let x_i be the empirical quantile at probability p_i. The l-vector of
  moment differences is g_i(beta) = F_beta(x_i) - p_i. Under a correctly
  specified continuous distribution with positive densities at the population
  quantiles and iid observations, the asymptotic covariance of sqrt(n)*g
  is S_ij = min(p_i,p_j) - p_i*p_j. Compute it in the cancellation-resistant
  form min(p_i,p_j)*(1-max(p_i,p_j)). This accounts for correlation among
  empirical quantiles. It is not an observation-level moment covariance and
  cannot be estimated by treating the l CDF errors as independent rows.
* Minimize Q = g' W g using Gauss-Newton directions and Armijo backtracking,
  with D = dg/dbeta, gradient = 2 D' W g, direction = -(D' W D)^(-1) D' W g.
  Each accepted evaluation requires a nonsingular information matrix, using
  the existing diagonally scaled SPD Cholesky solver from IV/GMM. Invalid
  trial evaluations are rejected. The stopping measure is the maximum
  absolute gradient scaled by sqrt(diag((2 D0' W D0)^(-1))), where D0 is
  evaluated at the initial point. If the initial Jacobian is rank deficient,
  choose a better starting value or parameterization.
* W is constant: there are no iterative reweighting or CUE stages, since S
  depends on the chosen probabilities and not on fitted parameters.

### Inference and result

Let B = inv(D' W D) D' W. The general sandwich covariance under correct iid
continuous distribution specification is `Cov(beta) = B S B'/n` for all three
weight choices, reducing to inv(D' inv(S) D)/n for optimal weighting.

Result `type(dist_quantiles_gmm_results)` includes `params`, `bse`, `tvalues`
(normal z statistics), `pvalues` (two-sided normal reference), `cov_params`,
`pquant`, `xquant`, `fitted_cdf`, `moments`, `moment_jacobian`, `moment_cov`
(S, not S/n), `weight_matrix` (W), `gradient` (unscaled Q gradient),
`grad_norm`, `objective` (n*Q), `j_stat` (= objective), `j_pvalue`, `df_j`,
`j_test_valid`, `nobs`, `k_params`, `k_moments`, `iterations`, `converged`,
`sample_has_ties`, `weight_method`, `status`, and `message`.

The J test uses chi-square(l-k) for a converged overidentified optimal fit
without exact sample ties; otherwise `j_test_valid` is false and `j_pvalue`
is quiet NaN. Custom or identity weights do not automatically receive the
chi-square reference. The flag checks method and fit conditions, not the
underlying assumptions or adequacy of sample size. Exact sample ties are
flagged conservatively and the fit is retained; standard errors may also
be inappropriate for discrete or heavily rounded data. Very small samples,
extreme quantiles, flat CDFs, weak identification, discontinuous distributions,
dependent observations, and misspecified distributions can invalidate the
normal and chi-square approximations. There is no HAC/cluster weighting or
misspecification-robust inference in this estimator. Inference is for the
callback parameterization; use the delta method for transformed parameters.

Status 0: converged and covariance computed; 1: invalid inputs/options;
2: invalid/nonfinite callback, singular weight or rank deficient information,
or invalid covariance; 3: optimizer did not reach scaled gradient tolerance,
retaining the last valid iterate and local covariance when possible. Inspect
status before accessing the result arrays. A local minimum is not guaranteed
to be global.

## Upstream compatibility and numerical verification

The CDF-matching objective and default probability grid follow
`statsmodels.sandbox.regression.gmm.DistQuantilesGMM` in statsmodels 0.14.6.
The implementation is independently written. Upstream returns a single row
of CDF differences in `momcond` and has incomplete covariance handling. Its
0.14.6 constructor fails with `AttributeError: GMMResults ... wargs`. The
reference generator bypasses that constructor and initializes only the
attributes used by the upstream `momcond` and inherited `fitgmm`. It compares
quantiles and moment values directly, and three identity-weight Gaussian fits
against upstream `fitgmm`. Optimal weighting and inference are a deliberate
extension and are verified using independent SciPy/NumPy calculations, not
claimed to reproduce the upstream broken `fitonce` covariance.

* `tools/generate_dist_quantiles_gmm_reference.py`: 117 cases for Gaussian,
  logistic, Weibull, exponential and shifted lognormal distributions; one to
  three parameters; default, custom and just-identified grids; optimal,
  identity and custom SPD weights. SciPy least_squares with analytic Jacobians
  and first-order root refinement generates references, with NumPy sandwich
  covariance and SciPy chi-square/normal tails.
* `test/fixtures/dist_quantiles_gmm_reference.dat`: reproducible fixtures.
* `test/test_dist_quantiles_gmm.f90`: 234 reference fits (every case with
  analytic and numerical derivatives), checking quantiles, fitted parameters,
  CDFs, moment covariance, weight matrix, Jacobian, sandwich, standard errors,
  coefficient p-values, objective, gradient, and J statistic and p-value.
  Includes permutation invariance, weight scaling, exact ties, invalid options,
  singular/asymmetric weights, invalid callbacks, underidentification,
  nonconvergence, and an exactly identified closed-form exponential fit with
  two observations and one probability.
* `example/dist_quantiles_gmm_example.f90`: Gaussian CDF matching with
  optimal and identity weights, including delta-method SE of standard deviation.
* `tools/verify_dist_quantiles_gmm_gfortran.py --all --regressions --jobs 4`:
  compile the full library and all test/example source files; run the new
  tests/example and six earlier runtime suites.

Verification: GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface
-fcheck=all -O0` (verifier also enables free line length and backtrace).
All 234 new reference fits passed, maximum scaled discrepancy 9.1737e-9
(abs(actual-expected)/(1+abs(expected))). All 197 library units and 577 test
and example sources compiled. The IV/GMM, CUE, clustered IV/GMM, GLM score,
constrained GLM and general GMM runtime regression suites passed (21, 52, 108,
80, 64, and 258 cases/fits respectively). This is not a run of every existing
runtime test. FPM was not installed; GNU ld emitted the usual executable-stack
warnings for internal procedure callbacks, without runtime failures.

On an FPM installation:

```sh
fpm test --target test_dist_quantiles_gmm
fpm run --example dist_quantiles_gmm_example
```

## Recommended next development

Implement `statsmodels.sandbox.regression.penalized.TheilGLS`: generalized
least squares with stochastic linear restrictions, `q = R beta + v`, prior
restriction covariance, a tunable penalty, and both sampling and mixed-model
covariance conventions. Include effective degrees of freedom and criteria
for choosing the penalty where supported by upstream. This extends the
estimator family beyond ordinary GLS, fixed equality constraints, and
elastic-net regression.
