# Continuation 0.275.0 — general moment-condition GMM

Date: 2026-11-26. Base: complete v0.274.0 archive.

## Public API

New procedures and result type in `statsmodels_iv_gmm`, also re-exported
from `statsmodels`:

```fortran
fit = gmm_fit(data, start_params, n_moments, moment_func, &
              nstep=2, weight_method='HC0', centered=.false., &
              jacobian=moment_jacobian)
cue = gmm_cue_fit(data, fit%params, n_moments, moment_func, &
                  weight_method='HC0', centered=.false., jacobian=moment_jacobian)
call gmm_cue_criterion(data, params, n_moments, moment_func, q, grad, status, &
                       weight_method='HC0', centered=.false., jacobian=moment_jacobian)
```

`data` is a real(dp) matrix with one row per observation. The contents are
entirely under the user's control: no response, regressor or instrument
columns are required by the library. `start_params` is a real(dp) vector
of length `k`; `n_moments=l` must satisfy `l>=k>=1`, and `nobs>k`.
The callbacks have these interfaces:

```fortran
subroutine moment_func(beta,data,moments)
    real(dp), intent(in) :: beta(:)
    real(dp), intent(in) :: data(:,:)
    real(dp), intent(out) :: moments(:,:) ! nobs by l
end subroutine moment_func

subroutine moment_jacobian(beta,data,jacobian)
    real(dp), intent(in) :: beta(:)
    real(dp), intent(in) :: data(:,:)
    real(dp), intent(out) :: jacobian(:,:,:) ! nobs by l by k
end subroutine moment_jacobian
```

The output arrays are already allocated to the specified dimensions by
Fortran GMM. Callbacks must fill every element, with row i giving that
observation's moment conditions or their parameter derivatives. The optional
Jacobian is the actual derivative (not the negative derivative convention of
IV/GMM). If omitted, the library uses central differences of the observation
moments, with `h=epsilon(dp)**(1/3)*max(1,abs(beta(j)))`. The analytic callback
uses an n-by-l-by-k work array; numerical differentiation uses two n-by-l
work arrays. For invalid trial parameters return nonfinite moments or
Jacobian values, rather than aborting. For derivatives near domain boundaries
use a valid unconstrained parameterization (e.g. log variance). The numerical
method requires valid finite callback outputs on both sides of each parameter.

### Fit options

* `nstep`: 1 through 30 (default 2); for fixed-stage GMM. One-step uses the
  supplied `weight_matrix` (a symmetric positive-definite W, not its inverse),
  or the identity. Two-step recomputes W after the first fit. More than two
  stages permit iterated estimation with coefficient convergence stopping
  beginning at the third stage. CUE has no discrete stages (`nstep=0` in result).
* `weight_method`: 'HC0' (default), 'HC1', 'HAC', or 'cluster'. HC1 multiplies
  HC0 by n/(n-k). HAC uses Bartlett weights with `hac_lags` (default 0;
  between 0 and n-1), and assumes rows are in time order. Cluster requires
  `groups(:)` of n arbitrary signed integer labels and optional
  `cluster_correction` (default false). These options are shared with IV/GMM.
  IV-specific `iid` factorization is deliberately not supported for generic
  moments because no instrument/error factorization is assumed.
* `centered`: subtract each moment column mean before forming the covariance
  (default false, consistent with the existing Fortran IV/GMM). The mean used
  in the objective is always the original, uncentered mean.
* `max_iter`: positive maximum accepted optimizer iterations per stage
  (default 300). `tol`: positive scaled gradient tolerance (default 1e-8).
  CUE starts directly from supplied parameters; use a one-step or two-step
  estimate as the start if the initial moment covariance is ill-conditioned.

### Result

`type(gmm_results)` includes `params`, `bse`, `tvalues`, `pvalues`,
`cov_params`, `moments` (mean of observation moments), `moment_jacobian`
(mean Jacobian, l by k), `weight_matrix` (actual estimation W), `moment_cov`
(final S), `gradient` (gradient of Q without n multiplier), `grad_norm`
(maximum gradient scaled using initial inverse information), `objective`
(n*Q), `j_stat`, `j_pvalue`, `j_test_valid`, `df_j`, `nobs`, `k_params`,
`k_moments`, `nstep`, `iterations` (total accepted optimizer steps),
`converged`, `weights_converged` (parameter stabilization across discrete
weighting stages), `weight_method`, `method`, `centered`, `n_clusters`,
`cluster_corrected`, `continuously_updated`, `status`, and `message`.
A successful fit has status 0 and a converged final optimizer;
`weights_converged` is separately reported because a fixed number of weighting
stages need not converge to an iterated fixed point. Status 1 indicates invalid
input/options, status 2 invalid/nonfinite callback output or singular weight,
moment covariance or information, and status 3 failure to reach the optimizer
gradient tolerance, retaining the last valid iterate if final inference can be
formed. Inspect `status` before using result arrays. A valid Hansen J requires
convergence, overidentification and feasible efficient weighting (at least two
stages or CUE); check `j_test_valid` before interpreting `j_pvalue`.

## Algorithms

Let m_i(beta) be a vector of observation moments, g = mean_i(m_i), and
D = dg/dbeta. Define S as the long-run covariance estimate of the moments.

    Q(beta;W) = g' W g
    HC0: S = sum_i m_i m_i' / n
    HAC: S = HC0 + Bartlett-weighted lagged cross-products / n
    cluster: S = F * sum_c A_c A_c' / n, A_c = sum_{i in c} m_i
    F = 1 or G/(G-1)*(n-1)/(n-k) (CR1 correction)

Use centered observation moments in the S formulas when requested. For
fixed-stage GMM, W is fixed within a stage; for subsequent stages W = inv(S)
from the preceding estimate. BFGS with Armijo backtracking uses initial
inverse information inv(2 D' W D), the gradient 2 D' W g and safeguarded
inverse Hessian updates. Each candidate for CUE recomputes S, W=inv(S), and
uses the total derivative

    grad_j Q = 2 D(:,j)' v - v' (dS/dbeta_j) v, v = inv(S) g.

The second term is calculated with projected observation moments and their
projected derivatives, including column centering, Bartlett lag terms and
cluster sums; it does not require forming a separate l-by-l derivative
matrix for each parameter. The reusable score covariance calculation is
factored out of IV/GMM without changing the existing IV-specific iid case.

The general sandwich uses the *actual* final estimation weight W and final
moment covariance S, which are distinct for a finite number of weighting
stages. Let B = inv(D' W D) D' W. Then

    Cov(beta) = B S B' / n.

Standard errors are square roots of the diagonal; coefficient p-values use
normal tails. For feasible efficient weighting, J = n*g'W*g has the
asymptotic chi-square(l-k) reference under regularity and valid moment
conditions. CR1 and HC1 scaling change J numerically but not the asymptotic
reference. One-step permits singular S when information remains invertible;
multistep and CUE require nonsingular S. These are local unconstrained
optimizers, not global searches. Rank deficiency, weak identification,
invalid moments, and a small number of independent clusters may invalidate
inference. No continuously updated second-order small-sample covariance,
weak-identification robust test, or multiway cluster estimator is included.

## Upstream and reference comparisons

The general callback is the Fortran analogue of subclassing
`statsmodels.sandbox.regression.gmm.GMM` and defining `momcond(params)`.
Identity initial weighting is consistent with generic upstream GMM. The
Fortran API explicitly separates the number of weighting stages from optimizer
iterations. The generic estimator uses column centering (not the grand-mean
centering in statsmodels 0.14.6's sandbox), an actual-weight sandwich, and
cluster covariance based on the upstream `S_crosssection` convention. The
reference generator compares uncentered one- and two-step fits directly with
upstream `GMM`, checks upstream HAC and cluster covariance helpers, uses
independent SciPy nonlinear least squares for fixed stages, and solves the
CUE first-order condition with full covariance derivatives from complex-step
differentiation. CUE references check positive-definite local Hessians.

* `tools/generate_general_gmm_reference.py`: 129 independent reference fits
  for mean and log variance via two or four nonlinear distribution moment
  conditions; three data sets; just- and overidentification, identity or custom
  initial weight, all covariance methods and both centering choices.
* `test/fixtures/general_gmm_reference.dat`: full deterministic fixtures.
* `test/test_general_gmm.f90`: 258 fits (every reference with analytic and
  numerical Jacobians); coefficients, moment means, Jacobians, W, S,
  covariance, standard errors, coefficient p-values, J, CUE gradients at
  nonstationary starting values and final optimizer gradients. Also tests
  closed-form just identification, HC1 scaling, cluster label/order invariance,
  invalid dimensions/options, singular and nonfinite callbacks, and
  optimizer nonconvergence.
* `example/general_gmm_example.f90`: jointly fit mean and log variance using
  the first four Gaussian moments, comparing two-step GMM and CUE.
* `tools/verify_general_gmm_gfortran.py --all --regressions --jobs 4`:
  compile all library, test and example sources and run the new tests/example
  and five earlier runtime suites.

Verification: GNU Fortran 14.2, Fortran 2018 mode, `-Werror=implicit-interface`,
`-fcheck=all`, `-O0`. All 258 reference fits passed, with maximum scaled error
8.3546e-8, defined as abs(actual-expected)/(1+abs(expected)). All 197 library
units and 575 test/example sources compiled using a dependency-aware build
from the previously verified 0.274.0 tree. The IV/GMM, CUE, clustered IV/GMM,
GLM score and constrained GLM suites passed (including 21, 52 and 108 prior
IV/GMM fits respectively). FPM was not installed. GNU ld emitted the usual
executable-stack warning when linking examples/tests with internal procedure
callbacks; no compilation or runtime test failures resulted.

Use `fpm test --target test_general_gmm` and
`fpm run --example general_gmm_example` on an FPM installation.

## Next development

Implement distribution fitting by quantile matching from
`statsmodels.sandbox.regression.gmm.DistQuantilesGMM`. Use CDF differences at
empirical sample quantiles, the analytic covariance of empirical quantile
probability errors (min(p_i,p_j)-p_i*p_j), user-supplied distribution CDFs,
and optional identity/custom/optimal weights. This extends distribution
estimation to a distinct new GMM algorithm rather than adding infrastructure.
The upstream sandbox routine's moment array has only one row, so a dedicated
quantile-matching algorithm is needed rather than pretending the differences
are independent observation-level moments.
