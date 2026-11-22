# v0.79.0 — Instrumental variables and generalized method of moments

This release adds three substantial estimators following the equations of
`statsmodels.sandbox.regression.gmm` (checked with Python statsmodels **0.14.6**):

- **IV2SLS:** Two-stage least squares for endogenous linear regressors.
- **LinearIVGMM:** One-step, feasible two-step, and iterated linear GMM with
  closed-form coefficient updates.
- **IVGMM:** General nonlinear IV GMM, accepting a user-supplied Fortran
  prediction callback and using numerical moment derivatives and damped
  Gauss–Newton optimization.

All three live in the standalone, MIT-licensed, Fortran 2008
`src/iv_gmm.f90` and are re-exported from the umbrella `statsmodels`
module. **Both** the original and portable FPM source packages contain the
same implementation; no new dependency, BLAS, or LAPACK link requirement
is introduced by this module.

## Mathematical conventions

For observations `y(n)`, regressors `X(n,k)`, and instruments `Z(n,l)`,
`l >= k`, the sample moment vector is `g(beta) = Z'(y-X beta)/n`. The
`Z` matrix **must include every exogenous regressor**, including the constant;
neither `X` nor `Z` receives an implicit intercept. The estimator requires
sufficiently independent columns of `Z` and sufficiently strong joint
identification of `X` by `Z`.

- **2SLS** uses `W0 = (Z'Z/n)^(-1)` and
  `beta = (X'Z W0 Z'X)^(-1) X'Z W0 Z'y`. Its conventional covariance is
  `RSS/(n-k) * (X' P_Z X)^(-1)`, reproducing `IV2SLS`'s scale and
  standard errors. Optional HC0, HC1, and Bartlett HAC covariances use a
  GMM sandwich without degrees-of-freedom correction unless HC1 is selected.
- **Linear GMM** with fixed weighting matrix `W` uses
  `beta = (D' W D)^(-1) D' W (Z'y/n)` where `D=Z'X/n`. One step uses `W0`;
  two-step GMM computes the moment covariance `S` from the one-step
  residuals, then updates `W = S^(-1)`. Additional steps repeat this process.
- **Nonlinear IVGMM** uses `g(beta) = Z'(y-f(beta,X))/n` and minimizes
  `g(beta)'Wg(beta)` using a caller-provided `f(beta,X)` and a damped
  Gauss–Newton iteration. The moment-gradient matrix is computed with central
  differences. The supplied parameter start matters for nonlinear models.

The covariance is **always** the general robust GMM sandwich
`(D'WD)^(-1) D'WSWD (D'WD)^(-1) / n` in the GMM models, so one-step
inference does **not** incorrectly assume the initial weight is efficient.
Here `S` is the covariance of the observation-level moment conditions, and
`D` is the negative derivative of the sample moments with respect to the
parameters. For conventional 2SLS only, the usual residual degrees-of-freedom
correction is applied.

`weight_method` options:

| Option | Definition |
| --- | --- |
| `HC0` | `S=sum(m_t m_t')/n` (default), `m_t=z_t u_t` |
| `HC1` | HC0 multiplied by `n/(n-k)` |
| `HAC` | Bartlett / Newey–West long-run covariance with `hac_lags` |
| `iid` | Homoscedastic `S=mean(u^2) * (Z'Z/n)` |

Optional `centered=.true.` subtracts **each moment column's** sample mean
before computing `S`. Default is uncentered; this matches statsmodels when
called with `wargs={'centered': False}`. In statsmodels 0.14.6 its default
`cov` code subtracts one global mean from the full moment matrix, not each
column; our `centered=.true.` deliberately uses statistically standard
column-wise centering. Bartlett HAC uses `n` as denominator at all lags;
Python statsmodels' HAC estimator can make different small-sample adjustments.

All solvers use diagonally scaled Cholesky with full-rank checks; singular
or near-singular instruments, moments, or parameter information produce a
nonzero `status` and descriptive `message` rather than silently returning
invalid estimates.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : iv2sls_fit, linear_ivgmm_fit, &
    ivgmm_fit, iv_gmm_results
implicit none
integer, parameter :: dp=real64
real(dp) :: y(100), x(100,2), z(100,3)
type(iv_gmm_results) :: fit
! Populate y and X, including a column of ones, and all instruments in Z.
fit=iv2sls_fit(y,x,z)
fit=iv2sls_fit(y,x,z,cov_type='HAC',hac_lags=3)
fit=linear_ivgmm_fit(y,x,z,nstep=2,weight_method='HC0')
fit=linear_ivgmm_fit(y,x,z,nstep=3,weight_method='HAC',hac_lags=4)
```

Nonlinear IVGMM receives a **prediction callback** with `intent` on every
argument. The `x` matrix represents explanatory data for the user's model;
its column count need not equal the number of nonlinear parameters.

```fortran
! In the specification/declarations of your program:
! type(iv_gmm_results) :: fit
! real(dp) :: start(3)
! start = [0.7_dp, 0.5_dp, -0.4_dp]
! fit = ivgmm_fit(y,x,z,start,predictor,nstep=2, &
!       weight_method='HC0',max_iter=100,tol=1.0e-8_dp)
! The callback may be placed under CONTAINS:
subroutine predictor(beta,x,predicted)
    real(dp), intent(in) :: beta(:)      !! Coefficients, (3)
    real(dp), intent(in) :: x(:,:)       !! Covariates, (n,3)
    real(dp), intent(out) :: predicted(:) !! Nonlinear fitted values, (n)
    predicted=beta(1)+exp(beta(2)*x(:,2))+beta(3)*x(:,3)
end subroutine predictor
```

`iv_gmm_results` contains `params`, `bse`, `cov_params`, `tvalues`,
`pvalues` (two-sided **normal** approximation), `fittedvalues`, `resid`,
`moments`, `moment_cov`, `weight_matrix`, `objective`, `j_stat`, `j_pvalue`,
`df_j`, `df_resid`, `nstep`, `converged`, `status`, and `message`.
`predict(newX)` is available for linear fitted models; nonlinear models
require `predict_nonlinear(newX,predictor)` with the same callback.

`j_stat=n*g'Wg` is interpreted as a **Hansen J test only** for overidentified
GMM after at least two weighting stages. Check `j_test_valid` before using
`j_pvalue`; its degrees of freedom are `l-k`. For exactly identified models,
or one-step GMM without an asymptotically efficient weight, `j_test_valid`
is false and `j_pvalue` is set to 1 (sentinel, not a meaningful test).

## Validation and files

New files in **each** package:

- `src/iv_gmm.f90`
- `test/test_iv_gmm.f90`
- `test/data/iv_gmm_cases.txt` and `test/data/iv_gmm_*.txt`
- `tools/generate_iv_gmm_reference.py`
- `tools/verify_iv_gmm_gfortran.sh`
- `example/iv_gmm_example.f90`
- `docs/CONTINUATION_0.79.0.md`

Run the independent comparison in either package root:

```bash
bash tools/verify_iv_gmm_gfortran.sh
```

To regenerate the reference fixtures, install `numpy`, `scipy`, and
`statsmodels==0.14.6`, then run
`python tools/generate_iv_gmm_reference.py` in the package root. The Python
script exercises the **actual** statsmodels `IV2SLS`, `LinearIVGMM`, and
`IVGMM` estimators; reference covariances, HAC moments, and J p-values
are also computed from independent NumPy/SciPy equations. The suite covers
exactly/overidentified models, one-/two-/three-step GMM, nonlinear callbacks,
HAC/HC0/HC1/iid weights, centered moments, scaled instruments, and invalid
or rank-deficient input. Numerical tolerance for nonlinear optimizer
comparisons is `8e-5`; linear comparisons use `2e-8` relative.

## Limitations and next recommended algorithm

- Matrices must have full identifying rank; there is no pseudoinverse-based
  weak-identification inference or Anderson–Rubin test.
- No continuous-updating GMM, nonlinear parameter constraints, clustered
  covariance, automatic optimal HAC bandwidth, or bootstrap confidence sets.
- Nonlinear fitting uses local Gauss–Newton search; a different start may
  converge to a different local optimum.
- Asymptotic coefficient p-values use the standard normal distribution,
  not the finite-sample Student t distribution returned by parts of
  `statsmodels.IV2SLS`.
- `ivgmm_fit` needs a predictor callback, so it is not a generic arbitrary
  moment-condition interface; it handles the **IVGMM** moment form `Z*(y-f)`.
- The complete `fpm test` suite has not been verified on this platform.

**Recommended next new family:** structural vector autoregression
(`statsmodels.tsa.vector_ar.svar.SVAR`), with A/B matrix restrictions,
structural impulse responses, and forecast-error variance decomposition.
This would reuse existing VAR infrastructure while adding new econometric
identification algorithms rather than iterating on GMM optimizers.
