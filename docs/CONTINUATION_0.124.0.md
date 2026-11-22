# Statsmodels-to-Fortran continuation — v0.124.0

Release date: 2026-11-17. Base: the complete v0.123.0 dual-package archive. Both FPM variants and all previously implemented algorithms are retained.

## New family: Quadratic Inference Functions

`src/qif.f90` implements Quadratic Inference Functions (`statsmodels.genmod.qif.QIF`, based on Qu, Lindsay and Li, 2000), adding a moment-based alternative to GEE for clustered and longitudinal responses. The implementation follows the objective, gradient, moment covariance normalization, and inference conventions in Python statsmodels **0.14.6**.

The module exports these interfaces, also accessible through `use statsmodels`:

- `qif_fit(y,x,groups,family='gaussian',cov_struct='independence',start_params=...,maxiter=100,tol=1.0e-6_dp,gtol=1.0e-4_dp,ddof_scale=...)`: fit a QIF model using a Gauss–Newton update of the quadratic inference function, with safeguarded backtracking for unstable trial steps. Families: `gaussian` (identity/constant variance), `binomial` (Bernoulli/logit), and `poisson` (log link). No intercept is added automatically.
- `qif_objective(y,x,groups,params,family=...,cov_struct=...)`: compute the quadratic inference statistic, analytic gradient, normalized covariance matrix of augmented cluster moments, mean moments, and their parameter derivatives at a **specified** coefficient vector. Returns `qif_objective_results`.
- `qif_results%predict(xnew)`: return fitted conditional means, with response transformation according to the fitted family.

Covariance basis keywords follow `QIFIndependence` (identity only), `QIFExchangeable` (identity and all-ones), and `QIFAutoregressive` (identity, adjacent off-diagonal ones, and endpoints diagonal). The latter requires **at least three observations in every cluster**. The supplied arbitrary integer group IDs need not be consecutive or contiguous within the observation arrays.

`qif_results` contains `%params`, `%cov_params`, `%bse`, `%zvalues`, `%pvalues`, `%fittedvalues`, `%qif`, `%aic`, `%bic`, `%scale`, `%gradient`, `%qif_history`, `%gradnorm_history`, `%nobs`, `%n_groups`, `%iterations`, `%converged`, `%status`, `%message`, `%family`, and `%cov_struct`. The `qif_objective_results` type contains `%qif`, `%gradient`, `%cmat`, `%mean_score`, `%score_deriv`, `%status` and `%message`.

For independent working covariance, the QIF statistic does not support QIF-based model selection. As in Python statsmodels, `aic` and `bic` are not meaningful in that case; the Fortran implementation returns quiet NaN values. For Gaussian outcomes, the residual scale is the usual squared-error sum divided by `n-ddof_scale` (default `ddof_scale=p`); the coefficient covariance corresponds to the QIF information matrix, consistently with statsmodels.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : qif_fit, qif_results
real(dp) :: y(n), x(n,3)
integer :: groups(n)
type(qif_results) :: fit
! Fill grouped observations; include a ones column in x if needed.
fit = qif_fit(y, x, groups, family='gaussian', cov_struct='exchangeable')
if (fit%status /= 0) error stop 'QIF failed'
print *, fit%params, fit%bse, fit%qif
```

A complete deterministic example is in `example/qif_example.f90`. It uses **unequal cluster sizes** to avoid a redundant exchangeable moment equation in a Gaussian model with an intercept.

## Cross-language numerical verification

`tools/make_qif_reference.py` independently creates committed reference fixtures with Python statsmodels 0.14.6. The portable and original packages both include `test/fixtures/qif_statsmodels_reference.dat` and `test/test_qif.f90`. These cover three mean families × three inverse-working-covariance bases and varying numbers of regressors, observations, and non-contiguous group labels. Two Gaussian/AR caveats are deliberately avoided by using a no-intercept design for that basis.

| Reference test | Portable | Original |
|---|---|---|
| Python statsmodels datasets | 63/63 passed | 63/63 passed |
| Numerical assertions per package | 15,182 | 15,182 |
| Largest scaled QIF objective, gradient, or moment discrepancy | 7.06201e-14 | 7.06201e-14 |
| Largest scaled fitted-coefficient, SE, covariance, QIF, or scale discrepancy | 2.36056e-09 | 2.36056e-09 |
| Additional invalid-input and singularity checks | Passed | Passed |

The objective tests cover the statistic, analytical gradient, moment means, moment covariance and moment derivatives; fitted-model tests cover coefficients, parameter covariance, standard errors, dispersion and predict consistency. The tests also check that singular moment matrices (including structural basis degeneracies) and invalid inputs receive nonzero status.

Run `bash tools/verify_qif_gfortran.sh` from either package root. This compiles the new module and its direct dependencies with GNU Fortran 14.2, Fortran 2018, runtime checks, and `-Werror=implicit-interface`, then runs the committed fixtures. Regenerate references if desired with `OPENBLAS_NUM_THREADS=1 python tools/make_qif_reference.py` (Python statsmodels 0.14.6 required for matching reference semantics).

## Clean full-library builds and regressions

The complete portable library compiles **95/95** Fortran source files and successfully links and runs `example/qif_example.f90` through `use statsmodels`. The original compiles **96/96** and links/executes the same example. The portable variant requires no BLAS/LAPACK; the original retains the existing `-llapack -lblas` link dependencies. Both builds use `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface` except the original pre-existing NumPy vendor module, which follows the earlier special `-w` compilation policy.

Selected previous regression checks (GLSAR, RecursiveLS, incremental RollingOLS/WLS, ARDL/UECM, Tukey HSD/Games–Howell and GEE/duration) pass in **both** variants, 12 prior-suite runs total. Combined with the new QIF check, 14 suite runs passed across the two variants.

An actual native Windows `fpm build` remains **unverified** because FPM is not installed in the working environment.

## Numerical and API limitations

- The covariance of the stacked cluster scores must have full numerical rank. The implementation uses a checked partial-pivot direct solver and returns a diagnostic on singular moments; it does not silently add ridge regularization or change the QIF objective. More independent clusters than moment dimensions (`p × number of covariance basis matrices`) are required.
- **Structural redundancy matters:** for *Gaussian identity-link regression with an intercept*, equal-sized groups and an exchangeable basis yield a duplicate intercept-related moment. With an AR basis, a constant intercept induces an exact linear relationship among the three covariance-basis scores. Those models can have singular moment covariance even with many clusters. The tests include these cases, which are rejected rather than returning misleading standard errors.
- This release supports Gaussian, Poisson, and Bernoulli canonical links, not arbitrary GLM families or custom link/variance functions. It has no implicit intercept, offset, observation-frequency weights, or missing-value removal. Inputs must be finite.
- Optimizer paths can differ from Python statsmodels: this implementation backtracks to avoid uphill or undefined trial steps, whereas statsmodels' reference QIF uses undamped Gauss–Newton steps. Fitted values agree closely in the tested well-conditioned cases; stopping paths need not match step-by-step. Nonconvergence is explicitly recorded; a successfully evaluated solution may have `status=0` and `converged=.false.`.
- The augmented covariance matrix is dense of size `(m*p) × (m*p)`, and evaluating the analytical derivatives requires repeated groupwise matrix operations. This is not optimized for very high-dimensional covariate sets.
- No plotting is performed.

## Recommended next distinct estimator family

Consider `statsmodels.genmod.generalized_estimating_equations.OrdinalGEE` and `NominalGEE`, expanding clustered-data estimators to ordinal and multinomial categorical outcomes. This would add a new statistical estimator family instead of only tuning QIF performance.
