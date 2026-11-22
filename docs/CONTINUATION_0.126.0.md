# Statsmodels-to-Fortran continuation — v0.126.0

Release date: 2026-11-17. Based on the full v0.125.0 dual-package archive. Both FPM packages retain all earlier algorithms. No external numerical library has been added to the portable package.

## New algorithm: regularized GEE using the SCAD penalty

`src/gee.f90` now exports:

- `gee_fit_regularized(y, x, groups, pen_wt, family, cov_struct, offset, scad_param, max_iter, ddof_scale, update_assoc, ctol, ztol, eps, scale)`: locally quadratic SCAD-penalized generalized estimating equations, following Python `statsmodels.genmod.generalized_estimating_equations.GEE.fit_regularized` (tested against statsmodels 0.14.6).
- `gee_scad_fit`: generic alias for `gee_fit_regularized`.
- `gee_regularized_results`, extending the existing `gee_results` type with `%penalty_weight`, `%scad_parameter`, `%history`, `%selected` and `%n_selected`. All inherited regression estimates, robust covariance, standard errors, p-values, `%scale`, `%dep_params`, `%predict()`, and diagnostic fields remain available.

All three canonical response/link combinations already provided by the GEE module are supported: **Gaussian/identity**, **Bernoulli/logit**, and **Poisson/log**. Working dependence may be **independence** or **exchangeable**. The `groups(:)` argument accepts arbitrary integer cluster labels in any observation order. `x(n,p)` must include a constant column if an intercept is desired. `offset(n)` is optional.

The estimation procedure uses the SCAD penalty derivative, divided by `eps + abs(beta)` for the local quadratic approximation. At each iteration it solves a penalized GEE system in which the regularization term is multiplied by the number of clusters. The exchangeable association parameter is reestimated at the specified iteration interval using Pearson residual moments. The final covariance uses a cluster-sandwich calculation based on the penalized sensitivity matrix. Convergence follows the statsmodels convention of requiring at least 21 accepted updates before checking the L2 update norm. Coefficients smaller than `ztol` are then set to zero.

Defaults follow the Python API: `scad_param=3.7`, `max_iter=100`, `ddof_scale=p`, `update_assoc=5`, `ctol=1e-5`, `ztol=1e-3`, and `eps=1e-6`. `pen_wt` must be nonnegative and the SCAD shape must exceed one. An optional strictly positive scalar `scale` overrides the family-dependent dispersion estimate; the Python string-scale argument is not implemented. SCAD penalizes **all** regression coefficients, including a constant column, as in Python statsmodels. Consider normalizing non-constant regressors before using a common penalty weight.

The fit result reports `status=0` for convergence, `status=1` for invalid inputs, `status=2` when the iteration limit is reached, and `status=3` for numerical failures. A nonconverged fit can still return coefficients and covariance; inspect `%converged` and `%message` before interpreting them.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : gee_fit_regularized, gee_regularized_results

type(gee_regularized_results) :: fit
fit = gee_fit_regularized(y, x, groups, 0.08_dp, &
    family='gaussian', cov_struct='exchangeable', &
    max_iter=200, ctol=1.0e-6_dp)
if (fit%status /= 0) error stop 'SCAD GEE did not converge'
print *, fit%params, fit%bse, fit%selected
```

See `example/gee_regularized_example.f90` for a complete, runnable program.

### Intentional and numerical differences from Python

- The Fortran implementation **supports `pen_wt=0`** and checks that it reproduces ordinary Gaussian independent GEE; statsmodels 0.14.6's SCAD calculation divides by zero in that special case.
- The exchangeable working correlation is clipped just within the positive-definite interval, preventing invalid correlation-matrix solves at extreme negative correlations. Reference fixtures avoid those boundary cases.
- The existing GEE mean solver caps the Bernoulli linear predictor and rejects very large positive Poisson linear predictors to prevent numerical overflow. Exact reference matching is only asserted for moderate predictors.
- The SCAD criterion is nonconvex and solutions can depend on starting values and numerical conditioning. This port starts all coefficients at zero, as the Python implementation does; it does not supply automatic tuning-weight selection or post-selection-valid p-values.
- The `cov_naive` component holds the inverse penalized sensitivity from the last update. The cluster-sandwich `%cov_robust` is the primary covariance reported by this algorithm.

## Numerical verification

`tools/make_gee_scad_reference.py` generates deterministic Python statsmodels 0.14.6 fixtures. Its committed `test/fixtures/gee_scad_statsmodels_reference.dat` contains **120 converged datasets (20 for each family/correlation combination)** with varying group sizes, 3–4 predictors, arbitrary cluster labels, a nonzero offset, and nontrivial coefficient shrinkage. The Fortran tester checks coefficients, robust standard errors, full robust covariance matrices, working correlation, dispersion, predicted values, selected-variable counts, and the exact number of accepted updates. It includes invalid-input checks, a one-step nonconvergence check, an all-zero selection case, fixed dispersion, and the zero-penalty equivalence check.

- **120/120 direct Python statsmodels cases passed** in each package variant.
- **2,562 scalar numerical reference comparisons** per variant passed; the maximum scaled discrepancy was **8.30505e-6** in an exchangeable working correlation, using `abs(actual - expected)/(1 + abs(expected))`.
- The test's allowed tolerance is `5e-5` to accommodate coupled numerical convergence differences; most components agree much more closely.
- Both new SCAD tests and the pre-existing unregularized GEE test pass in each package using `-std=f2018 -O0 -fcheck=all -Werror=implicit-interface`.
- Reproduce with `bash tools/verify_gee_regularized_gfortran.sh` from either package root. Regenerate fixtures with `OPENBLAS_NUM_THREADS=1 python tools/make_gee_scad_reference.py test/fixtures/gee_scad_statsmodels_reference.dat --per 20`.

## Full build and regression verification

See `docs/BUILD_VERIFICATION_0.126.0.md` for both complete-library compilation reports and seven earlier regression suites per package. The portable variant links without external BLAS/LAPACK, while the original retains its existing LAPACK/BLAS dependency. **FPM itself was not installed**, so an actual Windows `fpm build` remains unverified. On Windows, try:

```bash
fpm build --flag "-Werror=implicit-interface"
```

## Recommended next algorithm family

Consider covariance-structure hypothesis tests from `statsmodels.stats.multivariate`, particularly `test_cov_oneway` (Box's M), `test_cov_spherical`, and `test_cov_diagonal`. This would introduce multivariate covariance testing rather than continuing infrastructure refinements to an existing estimator.
