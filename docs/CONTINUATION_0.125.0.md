# Statsmodels-to-Fortran continuation — v0.125.0

Release date: 2026-11-17. Base: complete v0.124.0 dual-package archive. Both FPM variants and all previously implemented statistical families remain included.

## New family: categorical GEE for ordinal and nominal responses

`src/categorical_gee.f90` adds two new estimators following `statsmodels.genmod.generalized_estimating_equations.OrdinalGEE` and `NominalGEE` under their **default independent working covariance structures** in Python statsmodels 0.14.6. The methods account for correlated responses within clusters through Liang–Zeger sandwich covariance estimates. They have no new external BLAS/LAPACK requirement.

API, also exported through `use statsmodels`:

- `ordinal_gee_fit(y,x,groups,max_iter=120,tol=1.0e-9_dp,start_params=...)`: proportional-odds categorical GEE for ordered integer response labels. `x` has shape `(n,p)` **without an intercept column**; the implementation adds one threshold intercept per category boundary, followed by common slopes. The fitted probability for category `j` is the difference of adjacent logistic survivor functions. All cutpoints and coefficients are fit simultaneously using the correct threshold-indicator covariance and Fisher scoring.
- `nominal_gee_fit(y,x,groups,max_iter=120,tol=1.0e-9_dp,start_params=...)`: multinomial categorical GEE for integer response labels. The **largest category** is the reference category. Each other category receives a full block of `p` coefficients; `x` may contain an explicit constant column if category intercepts are wanted. The implementation follows the derivative convention of Python statsmodels 0.14.6, which is not the full multinomial-logit derivative (see caveat below).
- `ordinal_gee` and `nominal_gee`: aliases for the fit functions.
- `categorical_gee_results%predict_prob(xnew)`: predicted category-probability matrix, shape `(nnew,n_categories)`, in ascending category-label order.

Results contain `%params`, `%categories`, `%cov_robust`, `%cov_naive`, `%bse`, `%zvalues`, `%pvalues`, `%fitted_prob`, `%loglike` (the fitted category log-likelihood, not the QIF/GEE quasi-likelihood), `%nobs`, `%n_groups`, `%iterations`, `%converged`, `%status`, `%score_inf_norm`, `%model`, and `%message`.

### Important difference between nominal GEE and nominal maximum likelihood

**NominalGEE in Python statsmodels 0.14.6 uses a block-diagonal approximation to the derivatives of category probabilities.** This differs from the exact multinomial-logit derivative, which also contains cross-category terms. The Fortran routine deliberately reproduces the statsmodels `NominalIndependence` working covariance and `NominalGEE.mean_deriv` convention to match the requested translation. Consequently, `nominal_gee_fit` is **not** a substitute for conventional multinomial-logit maximum likelihood. Its coefficient estimates, standard errors, and covariance matrices match the specified statsmodels version; if exact multinomial MLE is desired, use a separate estimator. For ordinal GEE, the nested cut-indicator covariance is handled exactly; treating the binary thresholds as unrelated Bernoulli responses would not reproduce statsmodels standard errors.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : categorical_gee_results, ordinal_gee_fit, nominal_gee_fit
integer :: y(n), groups(n)
real(dp) :: x(n,p), xn(n,p+1)
type(categorical_gee_results) :: fit
! For ordinal GEE: fill x WITHOUT a constant column, y with ordered integer labels.
fit = ordinal_gee_fit(y,x,groups)
if (fit%status /= 0) error stop 'OrdinalGEE failed'
print *, fit%params, fit%bse
print *, fit%predict_prob(x(1:3,:))
! For nominal GEE: fill xn WITH a first constant column if desired.
fit = nominal_gee_fit(y,xn,groups)
if (fit%status /= 0) error stop 'NominalGEE failed'
print *, fit%params,fit%bse
```

The fully runnable example is `example/categorical_gee_example.f90`.

## Numerical verification

`tools/make_categorical_gee_reference.py` creates deterministic Python statsmodels 0.14.6 reference datasets. The committed fixture `test/fixtures/categorical_gee_statsmodels_reference.dat` contains **80 model fits (40 ordinal, 40 nominal)** with 3–4 categories, varying regressor dimensions, arbitrary spaced integer labels, shuffled non-consecutive cluster IDs, and synthetically correlated observations.

`test/test_categorical_gee.f90` checks fitted coefficients, robust standard errors, robust and model-based covariance matrices, category probabilities, predict-method agreement, category ordering, and the categorical log-likelihood computed from the reference probabilities. It also exercises invalid-input and singular-design diagnostics.

- **80/80 fitted reference datasets passed** in the portable and original variants.
- **49,013 scalar comparisons passed in each variant**, max scaled discrepancy **1.29563e-9** (`abs(a-b)/(1+abs(b))`).
- Strict standalone compilation: `-std=f2018 -O0 -fcheck=all -Werror=implicit-interface`.
- Re-run with `bash tools/verify_categorical_gee_gfortran.sh`; regenerate the fixture with `OPENBLAS_NUM_THREADS=1 python tools/make_categorical_gee_reference.py` from either package root.

## Library builds and regression checks

See `docs/BUILD_VERIFICATION_0.125.0.md` for clean full-library build status and prior regression suites. FPM itself is not installed in the verification environment, so a native Windows FPM build is not claimed.

## Limitations and recommended next work

- Only Python statsmodels' *default independence working covariance* is supported; **GlobalOddsRatio** for ordinal outcomes and alternative nominal dependence structures are not yet implemented. Cluster-robust sandwich inference accounts for empirical dependence across observations within each cluster even under independence working correlation.
- Outcomes and groups currently use integer labels; support for raw character labels and missing-value filtering is deferred. Input data must be finite and complete. No offset, frequency weights, or linear equality constraints are currently implemented.
- `max_iter` controls safeguarded Fisher scoring. Nonconvergence and singular information are returned as nonzero status; inputs with too few observations, collinear predictors, or invalid category probabilities are rejected. Extreme separation can require specialized penalization.
- The solver builds a dense coefficient information matrix. For large category counts or many regressors, its memory and cubic solve cost can become significant.
- No plotting is performed.

**Suggested next development:** Implement `statsmodels.stats.contingency_tables.Table2x2` remaining measures or extend categorical GEE with the global odds-ratio dependence structure and multinomial exact-derivative option. Prioritize another *new algorithm family*, such as `statsmodels.tsa.statespace.mlemodel` reusable likelihood utilities, if categorical extensions would mostly refine the current implementation.
