# v0.11.0: Johansen cointegration testing and VECM estimation

The `statsmodels_vecm` module adds Johansen trace and maximum-eigenvalue
cointegration tests, sequential rank selection, reduced-rank vector error
correction models, Gaussian conditional likelihood, and multivariate forecasts.
Every public routine is also exported by the umbrella `use statsmodels` module.

## API and output shapes

| Python statsmodels 0.14.6 | Fortran | Output |
|---|---|---|
| `coint_johansen(endog, det_order, k_ar_diff)` | `coint_johansen(y,det_order,k_ar_diff)` | `type(johansen_results)` |
| `select_coint_rank(..., method='trace')` | `select_coint_rank(y,det_order,k_ar_diff,method='trace',signif=0.05_dp)` | `type(coint_rank_results)` |
| `VECM(endog,k_ar_diff=p,coint_rank=r,deterministic='co').fit()` | `vecm_fit(y,p,r,deterministic='co')` | `type(vecm_results)` |
| `VECMResults.predict(steps)` | `fit%forecast(steps)` | `(steps,k)` levels |
| `VECMResults.var_rep` | `fit%var_rep()` | `(k,k,p+1)` |
| `VECMResults.ma_rep(periods)` | `fit%irf(periods)` | `(k,k,periods+1)` |
| `VECMResults.irf(periods).orth_irfs` | `fit%irf(periods,orth=.true.)` | `(k,k,periods+1)` |
| `VECMResults.predict(steps,alpha=...)` intervals | `fit%forecast_interval(steps,alpha=...)` | `(steps,k,2)` |

`y` is always shaped `(time,variable)` in `real(real64)`. Indexing is
**one-based**, and the final dimension of the forecast interval is lower=1,
upper=2. The VECM forecast covariance function `fit%forecast_cov(steps)`
returns `(k,k,steps)`. Both covariance and confidence bounds treat parameters
as known; **parameter-estimation uncertainty is not included**.

## Johansen test

`coint_johansen` supports `det_order=-1` (none), `0` (constant), and `1`
(linear trend), with any nonnegative number of lagged differences for which
the nuisance regressions are full rank. It matches the precise detrending,
lag alignment, and sample conventions of statsmodels 0.14.6's legacy Johansen
routine, including its unusual level alignment with `k_ar_diff=0`.

`joh%eig` holds descending eigenvalues; `joh%evec(:,i)` their associated
canonical cointegrating vector, whose **overall sign is arbitrary**.
`joh%trace_stat(r+1)` tests rank at most `r`; `joh%max_eig_stat(r+1)` tests
rank `r` against `r+1`. Each critical-value array has shape `(k,3)` and
columns 90%, 95%, and 99%. These tables are from statsmodels 0.14.6
`tsa/coint_tables.py` (see attribution). Critical values are available only
for `k<=12`. For `k>12`, Johansen statistics can be computed but the critical
value arrays contain NaN and `select_coint_rank` rejects the request.

`select_coint_rank` supports `method='trace'` (default) or `'maxeig'`,
and `signif=0.10,0.05,0.01`. It steps through hypotheses from rank zero,
stopping at the first failure to reject. The statistical test assumes that
the individual variables are integrated of order one (I(1)); test results
can be misleading for other integration orders or unstable sample windows.
The published critical-value tables are finite-sample approximations, not
p-values.

## Vector error correction model

The VECM specification is

```
Delta y(t) = alpha [beta^T y(t-1) + c_inside]
           + sum_{j=1}^p Gamma_j Delta y(t-j) + c_outside + epsilon(t)
```

where `r=coint_rank` and `alpha` and `beta` have `(k,r)` shape.
`deterministic='n'` (default) has no intercept, `'co'` adds an unrestricted
intercept outside the cointegration relation, and `'ci'` adds a restricted
intercept inside it. Both `p=0` and `rank=0` models are supported, except
`deterministic='ci'` with rank zero, which is rejected because the restricted
constant is unidentified.

The reduced-rank MLE computes the leading generalized eigenvectors of residual
covariance matrices after partialling out lagged differences and outside
intercepts. `beta(1:r,1:r)` is normalized to identity when nonsingular.
`fit%constant(:)` contains outside intercepts, `fit%constant_coint(:)` the
restricted intercept coefficients, and `fit%gamma(:,:,j)` is the short-run
lag-`j` matrix with `(response,predictor)` orientation. `fit%sigma_u` is
`E^T E / nobs`, the *MLE* innovation covariance. `fit%llf` is the conditional
Gaussian likelihood on the last `nobs=n-p-1` observations. Inspect
`fit%status` (zero means success) and `fit%message` for failures.

`fit%var_rep()` produces the level VAR(p+1) polynomial representation. Its
matrix ordering matches `statsmodels_var` (response, predictor, lag).
`fit%irf(periods)` begins at impact horizon 0 (`(:,:,1)`) and can be
orthogonalized by the lower Cholesky factor of the fitted MLE covariance.
Forecast covariances on future levels add successive MA response matrices,
with zero parametric estimation uncertainty. Orthogonalized IRFs depend on
the ordering of the variables.

## Validation

The deterministic `tools/reference_vecm.py` script generates a three-variable
cointegrated dataset (240 observations), then calculates statsmodels 0.14.6
references. The Fortran test `test/test_vecm.f90` checks:

- Johansen: all nine combinations of `det_order=-1/0/1` and `k_ar_diff=0/1/2`,
  including eigenvalues, trace and max-eigenvalue statistics and critical
  values, plus selected trace-test ranks.
- Rank-one VECM: all nine combinations of deterministic `'n'`, `'co'`, `'ci'`
  and lagged differences `p=0/1/2`, including loadings, cointegrating vectors,
  constants, short-run coefficients, likelihood, MLE covariance and 5-step
  forecasts.
- Rank-two (multiple cointegrating vectors) and rank-zero models.
- VAR coefficient representation, unorthogonalized and Cholesky IRFs,
  fixed-parameter forecast covariance, and 95% forecast intervals.
- Invalid inputs and zero-horizon response shapes.

The reference comparisons use an absolute tolerance of `1e-7`, whereas
numerical differences are generally on the order of `1e-10` or smaller
for the above test data.

Run `fpm test` or `bash tools/verify_gfortran.sh`. The portable version
requires no external BLAS/LAPACK; the NumPy backend uses LAPACK/BLAS.
FPM builds were not executed in the authoring environment.

## Remaining limitations

- No restricted/unrestricted linear trends (`li`,`lo`), arbitrary exogenous
  regressors (`exog`, `exog_coint`), seasonal dummies, or missing data handling.
- No coefficient standard errors, likelihood-ratio restrictions, or formal
  t/Wald inference for VECM coefficients.
- No parameter-estimation uncertainty in forecast intervals.
- Dense small-matrix inverse and symmetric Jacobi eigenproblem: ill-conditioned
  or high-dimensional systems may fail; future improvements should use
  more robust QR/SVD solves and a generalized symmetric eigensolver.
- Eigenvectors may differ in sign from Python while describing the same space.
- The critical-value tables are defined only for up to 12 variables.

## License and attribution

This is a new Fortran implementation of conventional cointegration formulas.
The Johansen test's 90%, 95%, 99% critical-value tables in
`src/vecm.f90` reproduce numerical data from statsmodels 0.14.6
`statsmodels/tsa/coint_tables.py` (BSD-3-Clause), originally associated with
MacKinnon, Haug and Michelis (1996) and the Johansen literature. The retained
statsmodels BSD-3-Clause license is in
`licenses/statsmodels-BSD-3-Clause.txt` and provenance is recorded in
`THIRD_PARTY_NOTICES.md`.
