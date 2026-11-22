# Statsmodels-to-Fortran continuation — v0.121.0

Release date: 2026-11-16 (America/New_York)  
Base: v0.120.0 complete dual-package ZIP. Both original and portable FPM packages and all prior algorithms remain present.

## New family: statsmodels.regression.recursive_ls.RecursiveLS

`src/recursive_ls.f90` implements **unconstrained** recursive least squares in pure Fortran. The algorithm is the static-state Kalman filter / expanding OLS recurrence, with zero process noise and observation variance normalized to one until the post-burn residual scale is estimated. It uses diffuse initialization through minimum-norm OLS for the first `k` observations and a full-rank square solve for the first `k` rows. From observation `k+1` onward, it updates the coefficients and inverse information matrix in `O(k**2)` operations per observation.

The module is publicly exported through `use statsmodels` in both packages:

- `recursive_ls_fit(y,x)` and its alias `recursive_ls(y,x)`; `y(n)` and `x(n,k)` are real64, with **no automatic intercept**.
- `recursive_ls_results`: `%params(k)`, `%cov_params(k,k)`, `%filtered(k,n)`, `%filtered_cov(k,k,n)`, `%resid_recursive(n)`, `%forecast_error(n)`, `%forecast_variance(n)`, `%cusum(n-k)`, `%cusum_squares(n-k)`, `%fittedvalues(n)`, `%resid(n)`, `%scale`, `%ssr`, `%llf`, and `%status/%message`.
- `%predict(xnew)` evaluates a new matrix of predictors using final recursive coefficients.
- `%cusum_bounds(alpha, points, ddof)` and `%cusum_squares_bounds(alpha, points)` return `recursive_ls_bounds_results` with allocatable `%lower`, `%upper`, `%points` arrays and `%status`. The optional `points` are observation counts between `k` and `n`, matching statsmodels' zero-based position convention. Without explicit points, the two endpoints are `k` and `n`.

Example:

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : recursive_ls_fit, recursive_ls_results
real(real64) :: y(100), x(100,3)
type(recursive_ls_results) :: fit
! Fill the response and predictors (include the intercept column if desired).
fit = recursive_ls_fit(y,x)
if (fit%status == 0) then
    print *, fit%params
    print *, fit%cusum
end if
```

`resid_recursive(1:k)` are zero, matching Python statsmodels' diffuse-filter residuals. Later recursive residuals are one-step innovations divided by the square root of conditional forecast variance (the innovation variance is concentrated out). The CUSUM denominator is the sample standard deviation of these residuals with `ddof=1`; CUSUMSQ uses their cumulative squared sum. CUSUM bands follow Brown–Durbin–Evans' constants as used by statsmodels, and CUSUMSQ bands follow the Edgerton–Wells approximation and its tabulated coefficients. The Gaussian log likelihood includes the diffuse normalization contribution `-k*log(2*pi)/2 - log(abs(det(X_1:k)))`.

## Verification

Using installed Python statsmodels **0.14.6**, `tools/make_recursive_ls_reference.py` generated **160 deterministic datasets** in `test/fixtures/recursive_ls_reference.dat`, with different sample lengths, regressor counts, intercepts, correlated regressors, changing residual variability, and parameter shifts. `test/test_recursive_ls.f90` checks **308,094 numerical values** per package: recursive coefficients and covariances, final estimates, recursive residuals, scale, SS, likelihood, forecast variance, CUSUM, CUSUMSQ, and every supported critical-band significance level.

- Both packages: 160/160 cases passed, 308,094 / 308,094 comparisons.
- Maximum scaled difference in the **159 well-conditioned datasets:** `6.1588e-10`.
- One deliberately near-singular initial design (`cond(X_1:k) ~= 1.4e4`) has maximum difference `1.7864e-6` against statsmodels 0.14.6. An independent expanding-QR calculation gave SSR `26.25795184591954`, agreeing closely with Fortran (`26.257951842651618`) rather than statsmodels (`26.257947788497358`). This known-conditioned case uses its own `5e-6` comparison tolerance; all other cases use `8e-8`.
- Input-validation tests cover initial rank deficiency, nonfinite data, insufficient observations and invalid CUSUM/CUSUMSQ significance inputs.
- Complete GNU Fortran **2018** source compilation with `-Werror=implicit-interface` and runtime checks: **92/92 portable**, **93/93 original**. Both complete libraries linked and executed `example/recursive_ls_example.f90` through `use statsmodels`.
- Previously implemented incremental RollingOLS/RollingWLS, ARDL/UECM, BDS and stability diagnostic test suites all pass in both variants (8 prior suite runs, 10 including the new suite).

Run from either FPM package root:

```bash
bash tools/verify_recursive_ls_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

The reference generator requires Python, NumPy and statsmodels; committed reference fixtures and the verification script require GNU Fortran only. The portable package uses no external BLAS/LAPACK, while the original retains its existing link requirements. **Native Windows FPM compilation was not exercised** because FPM is unavailable in this environment.

## Explicit limitations

- Currently **unconstrained** RecursiveLS only; Python statsmodels accepts optional linear equality constraints that have not been translated.
- The first `k` regressor rows must have full row rank, `n >= k+3`, all inputs must be finite, and recursive residual variance must be positive; failures return a nonzero status instead of aborting.
- The initialized covariance has the same pseudoinverse convention as statsmodels on the early underidentified observations; later coefficient covariance is multiplied by the estimated residual scale.
- The inverse-information Kalman form is less robust under extreme ill conditioning than a square-root QR or SVD filter. Users should inspect conditioning and diagnostics; only regular synthetic examples were tested beyond the near-singular reference case.
- No plotting functions are introduced, only numeric significance curves.

## Recommended next algorithm family

`statsmodels.stats.multicomp`, beginning with **Tukey HSD** simultaneous pairwise comparisons and **Games–Howell** unequal-variance comparisons (when available in the installed statsmodels version), including confidence intervals, adjusted p-values and group-size handling. This adds an inference family not yet implemented in the Fortran translation.
