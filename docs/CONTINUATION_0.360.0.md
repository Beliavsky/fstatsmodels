# Continuation 0.360.0: general ARMA innovations estimation

## Scope

Upstream numerical translation, not a supplementary extension. Implements the
ARMA enhancement in statsmodels PR #11229 (merged 2026-11-26), described in the
0.15.1 / 0.16 development release notes:

- https://github.com/statsmodels/statsmodels/pull/11229/files
- https://www.statsmodels.org/devel/release/
- Brockwell, P. J., and Davis, R. A. (2016), *Introduction to Time Series and
  Forecasting*, Springer, section 5.1.3.

The estimator is a sample-autocovariance method for a stationary input series,
not a maximum-likelihood estimator. It can produce nonstationary or
noninvertible estimated parameters, as can the upstream method.

## Public API

```fortran
use statsmodels, only: innovations, innovations_estimation_results, &
    armax_gls_fit, armax_gls_results
type(innovations_estimation_results) :: fit
type(armax_gls_results) :: gls
fit = innovations(y, ar_order=2, ma_order=3, m=17)
if (fit%status == 0) then
    print *, fit%ar_coefficients(3), fit%coefficients(3), fit%sigma2(4)
end if
gls = armax_gls_fit(y, x, 1, 1, arma_estimator='innovations', m=17)
```

`innovations(endog, ma_order, demean, ar_order, m)` accepts two new optional
integer arguments, appended to preserve existing positional calls. The result
has one row per candidate MA order `j=0,...,ma_order`, all with the same AR
order. `ar(j+1,:)` and `ma(j+1,1:j)` contain increasing-lag coefficients;
`sigma2(j+1)` is the innovation variance. `ar_coefficients(j)` and
`coefficients(j)` are zero-based order accessors. `recursion_level` identifies
the highest recursion level. The estimator and MA alias are now also exported
through `statsmodels_tsa`.

For `ar_order>0`, the default is `min(max(17,p+q),nobs-1)`. An explicit `m`
requires `p+q <= m < nobs`. Pure MA with no explicit `m` retains the original
per-order recursion and variance estimates. Explicit `m` uses a common
recursion even for pure MA. The centered, biased sample autocovariance array
extends through the chosen recursion level; only the needed lags are computed.
Both paths center sample autocovariances regardless of `demean`, as upstream
`acovf` centers internally. The optional `demean` controls the reported mean.

## Numerical method

Use the existing innovations recursion to estimate long-MA coefficients
`psi(0)=1, psi(1),...,psi(p+q)` at recursion level `m`. For each candidate
MA order `j`, solve the `p`-by-`p` Toeplitz system with entries
`psi(j+r-i)`, where `r,i=1,...,p` and negative indices are zero. The right
side is `psi(j+r)`. Recover the MA coefficients by convolving the AR polynomial
`[1,-ar]` with `psi`. The common variance is the recursion's prediction
error variance at `m`. This follows the upstream moment estimator.

The Fortran implementation computes only the required autocovariances (direct
lag dot products, O(n*m) time), uses data scaling before the common-level
recursion, and solves the AR system by partial-pivoted elimination. It rejects
numerically singular recovery systems and nonrepresentable variances. The new
common-level recursion has a cap of 1024, since its dense recursion uses
quadratic storage and cubic arithmetic. Legacy MA calls retain their former
limits, with a fix to zero-pad trailing zero covariance lags instead of
indexing past the recursion output.

`armax_gls_fit(...,arma_estimator='innovations',m=...)` now permits AR and
ARMA error models in addition to MA errors. It uses the final candidate's
AR/MA coefficients and retains the existing stationary Toeplitz covariance
whitening; nonstationary estimates return failure in GLS. No additional
external Fortran dependencies are needed. This does not add a Python-style
method dispatcher to the separate conditional and exact ARIMA fit routines,
nor seasonal/nonconsecutive-lag innovations estimation. Existing GLS size
and AR/MA-order limits still apply.

## Verification

GNU Fortran 14.2.0: clean runtime-checked build of all 251 source units using
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
New estimator and GLS test: 173 reference series, 42 GLS reference series
(126 GLS iterations), 7,715 numerical/validation checks, maximum scaled
difference 4.780108e-11. Includes p up to 8, q up to 5, recursion level 100,
short series, explicit MA recursion, input scales 1e-140 through 1e140,
singular systems, invalid inputs, and 100,000 observations. Also verifies
both public umbrella modules.

Recompiled `innovations`, `innovations_estimator` and `armax_gls` at
`-O3 -march=native`, linked to the checked build of the remaining library:
all 7,715 checks pass, maximum scaled difference 2.870116e-10. Both
configurations pass the existing 320 pure-MA cases (31,025 comparisons) and
58 ARMAX GLS cases (6,661 comparisons). The integrated example passes in the
checked build. The entire historical runtime suite was not rerun; FPM was
unavailable. Existing unrelated executable-stack linker warnings remain.

Reference generator: `tools/generate_innovations_arma_reference.py` uses
NumPy/SciPy Toeplitz Cholesky, linear solves and independent regression
whitening, checking the long-MA coefficients and variances against the
installed statsmodels 0.14.6 `innovations_algo`. The newer full Python ARMA
estimator was not executed directly. Its formulas were verified against
PR #11229. Reproduce the clean tests with
`python tools/verify_innovations_arma_gfortran.py` (or `--optimized` for a
complete optimized rebuild). The two restored legacy fixtures are included.

## Next

Implement the upstream `cov_nearest` minimum-diagonal constraint, then revisit
the partially translated upstream algorithms in `UPSTREAM_TRANSLATION_GAPS.md`.
Supplementary extensions remain deferred.
