# Continuation 0.359.0: multicollinearity diagnostics

## Scope

This release translates the numerical algorithms in the newer upstream
`statsmodels.stats.multicollinearity` module. It is not a supplementary extension.

Upstream sources (consulted 2026-11-30):

- https://www.statsmodels.org/dev/_modules/statsmodels/stats/multicollinearity.html
- https://www.statsmodels.org/dev/generated/statsmodels.stats.multicollinearity.vif.html
- https://www.statsmodels.org/dev/generated/statsmodels.stats.multicollinearity.vif_ridge.html
- https://www.statsmodels.org/devel/release/

See Belsley, Kuh and Welsch (1980), *Regression Diagnostics*, Wiley, and
Marquardt (1970), *Generalized inverses, ridge regression, biased linear
estimation, and nonlinear estimation*, Technometrics 12, 591–612.

## Public API

All three routines and the status constants are available from
`statsmodels_multicollinearity` and `statsmodels`.

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: vif, vif_ridge, collinear_index, multicol_success
real(dp), allocatable :: values(:), ridge(:,:)
integer, allocatable :: removed(:), retained(:)
integer :: status
! x contains observations in rows and predictors in columns.
values = vif(x, has_constant='skip', status=status)
ridge = vif_ridge(x, [0.0_dp, 0.01_dp, 0.1_dp], &
    has_constant='skip', status=status)
call collinear_index(x, removed, retained, status=status)
```

- `vif(data,is_moment,has_constant,status)` returns one real(real64) value per
  variable. Optional `is_moment=.true.` accepts a covariance or correlation
  matrix (or uncentered cross-product matrix, matching the upstream no-intercept
  interpretation). Otherwise predictors are centered and normalized internally.
  `has_constant='raise'` (default) rejects constant columns; `'skip'` returns
  NaN for these columns and computes the remaining values without them.
- `vif_ridge(data,pen_factors,is_moment,has_constant,status)` returns a matrix
  with one row per finite nonnegative penalty and one column per variable.
  Penalization is on the standardized scale. Zero penalty reproduces `vif`.
- `collinear_index(data,idx_collinear,idx_keep,tol,status)` is a subroutine with
  allocatable integer index-vector outputs, using Fortran 1-based indexing.
  It processes uncentered columns in their original order and returns indices
  of redundant and retained columns. The default relative residual tolerance is
  `max(nobs,k_vars)*epsilon(1.0_dp)`. Zero columns are always redundant; a
  constant column can be retained. Column order matters, so include an intended
  intercept as the first column.
- Optional integer `status`: `multicol_success=0`, `multicol_invalid=1`,
  `multicol_numerical=2` (failure of the numerical decomposition or scaling).
  Invalid VIF inputs produce NaN results; invalid column selection returns
  empty vectors. This replaces Python exceptions. A successful call can return
  NaN for skipped columns and infinity for collinear variables.

The existing `variance_inflation_factor(exog,index)` result type and behavior
are unchanged. Pandas labels and Python warning/exception interfaces are not
translated.

## Numerical algorithm

For a correlation matrix R, ordinary VIFs are diagonal elements of R^-1.
In a singular case, the retained spectral contributions give the pseudoinverse
of R. A variable with a meaningful component in the numerical null space has
infinite VIF; a variable not participating in the collinearity retains its
finite VIF. The eigenvalue cutoff and null-space spill test follow the
upstream definition.

Ridge VIFs are the diagonal of `(R+kI)^-1 R (R+kI)^-1`. After one cyclic Jacobi
eigendecomposition of R, every positive penalty is computed from squared
eigenvector entries and the spectral weights `lambda/(lambda+k)^2`. For zero
penalty use the ordinary VIF rule. The Fortran version treats all eigenvalues
classified as numerical zero as exactly zero for positive penalties (unlike
upstream clipping only negative eigenvalues); this avoids a spurious large
contribution at very small penalties in a rank-deficient design. Finite but
very large VIFs remain sensitive to rounding, and are best interpreted as
indicators of severe collinearity rather than precise estimates.

Scaled reference subtraction and normalization protect against extreme column
magnitudes. The observed Gram diagonal is used in the final correlation
normalization. Moment inputs are checked for symmetry and positive
semidefiniteness; zero marginal variance requires a zero corresponding row and
column. For column selection, two passes of Gram-Schmidt on individually scaled
columns preserve the original ordering and avoid overflow/underflow in norms.
The design is not demeaned for column selection. A basis of at most
`min(nobs,k_vars)` columns is retained.

The eigensolver uses cyclic sweeps, with O(p^3) work per sweep. Forming the
correlation matrix costs O(n*p^2); a ridge path with b penalties then costs
O(b*p^2) after the shared eigendecomposition. There is no external BLAS/LAPACK
requirement, and no change to the existing FPM dependencies.

## Verification

- GNU Fortran 14.2.0, NumPy 2.3.5, SciPy 1.17.0 and Python statsmodels 0.14.6.
- `tools/generate_multicollinearity_reference.py` generates references using
  independent NumPy inverse/solve/eigenvalue/least-squares calculations and the
  statsmodels Longley data. The generator uses extended-range NumPy longdouble
  to form reference correlations for extreme-scale examples; use an environment
  with extended-range longdouble (as on the verification Linux host) to
  regenerate those examples. All generated reference data are included.
- `python tools/verify_multicollinearity_gfortran.py` compiled all 251 library
  source units from scratch with `-O0 -fcheck=all,no-array-temps` and
  `-Werror=implicit-interface`, ran the new test, two previous test suites, and
  the public umbrella-module example.
- 124 VIF/ridge datasets and 69 column-selection datasets: 17,452 numerical
  and validation checks passed, both in the checked build and with the new
  module and test independently rebuilt at `-O3 -march=native`.
- Maximum scaled error over both builds 2.69e-7, in deliberately nearly singular
  examples; maximum in cases using the stricter tolerance 9.77e-13.
- 128-variable covariance inputs and 100,000-row design passed. Extreme scales,
  null-space classification, all-constant input, underdetermined designs,
  invalid moments and penalties, and penalties from zero to 1e150 tested.
- The two earlier runtime suites passed: 103 outlier/influence regression
  models and 365 correlation/covariance repair cases. The omitted older
  outlier-influence fixture was restored from the original attachment.
- The new upstream Python APIs are not available in installed statsmodels
  0.14.6; these are independent mathematical comparisons, not direct Python
  development-version API calls. FPM is unavailable. The full library was
  compiled in the checked build, not in the optimized build. The full
  historical runtime suite was not rerun. The integrated linker emitted the
  existing executable-stack warning for conditional.o; not changed here.

## Next priorities

General ARMA innovations estimation in the newer upstream API, followed by the
`cov_nearest` minimum-diagonal option. See `UPSTREAM_TRANSLATION_GAPS.md`.
Supplementary extensions remain deferred.
