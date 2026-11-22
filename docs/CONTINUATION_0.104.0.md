# Continuation v0.104.0 — Positive-semidefinite correlation and covariance matrices

Date: 2026-11-16. Added a new Fortran 2008 module
`src/correlation_tools.f90` to both FPM variants, corresponding to
`statsmodels.stats.correlation_tools` in Python statsmodels 0.14.6. No new
BLAS, LAPACK, or third-party library dependencies.

## New algorithms

1. **`corr_clipped(corr, threshold)`** — perform a symmetric eigendecomposition
   `R = Q diag(lambda) Q^T`, replace eigenvalues below `threshold`, then divide
   each row and column by the square root of the resulting diagonal. Mirrors
   Python `corr_clipped`: already-valid correlation matrices are returned
   unchanged. This fast projection is not necessarily the *nearest* matrix in
   Frobenius norm.
2. **`corr_nearest(corr, threshold, n_fact)`** — iterative Higham-style
   nearest-correlation approximation, using the Dykstra correction employed in
   statsmodels: project `X - difference` onto the eigenvalue-floor cone, update
   the correction, then reset the diagonal to one. The default limit is
   `100 * size(corr,1)` iterations (customizable with integer `n_fact`). As in
   Python statsmodels, the algorithm frequently reaches its iteration limit
   at the PSD boundary despite returning an excellent approximation. In that
   situation this Fortran API returns `%status=2`, preserving the result and
   diagnostic eigenvalue rather than claiming convergence.
3. **`cov_nearest(cov, method, threshold, n_fact)`** — convert a covariance
   matrix to correlation via original standard deviations, call one of the
   two projections (`method='clipped'` or `'nearest'`), then restore original
   variances. Return both repaired covariance and intermediate correlation.
   The eigenvalue `threshold` is applied to the **correlation** matrix.
4. **`corr_thresholded(data, minabs)`** — compute sample correlation between
   *rows* of an `n_variables x n_observations` matrix, set entries with
   magnitude below `minabs` to zero, and return COO coordinates and values
   using **1-based Fortran indices**. Zero-variance rows become zeros, matching
   statsmodels behavior. For compatibility with statsmodels **0.14.6 source**,
   the default threshold is `1/n_observations`, not the `1/sqrt(n)` quantity
   stated in the Python docstring. Unlike Python's batching implementation,
   the Fortran implementation computes pairwise dot products directly without
   ever constructing an `n_variables x n_variables` temporary matrix.
5. **`cov_ridge_regularize(cov, eigenvalue_floor)`** — an extra Fortran routine
   not claimed to be a direct statsmodels API translation. Adds the minimum
   common diagonal shift `max(0, floor - lambda_min(cov))` to enforce a strictly
   positive eigenvalue floor. This changes original marginal variances, unlike
   `cov_nearest`. Appropriate for covariance inverses and stable Cholesky
   factorization; not necessarily closest in Frobenius norm.

A dependency-free Jacobi symmetric eigensolver diagonalizes matrices without
requiring system BLAS/LAPACK. Runtime is suitable for modest matrix sizes;
large dense matrices should use an optimized LAPACK eigensolver instead.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : corr_nearest, cov_nearest, corr_clipped, &
    cov_ridge_regularize, corr_thresholded, correlation_dense, &
    correlation_repair_results, thresholded_correlation_results
implicit none
integer, parameter :: dp = real64
real(dp) :: r(3,3)
type(correlation_repair_results) :: fit

r(1,:) = [1.0_dp, 0.95_dp, 0.8_dp]
r(2,:) = [0.95_dp, 1.0_dp, -0.5_dp]
r(3,:) = [0.8_dp, -0.5_dp, 1.0_dp]
fit = corr_nearest(r, threshold=1.0e-8_dp)
if (fit%status == 1) error stop 'Invalid input or eigensolver failure'
! Status 2 means iteration limit (warning); check fit%min_eigenvalue.
print *, fit%matrix
print *, fit%min_eigenvalue, fit%iterations
```

The `correlation_repair_results` type has the allocatable repaired `%matrix`,
optional `%correlation` and `%standard_deviation` for `cov_nearest`, plus
`%min_eigenvalue`, `%frobenius_change`, `%iterations`, `%ridge_added`, `%status`,
and `%message`. `status=0` means success; `status=1` means invalid input or a
numerical eigensolver failure; `status=2` means an iteration-limit warning.

`corr_thresholded` returns `thresholded_correlation_results` with `%row`,
`%col`, `%value`, `%nrows`, `%nnz`, `%status`, `%message`. Use
`correlation_dense(sparse)` only if a dense matrix is desired. No `max_elt`
batching control is needed for the sparse construction.

The input matrices must be finite, square, and symmetric to within tolerance;
correlation inputs must have unit diagonal and covariance repair needs strictly
positive diagonal entries. As with statsmodels, an eigenvalue floor of zero
may yield tiny negative eigenvalues within floating-point error. In this
package nonconvergence is explicitly reported rather than suppressed.

## Numerical verification

`tools/generate_correlation_tools_fixtures.py` creates **365** deterministic
reference cases (245 matrix repair/regularization and 120 thresholded sparse
correlation matrices) with seed `20261116`. Python statsmodels 0.14.6
computes `corr_clipped`, `corr_nearest`, `cov_nearest`, `corr_thresholded`.
Independent NumPy eigenvalue calculations validate `cov_ridge_regularize`.

The tests include valid and indefinite matrices of sizes 2 through 10, positive
and zero clipping thresholds, heterogeneous variances, large correlations,
PSD-boundary iteration-limit cases, observed-data matrices with constant rows,
multiple thresholds, covariance diagonal preservation, invalid inputs, and
sparse COO reconstruction.

The maximum scaled matrix-entry discrepancy for the deterministic reference
cases is approximately `3.9e-15`, using the criterion
`abs(observed-expected)/(1+abs(expected))`. Run:

```bash
bash tools/verify_correlation_tools_gfortran.sh
```

The script compiles with `gfortran -std=f2008 -O2 -fcheck=all -Wall -Wextra
-Werror=implicit-interface`, verifies all reference outputs, and compiles a
public API example through a lightweight umbrella. It additionally checks
that the actual full umbrella source exports the new procedures. This is
**not** a full clean compilation of every existing library module.

Regenerate the fixtures with Python statsmodels and NumPy:

```bash
python tools/generate_correlation_tools_fixtures.py
```

## Attribution

- Python statsmodels 0.14.6, `statsmodels.stats.correlation_tools`
  ([BSD-3-Clause license](https://github.com/statsmodels/statsmodels/blob/v0.14.6/LICENSE.txt))
  establishes the comparison conventions and supplies independent reference
  calculations. This Fortran implementation was independently written.
- Higham, N. J. (2002). *Computing the nearest correlation matrix — a problem
  from finance*. IMA Journal of Numerical Analysis 22, 329–343.
- Classical Jacobi rotations are implemented independently in Fortran 2008.

## Recommended next development

Implement `statsmodels.stats.correlation_tools.corr_nearest_factor` and
`cov_nearest_factor_homog`, introducing low-rank plus diagonal factor
approximations, with associated factorized covariance multiplication and
inversion. These would add distinct algorithms rather than refining the
existing PSD projection solvers.
