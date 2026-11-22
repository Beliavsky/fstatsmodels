# Continuation v0.106.0 — Low-rank covariance and correlation factors

Date: 2026-11-16. Builds on the complete v0.105.0 statsmodels-to-Fortran
checkpoint in both FPM variants. New entry points extend the existing
`src/correlation_tools.f90` (not a replacement for its preceding
PSD repairs). All code is independent, MIT-licensed Fortran 2008 and uses no
BLAS/LAPACK, Python or runtime numerical-library dependencies.

## New algorithms

1. **`cov_nearest_factor_homog(cov, rank)`** computes the Frobenius-nearest
   factor covariance of the form `k*I + X*transpose(X)`, with `k >= 0` and
   `X` having at most `rank` columns. Unlike the current Python statsmodels
   0.14.6 implementation, it exploits a **closed-form dense symmetric
   eigenspectrum solution**, avoiding a stochastic partial SVD and nonconvex
   bounded scalar optimization. For sorted algebraic eigenvalues
   `lambda_1 >= ... >= lambda_n`, choose
   `k = max(0, sum(lambda_(rank+1:n))/(n-rank))` for `rank < n`, else `k=0`,
   and `X(:,j) = eigenvector(:,j)*sqrt(max(lambda_j-k,0))` for the leading
   `rank` eigenvectors. The resulting matrix is PSD even when `cov` is not.
   The formula matches NumPy dense eigendecomposition benchmarks and,
   on SPD examples, statsmodels' factor-covariance reconstruction.
2. **`corr_nearest_factor(corr, rank, ctol, lam_min, lam_max, maxiter)`** fits
   `I+X*transpose(X)-diag(X*transpose(X))` by minimizing its **squared
   Frobenius error** against the requested correlation matrix, subject to
   `norm2(X(i,:)) <= 1`. Implements dense **spectral projected gradient**
   (SPG) with projected stationarity, Barzilai--Borwein steps and a
   nonmonotone Armijo line search. The initialization uses the eigenspectrum
   of the off-diagonal target, with nonzero seeds for additional factor
   columns to avoid a zero-column stationary saddle. The optimization is
   **nonconvex**, and the final point need not be a global minimum.
   Defaults: `ctol=1e-6`, `lam_min=1e-30`, `lam_max=1e30`, `maxiter=1000`.
3. **`factored_psd_matrix`** returns `diag(:)`, `root(:,:)`, status and
   messages. Its type-bound procedures `to_matrix()`, `solve(rhs,status)`
   and `logdet(status)` reconstruct the matrix, compute Woodbury solves for
   multiple right-hand sides, and compute log determinants using a small
   Cholesky system (`rank` by `rank`). `solve` and `logdet` need a **strictly
   positive factor diagonal**; a singular solution (`k=0`), invalid
   dimensions or nonfinite arguments set `status=1` rather than abort.
   Callers must check that optional status. No square `n*n` matrix is needed
   by `solve` or `logdet`.

The covariance function returns `factored_psd_matrix` directly. The
correlation function returns `factor_correlation_results` containing
`%corr` (`factored_psd_matrix`), `%converged`, `%iterations`, `%objective`,
`%initial_objective`, `%projected_gradient`, `%status` and `%message`.
`%status=0` indicates success; `1` invalid input; `2` the iteration limit
or a failed line search, with a usable approximate factor still in `%corr`.

Both APIs are exported via `use statsmodels_correlation_tools` and via
`use statsmodels`. Dense square, symmetric, finite inputs are required;
`corr_nearest_factor` additionally requires a diagonal near 1. The
covariance function accepts symmetric *indefinite* inputs. Valid ranks are
`0 <= rank <= n` (zero gives a diagonal-only model).

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : corr_nearest_factor, cov_nearest_factor_homog, &
    factor_correlation_results, factored_psd_matrix
real(real64) :: corr(5,5), cov(5,5), rhs(5,1)
type(factor_correlation_results) :: rc
type(factored_psd_matrix) :: rv
integer :: status
! Set corr and cov to symmetric matrices; corr has unit diagonal.
rc = corr_nearest_factor(corr,rank=2)
if (rc%status == 0) print *, rc%corr%to_matrix()
rv = cov_nearest_factor_homog(cov,rank=2)
if (rv%status == 0) then
    print *, rv%to_matrix()
    rhs = 1.0_real64
    print *, rv%solve(rhs,status)
end if
```

A complete compilable main program is `example/correlation_factor.f90`.

## Validation

`tools/generate_correlation_factor_reference.py` creates deterministic
cross-language test data (NumPy eigenvalue calculations, with spot checks
against statsmodels 0.14.6's `cov_nearest_factor_homog` on SPD matrices;
selected correlation optimization objective benchmarks use Python statsmodels).
The fixture contains **160 covariance** cases (including SPD, indefinite,
negative shifts and rank 0/full rank) and **90 correlation** cases (exact
factor structure, noisy matrices and infeasible/indefinite targets). The
Fortran regression checks the exact covariance fit to a max scaled error of
approximately **2.65e-15**, correlation unit diagonals, row-norm bounds,
objective accuracy for exact factors and against Python or diagonal-only
baselines, Woodbury solves and Python NumPy reference log determinants.
Additional error handling, nonconvergence status, and an umbrella-API example
are checked. The existing correlation-tools regression cases run unchanged.

Run from either FPM root:

```sh
bash tools/verify_correlation_factor_gfortran.sh
bash tools/verify_dist_dependence_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

FPM was not present in the build environment; the complete source trees
were also compiled and linked manually with GNU Fortran and the strict
implicit-interface warning. This verifies compiler interfaces, not every
FPM toolchain configuration, particularly older Windows GNU Fortran versions.
The original package's pre-existing vendored NumPy module requires Fortran
2018; the portable variant compiles as Fortran 2008.

## Scope and limitations

- Both factorization algorithms currently use dense matrices and the existing
  Jacobi symmetric eigensolver; Python statsmodels can use sparse matrices.
  The initialization is deterministic rather than SciPy's randomized `svds`.
- `corr_nearest_factor` can settle at a **local optimum**. Check `%converged`,
  `%status` and `%objective`. Converged means projected stationarity, **not**
  a proof of globally nearest factor correlation.
- For a PSD but singular covariance, a factor diagonal may be exactly zero.
  Matrix reconstruction remains valid; `solve` and `logdet` signal failure.
  Regularization for invertibility is a separate modeling decision.
- Input matrices are required symmetric. This is stricter than Python's
  permissive square-array signature but avoids silently using half of an
  asymmetric input. The fitted rank can be *less than* `rank` when leading
  eigenvalues are clipped to zero.

## Attribution

- Python statsmodels 0.14.6 BSD-3-Clause, `statsmodels.stats.correlation_tools`,
  is the API/convention reference. Source was studied; the Fortran
  algorithms are independent implementations.
- R. Borsdorf, N. J. Higham & M. Raydan (2010), *Computing a nearest
  correlation matrix with factor structure*, SIAM Journal on Matrix Analysis
  and Applications 31(5), 2603–2622.
- Barzilai, J. & Borwein, J. M. (1988), *Two-point step size gradient methods*.

## Recommended next development

Implement additional covariance and precision-estimation algorithms from
`statsmodels.stats.regularized_covariance`, especially
`RegularizedInvCovariance`, rather than expanding bootstrap checkpointing
in already implemented models.
