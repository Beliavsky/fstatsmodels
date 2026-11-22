# Continuation v0.107.0 — Regularized inverse covariance by nodewise LASSO

Date: 2026-11-16. This full checkpoint builds on v0.106.0; the two bundled
FPM packages are self-contained and retain all earlier algorithms. The new
Fortran source is MIT-licensed and has no additional dependencies.

## New algorithm and API

`src/regularized_covariance.f90` provides:

- `regularized_inv_covariance_fit(exog, alpha, maxiter, tol)`;
- the shorter alias `regularized_inv_covariance` (same generic interface);
- `regularized_inverse_covariance_results`, which contains the resulting
  `approx_inv_cov(p,p)`, nodewise regression `nodewise_coeff(p,p)`,
  `nodewise_weight(p)`, `nodewise_rmse(p)`, `nodewise_penalty(p)`, and per-node
  `iterations(p)`, `converged(p)`, `max_kkt_residual`, `status`, `message`.

These are available directly with `use statsmodels_regularized_covariance`
and via the main `use statsmodels` umbrella. Each row of `exog(n,p)` is one
observation and each column is one predictor. **No intercept, centering,
scaling, or standardization is added**; Python's class also expects the
caller-supplied (possibly weighted) design matrix. `alpha` is an optional
nonnegative scalar, default 0. An alternative generic overload accepts a
nonnegative vector `alpha(p)`: `alpha(j)` penalizes predictor `j` in each
nodewise regression other than response column `j`.

The estimator follows `statsmodels.stats.regularized_covariance`:

For each response column `i`, fit coefficients `beta(:,i)` with `beta(i)=0`
minimizing

```text
(1/(2*n)) * sum_t (exog(t,i) - sum_(j!=i) exog(t,j)*beta(j))**2
    + sum_(j!=i) alpha(j)*abs(beta(j))
```

For scalar `alpha`, the last term is `alpha*sum(abs(beta))`. Set

```text
scale2(i) = RSS(i)/n + sum_j alpha(j)*abs(beta(j))
nodewise_weight(i) = sqrt(scale2(i))
approx_inv_cov(i,i) = 1/scale2(i)
approx_inv_cov(i,j) = -beta(j)/scale2(i), j != i
```

The **rowwise approximate precision matrix need not be symmetric or PSD**
for nonzero penalties; the code intentionally does not symmetrize it, matching
Python's estimator. With `alpha=0` and a full-column-rank design, it equals
`inverse(transpose(exog) * exog / n)` up to rounding. This is an inverse
*second-moment matrix*, not the inverse of an automatically centered,
unbiased covariance estimate.

For `alpha=0`, the implementation uses a Cholesky solve for each omitted
column. For positive penalties, it uses cyclic coordinate descent operating
on a Gram matrix, with nonzero/KKT subgradient convergence checks. Defaults
are `maxiter=5000` sweeps per node and `tol=1e-10` relative to Gram scale.
Nonfinite data, invalid penalties, invalid dimensions and invalid tuning
parameters are rejected. Near-zero residual scales, exact collinearities
in unpenalized regression and zero design columns report singular status,
preventing meaningless infinite precision entries.

Status values: `0` success; `1` invalid input; `2` not converged within
iteration limit (partial approximation and diagnostics may be returned);
`3` singular/degenerate design or inverse covariance. Check `%status` **before
using** `%approx_inv_cov`. The matrix is not guaranteed symmetric; use the
separate covariance-repair algorithms if a PSD estimate is required.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : regularized_inv_covariance_fit, regularized_inverse_covariance_results
real(real64) :: x(100,5)
type(regularized_inverse_covariance_results) :: fit
! Fill x with weighted/centered observations, if those transformations are desired.
fit = regularized_inv_covariance_fit(x, alpha=0.05_real64)
if (fit%status == 0) then
    print *, fit%approx_inv_cov
else
    print *, trim(fit%message)
end if
```

Complete executable example: `example/regularized_covariance.f90`.

## Numerical tests and Python reference caveat

`tools/generate_regularized_covariance_reference.py` creates a deterministic
188-case fixture using Python statsmodels 0.14.6 and NumPy (not required at
Fortran build or runtime). The independent Fortran test
`test/test_regularized_covariance.f90` compares approximate precision,
regression coefficients, nodewise weights and mathematical identities:

- **147 scalar-penalty cases** reproduce Python statsmodels directly;
- **13 scalar-penalty cases** use a separate converged NumPy nodewise LASSO
  oracle instead of the published Python result. On these 13 cases the
  statsmodels 0.14.6 50-sweep/active-set solver has appreciable KKT error,
  so exact numerical equality to the Python answer would *not* reproduce
  the stated optimization objective;
- **28 vector-penalty cases** (including p=1 and p>n) use that independent
  coordinate-descent oracle. Python statsmodels 0.14.6 exposes a vector-
  penalty interface in its nodewise helpers, but its complete
  `RegularizedInvCovariance.fit` errors on a vector `alpha`: the Fortran
  vector overload is therefore an explicit corrected extension, not a
  direct Python regression parity guarantee.

The maximum observed scaled difference in these reference comparisons was
approximately `1.27e-10` with GNU Fortran 14. Further tests cover a
collinear design with and without regularization, data with a zero column,
NaN inputs, vector-penalty shape mismatch, negative penalties and forced
nonconvergence.

Run from either package's root:

```sh
bash tools/verify_regularized_covariance_gfortran.sh
bash tools/verify_correlation_factor_gfortran.sh
bash tools/verify_dist_dependence_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The first three scripts use GNU Fortran directly and do not require FPM.
`tools/generate_regularized_covariance_reference.py` requires Python
NumPy and statsmodels only to regenerate test fixtures, **not** to compile
or use the Fortran library. The full portable package does not link any
external BLAS/LAPACK libraries. The original package retains the existing
vendored NumPy dependency, which requires LAPACK/BLAS on this GNU system.

## Attribution and scope

The estimator and public-facing conventions are based on Python statsmodels
0.14.6 (BSD-3-Clause), `statsmodels.stats.regularized_covariance`; the
Fortran solver is independently implemented. The module uses an ordinary
LASSO nodewise regression, not the graphical lasso constrained maximum-
likelihood precision estimator. Precision symmetry, PSD guarantees,
statistical standard errors, model selection, and large-scale sparse-matrix
implementations are not added in this version.

## Recommended next development

Add new algorithms from `statsmodels.regression.dimred`:
Sliced Inverse Regression (SIR), Principal Hessian Directions (PHD), and
Sliced Average Variance Estimation (SAVE). This would introduce a new
supervised dimension-reduction family rather than repeatedly extending
existing estimation infrastructure.
