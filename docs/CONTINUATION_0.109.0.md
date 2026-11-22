# Continuation v0.109.0 — CovarianceReduction (CORE)

Date: 2026-11-16. This is a **complete** successor to v0.108.0. Both the
original and portable FPM packages retain earlier algorithms and now contain
`core.f90`, its public umbrella exports, a numerical test, a
committed 100-case statsmodels reference fixture, an example program, and
verification script. The new code is portable Fortran 2008, requires no
BLAS/LAPACK, and does not call Python.

## New algorithm: grouped covariance reduction

This release implements the `statsmodels.regression.dimred.CovarianceReduction`
(CORE) method of Cook and Forzani (2008). CORE finds a dimension-`d`
projection `P` of multivariate predictors such that covariance differences
between labeled groups are represented in the reduced space. It is a
*likelihood-based dimension reduction procedure*, not an ordinary regression
or a covariance-matrix shrinkage estimator.

For observations `X(n,p)` with numeric group labels `y(n)`, the model computes:

- `C_g`: within-group **sample** covariance, denominator `n_g - 1`;
- `C_m = (sum_g n_g C_g) / n`: group-size-weighted marginal covariance;
- `ell(P) = (n/2) logdet(P' C_m P) - sum_g (n_g/2) logdet(P' C_g P)`;
- `grad ell(P) = n C_m P (P' C_m P)^(-1) -
  sum_g n_g C_g P (P' C_g P)^(-1)`.

These reproduce statsmodels 0.14.6's covariance/weighting/score conventions.
The likelihood has an arbitrary additive constant and does not define a
full data-density likelihood. The orientation and individual entries of `P`
are not uniquely identified: its column *span* is the relevant estimate.

The objective is maximized over column-orthonormal `P (p,d)` using a
Grassmann tangent gradient, modified Gram-Schmidt QR retraction and Armijo
backtracking. This is an independent implementation of the optimization;
Python statsmodels uses an SVD/geodesic search. Thus converged projections
may differ by an orthogonal rotation or may reach distinct local optima.

## Public Fortran API

`use statsmodels` and `use statsmodels_core` both export:

- `core_fit(endog,exog,dim,start_params,maxiter,gtol)`;
- synonym `covariance_reduction_fit(...)`;
- `covariance_reduction_prepare(endog,exog)` returning a
  `covariance_reduction_model` with `%covm`, `%covs`, `%labels`,
  `%group_sizes`, `%ngroups`, `%nobs`, `%nvars`, `%status`, `%message`;
- model methods `%loglike(params,status)`, `%score(params,status)`,
  and `%fit(dim,start_params,maxiter,gtol)`;
- `covariance_reduction_results` with `%params(p,dim)`, `%llf`,
  `%grad_norm`, `%iterations`, `%converged`, `%group_sizes`, `%status`,
  `%message`.

Arguments `endog(n)` may be **default integer** or `real(real64)` categorical
labels; `exog(n,p)` and optional `start_params(p,dim)` must be
`real(real64)`. Optional `maxiter` defaults to 200, optional `gtol` to
`1e-4`; optional starting projection defaults to the first `dim`
coordinate vectors. Input labels must be finite. Large integers not exactly
representable by `real64` should be recoded to small consecutive group IDs.
`endog` and `exog` must contain only finite values.

The output has `status=0` if the fitted tangent-gradient norm is at most
`gtol`. Other statuses: `1` invalid inputs or group configuration; `2`
initial or iterated projected covariance not positive definite; `3` invalid
starting matrix; `4` maximum iterations or line-search exhaustion before
convergence. `status=4` **still provides fitted parameters and likelihood**;
check `%converged` and `%grad_norm` before relying on the solution. A model
needs at least two groups and at least two observations per group, while
fitting dimension `d` requires every group to have more than `d` observations.
The projected covariance must be strictly positive definite; small/degenerate
groups and collinear projected predictors may be rejected.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only : core_fit, covariance_reduction_results
integer :: labels(100)
real(real64) :: x(100,3)
type(covariance_reduction_results) :: r
! Populate labels with groups of at least two rows and x with predictors.
r = core_fit(labels,x,dim=1,maxiter=500)
if (r%converged) then
    print *, r%llf, r%params(:,1)
else
    print *, r%status,trim(r%message),r%grad_norm
end if
```

The working populated-data example is `example/core.f90`.

## Numerical verification and build

The committed fixture in `test/fixtures/core_statsmodels_reference.dat`
contains **100 independently generated cases** using the locally installed
**statsmodels 0.14.6**, with 1–5 predictor variables, 2–5 labeled groups,
1–3 reduction directions, distinct group covariances, unbalanced group
sizes, shuffled labels and nonorthonormal test projections. Run the
reference fixture generator `python tools/generate_core_reference.py` to
rebuild it (Python plus numpy and statsmodels needed *only* for generation).

`test/test_core.f90` checks group sample sizes, all covariance matrices,
likelihoods and analytical score arrays against the reference, plus central
finite-difference gradients, optimizer monotonicity, orthonormality and
self-consistent fitted likelihoods for 50 fitted cases. Additional checks
reject invalid ranks, starting values, missing data, single-group and
singleton-group inputs. All 100 reference cases passed; the 50 optimization
cases all increased or preserved the likelihood, and **49 converged** under
the stated tolerance and iteration limit (the last returned status 4).

Representative maximum scaled differences (relative to `1+|reference|`):

| Check | Maximum scaled difference |
|---|---:|
| Sample covariance matrices | 2.72e-16 |
| CORE log likelihood | 2.68e-12 |
| CORE Euclidean score | 4.75e-10 |
| Central finite-difference gradient | 4.33e-08 |

From either FPM package root:

```sh
bash tools/verify_core_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The verifier uses `-std=f2008 -O2 -fcheck=all -Wall -Wextra
-Werror=implicit-interface`, compiles the new module, checks fixtures,
compiles a small umbrella, links and runs `example/core.f90`. A separate
full-library topological GNU Fortran check compiled and linked the portable
package without external BLAS/LAPACK, and compiled/linked the original package
with system BLAS/LAPACK (Fortran 2018 mode). Real Windows FPM execution is
not available in the development environment.

## Scope and provenance

- No bootstrap confidence intervals, automatic dimension selection, or
  inference for the covariance-reduction subspace is included.
- Optimization is nonconvex; initialization and iteration limits matter.
  A high log likelihood does not alone certify a global maximum.
- With a full-dimensional `P` (`dim=p`), all orthogonal projections span
  the same space, so the tangent gradient is essentially zero.
- Covariances are computed in ordinary double precision; badly scaled
  variables or nearly singular covariance projections can produce numerical
  difficulties. Preprocessing/standardizing predictors may help.
- The code is an independently written implementation based on the public
  statsmodels algorithm description (BSD-3-Clause) and on Cook and Forzani
  (2008). No Python code is copied. See `THIRD_PARTY_NOTICES.md`.

## Recommended next development

Implement the *regularized* Sliced Inverse Regression estimator
`SlicedInverseReg.fit_regularized` from `statsmodels.regression.dimred`,
including its smoothness/penalty matrix and constrained Grassmann optimization,
completing the next distinct estimator in the dimred subpackage.
