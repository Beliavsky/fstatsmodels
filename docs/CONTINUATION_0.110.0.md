# Continuation v0.110.0 — Regularized Sliced Inverse Regression

Date: 2026-11-16. This is a **complete** successor to v0.109.0. Both the
original and portable FPM packages retain earlier algorithms and now contain
`src/dimred_regularized.f90`, public exports from `use statsmodels`,
a direct statsmodels reference test, a committed 96-case fixture, a reproducible
reference generator, a runnable example and a GNU Fortran verification script.
The new estimator is pure Fortran 2008 and itself requires no BLAS/LAPACK.

## New algorithm

Implements penalized Sliced Inverse Regression, related to
`statsmodels.regression.dimred.SlicedInverseReg.fit_regularized`. For observations
`endog(n)` and `exog(n,p)`, a general linear penalty `pen_mat(m,p)` and a
specified subspace dimension `d`, the estimator finds an orthonormal matrix
`A(p,d)` minimizing

```
F(A) = ||pen_mat * A||_F^2 +
       tr(S) - tr[(B'B)^(-1) B'SB],
B = C A,
C = cov(exog),                      sample covariance, denominator n - 1,
S = sum_s (n_s / n) mu_s mu_s',
mu_s = mean(centered exog in response-ordered slice s).
```

Python statsmodels computes the SIR part as the weighted residual squared
length of slice means after their orthogonal projection onto the columns of
`B = C A`. The above trace expression gives the same objective. The analytic
Euclidean gradient implemented in Fortran is

```
G(A) = 2 pen_mat' pen_mat A
       - 2 C [S B - B (B'B)^(-1) B'SB] (B'B)^(-1).
```

As in statsmodels, `n_slices = floor(n / slice_n)` and any leftover observations
are distributed into the earlier slices (`numpy.array_split` convention).
Covariates are centered before computing sample covariance and slice means.

The optimization treats the *subspace*, not a particular orientation of its
basis, as the parameter. It projects `G` to the Grassmann tangent space
`G_t = G - A (A'G)`, applies an Armijo backtracking line search, and retracts
candidate steps using twice-reorthogonalized modified Gram-Schmidt QR.
The objective and penalty are invariant to right-orthogonal rotations of `A`.

**Compatibility note:** statsmodels 0.14.6 has a peculiarity in
`fit_regularized`: it assigns `slice_n = kwargs.get('slice_n', 20)` inside the
method, overriding the declared `slice_n` argument. The Fortran version honors
an explicitly provided `slice_n` as documented. The Python `_grass_opt` also
projects a flattened gradient differently for `d > 1`; the Fortran version
uses the full matrix tangent projector. Therefore the final optimized
parameters need not match Python's numerical solution, especially at `d > 1`.
The *objective and Euclidean gradient* themselves are directly tested against
Python statsmodels.

## Public Fortran API

These names are exported by `use statsmodels` and by
`use statsmodels_dimred_regularized`:

- `sir_fit_regularized(endog, exog, pen_mat, ndim, slice_n, maxiter, gtol, start_params)`
  (alias `sliced_inverse_regression_fit_regularized`);
- `regularized_sir_prepare(endog, exog, pen_mat, ndim, slice_n)` returning a
  `regularized_sir_model` with `%objective(A, status)`, `%gradient(A, status)`
  and `%fit(start_params, maxiter, gtol)`;
- `regularized_sir_results` holding `%params(p,ndim)`, `%objective`,
  `%grad_norm`, `%iterations`, `%converged`, `%n_slices`, `%slice_sizes`,
  `%status`, and `%message`.

`endog` is rank-one `real(real64)`, `exog` is rank-two `(n,p)`, and `pen_mat`
is rank-two `(m,p)` of the same type. `ndim` defaults to 1, `slice_n` to 20,
`maxiter` to 100, and `gtol` to `1e-3`. If `start_params(p,ndim)` is absent,
the first `ndim` coordinate vectors are used. Nonorthonormal but full-rank
starting matrices are orthonormalized before optimization. For an unpenalized
fit, pass a zero penalty array of the required width (which may have zero rows).
Second-difference rows `[1,-2,1]` impose smoothness on successive predictor
coordinates, suitable for functional SIR settings.

Input and error handling:

- `status=0`: successful fit; Grassmann tangent gradient norm <= `gtol`.
- `status=1`: invalid shape, nonfinite input, invalid `ndim`, `slice_n`,
  iteration limit or tolerance. Requires `n >= 3`, `n > p`, `p >= 1`.
- `status=2`: covariance not positive definite, or singular projected matrix.
- `status=3`: invalid starting matrix shape, nonfinite values or rank deficiency.
- `status=4`: optimization reached the iteration limit or exhausted the line
  search without converging; fitted parameters and objective are still returned.

When using `%objective` or `%gradient` on arbitrary directions, request their
optional `status`; an invalid gradient may be unallocated. Because the
optimization is nonconvex, convergence does not certify a global minimum.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : sir_fit_regularized, regularized_sir_results
real(real64) :: x(180,6), y(180), penalty(4,6)
type(regularized_sir_results) :: fit
! Populate X and Y; form a 4x6 second-difference penalty matrix.
fit = sir_fit_regularized(y, x, penalty, ndim=2, slice_n=15, &
                          maxiter=600, gtol=1.0e-3_real64)
if (fit%converged) then
    print *, fit%objective, fit%params(:,1)
else
    print *, trim(fit%message), fit%grad_norm
end if
```

See `example/dimred_regularized.f90` for working, populated data and penalty.

## Tests and builds

`test/fixtures/regularized_sir_statsmodels_reference.dat` contains **96**
deterministic comparisons generated from **Python statsmodels 0.14.6**:
2–7 predictors, 1–4 directions, a variety of sample sizes and slice counts,
dense or zero penalties, and second-difference smoothness penalties. Cases
compare the sample covariance, per-slice means, slice proportions,
regularized objective, and all gradient components for independently selected
full-rank projection matrices.

`test/test_dimred_regularized.f90` also checks finite-difference derivatives
of the objective, 70 optimizer cases, orthonormality, monotone objective
improvement, returned objective/gradient consistency, input validation and
singular sample covariance rejection. Of these 70 fits, 69 met the tangent
gradient tolerance within 450 iterations and the remaining fit returned its
status rather than silently claiming convergence.

Observed maximum scaled errors (relative to `1 + abs(reference)`):

| Value | Maximum scaled difference |
|---|---:|
| Penalized objective | 9.83e-16 |
| Analytic Euclidean gradient | 1.67e-15 |

Run from either FPM package root:

```sh
bash tools/verify_dimred_regularized_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The shell verifier compiles with GNU Fortran `-std=f2008 -O2 -fcheck=all
-Wall -Wextra -Werror=implicit-interface`, checks the statsmodels fixture and
optimizer, compiles a small umbrella module and runs the working example.
All 81 source modules in the portable package and all 82 in the original
package compiled with strict GNU Fortran implicit interface checking. Full
library examples linked and ran. The original needs system BLAS/LAPACK and
Fortran 2018 mode because of other existing compatibility code; the portable
variant links without external BLAS/LAPACK. **Actual Windows FPM execution
is not verified** in this environment.

## Provenance and limitations

This is an independent, MIT-licensed Fortran implementation of the mathematical
regularized-SIR objective and Grassmann optimization. Python statsmodels
0.14.6 (`statsmodels.regression.dimred`, BSD-3-Clause) is the documented
numerical reference; no Python source code was incorporated. See
`THIRD_PARTY_NOTICES.md` and:

- https://www.statsmodels.org/stable/generated/statsmodels.regression.dimred.SlicedInverseReg.fit_regularized.html
- L. Ferre and A. F. Yao (2003), *Functional sliced inverse regression analysis*,
  Statistics 37(6), 475–488.
- A. Edelman, T. A. Arias and S. T. Smith (1998), *The Geometry of Algorithms
  with Orthogonality Constraints*, SIAM Journal on Matrix Analysis and Applications.

Current scope: no automatic dimension/penalty selection, uncertainty intervals
or statistical tests for EDR directions. Ill-conditioned predictor covariance
matrices and poor initial directions can hamper optimization. Variables may
benefit from rescaling; scaling changes the interpretation of the penalty.

## Recommended next development

Implement `statsmodels.stats.inter_rater` algorithms (Fleiss' kappa,
Cohen's kappa, and contingency-table conversion) as a new statistical
reliability/agreement family. Preserve statsmodels 0.14.6 finite-sample
conventions and expose confidence intervals and tests where supported.
