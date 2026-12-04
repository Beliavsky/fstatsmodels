# Continuation 0.337.0 — Vectorized VMDDM and conditionally uncorrelated components

This independent extension adds `vecvmddm_fit`, `lagged_vecvmddm_fit`,
`cuc_joint_diagonalize` and `cuc_fit`, completing the main volatility
component methods in Lee and Shao (2020). No existing signatures change.

## Definitions

Lee, C. E. and Shao, X. (2020). Volatility Martingale Difference Divergence
Matrix and Its Application to Dimension Reduction for Multivariate Volatility.
*Journal of Business & Economic Statistics*, 38(1), 80–92.
https://doi.org/10.1080/07350015.2018.1458621
See also Lee (2017), dissertation chapter 3, sections 3.3.1–3.3.2:
https://www.ideals.illinois.edu/items/103489/bitstreams/328897/data.pdf

For observations (x_i,y_i), with p-dimensional residuals y_i, let

    b_i = vec(y_i y_i^T - mean_j(y_j y_j^T))
    G = -sum_ij ||x_i-x_j|| b_i b_j^T / n^2.

Vectorization stacks columns (Fortran order); component (i,j) has
one-based index i+(j-1)*p. G has shape (p*p,p*p). In the population,
conditional zero means are assumed for interpreting second moments as
conditional covariances. The ordinary p-by-p VMDDM is the partial trace
`V(i,j)=sum_k G(k+(i-1)*p,k+(j-1)*p)` and both matrices have the same trace.
The cumulative vecVMDDM sums the independently aligned lag terms
`G(Y_t | Y_(t-l))`, l=1,...,K. An optional joint-lag extension instead
conditions once on the concatenated lag vector (all lags 1 through K).
Each aligned term centers its own outer products and uses its own sample
size. When center=.true., remove the full-series mean before aligning lags.

For CUC, whiten the residual time series z so its unconditional sample
covariance (or second moment in uncentered mode) is the identity. Construct
G from z and its lagged values. Let Q have orthonormal columns q_i. The
Lee–Shao objective is

    L(Q) = sum_(i<j) (q_j kron q_i)^T G (q_j kron q_i).

L(Q) measures the summed conditional-mean dependence of the cross-products
of the rotated components on past observations. Factor G into a sum of
outer products of vectorized symmetric matrices B_l using its eigensystem.
Then L(Q) = sum_l sum_(i<j) (Q^T B_l Q)_(i,j)^2. This implementation
minimizes the equivalent joint-diagonalization objective using cyclic
analytic Jacobi plane rotations, rather than a general-purpose optimizer
on the angle parameterization. In each plane, if b collects the current
(i,j) entries and d the half-differences of the (j,j) and (i,i) entries,
then the rotated off-diagonals are b*cos(2 theta)+d*sin(2 theta).
The minimizing angle is obtained analytically from the corresponding
2-by-2 quadratic form. For p=2 this solves the global rotation problem;
for p>2 the algorithm is a local coordinate optimizer, initialized at
identity in the whitened coordinates. No guarantee of global optimality.
Numerically insignificant eigenvalues of G are dropped in the spectral
factorization (relative cutoff 64*epsilon*p*p), and small skew components
are symmetrized. The fit reports its final objective using G directly.

## API

All four routines and result types are available from `statsmodels`,
`statsmodels_tsa`, `statsmodels_dist_dependence`, and the implementation
module `statsmodels_martingale_difference`.

```fortran
use statsmodels, only : vecvmddm_fit, lagged_vecvmddm_fit, vecvmddm_results, &
    cuc_fit, cuc_results, cuc_joint_diagonalize, cuc_diagonalization_results, mdd_success

type(vecvmddm_results) :: single, cumulative
type(cuc_results) :: fit
type(cuc_diagonalization_results) :: diagonalized

single = vecvmddm_fit(x, y, center=.true.)
cumulative = lagged_vecvmddm_fit(y, max_lag=4)
fit = cuc_fit(y, max_lag=4, joint=.false.)
if (fit%status == mdd_success) then
    print *, fit%converged, fit%objective, fit%offdiag_fraction
    print *, fit%unmixing, fit%mixing
end if
! Given a collection of symmetric matrices A(:,:,j):
diagonalized = cuc_joint_diagonalize(A, max_sweeps=100, tol=1.0e-8_dp)
```

- `vecvmddm_fit(x,y,center)` accepts vectors or matrices, with observations
  in rows. At least two observations; both arguments must have the same
  number of rows. `center` defaults to false (known-zero-mean residuals).
- `lagged_vecvmddm_fit(y,max_lag,joint,center)` accepts a vector or matrix.
  Requires n>=3 and max_lag in [1,n-2]. `joint` and `center` default to false.
- `cuc_fit(y,max_lag,joint,center,rtol,max_sweeps,tol)` accepts a matrix,
  including a one-column matrix. `center` defaults to true, `joint` to
  false. Whitening uses the eigenvectors of the residual covariance
  in descending order. `rtol` is the relative covariance rank tolerance
  (default 1e-10; a machine-precision floor also applies). Rank deficiency
  returns `mdd_degenerate` rather than silently reducing the dimension.
- `cuc_joint_diagonalize(matrices,max_sweeps,tol)` accepts a rank-3 array
  of real square symmetric matrices, and returns their common orthogonal
  rotation. No covariance whitening is performed in this standalone routine.
  Both diagonalization routines default to 100 sweeps and tolerance 1e-8.
  `max_sweeps` must be in [1,1000], `tol` in (0,1). Convergence is checked
  by plane rotation size, residual energy, and sweep objective change.
  A finite usable iterate at the sweep limit has `status=mdd_success`
  but `converged=.false.`. Check both fields. `converged` is numerical,
  not a test of existence of population CUCs.

## Outputs and scaling

`vecvmddm_results` reports `nobs`, `nresponse`, `ndim`, `max_lag`,
`centered`, `joint`, `nterms`, `term_nobs`, `used_sort`, `matrix`,
`term_matrices`, `scaled_matrix`, and `scaled_term_matrices`. The scaled
matrices share a power-of-two `scale_exponent`; original values equal
`scale(scaled_matrix,scale_exponent)` when representable. Overflow in
original-unit outputs returns NaN and sets `units_overflow`; underflow
can return zero. The single-fit exponent is based on that matrix; the
lagged-fit exponent is common across all terms. Multiplying both inputs
by c multiplies G by |c|^5.

`cuc_diagonalization_results` contains `rotation`, `diagonalized`,
`scaled_diagonalized`, `initial_objective`, `objective`, their scaled
counterparts, `scale_exponent`, `sweeps`, `converged`, and `offdiag_fraction`.
The objective is the sum of squared upper-triangle off-diagonal entries,
not twice that sum. The objective scale is 2**scale_exponent; rotated
matrices use 2**(scale_exponent/2). The fraction is twice the objective
divided by the total squared Frobenius norm, or zero for zero matrices.

`cuc_results` contains `location`, `covariance_rank`,
`covariance_eigenvalues`, `whitening`, `unmixing`, `mixing`, `rotation`,
`whitened`, `scores`, `divergence`, `diagonalization`, `initial_objective`,
`objective`, `offdiag_fraction`, `converged` and `units_overflow`.
Rows of data are observations, so the transformations are

    whitened = matmul(y-location, whitening)
    scores = matmul(y-location, unmixing)
    y-location = matmul(scores, mixing).

Broadcast the location row over observations explicitly in Fortran (see
example). Location is zero in uncentered mode. The scaled transform
fields are available if original units overflow/underflow: use
`scale(scaled_whitening,-data_exponent)`,
`scale(scaled_unmixing,-data_exponent)`, and
`scale(scaled_mixing,data_exponent)`. Covariance eigenvalues have
exponent `2*data_exponent`. The CUC scaled objective fields use
`divergence%scale_exponent`, not the nested diagonalizer's exponent.
The fraction is 2*objective/trace(G), bounded to [0,1] for roundoff.
The nested diagonalization records optimization on spectral factors of
`divergence%scaled_matrix`, not original G; its objective omits dropped
numerically small eigenvalues. Column signs and permutations are not
identified by the CUC objective. Repeated whitening eigenvalues also
permit arbitrary orthonormal bases. A constant sample mean subtraction
does not remove changing conditional means; supply appropriate residuals.

## Complexity and scope

The vecVMDDM kernel exploits the exact scalar-X sorted prefix/suffix
identity and uses compensated accumulation. For q-dimensional predictors,
p responses, and n observations, scalar X costs O(n log n+n*p^4).
General X uses a factored pairwise-distance sweep costing
O(n^2*(q+p^2)+n*p^4) and O(n*(q+p^2)+p^4) extra storage, without
allocating an n-by-n distance matrix. Lagged fits accumulate terms on
a common binary scale. Extremely small variation relative to a common
input scale can still be lost to finite precision. CUC additionally
requires a p^2-by-p^2 eigendecomposition and repeated rotations of
p-by-p spectral factors; the p^4 matrix size limits high-dimensional use.
The vecVMDDM/CUC response dimension is capped at 16; working-element,
stored-term and estimated work budgets can return `mdd_budget` earlier.
The standalone diagonalizer has separate memory and sweep-work bounds.
No GARCH model, formal conditional-uncorrelatedness test, inferential
confidence intervals, or multiple-start global search is included. The
routine estimates finite-lag CUC directions; it does not establish
conditional independence or prove that separate volatility models suffice.

## Verification

```sh
python tools/generate_cuc_reference.py
python tools/verify_cuc_gfortran.py --all --regressions --jobs 4
fpm run --example cuc_example
```

Independent NumPy references use dense Euclidean distance matrices and
explicit vectorized outer products, with long-double arithmetic when
available. The suites include 96 vecVMDDM cases, 44 joint-diagonalization
cases and 45 full CUC cases. They verify lag alignment, centered and
uncentered responses, ties, constant inputs, extreme scales, the partial
trace identity, all vector/matrix overloads, exact simultaneous
orthogonal diagonalization, the analytic two-dimensional global solution,
whitening, reconstruction, objective reduction and coordinatewise
stationarity. A 100,000-observation scalar case has a closed-form value.
Both checked and optimized GNU Fortran 14.2 builds pass 3,091 checks;
maximum scaled discrepancy 2.8741e-12. FPM was unavailable. The example
simulates two mixed ARCH factors and checks all three public exports.
Its objective decreases from 0.07194264 to 0.02618466 and reconstruction
error is 8.88e-16 in the checked build. The integrated build compiled all
247 library units and 699 test/example sources (reusing unchanged objects);
all 19 selected earlier runtime regression suites passed. Preexisting GNU
linker executable-stack warnings remain. This example demonstrates the
optimization rather than proving population recovery.

## Next development

Add MDDM-based multivariate conditional-mean hypothesis tests using
matrix norm statistics and multiplier resampling, distinct from the
existing scalar-response MDD test and component-selection diagnostics.
