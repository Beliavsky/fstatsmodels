# Continuation v0.113.0 — Canonical correlation analysis (CCA)

Date: 2026-11-16. Complete successor to v0.112.0. Both the original and
portable Fortran Package Manager (FPM) source trees retain all prior modules.

## New statistical algorithms

`src/cancorr.f90` implements independent Fortran versions of
`statsmodels.multivariate.cancorr.CanCorr` and `CanCorr.corr_test()`:

- `cancorr_fit(endog, exog, tolerance)` and its descriptive alias
  `canonical_correlation_fit`: canonical correlations and canonical coefficient
  matrices for two multivariate observation blocks with matching rows.
  **The first argument is Y (`endog`) and the second is X (`exog`)**, following
  the statsmodels Python API.
- `fit%x_cancoef` and `fit%y_cancoef`: coefficient matrices (px,k) and (py,k).
  `fit%x_scores` and `fit%y_scores`: centered canonical score matrices (n,k).
  The columns have unit sums of squares, so `Xscore' * Xscore = I` and
  `Yscore' * Yscore = I`. Paired canonical scores have nonnegative correlation.
  Signs of individual coefficient pairs are not identifiable and may differ
  from a particular NumPy/SciPy SVD convention. `fit%x_mean` and `fit%y_mean`
  store the original column means for projecting future observations.
- `fit%cancorr`: `min(px,py)` canonical correlations sorted decreasing.
- `fit%corr_test()`, equivalently `canonical_correlation_tests(fit)`: sequential
  Wilks' lambda product, Rao-approximate F statistic and upper-tail F p-value
  for the remaining correlation dimensions, ordered from first to last.
- Four omnibus multivariate statistics and their F approximations:
  **Wilks' lambda, Pillai's trace, Hotelling-Lawley trace, and Roy's greatest
  root**, in that order. Returned as `mv_value(4)`, `mv_num_df(4)`,
  `mv_den_df(4)`, `mv_f_value(4)`, `mv_pvalue(4)`.

The hypothesis-test formulas follow the `CanCorr.corr_test` and
`multivariate_ols.multivariate_stats` algorithms in statsmodels 0.14.6.
Omnibus statistics use the reference's squared-correlation threshold `1e-8`.
F-distribution upper-tail probabilities use an independent regularized
incomplete-beta continued-fraction implementation. These are **approximate**
significance tests, not permutation tests or exact finite-sample tests.

## Implementation and diagnostic semantics

The new implementation centers each group, eigendecomposes its unnormalized
sample Gram matrix, symmetrically whitens X/Y, and eigendecomposes the smaller
whitened cross-Gram matrix. This is algebraically equivalent to the centered
SVD solution for nonsingular data, but is **less stable near collinearity** than
statsmodels' direct SVD. The symmetric eigensolver is a self-contained Jacobi
implementation, with no external BLAS/LAPACK dependency. All new code supports
Fortran 2008, `real(real64)`, `implicit none`, and explicit interfaces.

The `tolerance` optional argument defaults to 1e-8 as an **absolute singular
value cutoff** for both centered data blocks. The solver rejects degenerate
within-group Gram matrices. For especially ill-conditioned data, prefer a
numerically stable SVD or appropriately rescale variables before fitting.

- `fit%status=0` means success; 1 invalid shapes/tolerance/nonfinite data;
  2 collinear columns or nonpositive Gram eigenvalues; 3 eigensolver failure.
- `tests%status=0` means success; 1 model not fitted; 2 undefined F-test
  degrees of freedom. Samples should be large enough relative to both column
  counts for valid significance tests.
- Input data must be 2-D, finite and with matching observation counts;
  `n>=3`, `n>px`, and `n>py`. No automatic `missing='drop'`, pandas-style
  labels, formula interface, resampling, or regularized CCA are implemented.
- The Fortran API supports one-column X/Y blocks, although Python statsmodels
  0.14.6 flattens single-column endog/exog and cannot always fit that case.

## Usage

```fortran
program canonical_demo
    use, intrinsic :: iso_fortran_env, only : real64
    use statsmodels, only : cancorr_fit, canonical_correlation_results, &
        canonical_correlation_test_results
    implicit none
    integer, parameter :: dp=real64
    real(dp) :: x(30,2), y(30,3), t
    integer :: i
    type(canonical_correlation_results) :: fit
    type(canonical_correlation_test_results) :: tests
    do i=1,30
        t=0.41_dp*real(i,dp)
        x(i,:)=[sin(t),cos(t)]
        y(i,:)=[sin(t)+0.12_dp*cos(5*t), &
                cos(t)+0.1_dp*sin(7*t),sin(2*t)]
    end do
    fit=cancorr_fit(y,x)
    if (fit%status/=0) error stop 'CCA fit failed'
    tests=fit%corr_test()
    if (tests%status/=0) error stop 'CCA inference failed'
    print *, 'Canonical correlations: ',fit%cancorr
    print *, 'Sequential Wilks p-values: ',tests%pvalue
    print *, 'Omnibus p-values: ',tests%mv_pvalue
end program canonical_demo
```

## Numerical reference and regression verification

`tools/reference_cancorr.py` uses installed statsmodels 0.14.6, NumPy and
SciPy to generate the **220 deterministic Python reference cases** in
`test/fixtures/cancorr_statsmodels_reference.dat`. Cases vary group sizes,
variable scaling, shifts, correlation strength and sample size. The Fortran
fixture checker compares canonical correlations, **748 sign-aligned coefficient
pairs**, sequential Wilks-lambda statistics, F degrees of freedom and p-values,
and the four omnibus multivariate tests. It also checks normalized score Gram
matrices, invalid inputs, duplicate columns, aliases, and the special
one-variable test against SciPy Pearson correlation and its p-value.

Observed largest scaled numerical discrepancies:

| Quantity | Maximum scaled difference |
|---|---:|
| Canonical correlations | 2.87e-14 |
| Coefficient matrices (joint sign adjusted) | 1.52e-12 |
| Sequential Wilks tests | 5.96e-12 |
| Four omnibus tests | 6.12e-12 |

Run in either package directory:

```sh
bash tools/verify_cancorr_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

The verification shell script compiles the new module with `gfortran
-std=f2008 -O2 -fcheck=all -Wall -Wextra -Werror=implicit-interface`, runs
its reference fixture tests, and builds and runs a representative example.
Clean compilation and linking of **all 85 portable** and **all 86 original**
source modules also passed `gfortran -std=f2018 -O0 -fcheck=all -Wall
-Werror=implicit-interface`; both umbrella-module examples executed.
The portable package links without external BLAS/LAPACK; the original package
links with `-llapack -lblas` for its pre-existing NumPy module. An actual
FPM/Windows compilation has not been run in this environment.

Eighteen targeted regression suite runs, nine in each package, passed:
CCA, goodness-of-fit, inter-rater, distance-dependence, correlation-factor,
regularized inverse covariance, SIR/PHD/SAVE, CORE, and regularized SIR.

## Source provenance

This is an original Fortran implementation of published statistical formulas
and a Jacobi/incomplete-beta numerical calculation. No Python source code or
external numerical tables have been copied into this module. Python statsmodels
0.14.6 (BSD-3-Clause) and SciPy are used as numerical validation references;
the existing source notices and licenses remain in both distributions.

## Recommended next new algorithm family

Implement `statsmodels.stats._knockoff.RegressionFDR`, including knockoff
construction and false-discovery-rate-controlled regression variable selection.
Start with OLS or marginal-correlation effect scores and the equivariant
fixed-design construction; defer the optional SDP/CVXOPT solver backend.
This opens a new algorithm family instead of refining prior CCA or SIR code.
