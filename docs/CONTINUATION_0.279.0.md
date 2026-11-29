# Continuation 0.279.0 — kernel ridge regression

Date: 2026-11-27. Base: complete v0.278.0 archive.

## Public interface

The new `statsmodels_kernel_ridge` module is re-exported by `statsmodels`.
It implements kernel ridge regression as in
`statsmodels.sandbox.regression.kernridgeregress_class.GaussProcess`, extending
that class with additional kernels, an unpenalized intercept, exact
leave-one-out cross-validation and joint grid selection.

```fortran
use statsmodels, only : kernel_ridge_fit, kernel_ridge_select, &
    kernel_ridge_results, kernel_ridge_selection
! x(n,p), y(n), xnew(m,p); prediction is allocatable rank 1.
fit = kernel_ridge_fit(y, x, scale=0.5_dp, ridge=0.05_dp)
call fit%predict(xnew, prediction, status)
sel = kernel_ridge_select(y, x, fit_intercept=.true.)
call sel%fit%predict(xnew, prediction, status)
```

All observations are rows. At least two finite observations and one feature
are required. Default scale is 0.5 and ridge is 1e-10, matching upstream
`GaussProcess`; `fit_intercept` defaults to false, also matching upstream.
A zero ridge is permitted if the Gram matrix is numerically positive definite.
It is not a pseudoinverse interpolator for singular Gram matrices.

Built-in symmetric positive-semidefinite kernels (a and b are feature vectors):

| `kernel` | k(a,b) |
|---|---|
| `rbf` or `gaussian` | exp(-||a-b||^2/(2*scale)) |
| `linear` | a^T b / scale |
| `polynomial` | (coef0 + a^T b / scale)^degree |
| `laplacian` | exp(-||a-b||_1/scale) |
| `matern32` | (1+r) exp(-r), r=sqrt(3)*||a-b||/scale |
| `matern52` | (1+r+r^2/3) exp(-r), r=sqrt(5)*||a-b||/scale |

The RBF `scale` is the **squared** length scale, as in upstream statsmodels,
not a length scale. For the Laplacian and Matérn kernels it is a length scale.
Linear and polynomial use it as the divisor of the dot product. Polynomial
`degree` is a positive integer (default 2); `coef0` is finite and nonnegative
(default 1). All scales must be finite and strictly positive. Ridge is an
absolute, nonnegative addition to the kernel diagonal (no division by n).
Features are not automatically standardized; scale or transform them as
appropriate before fitting and apply the same transformation at prediction.

Custom scalar symmetric kernels can be supplied with `custom_kernel=fun`,
which selects the `custom` kernel implicitly unless a name is supplied.
`kernel_ridge_callback` is the abstract interface, with signature
`function fun(a,b,scale) result(value)` (real(dp) scalar result, rank-one
real(dp) `a` and `b`, scalar real(dp) `scale`, all intent(in)). The same
callback and external state must be supplied explicitly to each custom-kernel
prediction. The result intentionally does not retain a procedure pointer, so
internal procedures and temporary caller contexts do not create dangling
procedure pointers. Custom Gram matrices are checked for finite entries,
symmetry and nonnegative diagonal; the regularized matrix must be numerically
positive definite. This does **not** prove the custom kernel itself is PSD:
the user is responsible for that property. A sufficiently large ridge can
mask an indefinite kernel.

## Fitting and diagnostics

For training Gram matrix K, let A=K+ridge*I. Without an intercept solve
`A*alpha=y`; with an intercept solve `A*alpha+b*1=y` subject to
`sum(alpha)=0`. Prediction is `b+sum_j alpha_j*k(xnew,x_j)`. Use a scaled
Cholesky factorization, with no explicit dense inverse, no external BLAS or
LAPACK dependency, and no silent diagonal jitter. Ill-conditioned or singular
systems can fail, in which case try a larger ridge. Extremely ill-conditioned
systems may still lose accuracy; this is ordinary double-precision arithmetic.

Define P=A^(-1) without an intercept and
`P=A^(-1)-w*w^T/sum(w)` with `w=A^(-1)*1` when an intercept is included.
Then `alpha=P*y`, the smoother is `H=I-ridge*P`, and exact deleted residuals
are `alpha_i/P_ii`. Diagonal entries of P are computed using triangular
solves and sums of squares, using orthogonal projection in whitened space
for the intercept instead of subtracting two large inverse diagonals. This
avoids n separate fits and the unstable ratio `resid_i/(1-H_ii)` near
interpolation. At zero ridge the full Gram matrix must be positive definite;
the same deleted-residual formula continues to hold even though H=I.

`kernel_ridge_results` stores:

- `status` (0 success, 1 invalid input/options, 2 numerical failure) and
  `message`; `nobs`, `nvars`, `kernel`, `scale`, `ridge`, `degree`, `coef0`,
  `fit_intercept` and the stored training matrix `x`.
- `alpha`, `intercept`, `fittedvalues`, `resid`, `leverage` (diagonal of H),
  `loo_resid`, `loo_fitted` (each prediction excludes its response from the
  fit, holding kernel parameters fixed).
- `df_model=trace(H)` (effective df including the intercept if used),
  `train_mse`, `loo_mse`, `gcv`. The last is generalized cross-validation,
  `mean(alpha**2)/mean(diag(P))**2`, equivalently
  `train_mse/(1-df_model/n)**2` for nonzero ridge. At ridge=0 the reported GCV
  is the continuous positive-ridge limit, avoiding the 0/0 expression.
- Type-bound `predict(xnew,prediction,status[,custom_kernel])`, with
  allocatable rank-one real result and integer status. The query matrix must
  have the original feature count; empty query rows are allowed. A failed
  fit or missing/unexpected callback is rejected. Check the returned status
  before using numerical results.

The implementation is dense: O(n^2) storage and O(n^3) time for the fit
including all exact LOO diagnostics. Prediction is O(m*n*p) for standard
kernels. It is intended for moderate sample sizes, not a sparse large-scale
solver. It does not estimate Gaussian-process predictive variances or
likelihoods; those are separate existing estimators.

## Automatic tuning

`kernel_ridge_select(y,x[,scales,penalties,kernel,degree,coef0,fit_intercept,
custom_kernel,criterion])` minimizes LOO MSE (default `criterion='loo'`)
or GCV (`criterion='gcv'`) over the Cartesian product of scales and penalties.
The kernel matrix is built once per scale and reused for all penalties, with
a Cholesky factorization and diagonal solves for each penalty. Candidate
status and score matrices have shape `(size(scales),size(penalties))`.
Numerically failed candidates have nonzero `candidate_status` and NaN score;
all-failed grids return status 2. `best_scale_index` and `best_penalty_index`
are one-based; the first minimum encountered in scale-then-penalty order wins
exact floating-point ties. `fit` contains the selected model.

If grids are omitted, the default scale multipliers are
`[1/32, 1/8, 1/2, 1, 2, 8, 32]` times a data-dependent base: mean pairwise
squared Euclidean distance for RBF, its square root for Matérn, mean L1
absolute deviation from the feature means for Laplacian, mean squared row
norm for linear/polynomial, or 1 for custom kernels. A nonpositive or
nonfinite base falls back to 1. Default ridge penalties are 10^(-6), ...,
10^2 in powers of ten. These finite grids are heuristic, especially for
non-normalized polynomial or custom kernels. Use explicit grids, rescale
features or extend a grid when the optimum is at a boundary. The procedure
does not promise a global continuous optimum. The grid and CV score are
selected using the training data; evaluate generalization of the entire
selection procedure using independent held-out data or nested CV.

## Tests and verification

- `tools/generate_kernel_ridge_reference.py`: six datasets, seven kernels,
  264 fixed fits including intercept and no-intercept models and exact
  interpolation; 4,830 explicit deletion refits; 18 direct comparisons with
  statsmodels 0.14.6 `GaussProcess` (RBF without intercept); 168 selection
  grids with 20 candidates each, covering both LOO and GCV. NumPy and SciPy
  are used only to generate independent references.
- `test/fixtures/kernel_ridge_reference.dat` contains reproducible fixtures.
- `test/test_kernel_ridge.f90` tests coefficients, predictions, residuals,
  leverage, effective df, LOOCV, GCV and all grid scores. Also tests observation
  permutation invariance, duplicate inputs, zero ridge, a zero custom kernel,
  an asymmetric and an indefinite kernel, malformed inputs, failed grid
  candidates, large ridge shrinkage, default grids and constant outcomes.
- `example/kernel_ridge_example.f90` demonstrates fixed and automatic fits.
- `tools/verify_kernel_ridge_gfortran.py --all --regressions --jobs 4`
  compiles the project, runs the new reference suite and example and runs
  selected earlier suites.

For FPM:

```sh
fpm test --target test_kernel_ridge
fpm run --example kernel_ridge_example
```

Verification used GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface`
with `-fcheck=all -O0`. FPM itself was unavailable. All 264 fixed fits and 168
grid searches passed (40,516 scalar comparisons); maximum scaled discrepancy
was 1.795156e-8, measured as abs(actual-reference)/(1+abs(reference)).
All 200 library units and 583 test/example sources compiled in a fresh
build directory. Five earlier runtime regression suites passed: KernelReg,
kernel bandwidth CV, exact GP, projected GP and OneWayLS. This is not a
complete runtime regression run. GNU ld emitted executable-stack warnings
for internal callback procedures (including pre-existing library objects).

## Recommended next development

Implement `statsmodels.sandbox.nonparametric.densityorthopoly.DensityOrthoPoly`,
univariate orthogonal-series density estimation, with Fourier, shifted
Legendre and Chebyshev/Hermite basis options, explicit support transformations,
coefficient estimation, integrated-squared-error order selection, and optional
nonnegative normalized density correction. This would introduce another
nonparametric density estimation algorithm distinct from existing KDE and
Bernstein estimators. Upstream is experimental, so distinguish compatible
basis and normalization conventions from any corrected or extended options.
