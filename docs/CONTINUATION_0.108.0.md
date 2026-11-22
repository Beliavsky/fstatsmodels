# Continuation v0.108.0 — Supervised dimension-reduction regression

Date: 2026-11-16. This complete checkpoint builds on v0.107.0, retaining all
existing estimators and regressions. Both the original and portable FPM
packages contain the new implementation and associated tests. New code is
Fortran 2008 and is independent of BLAS, LAPACK, Python, and SciPy.

## New algorithms from `statsmodels.regression.dimred`

`src/dimred.f90` independently implements the **classical,
unpenalized** dimensionality-reduction regression algorithms:

| Python statsmodels | Fortran function | Options |
| --- | --- | --- |
| `SlicedInverseReg.fit()` / `SIR` | `sir_fit(endog,exog,slice_n)` | `slice_n=20` |
| `PrincipalHessianDirections.fit()` / `PHD` | `phd_fit(endog,exog,resid)` | `resid=.false.` |
| `SlicedAverageVarianceEstimation.fit()` / `SAVE` | `save_fit(endog,exog,slice_n,bc)` | `slice_n=50`, `bc=.false.` |

Longer descriptive aliases are also exported:
`sliced_inverse_regression_fit`, `principal_hessian_directions_fit`, and
`sliced_average_variance_fit`. These work from `use statsmodels_dimred` or
`use statsmodels`.

`endog(n)` is the numeric response and `exog(n,p)` is the matrix of predictor
observations, **rows = observations, columns = variables**. Each returns a
`dimred_results` derived type:

- `%params(p,p)`: reduction directions, ordered from most important to least;
- `%eigs(p)`: matching eigenvalues, descending for SIR/SAVE, descending by
  **absolute value** for PHD (eigenvalue signs are preserved);
- `%n_slices`, `%slice_sizes(:)`: SIR and SAVE slice metadata (PHD has none);
- `%status`: `0` success, `1` invalid input, `2` singular or nearly singular
  predictor covariance, `3` symmetric eigensolver nonconvergence;
- `%message`: an explanation; check `%status` before accessing the outputs.

**The number of columns is `p`, not an automatically estimated dimension.**
To request `d` directions, take `fit%params(:,1:d)` and inspect the relevant
leading eigenvalues. Eigenvector signs, and bases for repeated or zero
eigenvalues, are non-unique.

### Mathematical and implementation conventions

SIR sorts the observations by response, centers the predictors, computes
`covx = Xcentered' Xcentered / n`, obtains its lower Cholesky factor `L`, and
whitens the sorted predictors `Z = Xcentered * L^(-T)`. The number of slices
is `floor(n/slice_n)`, and `n` observations are distributed in order among
approximately equally sized consecutive slices (the first `mod(n,n_slice)`
are one observation larger), following `numpy.array_split`. SIR eigendecomposes
`sum_slice (slice_size/n) * slice_mean * slice_mean'`, and transforms its
orthonormal eigenvectors back using `L^(-T)`.

PHD centers predictors and response and computes the *unbiased* covariance
`cx = Xcentered' Xcentered / (n-1)`. The PHD matrix is
`cm = sum_i (Y_i-mean(Y)) * X_i X_i' / n`. The eigenproblem of
`cx^(-1)*cm` is solved through the similar **symmetric** matrix
`L^(-1)*cm*L^(-T)` for real eigendirections, which are mapped back and
normalized to Euclidean unit length, as in Python's `np.linalg.eig`.
When `resid=.true.`, response is first replaced with residuals of an
intercept-free OLS regression of centered response on centered predictors.

SAVE computes within-slice *sample* covariances `C_h` using denominator
`slice_size - 1`, **not** the global sample covariance denominator. In the
uncorrected estimator, the kernel is
`sum_h slice_size_h*(I-C_h)^2 / n_slices`, deliberately following the Python
implementation's normalization rather than dividing by `n`. In bias-corrected
SAVE (`bc=.true.`), the kernel uses the Li-Zhu `k1*mean(C_h^2)-k2*V_n`
correction, with `V_n` built from within-slice centered fourth moments.
The sum of slice covariances is divided by `n_slices`, matching statsmodels.

Numerical kernels use a relative-pivot-checked portable Cholesky routine,
triangular solves/inversion, a stable response sort, and an independently
implemented symmetric Jacobi eigensolver (best for moderate predictor counts).
No floating-point random numbers are required by the estimators.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : sir_fit, phd_fit, save_fit, dimred_results
real(real64) :: y(200), x(200,4)
type(dimred_results) :: fit
! Populate y and x with observations.
fit = sir_fit(y,x,slice_n=20)
if (fit%status == 0) then
    print *, 'Dominant SIR direction:',fit%params(:,1)
end if
fit = phd_fit(y,x,resid=.true.)
fit = save_fit(y,x,slice_n=25,bc=.true.)
```

A complete runnable example with populated data is
`example/dimred.f90`.

## Numerical and regression tests

A deterministic independent fixture generator is provided at
`tools/generate_dimred_reference.py`. It uses locally installed Python
**statsmodels 0.14.6** and NumPy; Python is **not** required at Fortran
compile or runtime. The committed fixture
`test/fixtures/dimred_statsmodels_reference.dat` contains **150 cases**:
30 SIR, 30 PHD without residualization, 30 PHD with residualization,
30 SAVE and 30 bias-corrected SAVE, including one- through eight-variable
predictors (PHD starts at two because the Python 0.14.6 implementation
mishandles its scalar covariance case), varied sample sizes and slice counts,
linear and nonlinear responses, and correlated predictors.

`test/test_dimred.f90` checks full sorted eigenvalue sequences and 644
separated identifiable eigen-directions up to arbitrary sign; also verifies
slice counts, output shapes, missing data, invalid slice sizes, mismatch
shapes, and singular covariance responses.

With GNU Fortran 14 and `-O2 -fcheck=all -Werror=implicit-interface`:

- **150/150** fixture cases passed.
- **644** separate eigen-directions matched.
- Worst scaled eigenvalue difference: **3.97e-15**.
- Worst scaled direction difference: **7.32e-14**.

Run, in either FPM package directory:

```sh
bash tools/verify_dimred_gfortran.sh
bash tools/verify_regularized_covariance_gfortran.sh
bash tools/verify_correlation_factor_gfortran.sh
bash tools/verify_dist_dependence_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The verifier compiles independently, checks the committed reference fixture,
links the public API using a small standalone umbrella, and executes the
example. The full portable source tree also compiles and links without
BLAS/LAPACK. The original tree needs LAPACK/BLAS for its older NumPy module,
and is checked with Fortran 2018 mode. FPM itself was not available in the
verification environment, so a real Windows FPM build remains to be tested.

## Scope, caution, provenance

These algorithms identify **directions**, not a predictive regression model,
so the `params` are not to be interpreted as ordinary OLS coefficients.
Nearly collinear predictors are rejected; whitened eigenvectors may be
sensitive when eigenvalues are nearly tied. The stable Fortran sorting rule
for equal response values can differ from NumPy's default unstable argsort,
affecting slices at tie boundaries. If `floor(n/slice_n)` is 1, SIR has no
meaningful directions; for useful SIR, choose several slices. For SAVE,
observations per slice must be at least 2. Missing observations must be
filtered before fitting; NaN and infinity are rejected.

Not implemented in this version: `SIR.fit_regularized` (penalty/Grassmann
optimization) and `CovarianceReduction` (`CORE`). These are separate methods
in the same Python statsmodels module.

The Fortran algorithms were independently written using the published SIR,
PHD and SAVE estimators, with API and numerical conventions verified against
`statsmodels.regression.dimred` in statsmodels 0.14.6 (BSD-3-Clause). No
Python source code is copied into the Fortran module. See
`THIRD_PARTY_NOTICES.md` and the bundled statsmodels license.

## Recommended next development

Implement **CovarianceReduction (CORE)**, the likelihood-based reduction of
heterogeneous group covariance matrices in `statsmodels.regression.dimred`,
including its projection optimization and score, followed by regularized
SIR if desired. CORE is another distinct multivariate estimator and can
reuse the new `dimred_results` representation and symmetric linear algebra.
