# Continuation 0.304.0 — Multivariate elliptical distributions

New module: `src/mv_elliptical.f90`. The umbrella module exports
`mv_elliptical_distribution`, `mvnormal` and `mvt`. Based on the interfaces in
statsmodels 0.14.6 `sandbox.distributions.mv_normal` (`MVElliptical`,
`MVNormal`, `MVT`), with correct conditional Student-t distributions and
standardized distributions even at nonzero locations. It is an independent
implementation and uses existing SciFort Cholesky and multivariate probability
routines. No external BLAS or LAPACK is required.

## Usage and conventions

```fortran
use statsmodels, only : mv_elliptical_distribution, mvnormal, mvt, mv_probability_result
! All floating-point arguments are real(real64).
! mu(p), sigma(p,p), x(p), samples(n,p)
normal = mvnormal(mu,sigma)
student = mvt(mu,sigma,5.0_dp)
if (.not. student%valid()) error stop 'Invalid distribution'
log_density = student%logpdf(x)
! Keep coordinates 1 and 3, condition on all others in ascending order.
! For p=3, only coordinate 2 is excluded.
conditional = student%conditional([1,3],[x(2)])
rectangle = student%rectangle_probability(lower,upper,maxpts=32768,seed=123)
call student%rvs(samples,status)
```

`call model%init(location,shape,df,status)` is the alternative initializer.
Omit df or supply positive infinity for a normal law. A finite df must be
positive, with a representable half-df. The input shape matrix must be
symmetric, positive definite at working precision, and all location and shape
entries must be finite. `status` (optional) uses the existing
`mv_prob_success` (0) and `mv_prob_invalid` (2) codes. Failed initialization
clears the object; check `valid()` before using returned objects. Invalid or
wrong-shape scalar evaluations return quiet NaN. Invalid objects have
`dimension()==0`; vector and matrix queries return empty arrays. Shape and
location are copied, and internal factors are private to preserve consistency.

### Parameter and moment queries

- `location()`, `shape()`, `df()`, `dimension()`, `logdet_shape()`.
- `mean()` is the location for df > 1 (or normal), NaN otherwise.
- `cov()` is shape for the normal, df/(df-2) times shape for df > 2, NaN
  otherwise. `std()` is the corresponding standard deviation vector.
- `std_sigma()` returns square roots of the shape diagonal, not the actual
  standard deviations of a Student-t. `corr()` returns the normalized shape
  matrix (actual correlation when covariance exists).

### Densities and probabilities

`pdf(x)` and `logpdf(x)` accept a vector or a matrix with observations in
rows. Log densities use a scaled Cholesky factorization (no explicit inverse),
a log-squared-radius evaluation for extreme Student-t observations, and a
half-integer gamma-ratio recurrence/asymptotic for large degrees of freedom.
`mahalanobis2(x)` returns (x-mu)' Sigma^-1 (x-mu).

`rectangle_probability(lower,upper,maxpts,abseps,releps,seed)` returns the
existing `mv_probability_result` type. `cdf(x,...)` gives P(X_i <= x_i for
all i); `sf(x,...)` gives P(X_i > x_i for all i), not 1-CDF for p>1.
Both accept optional `info` for the full probability result. Infinite limits
are accepted. These methods forward the settings and diagnostics to the
existing randomized quasi-Monte Carlo integration from v0.285.0. Accuracy
and convergence depend on the evaluation budget and the particular problem;
reported errors are estimates rather than guaranteed bounds. Density and
transformation calculations are deterministic; RVS uses the Fortran RNG and
supports its usual random_seed interface.

### Transformations and conditioning

Write Sigma = D R D, D diagonal, R the shape correlation, R = L L'.
`whiten(x)` solves L z = D^-1 x (no subtraction). `standardize(x)` solves
L z = D^-1 (x-mu). `normalize(x)` returns D^-1 (x-mu). These vector methods
use lower-Cholesky whitening, which can differ by an orthogonal rotation from
upstream inverse-Cholesky whitening. `standardized()` returns zero location
and identity shape. `normalized()` returns zero location and shape R;
`normalized(demeaned=.false.)` preserves D^-1 mu as the location. For
Student-t, whitening produces identity *shape*, not identity covariance or
independent coordinates. The common stochastic scale still induces dependence.

`marginal(indices)` uses unique, one-based retained indices, in requested
order. `conditional(indices,values)` takes the conditioning values in ascending
order of the excluded indices. The retained dimension must be positive; an
empty conditioning set is allowed and returns the corresponding marginal.
For retained indices K and excluded G, use

    mu_c = mu_K + Sigma_KG Sigma_GG^-1 (values - mu_G)
    S_c = Sigma_KK - Sigma_KG Sigma_GG^-1 Sigma_GK

For the Student-t, conditional df is nu+|G| and conditional shape is S_c
multiplied by (nu+delta)/(nu+|G|), where delta is the squared Mahalanobis
distance in the conditioning coordinates. The reordered correlation Cholesky
factor directly supplies the Schur complement factor, avoiding cancellation
from matrix subtraction. For normal laws the multiplier is 1.

`affine_transformed(shift,scale_matrix)` returns the law of shift + B X;
B can be rectangular, with m <= p and full numerical row rank. New location
and shape are shift+B mu and B Sigma B', computed from the original factor.
Rank-deficient transforms return invalid objects. Near-singular inputs and
nonrepresentable transformed scales can be rejected; singular densities,
generalized inverses and distributions supported on subspaces are not provided.
`rvs(draws,status)` expects a preallocated array with shape (n,p) and uses the
existing multivariate sampler. Heavy tails can yield unrepresentable random
values; finite mathematical moments do not imply bounded floating-point draws.

## Reference verification

- `tools/generate_mv_elliptical_reference.py` generates the fixture from
  SciPy densities, NumPy conditional formulas and independent one-dimensional
  conditional quadrature; mpmath at 90 digits checks large-df log densities.
  The generator passes 66 upstream MVNormal/MVT comparisons.
- `test/fixtures/mv_elliptical_reference.dat`: 264 density/transformation
  cases in dimensions 1,2,3,4,5,8; df 0.3 to 1e15 and normal; scales from
  1e-140 to 1e140, including mixed-unit shape matrices. Tests check density
  factorization into marginal and conditional densities, moment existence,
  affine transformations and standardization. 48 bivariate rectangles each
  check CDF, SF and rectangle probabilities against independent quadrature.
- `test/test_mv_elliptical.f90`: 40,603 scalar checks, maximum scaled error
  1.13798e-13. For 144 numerical probability checks (8,192-point budgets),
  maximum absolute discrepancy 2.83858e-4. Additional checks cover extreme
  tails where standardized observations overflow, df=1e300, invalid inputs,
  and 200,000 simulated vectors. Runtime checks enabled.
- `example/mv_elliptical_example.f90` demonstrates the complete interface.
- `python tools/verify_mv_elliptical_gfortran.py --all --jobs 4` compiles all
  library units, test/example source files, and runs the new test and example.
  Use `--regressions` to run related earlier suites; restore their reference
  fixtures from an older complete archive or regenerate them. The reduced ZIP
  retains the previous reduced archive's files plus all new files, including
  the new fixture. `OMITTED_PREVIOUS_FIXTURES.txt` lists the older omissions.

## Build and regression verification

GNU Fortran 14.2 was used with runtime checking enabled. FPM was not
available. All 225 library source units and 633 test/example source files
compiled or were reused from the existing verified build. The new test and
example ran successfully. Five earlier runtime regression suites passed:
multivariate probability, multivariate covariance, multivariate mean,
copulas, and extreme-value copulas. The linker emitted the pre-existing
executable-stack warning for `glm_power_enet.o`.

## Suggested next development

Implement `BivariateNormal`'s integration and divergence methods from
`sandbox.distributions.mv_normal` only if useful; the priority is distinct
new algorithms. A broader next algorithm is Gaussian and Student-t
multivariate distribution fitting (location, shape, Student-t degrees of
freedom), including EM/ECM estimation for heavy-tailed multivariate data,
log likelihood, and covariance/shape regularization. This extends the new
probability distributions beyond fixed parameters.
