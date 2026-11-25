# v0.201.0 — sparse inducing-point Gaussian-process regression (DTC and FITC)

This release continues v0.200.0 with a **new algorithm** from the machine
learning section of the Fortran-code-on-GitHub catalog. Source and third-party
license notices are retained. The package remains a portable Fortran FPM
library with no additional runtime dependencies.

## Purpose and origin

Python statsmodels implements grouped, nonstationary `ProcessMLE`, and that
translation remains in `src/process_regression.f90`. The additional
`statsmodels_gp_projected` utility is *not* an API present in Python
statsmodels. It extends the portable exact GP implemented in v0.200.0 to
larger training sets using inducing-point approximations:

- **DTC:** deterministic training conditional / projected-process GP from
  Rasmussen and Williams (2006, chapter 8), implemented in Fortran by
  the Apache-2.0 `ots22/gpf` project; this module is a modified adaptation.
- **FITC:** fully independent training conditional (Snelson and Ghahramani,
  2006) diagonal correction, independently implemented here. The FITC
  correction preserves the exact prior variance of each training point.

Attribution is at the top of `src/gp_projected.f90`, in
`THIRD_PARTY_NOTICES.md`, and the complete license is at
`licenses/gpf-Apache-2.0.txt`.

## Mathematical model

For `n` observations and `m` inducing observations (`1 <= m <= n`), let
`Kmm` be the `m x m` covariance of inducing points and `Kmn` their `m x n`
cross-covariance with training data. Let

```
    Qnn = Knm Kmm^(-1) Kmn
    DTC:  D = diag(noise_var)
    FITC: D = diag(noise_var + max(0, diag(Knn) - diag(Qnn)))
    Sigma_approx = Qnn + D
```

The `max(0,...)` guards against tiny roundoff negative conditional
variances; materially negative values are rejected as invalid.
Define `A = Kmm + Kmn D^(-1) Knm` and `b = Kmn D^(-1) y`. The fitter uses
Cholesky factors, never explicit matrix inverses, to compute

```
    alpha = solve(A,b)
    log|Sigma_approx| = sum(log(diag(D))) + log|A| - log|Kmm|
    y^T Sigma_approx^(-1) y = sum(y**2 / diag(D)) - b^T alpha
    llf = -0.5 * (n log(2*pi) + log|Sigma_approx| + quadratic)
```

For query locations with inducing-to-query covariance `Km*` and full
prior query covariance `K**`, prediction is

```
    mean_* = Km*^T alpha
    latent_cov_* = K** - Km*^T (Kmm^(-1) - A^(-1)) Km*
```

The result is symmetrized and optional diagonal future measurement noise
is added to the returned observation covariance. In this specification
both methods use the full `K**` at query points. Posterior covariance is
a full `nquery x nquery` matrix, not just marginal variances.

The kernel supports the same first-order partial derivative observations
as the v0.200.0 `gp_rbf_covariance` routine: type 0 denotes values and
1..`ndim` denotes the derivative along a given coordinate. This is useful
for gradient-enhanced GP models.

Computational complexity is approximately `O(n*m*m + m**3)` for fitting,
with `O(n*m + m*m)` workspace, compared with `O(n**3)` and `O(n**2)` for the
dense exact GP. Prediction adds `O(nquery*m*m + nquery**2*m)` work and stores
a full `nquery**2` result by design.

## Fortran API

Public umbrella-module symbols:

```
use statsmodels, only : gp_projected_fit, gp_projected_results

fit = gp_projected_fit(x, y, noise_var, inducing_x, amplitude, length, &
                       obs_type, inducing_obs_type, method)
call fit%predict(query, mean, latent_cov, status, query_obs_type, &
                 future_noise_var, observation_cov)
```

- Input matrices `x(ndim,n)` and `inducing_x(ndim,m)` use *columns* as points.
- `length(ndim)` and `amplitude` must be strictly positive and finite.
- `noise_var(n)` contains **variances**, not standard deviations. Every
  element must be strictly positive (including for DTC).
- `obs_type(n)` and `inducing_obs_type(m)` are optional integer arrays.
  Omitted means observations of function values. For support points that
  represent derivative observations, supply the corresponding types.
- `method` accepts `dtc` (default), `fitc` or uppercase variants.
- On success `fit%status=0`; `%method`, `%nobs`, `%ninducing`, `%llf`, and
  `%diagonal_correction` are available, as well as `%message`.
- `fit%predict` returns allocatable `%mean(nquery)` and
  `%latent_cov(nquery,nquery)` via output arguments, and optionally
  `observation_cov(nquery,nquery)` after adding `future_noise_var(nquery)`.
  Future variances may be zero and may differ between query points.
- Invalid fit inputs return status 1; singular/non-positive-definite inducing
  kernels return status 2. Queries return status 1 on invalid input.
- Covariance kernel parameters are supplied, **not estimated**. Hyperparameter
  estimation, unknown mean functions, correlated measurement noise and
  other inducing-point approximations are future candidates.

## Tests and reproducibility

`tools/generate_gp_projected_reference.py` independently constructs the
**full** `n x n` DTC or FITC training covariance in NumPy, takes dense
linear solves and determinants, and checks the joint query posterior; it
does not reuse the Fortran Woodbury formula as its numerical oracle.
126 deterministic scenarios contain 1..3 input dimensions, derivative
observations, arbitrary or selected inducing points, heteroscedastic noise,
and exact-GP equivalence when all training points are inducing points.

Checked-in reference: `test/fixtures/gp_projected_reference.dat`.
Verifier: `test/test_gp_projected.f90` tests likelihood, FITC diagonals,
predictive means, latent/noisy covariance, all-inducing equivalence and
invalid inputs. An additional stress case fits 1,200 observations with
12 inducing points in each approximation without allocating a 1,200 x 1,200
training covariance. Generate and run from the project root:

```
python tools/generate_gp_projected_reference.py
python tools/verify_process_regression_gfortran.py
python tools/verify_process_regression_gfortran.py --all
fpm test --target test_gp_projected
fpm run --example gp_projected_example
```

The existing v0.200.0 exact-GP and ProcessMLE tests are rerun by the
verifier. `--all` compiles every library module and every test and example
source with extra interface and runtime checks, but does not execute all
legacy test programs. An `fpm` executable was not available in the build
environment, so native `fpm` and Windows tests must still be verified on
those systems.

## Suggested next algorithms

Additional *distinct statsmodels algorithms* should take precedence over
hyperparameter optimization or further refinements of existing GP routines.
Before starting another module, compare the existing Fortran exports with
the current statsmodels API to find unimplemented statistical models, tests,
or estimators. Avoid importing large neural-network/ML frameworks merely
for small numerical subroutines.
