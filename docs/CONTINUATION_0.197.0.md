# Statsmodels-to-Fortran continuation: v0.197.0

Date: 2026-11-20

## Added: Innovations-likelihood estimation for ARMA / ARIMA

`src/innovations_mle.f90` implements a separate, exact Gaussian
**innovations-method maximum-likelihood estimator** for univariate nonseasonal
ARMA models. Optional nonseasonal differencing permits ARIMA(p,d,q) with
d=0,1,2. Its reference is Python statsmodels 0.14.6
`statsmodels.tsa.arima.estimators.innovations.innovations_mle`, with the
following documented scope differences.

The implementation calculates stationary ARMA autocovariances analytically
using the already ported `arma_acovf` routine, and then applies the
Levinson–Durbin innovations recursion to obtain exact one-step prediction
errors and conditional variances. It computes the Gaussian likelihood as the
sum of individual innovation terms. During MLE, the innovation variance is
profiled out analytically. An adaptive Nelder–Mead optimizer works with
reflection-coefficient coordinates, guaranteeing AR stationarity and,
optionally, MA invertibility. It uses Hannan–Rissanen starting estimates
and deterministic alternative starts for more difficult mixed models.

No system linear algebra dependency is introduced.

## Interfaces

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only : innovations_mle, innovations_mle_results, &
    arma_innovations_exact, innovations_likelihood_results

type(innovations_mle_results) :: fit
fit = innovations_mle(y, ar_order=1, ma_order=1, &
    demean=.true., enforce_invertibility=.true., &
    max_iter=900, tol=1.0e-8_real64)
if (fit%status /= 0) error stop 'Innovations MLE failed'
print *, fit%ar, fit%ma, fit%sigma2, fit%llf, fit%aic, fit%bic

! First differences are passed to the same stationary ARMA likelihood.
fit = innovations_mle(y,1,1,difference_order=1)

! Evaluate innovations and exact likelihood at fixed coefficients and variance.
! If sigma2 is omitted, estimate the common innovation variance by ML.
block
    type(innovations_likelihood_results) :: likelihood
    likelihood = arma_innovations_exact(y, [0.4_real64], &
        [0.25_real64], sigma2=1.0_real64)
    if (likelihood%status /= 0) error stop 'Likelihood failed'
    print *, likelihood%innovations, likelihood%innovation_variance
end block
```

The MLE result returns `ar`, `ma`, `sigma2`, `mean`, `llf`, `aic`, `bic`,
`innovations`, `innovation_variance`, the original and effective sample
lengths, differencing order, iteration/evaluation counts, `converged`,
`status`, and a diagnostic message. All dummy arguments have explicit `intent`.

`arma_innovations_exact` optionally subtracts the sample mean (`demean`,
default false). When a positive `sigma2` is supplied, it computes the ordinary
fixed-variance likelihood. Otherwise it profiles out `sigma2`. Its returned
`innovation_variance` is the **physical prediction-error variance**, whereas
statsmodels 0.14.6's `arma_innovations` output `innovations_mse` is normalized
by `sigma2`.

## Numerical verification

A fixed-seed Python generator (`tools/generate_innovations_mle_reference.py`)
records 96 independent exact-likelihood examples over all AR and MA orders
0–3, several sample sizes, variance scales and nonzero means. The Fortran
reference test compared the 96 innovation vectors, variance vectors and
log-likelihood sums in 14,944 comparisons. The largest **absolute** numerical
difference was 1.14e-13.

Forty-five further fitted-model reference cases include ARMA/ARIMA orders up
to (2,2,2), sample mean removal, and differencing orders 0, 1, 2. All 45
fit tests attain **at least** the Python statsmodels reference log-likelihood
within 0.002. Of those, 43 have matching reference likelihood/coefficients
within the documented test tolerances; two converge to **higher** likelihoods
than Python's default numerical optimizer and thus can have different
coefficients. Including four invalid-input cases, the Fortran test makes
15,128 numerical and validation checks.

Test and example: `test/test_innovations_mle.f90` and
`example/innovations_mle_example.f90`. The complete verifier is
`tools/verify_innovations_mle_gfortran.py`. Run from either package root:

```bash
python tools/verify_innovations_mle_gfortran.py --all
```

The strict source checks are in `BUILD_VERIFICATION_0.197.0.md`.

## Scope and limitations

- Only scalar, **nonseasonal**, linear Gaussian ARIMA(p,d,q) models are
  supported. There are no exogenous regressors, missing observations or
  seasonal polynomial parameters.
- For MLE, p and q must each lie between 0 and 10; the total model order must
  leave an adequate sample. Direct fixed-coefficient likelihood evaluation
  supports larger orders but retains finite-sample covariance checks.
- Differencing is applied first; when `demean=.true.` (the default), the
  differenced sample mean is subtracted rather than jointly estimated by ML.
- The optimizer uses unconstrained reflection coordinates and Nelder–Mead,
  unlike the default BFGS optimization used by Python statsmodels. Local
  optima and near-unit-root parameter boundaries can yield different
  numerical coefficients. Convergence status and iteration limits are exposed.
- The exact Levinson–Durbin likelihood here takes O(n²) floating-point work
  per evaluation; long series may be slower than statsmodels' optimized
  Cython implementation.
- Approximate parameter standard errors, a seasonal model, and the many
  `minimize_kwargs` of Python are not yet translated.
- Native Windows `fpm build` remains untested; verification uses GNU Fortran
  with strict implicit-interface and runtime bounds checking.

## Recommended next algorithms

For new coverage rather than additional optimizer refinement: extend
`statsmodels.tsa.arima.estimators.innovations` to the *non-ML* innovations MA(q)
order-by-order estimator, or implement additional `statsmodels.tsa` algorithms
not yet present in the port.
