# Statsmodels-to-Fortran v0.189.0 — DiscretizedModel maximum likelihood

## New algorithm

Added `statsmodels.distributions.discrete.DiscretizedModel` to both Fortran FPM
variants, as `src/discretized_mle.f90` (module
`statsmodels_discretized_mle`). The umbrella module `statsmodels` re-exports
`discretized_model_fit`, `discretized_model_loglike` and
`discretized_model_fit_results`.

The new routine fits the parameters of a `discretized_count_model` to a vector
of observed nonnegative integer counts by maximizing the log-likelihood

`L(theta) = sum_k n_k * log[S(k + d; theta) - S(k + 1 + d; theta)]`,

where `n_k` is the number of observations equal to `k`, `S` is the survival
function of the continuous base distribution, and `d` is the discretization
offset. The count histogram is computed once for faster repeated evaluation.
A Nelder–Mead simplex searches the original (untransformed) parameter space,
using a penalty for invalid parameters or undefined probability masses.

- Initial free parameters are all `0.5` by default, matching the Python model.
- `maxiter` defaults to 500; `xatol` and `fatol` default to `1e-8`.
- Gamma, Weibull, lognormal and exponential models are supported, together
  with the existing arbitrary CDF/SF callback constructor.
- The scale is estimated by default, after all shape parameters; pass
  `estimate_scale=.false.` to hold it fixed at `distribution%scale`.
- Built-in distribution shape and scale parameters must be strictly positive;
  callback shape parameters may be negative as determined by their callbacks.
- When a model has no free parameters (fixed-scale exponential), it directly
  evaluates the likelihood without invoking an optimizer.

### API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : discretized_count, discretized_model_fit, &
    discretized_count_model, discretized_model_fit_results, &
    count_distribution_results

type(discretized_count_model) :: base
 type(discretized_model_fit_results) :: fit
 type(count_distribution_results) :: predictions

base = discretized_count('gamma', shape=[1.0_real64], scale=1.0_real64)
fit = discretized_model_fit([0,1,2,0,3,2,1,1,4,0], base)
if (fit%status /= 0) error stop 'MLE failed'
if (.not.fit%converged) error stop 'MLE did not converge'
print *, 'shape, scale = ', fit%params
print *, 'llf, AIC, BIC = ', fit%llf, fit%aic, fit%bic
predictions = fit%predict(10)  ! 10 probabilities for counts 0 through 9
print *, predictions%pmf
```

`discretized_model_fit_results` provides `params`, `llf`, `aic`, `bic`,
`nobs`, `iterations`, `evaluations`, `converged`, `status`, `message`,
`estimated_scale`, `distribution`, `has_covariance` and, when available,
`covariance` and `bse` from the inverse of a numerically differentiated
observed information matrix. The result has type-bound `predict(k_max)` and
`get_distr()` methods. The standalone `discretized_model_loglike` returns a
real-valued log-likelihood (negative infinity for invalid input).

A complete runnable illustration is in `example/discretized_mle_example.f90`.

## Reference verification

`tools/generate_discretized_mle_reference.py` produces 60 deterministic
reference datasets containing 7,473 count observations in total. The cases
cover 14 exponential, 16 gamma, 16 Weibull and 14 lognormal models. Selected
gamma and Weibull cases keep scale fixed rather than estimate it. The data
fixture is `test/data/discretized_mle_reference.txt`.

For 46 exponential, gamma and Weibull cases, reference parameter estimates
and log-likelihoods are computed from **statsmodels 0.14.6** with the default
Nelder–Mead optimizer and strict `xtol=ftol=1e-9`. The 14 lognormal cases use
the same SciPy Nelder–Mead objective directly because upstream statsmodels
0.14.6's `DiscretizedCount(stats.lognorm)` constructor conflicts with the
lognormal's `s` shape argument. For fixed-scale gamma/Weibull models, public
`DiscretizedCount.pmf` can return incorrect zeros in statsmodels 0.14.6, so
reference predictions use the underlying `_pmf` equation directly.

`test/test_discretized_mle.f90` checks fitted parameters, likelihoods, AIC,
BIC, predicted probabilities, optional covariance, fixed-scale/no-parameter
cases, invalid inputs and unrestricted callback shape parameters. The test
passes **60/60 cases and 1,493 assertions** in each package variant. Maximum
scaled fitted-parameter difference `3.436179e-08`; maximum scaled
log-likelihood difference `4.184052e-16`; maximum absolute prediction
difference `1.272239e-08`. Numerical covariance matrices are available
for 59 of the 60 reference fits.

The two package variants pass all 13 selected runtime test/example programs
and the all-source compilation check (143 portable library source modules,
144 BLAS/LAPACK library source modules, and 399 test and example source files
in each). GNU Fortran 14.2.0 was used with `-std=f2018`,
`-Werror=implicit-interface`, and `-fcheck=bounds`. Previously verified
unchanged module objects were reused; the new and modified modules were
recompiled. The verification scripts can also compile from scratch.

Reproduce from either variant's root:

```bash
python tools/verify_discretized_mle_gfortran.py --all
```

`--reuse /path/to/verified/object-cache` is optional for faster incremental
verification. The BLAS/LAPACK variant links with `-llapack -lblas`.
A native Windows `fpm build` has not been executed.

## Scope and limitations

- This implementation fits **intercept-only count distributions** (without
  covariates), matching the current upstream DiscretizedModel's lack of exog.
- It does not implement optimizer choices other than Nelder–Mead, or
  analytic scores/Hessians, profile intervals, or weighted counts.
- Standard errors use a central finite-difference Hessian and Cholesky
  inversion. They can be unreliable for nearly unidentified parameters;
  `has_covariance=.false.` flags unavailable matrices.
- Count probabilities for very large values can underflow. Starting points
  that assign zero mass to observed data fail rather than silently yielding
  invented parameter estimates. Specify better `start_params` when needed.
- A nonconverged but finite optimum has `status=0`, `converged=.false.` and a
  diagnostic message. Callers must inspect both fields.
- Nonzero discretization offsets preserve the upstream formulas, including
  its unusual restricted-support behavior for positive offsets. Use zero
  offset for ordinary properly normalized count likelihoods.

## Next work

Continue with another unimplemented statsmodels statistical algorithm family
rather than focusing on optimizer infrastructure for the now-covered
DiscretizedModel estimator.
