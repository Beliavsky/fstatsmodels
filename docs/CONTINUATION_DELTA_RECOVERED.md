# Statsmodels-to-Fortran v0.178.0 — Nonlinear delta-method inference

## New statistical algorithm family

Implemented `statsmodels.stats._delta_method.NonlinearDeltaCov` in
`src/delta_method.f90` in **both** FPM variants, using portable
Fortran 2018 and the existing SciFort normal, Student-t and incomplete-gamma
routines. This adds general first-order **delta-method inference for a vector
of nonlinear transformations of estimated regression coefficients**.

The public API is exported by both `use statsmodels` and
`use statsmodels_delta_method`:

- `nonlinear_delta_method(params, cov_params, transform, ...)` and the equivalent
  generic alias `delta_method(...)`;
- `nonlinear_delta_results` with `predicted`, `gradient`, `covariance`,
  `variance`, `std_error`, `conf_int`, `wald_statistic`, `wald_pvalue`,
  `wald_df`, `status` and `message`;
- `delta_transform` and `delta_jacobian` abstract interfaces for callbacks.

`params` is a rank-one real64 vector of length `k`, `cov_params` is `(k,k)`,
`transform(params)` is a Fortran function returning an **allocatable rank-one
real64 vector** of length `m`. An optional `jacobian(params)` function returns
an allocatable matrix `(m,k)`. If omitted, a **fourth-order, five-point
central difference** approximation computes the Jacobian with a configurable
relative step (`step` default `1e-4`). For a transformation f with Jacobian J,
this implements the usual delta-method covariance `J cov_params J**T`.

`alpha` controls two-sided intervals (default `0.05`); optional `use_t=.true.`
and positive `df` request Student-t critical values; the default is normal.
`var_extra(m)` adds independent variance to the **confidence/prediction interval
only**, not to the underlying delta covariance or Wald statistic. Passing
`null_value(m)` requests the joint Wald test of `f(params)=null_value`, with
`m` degrees of freedom and asymptotic chi-square p-value. In the joint test,
Cholesky solves the transformed covariance system without needing LAPACK.
Invalid shapes, nonfinite inputs, negative variances, nonsymmetric covariance,
missing/invalid t degrees of freedom, and singular transformed covariance
when a Wald test is requested cause `status /= 0` with a descriptive message.

## Minimal example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : nonlinear_delta_method, nonlinear_delta_results
! See example/delta_method_example.f90 for rate_ratio and rate_ratio_jacobian.
real(real64) :: params(2), cov(2,2)
type(nonlinear_delta_results) :: result
params = [0.8_real64, 0.3_real64]
cov(1,:) = [0.04_real64, 0.008_real64]
cov(2,:) = [0.008_real64, 0.02_real64]
result = nonlinear_delta_method(params, cov, rate_ratio, &
    jacobian=rate_ratio_jacobian, null_value=[1.0_real64])
if (result%status /= 0) error stop 'Delta method failed'
print *, result%predicted, result%std_error, result%conf_int
```

## Validation

The deterministic reference fixture from `tools/generate_delta_method_reference.py`
is built with **Python statsmodels 0.14.6**. It covers **240 datasets** across:

1. Nonlinear ratios;
2. Exponential and hyperbolic-tangent transforms;
3. Polynomial products and logarithms;
4. Logistic and mixed polynomial/logarithmic transforms;
5. Linear and nonlinear multivariate transforms.

Both analytic and numerical Jacobians are tested. Each reference has full
transformed covariance, variances, standard errors, normal or Student-t
confidence intervals, optional extra interval variance, and a joint Wald
statistic and p-value. Cases vary in the number of parameters, the output
dimension, significance level and covariance matrix. The test also covers
invalid inputs and tiny but positive-definite covariance matrices.

Using **GNU Fortran 14.2.0**, both variants passed **240/240 datasets and
13,525 numerical/validation checks**. The maximum scaled difference was
**1.67602e-11** in each variant (including numerical derivative tests).

Strict flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=bounds -O0`. **134/134** portable library sources and **135/135**
BLAS/LAPACK library sources compiled or were reused from verified unchanged
objects, with the new/modified sources recompiled. **377/377** example/test
source files in each variant compiled or reused. Both new examples/tests and
retained Oaxaca, panel/sandwich covariance, moment conversion, OLS, Type I/II/III
and repeated-measures ANOVA, recursive OLS, diagnostics, goodness-of-fit,
proportion and Poisson-rate test suites passed.

To reproduce from either package root:

```sh
python tools/generate_delta_method_reference.py
python tools/verify_delta_method_gfortran.py --all
```

For faster verification, pass an existing precompiled object directory as the
first argument to the verification command. The BLAS/LAPACK variant links
against `-llapack -lblas`. Native **Windows `fpm build` was not run** because
FPM is unavailable in the verification environment.

## Scope, limitations, and recommended next work

- The implementation computes **first-order asymptotic delta-method** inference,
  not bootstrap or higher-order corrections. Standard errors are conditional
  on the supplied parameter covariance matrix and Jacobian.
- Numerical differentiation is real finite differences; unlike Python's
  preferred complex-step approximation it can suffer cancellation for highly
  ill-scaled functions. Supplying an analytic Jacobian is preferable there.
- The transformation callback returns a rank-one array, even for a scalar
  transformation. A caller can return `[value]` for a scalar result.
- Joint Wald tests require a full-rank positive-definite transformed covariance.
  Exact singular covariances return a status rather than a pseudoinverse result.
- Future work should target an additional previously unimplemented statsmodels
  estimator or test family, not further refine existing delta-method routines.
