# v0.223.0 — Extreme-value copulas for dependence in the tails

## New statsmodels algorithm family

`src/extreme_value_copula.f90` adds three bivariate extreme-value copula
families corresponding to `statsmodels.distributions.copula.extreme_value`
and `depfunc_ev` in Python statsmodels 0.14.6:

| Fortran constructor | Statsmodels Pickands transform | Parameters |
| --- | --- | --- |
| `ev_asym_logistic(a1,a2,theta)` | `AsymLogistic` (Tawn 1988) | `0<=a1,a2<=1`, `0<theta<=1` |
| `ev_husler_reiss(lambda)` | `HR` (Hüsler–Reiss 1989) | `lambda>0` |
| `ev_asym_mixed(theta,k)` | `AsymMixed` (Tawn 1988) | `theta>=0`, `theta+3*k>0`, `theta+k<=1`, `theta+2*k<=1` |

Fortran source is independently written; the existing statsmodels BSD-3-Clause
attribution and license are retained. No new external Fortran dependency.

All constructors return an `extreme_value_copula` with a `status` flag and
`message` for bad parameters. The type-bound methods are:

- `call model%pickands(t,a,d1,d2)`: Pickands function and first two derivatives
  for `0<t<1`.
- `model%cdf(u)`, `model%pdf(u)` and `model%logpdf(u)`: bivariate evaluation at
  `u(2)` strictly inside `(0,1)^2`.
- `model%conditional_2_given_1(u)` and `conditional_1_given_2(u)`: conditional
  CDFs, namely the corresponding partial derivatives of the copula CDF.
- `model%upper_tail_dependence()`: coefficient `lambda_U=2-2*A(1/2)`.
- `model%loglik(data)`: log-likelihood for `data(n,2)` pseudo-observations.

`ev_fit_mle(data,family,start_params,max_iter,tol)` performs a transformed,
derivative-free Nelder–Mead search to maximize the copula pseudo-likelihood.
`family` is `husler_reiss` or `asym_logistic`. Starting values are optional;
for Hüsler–Reiss the parameter is optimized on a log scale, and for asymmetric
logistic each parameter uses a logit transform. The result contains the fitted
model, log likelihood, iteration count, convergence flag, and status/message.
**The asymmetric mixed family is evaluation-only in this release.**

Example:

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : extreme_value_copula, ev_asym_logistic
implicit none
type(extreme_value_copula) :: model
model=ev_asym_logistic(0.75_real64,0.9_real64,0.6_real64)
if (model%status/=0) error stop model%message
print *, model%cdf([0.35_real64,0.65_real64])
print *, model%upper_tail_dependence()
```

## Mathematical implementation

Let `x=-log(u)`, `y=-log(v)`, `L=x+y` and `t=x/L`. The extreme-value copula is
`C(u,v)=exp(-L*A(t))` for a convex Pickands dependence function `A`. With
`A1=A'(t)` and `A2=A''(t)` its copula density is

`c(u,v)=C(u,v)/(u*v) * [(A+(1-t)*A1)*(A-t*A1) + t*(1-t)*A2/L]`.

Conditional CDFs follow by differentiating `C` with respect to either argument.
For the asymmetric logistic family, logarithmic sum-exp and power weights
stabilize the asymmetric power mean and derivatives. For Hüsler–Reiss, the
following exact identities prevent catastrophic cancellation when densities
are extremely small:

- `A+(1-t)A' = Phi(lambda-g)`;
- `A-t*A' = Phi(lambda+g)`;
- `g=log((1-t)/t)/(2*lambda)`.

This stabilization is particularly important when one margin is near zero and
the other near one. Reference-generation code also applies the stable formula
in that region because direct double-precision evaluation in Python statsmodels
can lose several significant figures in the log density.

## Reproducible numerical validation

`tools/generate_extreme_value_copula_reference.py` generates two text fixtures:

- 72 deterministic models with 3,744 evaluation points and 30,035 numerical
  comparisons. The oracle is statsmodels 0.14.6 for general inputs and
  algebraically stable Hüsler–Reiss expressions in poorly conditioned tails.
- Six independently optimized pseudo-MLE cases, with reference objective
  values obtained from SciPy Nelder–Mead and simulated extreme-value copula
  pseudo-observations.

```bash
python tools/generate_extreme_value_copula_reference.py
python tools/verify_extreme_value_copula_gfortran.py --all --jobs 8
python tools/verify_extreme_value_copula_regressions.py
```

Or with FPM:

```bash
fpm build
fpm test --target test_extreme_value_copula
fpm run --example extreme_value_copula_example
```

## Limitations and potential next steps

The implementation is bivariate. No simulation sampler, confidence intervals,
multivariate generalization, singular dependence boundary support, or
asymmetric-mixed-model MLE is provided. Optimizing the three-parameter Tawn
model is nonconvex; fits can depend on starting values and sample size. As for
other copula pseudo-MLEs, valid marginal pseudo-observations are the caller's
responsibility. At finite precision, parameters arbitrarily close to singular
limits (for example Hüsler–Reiss lambda tending to zero) are ill conditioned.

**Recommended next step:** Return to another missing statsmodels algorithm
family rather than further refining these copula implementations.
