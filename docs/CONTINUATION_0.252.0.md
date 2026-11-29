# Version 0.252.0: Multinomial logistic regression marginal effects

This checkpoint extends `statsmodels_mnlogit` with an independently implemented
translation of `statsmodels.discrete.discrete_model.MNLogitResults.get_margeff`
(statsmodels 0.14.6). Ordinary and elastic-net multinomial fits now save the
full training design in `fit%exog`; the existing fit and prediction APIs are
unchanged. Both the type-bound method and the standalone function are public.

## Interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: mnlogit_fit, mnlogit_results, &
    mnlogit_marginal_effects, mnlogit_marginal_effects_results
integer, parameter :: dp=real64
type(mnlogit_results) :: fit
type(mnlogit_marginal_effects_results) :: me
! y(n) has integer labels 0,...,J-1; x(n,k) contains predictors.
fit=mnlogit_fit(y,x,add_intercept=.true.)
if (fit%status/=0) error stop fit%message
me=fit%get_margeff(at='overall',dummy=.true.,alpha=0.05_dp)
if (me%status/=0) error stop me%message
print *, me%regressor_index, me%margeff
if (me%has_inference) print *, me%margeff_se, me%lower, me%upper
! Evaluate at new rows (the inserted constant can be omitted):
me=fit%get_margeff(at='all',atexog=xnew)
print *, me%margeff_obs
```

The standalone equivalent is `mnlogit_marginal_effects(fit, x, at, method,
dummy, count, atexog, alpha)`. The method takes these arguments without `fit`.
All arguments except the fitted model are optional. `x`, if provided, replaces
the stored reference design used to identify nonconstant, binary and count
variables. Otherwise the original fitted design is used. `atexog`, if
provided, specifies the evaluation rows without changing variable type
classification. Matrices may omit the first column only when the original
fitter inserted an intercept. A complete reference design (including variation
in the regressors of interest) is needed for manually constructed fit objects.

`at` choices (lowercase):

- `overall` (default): average each observation's effect, then form the delta
  covariance of that average, not the average of the individual covariances.
- `mean`: evaluate at the column means of the evaluation design.
- `median`: evaluate at the column medians.
- `zero`: set nonconstant reference columns to zero, preserving the actual
  constant column values (not forcing them to one); ignores `atexog`.
- `all`: return observation-specific effects only, without Jacobian or
  inference, as in statsmodels.

Let B include the zero coefficient vector for category zero, and let P be the
softmax probabilities. For predictor h and outcome j, define

    C_hj = B_hj - sum_l P_l B_hl.

The continuous effects are:

    dydx = P_j C_hj       (default)
    eydx = C_hj
    dyex = x_h P_j C_hj
    eyex = x_h C_hj

The log-x transformations use multiplication by x_h, as in statsmodels;
interpretation as a derivative with respect to log(x_h) requires positive x_h.
For `dummy=.true.`, varying reference columns containing only zeros and ones
use the exact 0-to-1 contrast. For `count=.true.`, varying nonnegative integer
columns other than binary columns use half the contrast from x_h-1 to x_h+1
(the actual centered-difference convention in statsmodels 0.14.6, not the
one-unit forward contrast described in its docstring). Count effects at zero
therefore extrapolate to -1. `eydx` differences log probabilities for discrete
variables. As in statsmodels, discrete requests reject `median`, `zero`,
`dyex` and `eyex`, even if no discrete columns are ultimately identified.
Effects for a single dummy are not a joint change of mutually exclusive dummies.

## Results and inference

`regressor_index` contains the 1-based nonconstant column indices in the full
reference design. `regressor_type` gives 0 for continuous, 1 for binary
contrast, and 2 for count contrast. Let r be the number of nonconstant
columns and J the number of categories, including zero. `margeff`,
`margeff_se`, `zvalues`, `pvalues`, `lower`, `upper` have shape (r,J);
`margeff_obs` has shape (n_eval,r,J) and is allocated only for `at='all'`.
`jacobian` has shape (r*J,k*(J-1)). Rows and columns are flattened in Fortran
column-major order: predictors vary fastest, then categories. `margeff_cov`
is the full (r*J,r*J) delta-method covariance, including cross-category and
cross-regressor covariances. Wald limits use `alpha` (default 0.05). Probability
effects and their coefficient gradients sum to zero across all outcome
categories, so the full effects covariance is normally singular.

For non-`all` modes the analytic Jacobian is always provided when the effect
calculation succeeds. With a valid fitted coefficient covariance V, the
routine computes G V G' and normal-theory SEs, two-sided p-values and
confidence intervals. If coefficient covariance is unavailable (e.g.,
penalized-only fitting), it returns point estimates and G with `has_inference`
false. Inference after selected-model refitting is conditional on the selected
model, not adjusted for selection. Zero standard errors give NaN z and p
values. The input covariance must have the correct dimension and finite
entries; negative effect variances beyond numerical roundoff are rejected.
Check `status`, `message`, and `has_inference` before using the results.

## Numerical algorithm and differences from Python

With parameter index (a,l) for coefficient a of nonreference category l,

    dP_j/db_al = P_j (1[j=l]-P_l) x_a
    dC_hj/db_al = 1[a=h](1[j=l]-P_l) - x_a P_l C_hl.

Their product rule gives the exact continuous-effect Jacobian; discrete effects
are differentiated as differences of the two prediction Jacobians. The code
uses centered logits for the softmax and log probabilities, rather than
computing log(exp(logit)/sum(exp(logit))) or dividing by underflowed probabilities.
Pairwise coefficient differences and complementary probability sums reduce
cancellation in dominant categories. No full observation-by-Jacobian tensor
is allocated for averaged effects. Median evaluation uses a private quicksort.
The algorithm is dense and full covariance memory grows with r*J; observation
specific covariance, sparse computation, prediction intervals and uncertainty
from the distribution of covariates themselves are not included.

Statsmodels 0.14.6 broadcasts exog incorrectly for some multinomial `dyex` and
`eyex` cases and has dimension problems in `_derivative_predict` for discrete
changes. The reference generator checks the exact continuous formulas and
finite contrasts, with independently computed complex-step Jacobians, and
compares with statsmodels wherever possible. It yields 480 cases on 12 fitted
models (categories 2 through 5), of which 208 agree directly in both effects
and available covariance, 24 return discrepant upstream results, 224 raise
upstream errors, and 24 use custom evaluation designs. The independent
reference is used for all 480 cases. Additional tests exercise rare-category
underflow, nonunit constants, invalid input, reordered observations and
regularized fits.

## Verification

```text
python tools/generate_mnlogit_marginal_effects_reference.py
python tools/verify_mnlogit_marginal_effects_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_mnlogit_marginal_effects
fpm run --example mnlogit_marginal_effects_example
```

Reference regeneration requires NumPy, SciPy and statsmodels; Fortran builds
and tests use the supplied fixture and do not require Python statistics packages.
See `docs/BUILD_VERIFICATION_0.252.0.md` for the executed checks and limitations.
