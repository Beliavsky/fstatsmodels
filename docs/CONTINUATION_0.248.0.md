# Version 0.248.0: Generalized hurdle count regression

Extends the censored-zero/zero-truncated hurdle count model corresponding to
`statsmodels.discrete.truncated_model.HurdleCountModel`. Either component can
be Poisson or negative binomial with variance `mu + alpha * mu**p` for `p=1`
(NB1) or `p=2` (NB2). The two components have independently selected powers
and dispersion parameters. Both predictors use a log link and the supplied
common offset plus log exposure.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: hurdle_negative_binomial_p_fit, hurdle_results
! x includes a constant; z omits a constant for an estimated NB1 zero process.
type(hurdle_results) :: fit
fit = hurdle_negative_binomial_p_fit(y, x, exog_zero=z, p=1, &
    zero_dist='negbin', pzero=1, offset=offset, exposure=exposure)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%alpha, fit%alpha_zero
print *, fit%p, fit%pzero
```

The alias `hurdle_negative_binomial_p_fit` is the same generic interface as
`hurdle_negative_binomial_fit`, which retains all original arguments in their
original positions; `p` and `pzero` are appended optional arguments. The
`hurdle_poisson_fit` function accepts appended optional `pzero`. As before,
`zero_dist='poisson'` is the default. Specify `zero_dist='negbin'` for a censored
NB gate (default power 2); aliases `'nb1'` and `'nb2'` select their corresponding
powers. When the gate is Poisson, `pzero` is ignored (the result field is 0);
conflicting NB alias and explicit power selections are rejected. The main count
power defaults to 2 in the NB fitter. Result field `p` is 0 for a Poisson main
component, 1 for NB1 and 2 for NB2; `pzero` follows the same convention. `model`
is `hpoisson`, `hnb1` or `hnb2`, independent of the gate distribution. `zero_dist`
is canonicalized to `poisson` or `negbin`. `params` contains the gate coefficients,
optional gate dispersion, count coefficients, optional count dispersion; both
dispersions are reported in their original positive scale. `compare_count_models`
now accepts an additional optional `hurdle_nb1` model alongside `hurdle_nb2`.

All previous covariance types (nonrobust, HC0, HC1, cluster, cluster2), fitted
means, variance, probability, CDF, residual, marginal-effect and bootstrap
methods are retained. Prediction with separate designs requires both designs.
Supply new offsets/exposures explicitly for prediction. The diagnostic
`prob_zero` now correctly uses the censored NB gate probability instead of
`exp(-lambda)` when the gate is NB. Parametric bootstrap simulation and
likelihood callbacks now select both powers. New NB1 configurations have
separate checkpoint model codes; do not assume cross-version checkpoint
compatibility.

## Identification of the NB1 zero component

For underlying mean `lambda=exp(Z*gamma+offset)` and NB1 dispersion `a`, the
censored gate has

```
P(Y=0) = exp(-lambda*log(1+a)/a).
log(-log(P(Y=0))) = Z*gamma + offset + log(log(1+a)/a).
```

The last term is a constant and is confounded exactly with a free gate
intercept. Thus an NB1 censored gate with a constant anywhere in the column
space of `Z` cannot identify both the regression coefficients and dispersion,
even with varying offset/exposure. The fitter detects this via projection of
ones onto `Z` and returns an explicit nonzero status. The count design may
still include an intercept. With no constant in the zero design, the
parameter is estimable if the constrained complementary log-log intercept
is negative and the information is positive definite. A boundary solution
at zero dispersion or a fixed gate dispersion is not implemented. For the
usual intercept-containing gate, a censored Poisson gate represents exactly
the same probabilities after shifting its intercept. A censored NB2 gate
with sufficiently varying means can identify its separate dispersion.

In statsmodels 0.14.6, `HurdleCountModel._initialize` does not pass `pzero`
to `_RCensored`/`NegativeBinomialP`, so specifying `pzero=1` there still fits
an NB2 gate. The Fortran implementation implements the requested NB1 gate
rather than reproducing that behavior. Statsmodels 0.14.6 also does not
support offset/exposure or a distinct gate design for the public hurdle
model. Those Fortran extensions are checked independently.

## Numerical algorithm

The NB shape is `r=mu**(2-p)/alpha`. The ordinary NB-P scalar kernel from
`statsmodels_truncated_negbin` evaluates stable log probabilities, scores
and Hessians, including large-count sums. Write `l0=log(P_base(Y=0))`,
`D=1-exp(l0)`, and `A=exp(l0)/D`. The log-likelihood for a zero count is the
gate `l0`; for a positive count it is the sum of the gate `log(D)` and the
count `log(P_base(Y=y))-log(D)`. For a component score `s0` and Hessian `H0`
of `l0`, the derivatives of `log(D)` are `-A*s0` and
`-A*H0-(A/D)*s0*s0'`. The estimator builds the joint analytic score and
block-diagonal observed information. Per-observation scores are computed
directly rather than by subtracting cumulative sums. Damped BFGS is
followed by analytic Newton polishing and Cholesky inversion. Main-model
starting coefficients use the existing offset-aware Poisson initializer.
The gate and count score cross-products are included in sandwich covariance.

The unconditional mean is `(1-gate_p0)*mu/(1-count_p0)`. The second moment is
`(1-gate_p0)*(mu+mu**2+alpha*mu**p)/(1-count_p0)` for NB, with `alpha=0`
for Poisson. In NB1 the derivative of `log(P0)` with respect to log mean
is `log(P0)`; in NB2 it is `-mu/(1+alpha*mu)`. These expressions propagate
through the marginal-effect and diagnostics routines. Simulation maps NB1
to the equivalent NB2 dispersion `alpha/mu` for each observation.

The solver targets interior positive-dispersion solutions and does not
guarantee a global maximum. It retains the original safe domains
`abs(eta)<=26`, `-12<=log(alpha)<=5`, full-rank designs and both zero and
positive outcomes. Parametric-bootstrap simulation has more restrictive
safe domains. Automatic Poisson-boundary fitting, fixed gate dispersion,
other variance powers and cross-version checkpoint resumption are not
implemented or guaranteed. No new Fortran dependency is needed.

## Reproduce verification

```sh
python tools/generate_hurdlep_reference.py
python tools/verify_hurdlep_gfortran.py --all --regressions --jobs 4
```

With FPM:

```sh
fpm build
fpm test --target test_hurdlep
fpm run --example hurdlep_example
```

The 27 reference datasets cover all nine Poisson/NB1/NB2 combinations.
Independent component optimization uses SciPy log probabilities, digamma
scores, a numerical Hessian of those scores, and independent moment and
probability calculations. Six cases additionally check statsmodels hurdle
component fits; nine NB1 gate cases check a complementary log-log GLM with
an extra intercept and invert its coefficient to obtain the NB1 dispersion.
The test also checks all four NB1/NB2 simulation combinations (100,000
simulated values each), offsets/exposures, HC0 covariance, marginal effects,
identification failures, aliases and model comparison. See
`docs/BUILD_VERIFICATION_0.248.0.md` for actual executed results.
