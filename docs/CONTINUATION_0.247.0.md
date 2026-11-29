# Version 0.247.0: Generalized zero-inflated negative binomial regression

Adds the NB1 parameterization to the existing ZIP/ZINB2 module, corresponding to
`statsmodels.discrete.count_model.ZeroInflatedNegativeBinomialP`. The two NB
parameterizations use shape `r=mu**(2-p)/alpha`, with positive dispersion `alpha`,
log mean `eta=X beta+offset+log(exposure)`, and logit structural-zero probability
`pi=logistic(Z gamma)`. The mixture distribution has

- `P(Y=0)=pi+(1-pi)*NB(0;mu,alpha,p)`;
- `P(Y=j)=(1-pi)*NB(j;mu,alpha,p)` for `j>0`;
- `E[Y]=(1-pi)*mu`;
- `Var(Y)=(1-pi)*(mu+alpha*mu**p+pi*mu**2)`.

## Public fitting interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: zero_inflated_negative_binomial_p_fit, zero_inflated_results
! y is a real(real64) vector of nonnegative integer counts.
! x and z are full count and inflation design matrices.
type(zero_inflated_results) :: fit
fit = zero_inflated_negative_binomial_p_fit(y,x,exog_infl=z,p=1,exposure=exposure)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%alpha, fit%llf, fit%aic, fit%bic
```

`zero_inflated_negative_binomial_p_fit` is a generic alias for the existing
`zero_inflated_negative_binomial_fit`. The latter's previous arguments are
unchanged, with two optional arguments appended: `p` and `start_params`.
Use `p=1` or `p=2`; omitted `p` selects NB2. The optional starting vector is
on the reported scale `[gamma,beta,alpha]`, including any inserted intercept.
The default inflation design is a single constant, and `add_intercept=.true.`
adds a count-model constant if needed. Offsets and exposures are combined on
the log-mean scale. Supply new offsets and exposures explicitly for prediction.
The new result field `p` is 1 or 2 for ZINB, 0 for ZIP, and `model` is `zinb1`,
`zinb2` or `zip`.

The existing covariance types (`nonrobust`, `HC0`, `HC1`, `cluster`, `cluster2`),
count and inflation marginal effects, PMF/log-PMF/CDF, randomized quantile and
Pearson diagnostics, joint Wald and bootstrap methods are retained. The shared
parametric-bootstrap sampler now uses NB1 shape `mu/alpha` rather than NB2
shape `1/alpha` when appropriate. A distinct checkpoint model code (7) separates
ZINB1 from ZIP, ZINB2 and the hurdle configurations. The model-comparison `zinb`
argument accepts either ZINB1 or ZINB2 and labels it accordingly; it still
accepts only one ZINB fit at a time.

## Public likelihood and derivative utility

```fortran
call zero_inflated_negative_binomial_p_loglike_score(y,x,z,params,ll,score,valid, &
    p=1,offset=off,exposure=expo,score_obs=scores,ll_obs=llobs,information=info)
```

`score`, `score_obs`, `ll_obs`, and `information` are allocatable real(real64)
outputs; the last three are optional. `score_obs` has shape `(n,m)` where
`m=size(x,2)+size(z,2)+1`; information is the negative observed Hessian in
raw parameter coordinates, not the expected information. Use the full count
and inflation design matrices. `valid=.false.` indicates inadmissible input;
outputs are usable only if valid. This routine does not require a fitted model.

## Numerical approach and limitations

The ordinary NB-P scalar kernel from `statsmodels_truncated_negbin` provides
stable likelihoods, first and second derivatives in log-mean/log-dispersion
coordinates, and large-count asymptotic sums. Mixture scores and information
use posterior component probabilities and the mixture covariance term.
The raw dispersion information is calculated directly to avoid subtracting
nearly equal log-dispersion derivatives. Per-row scores are computed directly,
not by differencing cumulative sums. Both ZIP and ZINB-P now use analytical
observed information. NB-P fitting uses offset-aware Poisson initialization,
damped BFGS, and an analytical Newton step near the optimum. Existing ZIP
initialization is retained. No new external Fortran dependency is introduced.

The model is fitted only at an interior positive-dispersion solution; it does
not guarantee a global maximum, fit a Poisson or no-inflation boundary model,
provide probit inflation, estimate the variance power, or implement powers
other than 1 and 2. Evaluation is restricted to `abs(log(mu))<=30`,
`abs(logit(pi))<=38`, and `-12<=log(alpha)<=5`; counts must be nonnegative
integers within half the default-integer maximum. As before, fits require at
least eight observations, more observations than parameters, both zero and
positive counts, and full-rank count and gate designs. For bootstrap simulation
there are additional safe-domain constraints (including `mu<=1e6`). Only
selected bootstrap cases were tested; no cross-version checkpoint compatibility
is claimed. Standard inference can be unreliable near nonidentified or
boundary solutions.

## Verification

```sh
python tools/generate_zinbp_reference.py
python tools/verify_zinbp_gfortran.py --all --regressions --jobs 4
```

With FPM:

```sh
fpm test --target test_zinbp
fpm run --example zinbp_example
```

See `docs/BUILD_VERIFICATION_0.247.0.md` for the actual test results.

## Recommended next development

Extend the existing hurdle-count regression to the full NB-P options in
`statsmodels.discrete.truncated_model.HurdleCountModel`, implementing NB1 for
both the zero-truncated count component (`p=1`) and the censored zero gate
(`pzero=1`). Reuse the existing truncated NB1 and stable ordinary NB-P kernels.
