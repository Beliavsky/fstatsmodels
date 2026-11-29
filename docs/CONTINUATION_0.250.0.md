# Version 0.250.0: Probit inflation for count regression

This checkpoint extends the existing zero-inflated count-model implementations
corresponding to `statsmodels.discrete.count_model` in statsmodels 0.14.6.
ZIP, NB1, NB2, GP1 and GP2 all support the optional `inflation="probit"`
argument. The default is `inflation="logit"`; previously valid positional and
keyword calls remain valid. The count-model link remains logarithmic.

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: zero_inflated_poisson_fit, zero_inflated_results, &
    zero_inflated_negative_binomial_p_fit, zero_inflated_generalized_poisson_fit, &
    zigp_results, count_marginal_effects
integer, parameter :: dp=real64
type(zero_inflated_results) :: fit
type(zigp_results) :: gp
type(count_marginal_effects) :: eff
! y contains real integer-valued counts for ZIP/NB; GP takes integer counts.
fit=zero_inflated_poisson_fit(y,x,exog_infl=z,inflation='probit',cov_type='HC0')
if (fit%status/=0) error stop fit%message
eff=fit%marginal_effects(x,z)
print *, fit%params,fit%bse,eff%ame_count,eff%ame_gate
fit=zero_inflated_negative_binomial_p_fit(y,x,exog_infl=z,p=1,inflation='probit')
gp=zero_inflated_generalized_poisson_fit(int(y),x,exog_infl=z,p=2, &
    inflation='probit',cov_type='HC1')
if (gp%status/=0) error stop gp%message
eff=gp%marginal_effects(x,z)
```

`zero_inflated_negative_binomial_fit` and its `..._p_fit` alias have the same
new argument. All fitted objects store the selected link in `%inflation`.
The parameter ordering is unchanged: inflation coefficients, count coefficients,
and (for NB/GP) raw dispersion. `zero_inflated_poisson_fit` additionally accepts
`start_params` for explicitly supplied initial coefficients. Invalid link names
are rejected; spelling is lowercase `logit` or `probit`.

### Analytic likelihoods and covariance

The new public `zero_inflated_poisson_loglike_score` mirrors the NB-P
`zero_inflated_negative_binomial_p_loglike_score` interface, except that there
is no power argument or dispersion coefficient. It returns total log likelihood,
analytic score, validity, and optionally observation scores, observation log
likelihoods, and the negative observed Hessian. Both take the final optional
`inflation` argument. Full designs are required; these evaluation routines do
not insert intercepts. Offsets and exposure are accepted.

`zigp_loglike_score` now accepts `inflation`, `score_obs`, and `ll_obs` after its
previous arguments. `zigp_information` and `zigp_probabilities` accept an
optional trailing `inflation`. The GP result gains `cov_params_nonrobust`,
`score_obs` (when robust), and `cov_type`. GP supports `nonrobust` (default),
`HC0`, or `HC1`; HC1 multiplies HC0 by n/(n-m), counting all m parameters.
Existing ZIP/NB covariance options, including clustering, are preserved.

For gate predictor t, let p=F(t), q=F(-t) and let s1,s0 be the first
derivatives of log(p),log(q). Let I1,I0 be their negative second
derivatives. For probit, F=Phi, s1=phi(t)/Phi(t), s0=-phi(t)/Phi(-t),
Ij=sj*(t+sj). In logit, s1=q, s0=-p, and I1=I0=p*q. For a zero observation,
u and w denote the posterior structural-zero and count-component probabilities.
The gate score is u*s1+w*s0, and its information is
u*I1+w*I0-u*w*(s1-s0)^2. The mixed gate/count information is
u*w*(s1-s0) times the count-component score. Nonzeros have u=0,w=1.
This applies the same mixture calculus to all three count families. For NB,
the internal dispersion coordinate remains log(alpha); external scores and
information use raw alpha.

Normal log-CDF calculations use erfc and a Mills-ratio asymptotic expansion
below -36, avoiding clipped probabilities or underflow in likelihood evaluation.
Count-component probability predictions use F(-t) rather than 1-F(t), and
ZIP/NB logpmf uses the log count-component probability directly. Returned
CDFs and total zero probabilities can still round to one in double precision.
The original admissible likelihood search ranges remain in force (absolute gate
predictors at most 38 for ZIP/NB, 40 for GP). Tiny probabilities can underflow
in ordinary probability space; log likelihoods remain available in this range.

### Predictions, margins, and bootstrap

All previously available predictions now use the fitted link. For the overall
mean E[Y]=mu*F(-t), the gate-predictor derivative is -mu*f(t), where f is the
normal or logistic density. The count-predictor derivative is E[Y]. Existing
ZIP/NB marginal-effect calculations and delta-method inference respect the link.
The GP result now also has `%marginal_effects`, with analytic Jacobians and
joint-count/gate mappings through `joint_count_columns` and `joint_gate_columns`.

ZIP/NB restricted wild and parametric LR callbacks use the fitted link, and
`count_simulate_model` accepts a final optional `inflation` for ZIP/NB. Existing
hurdle simulation is unchanged. Probit checkpoint cache keys use distinct
model IDs; logit checkpoint identifiers are unchanged. GP does not yet have
clustered covariance or the ZIP/NB bootstrap suite. Checkpoint resume for the
new link was not tested in this checkpoint.

## Verification

Run `python tools/generate_inflation_probit_reference.py` with NumPy, SciPy,
statsmodels and mpmath to regenerate the reference file, or use the included
fixture. The independent mixture optimizer uses the base-model analytic score
and stable normal/logistic log probabilities, and verifies the result against
statsmodels initialized at the independent optimum. The reference information
is obtained by fourth-order differentiation of that independent score.
High-precision scalar likelihood, score, and Hessian references use mpmath
with 100 decimal digits. The new test includes 20 probit and 10 logit fitted
models, 30 stress cases, HC0 covariance, marginal effects/standard errors,
default gate equivalence, a ZIP probit parametric LR bootstrap, predictions
at gate predictor +10 and a 100,000-observation simulation check.

```sh
fpm build
fpm test --target test_inflation_probit
fpm run --example inflation_probit_example
python tools/verify_inflation_probit_gfortran.py --all --regressions --jobs 4
```

See `BUILD_VERIFICATION_0.250.0.md` for results and limitations.

## Suggested next algorithm

Implement penalized unconditional multinomial logistic regression, extending
`statsmodels.discrete.discrete_model.MNLogit.fit_regularized`. Reuse the existing
analytic multinomial likelihood and the proximal Newton elastic-net infrastructure
from conditional regression; support LASSO, ridge and mixed penalties, and
optional selected-model refitting.
