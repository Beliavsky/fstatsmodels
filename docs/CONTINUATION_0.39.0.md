# v0.39.0 — ZIP and ZINB-2 count regression

Adds **zero-inflated Poisson (ZIP)** and **zero-inflated negative binomial
(ZINB-2)** maximum-likelihood estimators, extending the existing Poisson GLM
and NB2 discrete-count estimators without changing their APIs.

```fortran
use statsmodels, only: zero_inflated_poisson_fit, &
    zero_inflated_negative_binomial_fit, zero_inflated_results

type(zero_inflated_results) :: zip, zinb
! y(n) are integer-valued real(real64) counts; x(n,k), z(n,q) are real(real64).
! x does NOT acquire an intercept unless add_intercept=.true.; z is provided
! explicitly here, including its own intercept column.
zip = zero_inflated_poisson_fit(y, x, exog_infl=z, add_intercept=.true.)
zinb = zero_inflated_negative_binomial_fit(y, x, exog_infl=z, &
    add_intercept=.true.)
if (zip%status /= 0) error stop 'ZIP fit failed'
if (zinb%status /= 0) error stop 'ZINB fit failed'
print *, zip%params, zip%aic
print *, zinb%params, zinb%alpha
print *, zinb%predict(xnew, new_exog_infl=znew)
print *, zinb%predict_prob_zero(xnew, new_exog_infl=znew)
```

If `exog_infl` is **not** present, an intercept-only inflation design is
created automatically, matching Python statsmodels' default. Otherwise
`exog_infl(n,q)` is used exactly as passed, without an implicit intercept.
`add_intercept` applies only to `x`, defaults to `.false.`, and follows the
same constant-detection convention as the existing regression modules.
Optionally pass `offset(n)` and/or **strictly positive** `exposure(n)` to both
fit functions; they enter only the count component as `offset+log(exposure)`.
For prediction on new observations, pass corresponding new offsets/exposures.
If the model was fitted using a supplied inflation design, a new inflation
design must be passed to its prediction methods.

## Parameterization

The model is a two-component mixture:

- `mu_i=exp(x_i beta + offset_i + log(exposure_i))` is the underlying count mean;
- `pi_i=1/(1+exp(-z_i gamma))` is the structural-zero probability;
- `P(Y_i=0)=pi_i+(1-pi_i)*P_count(0|mu_i,alpha)`;
- `P(Y_i=y>0)=(1-pi_i)*P_count(y|mu_i,alpha)`.

ZIP uses the Poisson law, with `P_count(0)=exp(-mu)`. ZINB uses the NB2 law,
`Var(Y_count)=mu+alpha*mu**2` and `P_count(0)=(1+alpha*mu)**(-1/alpha)`,
with `alpha>0` estimated by maximum likelihood. The ZINB implementation
corresponds to statsmodels `ZeroInflatedNegativeBinomialP(p=2)` and supports
**logit**, but not probit, inflation at this stage. The returned parameter
vector follows statsmodels ordering: `[gamma(1:q), beta(1:k), alpha]` for
ZINB and `[gamma(1:q), beta(1:k)]` for ZIP. The optimizer's last ZINB
coordinate is `log(alpha)`; returned `alpha`, its standard error, and covariance
are transformed to the original scale by the delta method.

The unconditional mean and variance are

- `E[Y]=(1-pi)*mu`;
- `Var[Y]=(1-pi)*(mu+(alpha+pi)*mu**2)`, setting `alpha=0` for ZIP.

`zero_inflated_results` provides `params`, `bse`, `cov_params`, `zvalues`,
`pvalues`, `llf`, `aic`, `bic`, `nobs`, `df_resid`, `iterations`,
`gradient_inf_norm`, `converged`, `status`, `message`, and per-observation
arrays `fittedvalues`, `resid_response`, `main_mean`, `inflation_prob`,
`prob_zero`. For new data, its type-bound methods return:

- `predict(...)` — unconditional mean;
- `predict_main(...)` — underlying count mean;
- `predict_inflation(...)` — structural-zero probability;
- `predict_prob_zero(...)` — total probability of an observed zero;
- `variance(...)` — unconditional response variance.

## Optimization, inference, and validation

The independent Fortran likelihood uses log-sum-exp for observed zeros,
analytic gradients, damped BFGS (default `max_iter=500`, score infinity-norm
`tolerance=1e-6`), central differences of the analytic score for the **full**
observed Hessian, and a Cholesky inversion for covariance. It reports a failed
fit rather than a successful status if the optimizer fails or information is
not positive definite. It checks full column rank of both design matrices,
finite predictors/offsets, nonnegative integer counts with at least one
observed zero and positive count, and valid exposure.

Important reference **standard-error discrepancy**: Python statsmodels 0.14.6
`ZeroInflatedPoisson.hessian` sets inflation/count cross-derivative blocks to
zero for ZIP, despite those derivatives generally being nonzero. As a result,
statsmodels' ZIP `bse` can differ from the inverse of the *full* observed
Hessian. This implementation retains the cross blocks; ZIP standard errors in
`test/test_zero_inflated.f90` are compared against independently evaluated
**numerical derivatives of the total log-likelihood** (using
`statsmodels.tools.numdiff.approx_hess` in the reference script), not
statsmodels' truncated analytic ZIP Hessian. For ZINB-2, the inverse observed
Hessian results agree with Python statsmodels 0.14.6's reported standard errors.

Unpenalized ZIP/ZINB maximum likelihood may be ill-identified when there is
little excess zero inflation, NB2 dispersion approaches the Poisson boundary,
model regressors nearly separate observed zero/nonzero outcomes, or the design
is rank deficient. Optimization may converge to a local maximum; there is no
multi-start global guarantee. No `p=1` NB-P law, probit inflation, robust or
clustered covariance, observation weights, regularization, or automated model
comparison is currently implemented. The ZINB dispersion score uses a finite
sum for each integer observed count and is not optimized for very large counts.

## Verification

`tools/reference_zero_inflated.py` (Python statsmodels 0.14.6, NumPy, SciPy)
regenerates seeded ZIP/ZINB count data and numerical references. The Fortran
fixture `test/test_zero_inflated.f90` checks **six fits**: ZIP/ZINB with
intercept-only inflation, covariate-dependent inflation, and both offset plus
exposure; as well as coefficients, log likelihood, AIC/BIC, covariance standard
errors, means, zero probabilities, variances, invalid-input statuses, rank
checks, and iteration limits. No Python is required for FPM builds or tests.

```sh
cd statsmodels-fortran-portable  # or statsmodels-fortran (requires BLAS/LAPACK)
fpm build
fpm test
fpm run --example zero_inflated_models
# Without fpm: tools/verify_gfortran.sh
```

New source: `src/zero_inflated.f90`. Exported by `use statsmodels`;
existing `statsmodels_discrete` APIs are unchanged. Both alternative package
trees contain the same zero-inflated module, tests, and example. All new
Fortran algorithms are independently implemented under the package MIT
license; Python statsmodels was used for numeric comparison, not code copying.
