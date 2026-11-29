# Version 0.246.0: Ordinary generalized negative binomial regression

Adds an independently implemented equivalent of `statsmodels.discrete.discrete_model.NegativeBinomialP` for NB1 (`p=1`) and NB2 (`p=2`). Both use a log mean, `mu=exp(X beta+offset+log(exposure))`, and variance `mu+alpha*mu**p`, with positive dispersion `alpha` estimated jointly with `beta`. The NB shape is `mu**(2-p)/alpha`. Zero counts are allowed. The older truncated-negative-binomial API continues to require observations strictly above a nonnegative truncation threshold.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: negative_binomial_p_fit, negative_binomial_p_results
! y is a default-integer vector, x a real(real64) matrix with observations in rows.
type(negative_binomial_p_results) :: fit
fit = negative_binomial_p_fit(y, x, p=1, exposure=exposure, add_intercept=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%alpha, fit%llf, fit%aic, fit%bic
```

The arguments are `y,x,p,offset,exposure,add_intercept,start_params,max_iter,tol`.
`p` defaults to 2. Offsets are on the log-mean scale; exposures must be positive and are logged internally. If both are supplied their contributions are added. The optional intercept is added only if a constant is absent; starting parameters (when supplied) must include that intercept and the **raw positive** dispersion parameter as the final entry. The optimizer works internally on log dispersion. The default iteration limit is 300 and the default tolerance for the mean internal score is 2e-8.

Result fields include parameters, standard errors, covariance, z and p values, fitted means and variances, response and Pearson residuals, Pearson chi-square, individual log likelihoods and raw-parameter score rows, likelihood, AIC/BIC, degrees of freedom, and convergence diagnostics. Residual degrees of freedom follow the ordinary statsmodels discrete-model convention (`n-k`); information criteria count the estimated dispersion as an additional parameter. The inherited `truncation` value is -1 to designate an ordinary count distribution; `variance_trunc` and `main_mean` alias the ordinary fitted variance and mean. The fitted result provides `predict`, `predict_main`, `variance`, and `predict_prob` methods. Supply the desired offsets/exposures explicitly for prediction; they are not implicitly retained. When the fitting routine inserted an intercept, prediction accepts the original design or the augmented design.

## Likelihood utilities

```fortran
call negative_binomial_p_loglike_score(y,x,params,ll,score,valid,p=1)
call negative_binomial_p_score_obs(y,x,params,llobs,scores,valid,p=1)
call negative_binomial_p_information(y,x,params,info,valid,p=1)
probs = negative_binomial_p_probabilities(x,params,counts,p=1,valid=valid)
```

These routines accept optional offsets and exposures. Supply the full design matrix, including any intercept. They use the raw parameterization `[beta,alpha]`; `info` is the negative observed Hessian, not the expected Fisher information. The probability matrix has shape `(n,size(counts))` and returns zero for negative counts.

## Numerical approach and limitations

The fit uses Poisson IRLS initialization, damped BFGS and a Newton refinement, sharing the existing truncated NB-P fitting infrastructure. The ordinary-count path evaluates scores and Hessians analytically. Scaled gamma ratios, `log1p`, direct dispersion-curvature formulas and Euler-Maclaurin expansions for counts above 512 avoid loss of accuracy and count-length summation. The older truncated path retains its previous likelihood and information calculations. No new external Fortran dependency is introduced.

The current implementation estimates only an interior positive-dispersion maximum and reports nonconvergence for unresolved boundary solutions (in particular when the fitted alpha is below 1e-6). It rejects rank-deficient designs, invalid inputs and all-zero responses, requires more observations than the number of parameters and at least four observations, and uses a finite numerical evaluation domain. It does not estimate the power p, implement powers other than 1 or 2, fit a Poisson-boundary model automatically, or provide robust/cluster covariance or regularization for this new interface. A likelihood derivative can still be evaluated at much smaller positive dispersions than the fit accepts. Wald inference for dispersion near the boundary should be treated with caution.

## Verification

The reference generator uses Python statsmodels 0.14.6, SciPy and mpmath (70 decimal digits for stress cases). Run:

```sh
python tools/generate_negative_binomial_p_reference.py
python tools/verify_negative_binomial_p_gfortran.py --all --regressions --jobs 4
```

With FPM:

```sh
fpm test --target test_negative_binomial_p
fpm run --example negative_binomial_p_example
```

See `docs/BUILD_VERIFICATION_0.246.0.md` for the checks actually run.

## Recommended next development

Extend zero-inflated negative binomial regression to `ZeroInflatedNegativeBinomialP` with NB1 as well as NB2, and reuse the new ordinary NB-P likelihood derivatives for the count component. Preserve the existing ZINB2 interface.
