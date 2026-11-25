# v0.207.0 — Left-truncated negative-binomial P regression

This release adds a self-contained Fortran implementation of Python statsmodels
`statsmodels.discrete.truncated_model.TruncatedLFNegativeBinomialP`, extending
the standalone Poisson regression of v0.206.0 to **overdispersed count data**.
Both NB-1 (`p=1`) and NB-2 (`p=2`) are implemented. No Python code or source
from other projects was copied; there are no new runtime dependencies.

## Statistical model

For observation `i`, let

```text
mu_i   = exp(x_i^T beta + offset_i + log(exposure_i))
Var(Y_i) = mu_i + alpha * mu_i**p       alpha > 0; p = 1 or 2
r_i    = mu_i**(2-p) / alpha
z_i    = mu_i / (r_i + mu_i)
P_base(Y=y) = Gamma(r_i+y)/(Gamma(r_i)*y!) * (1-z_i)**r_i * z_i**y
P(Y=y | Y>t) = P_base(Y=y) / P_base(Y>t) for y>t; 0 otherwise
P_base(Y>t) = I_{z_i}(t+1,r_i)
```

`I_z(a,b)` is the *regularized incomplete beta function* provided by the
bundled SciFort implementation; it computes the survival probability without
subtracting a CDF close to 1. The analytic likelihood score includes the
derivative of the excluded probability mass `Y<=t`. For inference, an
observed information matrix is computed with fourth-order centered
finite differences of the analytic score. Positive dispersion is enforced by
optimizing `gamma = log(alpha)` via BFGS and a damped Newton refinement.
The final coefficient covariance is transformed back to the **raw alpha**
parameterization with the delta method.

Prediction includes exact conditional first and second moments. The
factorial-tail identities with `r=r_i`, `z=z_i`, `S_j(a)=P(NB(a,z_i)>j)` are

```text
E[Y | Y>t] = mu * S_(t-1)(r+1) / S_t(r)
E[Y(Y-1) | Y>t] = mu**2*(1+1/r)*S_(t-2)(r+2)/S_t(r)
Var[Y|Y>t] = E[Y(Y-1)|Y>t] + E[Y|Y>t] - E[Y|Y>t]**2
```

The implementation does not confuse the base mean `mu` with the mean of the
truncated distribution.

## Public API

`src/truncated_negbin.f90` defines `module statsmodels_truncated_negbin`, and
all entry points are exported by the umbrella `use statsmodels`:

```fortran
use statsmodels, only : truncated_negbin_fit, truncated_negbin_results, &
    truncated_negbin_loglike_score, truncated_negbin_information, &
    truncated_negbin_probabilities

type(truncated_negbin_results) :: fit
fit = truncated_negbin_fit(y, X, p=2, truncation=1, &
                           offset=log_offset, exposure=exposure, &
                           add_intercept=.true.)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params        ! beta, followed by positive alpha
print *, fit%bse, fit%cov_params, fit%zvalues, fit%pvalues
print *, fit%llf, fit%aic, fit%bic, fit%gradient_inf_norm
print *, fit%fittedvalues, fit%variance_trunc, fit%main_mean
print *, fit%predict(Xnew)                   ! Conditional count means
print *, fit%variance(Xnew)                  ! Conditional count variances
print *, fit%predict_main(Xnew)              ! Untruncated means
print *, fit%predict_prob(Xnew, [2,3,4,5])  ! Conditional PMF
```

`y(n)` is integer, `X(n,k)` has observations in rows, `p` is 1 or 2 (default
2), and `truncation=t>=0` requires *every observed count to be strictly
greater than t*. The default design must already include an intercept;
`add_intercept=.true.` inserts one if required. Prediction accepts either
the original design or the augmented design. `offset(n)` and `exposure(n)`
are optional. Exposure is strictly positive and contributes
`log(exposure)` to the linear predictor. New-data predictions require
new-data offsets/exposures if used. The `start_params(k+1)` argument is on
the **raw dispersion** scale `[beta..., alpha]`. The `max_iter` default is
300 and the mean-score tolerance `tol` defaults to `2e-8`.

Direct evaluation routines are:

```fortran
call truncated_negbin_loglike_score(y, X, params, llf, score, valid, &
    p=2, truncation=1, offset=log_offset, exposure=exposure)
call truncated_negbin_information(y, X, params, information, valid, &
    p=2, truncation=1, offset=log_offset, exposure=exposure)
probabilities = truncated_negbin_probabilities(X, params, counts, &
    p=2, truncation=1, offset=log_offset, exposure=exposure, valid=valid)
```

Unlike truncated Poisson, **the observed NB information depends on the
observed counts** and therefore requires `y`. The score and information
returned by these entry points are on the `[beta, alpha]` scale.

## Numerical reference tests

- `tools/generate_truncated_negbin_reference.py` creates 36 deterministic
  reference datasets: p=1 or p=2, cutoffs t=0..3, two or three regressors,
  mixed offsets and exposures and inserted intercepts. It computes the
  conditional likelihood using statsmodels 0.14.6, independently derives
  the gradient from the NB PMF and excluded count mass, and obtains the
  observed Hessian by differentiating the independent gradient.
- **Important statsmodels compatibility detail:** statsmodels 0.14.6 has an
  incorrect truncated NB-P gradient for p=1. Its score of `Y<=t` terms
  uses the default NB parameterization. This was corrected in the 0.15.1
  release. The Python statsmodels 0.14.6 *likelihood*, not that flawed
  p=1 score, is used as the reference objective. The independent analytic
  score is cross-checked against statsmodels' score where p=2.
- `test/test_truncated_negbin.f90` passes 36 datasets and **99,387** numeric
  comparisons, including fitted coefficients, standard errors and
  covariance, observed information, score, likelihood, fitted/conditional
  means, variances, count PMF, AIC/BIC, and single-row predictions. It tests
  equivalence of exposure and log offset, user-supplied starts, rank checks,
  invalid dispersion, truncation, and non-finite predictors.
- `example/truncated_negbin_example.f90` exercises a deterministic NB-2 fit.
- `tools/verify_truncated_negbin_gfortran.py` compiles and runs the new tests
  and example without FPM. Its `--all` option also compiles all other source
  and test/example units, but does not run the entire legacy test suite.

```text
python tools/generate_truncated_negbin_reference.py
python tools/verify_truncated_negbin_gfortran.py --all
fpm build
fpm test --target test_truncated_negbin
fpm run --example truncated_negbin_example
```

## Limitations

The optimizer is a maximum-likelihood point estimator. It currently requires
positive finite dispersion, independent integer observations above cutoff,
full-column-rank design, nondegenerate observed information, finite predictors
and positive exposures. The cutoff is limited to 1000. Very small alpha
approaching the Poisson boundary, very heavy tails, and extreme truncation
may cause nonconvergence; the result then reports a nonzero status and
message. There are no formula interfaces, observation or probability
weights, L1-regularized fits, or robust/clustered covariance estimates.
The implemented power values are **only** p=1 and p=2.

## Next suggested distinct statsmodels algorithm

Implement another not-yet-ported statsmodels model family, or consider
`TruncatedLFGeneralizedPoisson` if the standalone truncated count family
is being completed. Do not prioritize numerical refinements of the existing
NB/Poisson estimators over adding missing statistical algorithms.
