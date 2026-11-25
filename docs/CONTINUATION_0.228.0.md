# v0.228.0 — General maximum-likelihood influence diagnostics

## Algorithm and API

Added `src/mle_influence.f90`, an independent Fortran implementation of the
model-generic influence calculations in
`statsmodels.stats.outliers_influence.MLEInfluence`. It complements (rather
than replaces) the existing OLS and GLM influence functions. There is no new
external numerical or optimization dependency.

The public interface is:

```fortran
use statsmodels, only : mle_influence, mle_influence_results
fit = mle_influence(score_obs, information, params, &
    cov_params=covariance, leverage=hat, deriv_mean=dmu, &
    resid=pearson_resid, prediction_se=mean_se)
if (fit%status /= 0) error stop 'MLE influence failed'
print *, fit%cooks_distance, fit%dfbetas
```

`score_obs(n,k)` contains **per-observation log-likelihood scores** at the
full-sample fitted parameters, `information(k,k)` is the **negative full-sample
observed log-likelihood Hessian**, and `params(k)` is the fitted coefficient
vector. All three must share the same full likelihood parameterization.

Let `I` denote the observed information, `s_i` each row score, and
`S = sum_i s_i`. The first-order one-observation deletion approximation is

    d_params(i,:) = I^{-1} (s_i - S) / (1 - h_i),
    params_one(i,:) = params - d_params(i,:).

Here `h_i` is generalized leverage. Supply `leverage(n)` directly, or both
`deriv_mean(n,k) = d E[y_i]/d params` and
`deriv_score_endog(n,k) = d score_obs(i,:)/d y_i`, in which case

    h_i = deriv_mean(i,:) I^{-1} deriv_score_endog(i,:)^T.

When leverage is not supplied and its two derivatives are unavailable, the
`1/(1-h_i)` factor is omitted. Leverage-dependent diagnostics such as
studentized residuals are then unavailable, matching upstream behavior.

The result includes the coefficient covariance, standard errors, approximate
deleted coefficients, `d_params`, `dfbetas`, Cook's quadratic distance divided
by `k`, approximate F(k,df_resid) upper-tail probabilities, joint score
quadratics, and per-coefficient standardized scores. If residuals are supplied,
`resid_studentized = resid / sqrt(1-h_i)`. For optional fitted-mean derivatives,
`d_fittedvalues(i) = deriv_mean(i,:)*d_params(i,:)`; supplying positive
`prediction_se(n)` also enables `d_fittedvalues_scaled`.

With `cov_params`, Cook's distance uses the provided covariance, which need not
be the inverse Hessian (e.g., it may be a robust sandwich estimate).
`bse(k)` can be specified separately for the DFBETAS denominator, reflecting
statsmodels' behavior when the covariance override is supplied. Both covariance
and information matrices must be symmetric positive definite for this
implementation; rank-deficient cases return an explicit nonzero status.

## Verification

`tools/generate_mle_influence_reference.py` creates deterministic reference
fixtures with Python statsmodels 0.14.6. Four model variants are tested:
`Logit`, `Probit`, `Poisson` and binomial `GLM`. Cases include 2, 3, and 4
coefficients, 48–81 observations, robust-covariance override variants, and
both direct and derivative-computed generalized leverage. The Fortran test
compares case-deletion coefficients, DFBETAS, Cook's distance and p-values,
score diagnostics, studentized residuals, and predicted-mean changes.

**48 datasets and 61,696 numerical comparisons passed**, with maximum scaled
absolute discrepancy approximately `1.201e-15`, calculated as
`abs(Fortran-Python)/(1+abs(Python))`. Invalid information, leverage, and
covariance, as well as unavailable-leverage behavior, are tested separately.

Reproduce the Linux checks:

```sh
python tools/generate_mle_influence_reference.py
python tools/verify_mle_influence_gfortran.py --all --jobs 8
fpm build
fpm test --target test_mle_influence
fpm run --example mle_influence_example
```

## Limitations

- The results are **first-order deletion approximations**, not exactly
  refitted leave-one-out MLEs. They are most reliable for well-converged,
  differentiable likelihoods with positive-definite observed information.
- The model developer must supply score contributions, information, and
  any needed derivatives; this module does not fit a likelihood model itself.
- Generalized leverage can be unavailable for non-smooth response models.
  No artificial leverage value is inferred when the required derivatives
  are missing. Near-unit leverage is rejected.
- The Cook F p-values are heuristic for non-Gaussian MLEs; do not regard
  them as exact finite-sample tests. They use `df_resid=n-k` unless specified.
- Constrained or penalized likelihoods, singular Hessians, and exact
  case-deletion refitting are not covered.

## Attribution and licensing

The mathematical definitions follow `statsmodels.stats.outliers_influence`
(BSD-3-Clause). The source code in this module is independently written in
Fortran; no Python source has been copied. The upstream license notice is
retained in `licenses/statsmodels-BSD-3-Clause.txt`.
