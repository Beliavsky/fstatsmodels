# v0.405.0 — Ordinary GLM prediction and aggregation inference

## Scope and public API

`glm_results`, `glm_power_results`, and `glm_negative_binomial_results`
now expose the type-bound method

```fortran
pred = fit%get_prediction(x, offset, exposure, alpha, which, average, agg_weights)
```

All arguments are optional. `x` is the prediction design; the original fitted
training design is used if it is absent. If an intercept was automatically
inserted during fitting, either a full design including the intercept or the
original number of nonconstant columns is accepted. `offset` is an additive
linear-predictor term, and `exposure` is a strictly positive vector whose log
is added (log links only, not binomial). The fitted results store a combined
training offset/log-exposure: that vector is reused only when no new `x`,
`offset` or `exposure` is supplied. Otherwise the explicitly supplied terms
are used, with zero for omitted terms. In particular, to replace just one
part of a training offset/exposure combination, supply both parts explicitly.
This is the existing generalized constrained-result convention; Python stores
the two terms separately and can override either one independently.

The result type is `glm_prediction_results` and the standalone numerical
interface is `glm_prediction_from_params(params,cov_params,x,family,link, &`
`offset,alpha,which,average,agg_weights,variance_power,link_power,nb_alpha)`.
The standalone function takes an explicit complete design, including any
constant column, plus a coefficient covariance. Supply `variance_power` for
Tweedie, `link_power` for a general power link, and `nb_alpha` for the fixed
negative-binomial ancillary parameter (default one). Both public symbols
are exported by `statsmodels`.

```fortran
fit = glm_poisson(y,x,add_intercept=.true.,cov_type='HC0')
pred = fit%get_prediction(newx,which='mean',alpha=0.10_dp)
print *, pred%predicted, pred%se, pred%lower, pred%upper

pred = fit%get_prediction(newx,which='mean',average=.true.)
print *, pred%predicted(1), pred%se(1)
```

The supported statistics are `which='mean'` (default), `'linear'`, and
`'var_unscaled'`. The latter is the family variance function V(mu), not the
variance of an estimated mean and not the dispersion- or precision-adjusted
conditional variance of a future observation. For grouped binomial data,
V(mu)=mu*(1-mu), as in the upstream prediction variance-function API. Fixed
negative-binomial dispersion is included in V(mu); its estimation uncertainty
is not included. All seven previously translated GLM families, all their
named links and the supported general power links are covered.

## Numerical conventions

For each statistic f_i(beta), the analytic Jacobian is the corresponding
inverse-link derivative (and variance-function derivative when necessary)
times the design row. For mean/variance aggregation, the statistic and
Jacobian are averaged before computing the quadratic form. `agg_weights`
are **not** normalized by their sum: the definition is sum(w_i*f_i)/n,
matching statsmodels 0.14.6. For a conventional normalized weighted mean,
rescale weights to have mean one. Negative finite weights are allowed for
contrasts. Supplying weights with `average=.false.` is invalid. Linear
predictor averaging is also supported, although upstream's generic linear
prediction path ignores the averaging keywords. That particular convenience
is separately classified as an extension.

`predicted`, `se`, `var_pred`, and `jacobian` refer to the chosen statistic;
when averaging, the first dimension is one. The covariance quadratic forms
use the full fitted coefficient covariance (including robust covariance if
present) without allocating an observation-by-observation covariance matrix.
`alpha` defaults to 0.05. `delta_lower` and `delta_upper` give normal
confidence intervals on the statistic scale. For individual conditional
means, `lower`/`upper` transform linear-predictor endpoints through the
inverse link and order them, including decreasing links. Invalid endpoint
transforms (including a signed Gaussian inverse interval crossing zero)
are marked by `endpoint_valid=.false.` and quiet NaNs; the point and delta
interval remain usable. For other statistics or averages, `lower`/`upper`
are the delta interval and `endpoint_valid` is false (not applicable).

Prediction inference requires fitted coefficients and covariance. It does
not refit the model and does not automatically incorporate uncertainty in
fixed offsets, exposure or ancillary parameters. It uses the shared
inverse-link domain and numerical bounds from constrained prediction and
influence diagnostics. Invalid shapes, nonfinite inputs and materially
negative prediction variances return a nonzero `status`. Existing `predict`
methods and generalized constrained-result inference retain their interfaces.
Confidence intervals refer to estimated statistics rather than individual
future outcomes; Student-t inference and generalized constrained-result
aggregation remain untranslated.

## Verification

The reproducible reference generator is
`tools/generate_glm_prediction_reference.py` (Python statsmodels 0.14.6).
It reuses the deterministic general-score input fixture and refits 102
weighted/unweighted datasets spanning 34 family/link combinations, with
HC0 covariance in 34 datasets. Independent analytic Jacobians and covariance
quadratic forms are checked against 714 direct upstream prediction results
and 510 valid endpoint confidence intervals. The linear-average cases use
independent analytic results rather than the upstream ignored options.

The Fortran suite `test/test_glm_prediction.f90` checks 918 configurations,
306 HC0 configurations, 510 endpoint intervals, 18 exposure/log-offset
comparisons, training predictions, standalone/method equivalence, invalid
arguments, signed inverse pole detection, signed aggregation weights and
zero-parameter predictions. It passed 30,276 numerical comparisons with
maximum scaled error 6.6178619526832258e-9. Run the clean checked build and
regressions with `python tools/verify_glm_prediction_gfortran.py`. GNU Fortran
14.2 was used. FPM, Windows, optimized builds and the full historical
runtime suite were not tested.

The clean build compiled all 254 library source units. All 54 targeted
regression programs and 34 examples passed using the checked static library.
The existing executable-stack linker warning remains; the reduced archive
still lacks the historical QIF fixture.
