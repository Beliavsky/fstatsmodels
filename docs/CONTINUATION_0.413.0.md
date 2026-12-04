# v0.413.0 — Gamma and inverse Gaussian generalized estimating equations

## Numerical functionality

`gee_fit` and `gee_weighted_fit` now accept `family='gamma'` or
`family='inverse_gaussian'`. Both use the log link, not the default link
selected by the corresponding Python family constructor; the equivalent
statsmodels model uses `families.links.Log()` explicitly. The variance
functions are respectively `mu**2` and `mu**3`, and the derivative of the
mean with respect to the linear predictor is `mu` for both families.
The ordinary GEE equations use `D' V^-1 (y-mu)` and sensitivity `D' V^-1 D`,
where `V` is the working covariance excluding the scalar dispersion.
The existing independence and exchangeable cluster kernels are reused,
including the robust sandwich, naive covariance and Mancl–DeRouen
bias-reduced covariance. Dispersion is the Pearson residual sum of squares
divided by `n-p`. The weighted version uses the previously implemented
weighted Pearson scale convention. Offsets and new-design prediction are
supported. The starting coefficient vector for the new families is a
least-squares fit to `log(y)-offset` (weighted when applicable). The fitter
also limits the change in the linear predictor per scoring update. The
existing bounds on the exchangeable correlation enforce positive definiteness.

```fortran
fit = gee_fit(y,x,groups,family='gamma',cov_struct='exchangeable', &
    cov_type='bias_reduced')
print *, fit%params, fit%bse, fit%dep_params, fit%scale
fit = gee_fit(y,x,groups,family='inverse_gaussian',cov_struct='independence')
```

As with earlier GEE interfaces, `x` includes the intercept column if desired.
Responses must be finite and strictly positive. The new log-link calculations
reject predictors outside [-30,30] rather than silently clipping them. The
legacy three families retain their previous defaults and behavior.

## Post-estimation

The existing standalone QIC and fitted-result `qic` methods now handle both
families for unweighted fits. Saturated-normalized exact quasi-likelihood is
minus half the family deviance divided by scale. Gamma half-deviance is
`y/mu - 1 + log(mu/y)` (with a cancellation-resistant series near equality);
inverse Gaussian half-deviance is `(y-mu)**2/(2*y*mu**2)`. The optional
`n_step` path reproduces upstream truncated trapezoidal integration. The
statsmodels trace uses `D'D/scale`; the already available independence trace
uses `D' diag(1/variance) D/scale`. Use a common dispersion when comparing
models. The existing `gee_compare_score_test` and `gee_fit_constrained`
interfaces now also support both new families for ordinary independence and
exchangeable correlations. The constrained fitter continues to work in the
free coefficient coordinates, and its restriction score test uses the
new family moments.

## Weighting and limitations

The existing precision-weight and right-weight options are reused; the
precision-weighted association uses geometric pair weights, not the
problematic upstream weighted exchangeable update. Right-weighted
exchangeable models provide robust covariance only; at a fixed correlation
their coefficient equations match upstream. Precision weighting is an
existing supplementary convention. Weighted QIC and weighted score testing
remain unsupported. All other links, working correlations, negative binomial
and Tweedie GEE, custom dispersion degrees of freedom, separate exposure
arguments and SCAD-regularized fitting for these two families remain pending.
Extreme response units, near-singular designs and boundary association
estimates retain limitations of the existing GEE optimizer. Fully fixed GEE
models are not supported.

## Verification

`tools/generate_gee_positive_reference.py` generates 56 deterministic dense
reference cases (two families, seven weighting/correlation configurations,
four replications). The generator independently solves the cluster estimating
and association equations. It checks 48 fitted configurations against
statsmodels 0.14.6 (fixed association for weighted comparisons; right-weighted
exchangeable comparisons concern coefficients and scale), 48 direct QIC
comparisons, and 16 direct score and constrained comparisons.
`test/test_gee_positive.f90` verifies 176 ordinary/weighted fits, 16
constrained fits, 16 added-regressor and 16 restriction score tests, 144 QIC
comparisons, and 21,404 numerical checks. The maximum scaled discrepancy
`abs(actual-reference)/(1+abs(reference))` is 4.0931193172000146e-12.
Checks include unit-weight equivalence, response-unit scaling by 1e4,
weight scaling by 1e12, row reordering and invalid responses.

GNU Fortran 14.2 compiled all 255 library source units with Fortran 2018,
implicit-interface errors and runtime checks enabled. The 13 prior regression
programs `gee`, `gee_weighted`, `gee_bias_reduced`, `gee_qic`, `gee_nested`,
`gee_unstructured`, `gee_stationary`, `gee_structured_weights`, `gee_ar1`,
`gee_constrained`, `gee_score`, `glm`, and `glm_cov_scaling` passed. The new
positive-response example and the existing correlated GEE example passed.
The pre-existing executable-stack linker warning remains. The older GEE SCAD
and categorical GEE fixtures were not restored or tested. FPM, optimized
builds, Windows, and the complete historical runtime suite were not tested.

To verify with GNU Fortran:

```sh
python tools/verify_gee_positive_gfortran.py
```

This builds the actual library and runs the new regression, three available
smoke regressions and both examples. The optional historical fixture archive
contains ten regenerated reference files (AR1, nested, unstructured,
stationary, weighted, structured weights, bias-reduced, QIC, constrained,
and score). Extract it over the project tree to run the wider targeted suite:

```sh
python tools/verify_gee_positive_gfortran.py --regressions
```

The main reduced and incremental archives include only the new fixture, not
the historical fixture archive, preserving the earlier reduced-size policy.
