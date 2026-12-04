# v0.404.0 — GLM separate-score tests and fitted-result score methods

## Interface

All seven ordinary GLM families and their translated links support
`fit%score_test(exog_extra, cov_type, observed, hypothesis,
statsmodels_compat, scale)` on `glm_results`, `glm_power_results`, and
`glm_negative_binomial_results`. The method evaluates the stored null fit;
it does not refit the model. Generalized linear-constrained results expose
an analogous method, with optional `exog_extra`. If omitted, the constrained
method tests the original equality restrictions. If supplied, it jointly
considers the restrictions and the omitted columns.

```fortran
fit = glm_gamma(y,x,link='log',add_intercept=.true.)
test = fit%score_test(extra,observed=.false.,hypothesis='separate')
print *, test%separate_statistic, test%separate_pvalue

test = fit%score_test(extra,cov_type='HC0')
print *, test%statistic, test%pvalue, test%df

restricted = glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true.)
test = restricted%score_test(observed=.false.)
```

The existing `glm_score_test_general` and `glm_score_test_from_eta` functions
also accept the appended optional `hypothesis` argument (`'joint'` default,
`'separate'` new). The lower-level function additionally accepts optional
`separate_design`, which specifies original design coordinates when the
nuisance and alternative matrices are transformed or overlap. Without it,
separate tests return components in concatenated nuisance/extra order. The
existing canonical standalone APIs retain their original joint behavior.
The result type and score-factor implementation are now in the independent
`statsmodels_glm_score_core` module to avoid circular dependencies; they are
still re-exported through `statsmodels_glm_score` and `statsmodels`.

## Numerical conventions

The upstream `hypothesis='separate'` calculation is `score_j/sqrt(H_jj)`,
where H is the negative Hessian (observed or expected information), and
p-values are two-sided standard-normal tails. This is a componentwise score
standardization, **not** a collection of separately refitted, nuisance-adjusted
one-degree-of-freedom tests. It returns every original design component,
including the fitted nuisance columns. Separate results use
`separate_statistic` and `separate_pvalue`; the scalar joint statistic and
p-value are quiet NaNs, `df=0`, and the joint covariance/rank diagnostics are
not populated (nuisance rank and null score norm are still computed).

Unlike joint testing, separate statistics do not require full-rank positive
definite information: duplicate columns retain their positions, and a zero
or nonpositive information diagonal produces NaN for the corresponding
component. If all components are undefined the routine returns failure.
The tested column is scaled before computing the score and diagonal, to
avoid unnecessarily squaring large design values. Nonrobust covariance is
required for separate tests; robust separate requests return invalid status
instead of silently reverting to a joint test.

The joint path preserves the rank-revealing efficient-score projection,
nonrobust and centered/uncentered HC0 options, and degrees-of-freedom rules
from v0.395.0. The constrained method uses `X Z` as the nuisance design and
`X` (optionally augmented by extra columns) as the alternative, where Z is
the stored null-space basis. Separate scores for that method use the original
X coordinates, not the nuisance basis. Fully fixed models have zero nuisance
columns. The methods use the stored fitted dispersion, unless overridden by
`scale`, and default to the fitted covariance type. Only `nonrobust` and
`HC0` are accepted, matching the supported upstream joint variants. Explicit
`cov_type` overrides the fitted choice. Both information types retain the
zero-frequency limit, grouped-binomial trial counts, offsets and exposure
via the combined fitted offset. The lower-level core continues to reject
nonstationary supplied nuisance predictors.

Regularized results, the legacy canonical constrained result type, the
upstream tuple form of `exog_extra`, and cluster/HAC score covariance are
not implemented by these new methods. The generalized constrained fitter
should be used for constrained result methods.

## Classification

The separate-score calculation and ordinary and constrained fitted-result
score-test interfaces translate upstream statsmodels 0.14.6 functionality.
Joint restriction-plus-added-regressor testing and its separate-component
counterpart are a convenience extension (upstream rejects `exog_extra` on
constrained results), as is support for fully fixed constrained models. These
are not counted as additional upstream statistical algorithms.

## Reproduction and verification

```sh
python tools/generate_glm_score_methods_reference.py
python tools/verify_glm_score_methods_gfortran.py
```

The new fixture reuses the original 102 general-score datasets; it records
independent original-coordinate score references and null-space restriction
references. It includes 170 direct upstream ordinary separate-score and 68
constrained separate-score API comparisons. The latter use the upstream
`statsmodels.base._parameter_inference.score_test` function with explicit
scale, which is not exposed by the 0.14.6 GLMResults wrapper. Zero-frequency
observed curvature is checked independently to avoid upstream's division by
zero. The 68 partially constrained and 34 fully fixed datasets cover all
translated links and multiple general power exponents.

GNU Fortran 14.2.0, `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`: all 253 source units compiled from a
clean directory; 102 datasets, 204 standalone separate, 204 ordinary-method
separate, 204 constrained separate, 204 constrained-plus-extra separate,
68 automatically fitted separate, and 1,224 joint method configurations
passed (10,794 numerical comparisons, maximum scaled error 4.1591e-8).
The fully fixed subset includes 68 constrained separate configurations.
Additional checks cover signed and large column rescaling, duplicate/zero
columns, scale overrides, inherited HC0, explicit covariance override,
and rejection of invalid hypotheses or unsupported covariance.
All 53 targeted regression programs and 33 examples passed using a static
archive of the checked objects. The regression driver initially reached
its test stage before the new test file was created; the test and regression
runs were then completed using those same compiled objects, with the final
expanded score test rerun separately. FPM, optimized builds, Windows and the
complete historical suite were not tested. The existing executable-stack
linker warning and omitted historical QIF fixture remain.

Next: ordinary GLM prediction inference, aggregation and small-sample
Student-t options, including cluster-adjusted inference.
