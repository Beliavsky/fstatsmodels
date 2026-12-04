# v0.410.0 — Generalized constrained GLM prediction aggregation

## API

`glm_general_constrained_results%get_prediction_statistic` returns the same
`glm_prediction_results` type as ordinary GLM prediction inference. The
specialized `get_prediction` method and its return type remain unchanged.
All seven GLM families and their translated links are supported.

```fortran
fit = glm_fit_constrained_general(y, x, r, q, &
    family='poisson', link='log', add_intercept=.true.)
pred = fit%get_prediction_statistic(newx, which='mean', average=.true.)
print *, pred%predicted, pred%se, pred%lower, pred%upper
```

The new method accepts `x`, `offset`, `exposure`, `alpha`, `which`,
`average`, `agg_weights`, and `statsmodels_compat`. The default statistic is
`mean`. The other choices are `linear` and `var_unscaled` (the family variance
function without dispersion or analytic weights). Prediction design, intercept,
offset and exposure conventions are the same as the existing constrained
prediction methods. Aggregation is `sum(w*f)/n` without automatic weight
normalization; omitted aggregation weights are one. All three quantities can
be averaged, including the linear predictor (a convenience extension).

Point estimates use the original full predictor, including the particular
solution. If `Z` is the null-space basis of the equality restrictions, the
Jacobian with respect to the estimated free parameters is `J_full Z`. The
returned `jacobian` is in these free coordinates; its number of columns is
`df_free`, not the original coefficient count. Variances are calculated using
the free-coordinate covariance. In particular, fully fixed fits have zero
parameter uncertainty and zero-column Jacobians. The existing prediction
engine accepts an appended optional `linear_predictor` argument for this
use: it supplies the predictor at which values and derivatives are evaluated,
while `x` supplies the derivative design. It cannot be combined with `offset`.

Inference conventions match the ordinary GLM engine: in compatibility mode,
individual conditional means and linear predictions use residual df if
Student-t is enabled, while aggregated means and unscaled variance predictions
use normal intervals. `statsmodels_compat=.false.` applies the fitted
reference distribution consistently, including cluster-adjusted df when
present. Individual mean predictions also have inverse-link confidence
intervals, subject to valid link domains. Aggregated predictions have
delta-method intervals, not individual future-outcome prediction intervals.

## Verification

The reference generator uses independent constrained-fit fixtures (102
partially and 136 fully constrained datasets). It constructs full-coordinate
point estimates and delta-method covariance using the reference coefficients
and covariance; 1,666 configurations are also checked directly against
statsmodels 0.14.6 prediction results. The two aggregated linear-predictor
configurations per dataset are checked independently because upstream ignores
those aggregation keywords. The generator reproduced its fixture byte for byte.

The GNU Fortran 14.2 runtime-checked build compiled all 255 library source
units. The new test passed 2,142 reference configurations and 2,142 additional
Student-t configurations using explicit reference-distribution metadata,
59,755 numerical comparisons, maximum scaled error 1.72846657e-7. This
includes free-coordinate Jacobians, compatibility with the legacy prediction
method, training predictions, exposure/offset equivalence, invalid weights,
fully fixed models, an exactly fixed aggregated linear contrast, and constant
Gaussian variance. All 59 targeted regression programs and 39 examples passed
against the clean static library. The initial verification attempt compiled
all source units but reached the new test before its source had been written;
all tests were subsequently compiled and run successfully using that library.
The cleaned final test source was compiled and rerun separately. FPM, Windows,
optimized builds and the complete historical suite were not tested. The
existing executable-stack linker warning remains.

Reproduce the new fixture with
`python tools/generate_glm_constrained_aggregate_reference.py` and the checked
build with `python tools/verify_glm_constrained_aggregate_gfortran.py`.

## Scope and next priorities

The new method integrates the already translated prediction algorithm into
constrained results rather than adding a distinct upstream numerical algorithm.
Fixed-model inference, linear aggregation and consistent Student-t inference
are previously identified convenience extensions. Remaining upstream GLM
covariance options, especially panel HAC and group-sum HAC, should take
priority over additional convenience features.
