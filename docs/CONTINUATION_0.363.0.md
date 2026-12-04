# v0.363.0: Generalized GLM marginal effects

## Upstream scope

Completes the core `GLMResults.get_margeff` numerical translation for the existing
Gamma, inverse Gaussian and Tweedie log-link GLMs (including estimated-power
Tweedie). The common evaluator also supports coefficients fitted elsewhere using
identity, reciprocal, inverse-squared and square-root links, in addition to the
existing log, logit and probit links. See the upstream
[GLMResults.get_margeff](https://www.statsmodels.org/v0.14.6/generated/statsmodels.genmod.generalized_linear_model.GLMResults.get_margeff.html)
and [inverse-link derivatives](https://github.com/statsmodels/statsmodels/blob/main/statsmodels/genmod/families/links.py).
This is upstream functionality, not a new independent statistical method.

## API

```fortran
use, intrinsic :: iso_fortran_env, only: dp=>real64
use statsmodels, only: glm_gamma_log, glm_power_results, &
    glm_mean_marginal_effects, glm_mean_marginal_effects_results

type(glm_power_results) :: fit
type(glm_mean_marginal_effects_results) :: me
fit = glm_gamma_log(y, x, add_intercept=.true.)
me = fit%get_margeff(at='overall', method='dydx')
if (me%status == 0) then
    print *, me%margeff
    if (me%has_inference) print *, me%margeff_se
end if
```

`glm_mean_marginal_effects(params,x,link,cov_params,inserted_intercept,at,method,
dummy,count,atexog,alpha,offset,exposure)` is exported through `statsmodels`.
The result type is an alias for the existing binary marginal-effects result;
its six-character `link` field stores `ident`, `inv`, `invsq`, or `sqrt` for
new links (or the unchanged `log`, `logit`, `probit`). Accepted input names
include `identity`, `inverse`/`inverse_power`, `inverse_squared`, and `sqrt`.
Reciprocal links require a positive linear predictor; square-root requires a
nonnegative one (strictly positive for log-mean transforms). The identity
link permits negative predictions for untransformed effects but not for
log-mean effects. Domain-invalid inputs return nonzero status.

For the power-family fitted result, training exog and the combined linear
offset are saved. The stored offset is used when there is no explicit reference
or evaluation design or offset/exposure; for a new design, fixed offsets default
to zero unless supplied. Exposure must be positive and is permitted only for log
links. `atexog` replaces the evaluation design (not Python's dictionary API).
`add_intercept` insertion and constant-column exclusion match prior margins.
Modes: `overall`, `mean`, `median`, `zero`, `all`. Methods: `dydx`, `eydx`,
`dyex`, `eyex`. Dummy contrasts use 0 and 1; count contrasts use the centered
one-unit difference. `at='all'` returns observation-level effects only.

Regularized power-family results inherit the method. No ordinary covariance
is returned for a penalized fit without refitting. A refit with available
covariance returns conditional selected-model inference, **not** inference
adjusted for model selection.

## Numerical method

For F the inverse link, the continuous effect is beta_j F'(eta), with an
additional x_j multiplier for log-x transforms. For log-y effects replace F
by log F. The Jacobian includes the derivative of beta_j and the contribution
of F''(eta) times the entire design row. Finite differences of F at discrete
predictor contrasts use the difference of the corresponding parameter
gradients. Averaged effects have covariance J Cov(beta) J^T. The existing
stable log-link discrete contrasts are reused, including fixed offsets/exposures.
No numerical differencing of the Fortran parameters is needed.

## Verification

`tools/generate_glm_mean_margins_reference.py` generates 54 fitted Python GLM
reference datasets, 2,052 configurations, 1,032 direct statsmodels `get_margeff`
comparisons and 369 alternate evaluation designs. Independent complex-step
Jacobians cover both offset and exposure cases that the upstream method does
not directly support. The new test performs 357,559 checks, including 912
fitted-result comparisons, regularized/refit behavior, invalid domains and a
100,000-observation case. Both checked and affected-module optimized builds
passed; maximum scaled reference discrepancy 1.27e-12, fitted-result discrepancy
8.05e-7 (includes GLM coefficient-estimation differences).

Seven older regression programs passed in both configurations: GLM, power GLM,
regularized power GLM, Tweedie power, binary margins, count-mean margins, NB2 GLM.
The six older reference fixtures needed by these tests are restored. GNU Fortran
14.2, Python statsmodels 0.14.6, NumPy and SciPy were used. The five affected
Fortran modules were rebuilt; unchanged objects from the previous library build
were reused. FPM was unavailable; the full historical suite was not rerun.

Reproduce with `python tools/verify_glm_mean_margins_gfortran.py` (clean build),
optionally with `--optimized`. The standalone evaluator does not add new
non-log fitting algorithms. Other links, frequency/variance-weighted averaging,
Python dictionary overrides, and model-selection-adjusted inference remain out
of scope. Offsets/exposures extend existing Fortran conventions beyond the
upstream `get_margeff` restrictions, rather than introducing a separate estimator.

Next upstream priority: two-sided exact `binom_test` confidence interval
inversion. Supplementary extensions remain deferred.
