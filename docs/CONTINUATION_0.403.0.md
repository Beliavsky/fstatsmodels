# v0.403.0 — generalized constrained GLM influence diagnostics

## Interface

Successful `glm_general_constrained_results` objects retain the response,
frequency and variance weights, grouped-binomial trial counts when supplied,
and the existing design, combined offset and restriction basis. The new
`get_influence(observed)` method defaults to observed curvature, matching
ordinary `get_influence`. Set `observed=.false.` for expected information.
The new public result type is `glm_constrained_influence_results`.

```fortran
fit = glm_fit_constrained_general(y,x,r,q,'gamma','log',add_intercept=.true.)
influence = fit%get_influence(observed=.false.)
print *, influence%hat_matrix_diag, influence%cooks_distance
print *, influence%dfbetas, influence%params_one
```

The result extends `glm_influence_results` and includes its usual status,
message, fitted means, Hessian weights, leverage, studentized Pearson
residuals, Cook's distance and approximate F tails, coefficient changes,
DFBETAS, one-step deletion coefficient vectors, and linear/response prediction
changes with their standardized versions. The inherited `k_vars` field counts
free coefficients (the denominator of Cook's distance). `k_full` gives the
number of original coefficients; `cov_params`, `bse`, `d_params`, `dfbetas`,
and `params_one` use original coordinates. The component `free` contains the
complete reduced-coordinate influence result. `fixed_params` identifies fixed
coefficients and `fixed_predictions` identifies design rows whose fitted linear
predictors are fixed by the constraints. `status=0` indicates evaluation success;
individual undefined quantities are quiet NaNs as described below. The original
ordinary and canonical constrained interfaces are unchanged.

## Computation and conventions

For restrictions `R beta = q`, use `beta = beta0 + Z theta` and `W = X Z`,
with `Z` the orthonormal null-space basis retained by the constrained fitter.
Run the existing GLM influence calculation on `W`, using the offset
`offset + X beta0`, the fitted dispersion, grouped-binomial trial counts,
observation weights, and the free-coordinate fitted covariance. The one-step
change of `beta` is `Z` times the one-step change of `theta`. Thus the
one-step deleted coefficient estimates satisfy the original equalities,
up to floating-point roundoff. Leverage sums to the number of free
coefficients when the weighted reduced design has full rank. Cook's distance
uses free-coordinate degrees of freedom and curvature, not robust coefficient
covariance. DFBETAS divide by the full-coordinate fitted standard errors;
prediction changes use covariance in the free coordinates. The chosen
model-based or robust covariance is retained for standardization.

The reduced-coordinate predictor includes the fixed coefficient contribution.
Omitting this term from the response-prediction standard error would produce
basis-dependent or even invalid inverse-link results. Accordingly the new
method uses the actual fitted predictor for response standardization, unlike
the implicit offset-free prediction divisor in statsmodels 0.14.6. Ordinary
GLM influence preserves its existing upstream behavior.

Fixed individual coefficients have zero deletion change and NaN DFBETAS.
Rows with a fixed prediction have zero leverage and changes, with NaN scaled
prediction changes. Projected design entries that cancel at floating-point
roundoff are set to zero. Fully fixed models have zero leverage and deletion
changes, ordinary dispersion-standardized Pearson residuals, and undefined
Cook distances, Cook p-values, DFBETAS, and scaled prediction changes. No
information matrix is inverted in that case. Weighted influence remains the
upstream one-step approximation, not literal deletion/refitting of an entire
frequency-weighted row. Zero-frequency rows have zero leverage and coefficient
changes; their residuals can still be nonzero. For unweighted Gaussian identity
models the one-step coefficient deletion is exact.

The routine retains the original influence engine's limits: at least three
physical observations, fewer free coefficients than observations, positive
dispersion and residual df, valid inverse-link derivatives, full-rank reduced
information, no negative individual observed weights when free parameters
remain, and positive standard errors for nonfixed reduced predictions and
free coefficients. Negative or singular covariance estimates can prevent
standardization. It does not refit nonlinear models for every observation.

## Reproduction and verification

```sh
python tools/generate_glm_constrained_influence_reference.py
python tools/verify_glm_constrained_influence_gfortran.py
```

The deterministic reference generator reuses the independent ordinary
constrained and fully constrained fixtures. It uses SciPy SVD null-space
coordinates, independent inverse-link/variance derivatives and matrix
formulas, and compares the shared influence quantities directly with
statsmodels 0.14.6 in 170 partially constrained configurations. The observed
Hessian at zero-frequency rows uses the finite zero-weight limit rather than
upstream's undefined division. All 476 configurations across 238 datasets
(102 partially restricted and 136 fully fixed; both expected and observed
information) passed. They include all 34 family/link specifications,
fractional and zero frequencies, grouped binomial trials, fixed scales and
HC0 covariance. All 453,180 numerical/structural comparisons passed with
maximum scaled discrepancy 3.1208919652907497e-8. Additional checks cover
fixed prediction rows, undefined quantities, exact Gaussian deletion refits,
rescaled restrictions, and rejection of unsuccessful fits.

The clean GNU Fortran 14.2 build compiled all 252 library source units with
runtime checks. The new suite and three prior suites passed in the first
verification invocation; after its execution-time limit, all 48 remaining
regressions and 32 examples passed using a static archive of the same checked
objects. In total 52 regression programs and 32 examples passed. FPM, Windows,
optimized builds and the complete historical runtime suite were not tested.
The reduced archive retains earlier omitted fixtures and the historical QIF
fixture is still absent.

## Translation classification

The new method applies existing upstream GLMInfluence algorithms to the
reduced constrained model. The combined constrained-result interface, fitted-
offset standardization, and fixed-predictor/fully fixed boundary handling are
supplementary integration features, not additional distinct upstream
algorithm coverage. Next upstream work: additional score-test variants
(including separate-score hypotheses), fitted-result score-test methods, and
small-sample inference.
