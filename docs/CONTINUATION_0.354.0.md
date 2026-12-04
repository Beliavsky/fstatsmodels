# v0.354.0 — regularized hurdle count models

This is a numerical translation of the L1 likelihood in upstream statsmodels
`statsmodels.discrete.truncated_model.HurdleCountModel.fit_regularized`, not a
supplementary statistical extension. The 0.14.6 version has an unusable joint
regularized-fit path (its joint score raises NotImplementedError). The 0.15
version documents the corrected scalar/array penalties, separate component
initialization, and joint fit.

Sources:

- https://www.statsmodels.org/stable/generated/statsmodels.discrete.truncated_model.HurdleCountModel.fit_regularized.html
- https://www.statsmodels.org/dev/_modules/statsmodels/discrete/truncated_model.html

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: hurdle_fit_regularized, hurdle_regularized_results
! Within a program/procedure, with y(:), x(:,:) already supplied:
type(hurdle_regularized_results) :: fit
fit = hurdle_fit_regularized(y, x, alpha=3.0_dp, dist='negbin', p=2)
```

`statsmodels_hurdle` also exports the routine. `dist` and `zero_dist` default to
`poisson`; `negbin` selects NB-P with `p` and `pzero` equal to 1 or 2 (default 2).
The existing `zero_dist='nb1'/'nb2'` aliases, separate `exog_zero` design,
`add_intercept`, common `offset`, and common positive `exposure` are supported.
As with the unpenalized Fortran interface, y contains real-valued nonnegative
integer counts. `x` includes the intercept unless `add_intercept=.true.`.
The zero design defaults to the actual count design, including any inserted
intercept. An explicitly supplied zero design must include its own intercept
if desired.

The objective is the **sum** negative log likelihood plus sum(alpha * abs(params)),
not the mean-likelihood elastic-net convention used by some other Fortran APIs.
Supply either scalar `alpha` or `alpha_vector`, or omit both for zero penalty.
A scalar penalizes all regression coefficients (including intercepts), but does
not penalize NB dispersion. A vector has one finite nonnegative entry per
reported parameter, ordered as zero regressors, optional zero dispersion, count
regressors, optional count dispersion. For example with two regressors in each
Poisson component, `[0,3,0,5]` leaves both intercepts unpenalized. A vector may
explicitly penalize positive NB dispersion parameters on their original scale.
Optional `start_params` uses the same order and original positive dispersion
scale; the default is deterministic initialization. `max_iter` defaults to 600
per solver stage; an NB2 gate may use a preliminary censored Poisson fit and a
retry. `tol` (default 1e-8) bounds the raw-parameter KKT residual divided by n.

The result extends `hurdle_results`: `%params`, `%llf`, `%converged`, `%status`,
`%message`, `%fittedvalues`, `%prob_zero`, `%alpha`, `%alpha_zero`, `%predict`,
`%variance`, `%predict_prob`, `%pmf`, `%cdf` and `%diagnose` are available.
Inspect `%regularization%alpha`, `%regularization%score` (raw score, before
penalty), `%regularization%kkt_inf_norm`, `%regularization%penalty`,
`%regularization%objective`, `%regularization%selected` (1-based indices),
`%regularization%trimmed`, and `%regularization%covariance_valid`. Status zero
means the penalized optimization met its convergence criterion; status 2 means
optimization failed or the raw KKT condition was not met. Inspect status before
calling prediction routines. When selected observed information is singular,
status can be zero but `covariance_valid` is false.

## Numerical method

Reuse the existing analytic censored and zero-truncated likelihood, score,
and observed information. Because the likelihood and penalty split by component,
solve the joint separable problem directly using the existing proximal Newton /
coordinate soft-thresholding solver. This differs from the Python sequence of
separate fits and a joint SLSQP optimization but minimizes the same objective.
Use log dispersion coordinates to preserve strict positivity, incorporating
explicit raw dispersion penalties as smooth exponential terms in those
coordinates. Convert score and information back to the original parameter scale
(including the score correction to the dispersion diagonal). If the NB working
Hessian is indefinite, shift its spectrum to obtain positive quadratic curvature;
the line search and KKT criterion still use the actual objective and score.
NB2 gate initialization uses a censored Poisson fit and a second deterministic
start if necessary; supplied starts are honored. NB likelihoods may have local
optima. No claim of global optimality is made for NB components.

Zero penalized coefficients are exactly trimmed. Unpenalized zero coefficients
remain in the active set. Invert the unpenalized observed information restricted
to retained parameters **at the penalized fit**, with no unpenalized post-fit
refitting. Trimmed covariance rows/columns and standard errors are NaN, as in
upstream L1 results; when information is not positive definite all covariance
entries are NaN. The reported normal p-values and standard errors are descriptive
active-model approximations, not selection-adjusted inference. AIC/BIC count
retained parameters. Ordinary joint Wald tests and MLE-refitting bootstraps
are disabled for the regularized result; marginal effects and joint marginal
effects provide point estimates only, without delta-method SEs or intervals.

## Limitations

The existing hurdle likelihood's validation is retained: full-rank designs,
more observations than total parameters, more positive counts than count design
columns, and an identified NB gate. NB1 dispersion is confounded when the zero
design spans a constant; an NB2 gate with only a constant predictor and constant
offset is not identified. The existing safe numerical bounds on predictors
(abs(eta) <= 26) and log dispersion (-12 to 5) apply. Boundary solutions at zero
NB dispersion, high-dimensional/rank-deficient designs, upstream alternate trim
modes, robust/clustered covariance and post-selection inference are not included.
This is a core numerical translation, not full Python API parity. No additional
external Fortran dependencies are introduced.

## Verification

`tools/generate_hurdle_regularized_reference.py` generates 68 independent raw-
parameter SLSQP reference datasets with analytic scores and active-set Hessians
obtained by finite differences, across all nine Poisson/NB1/NB2 zero/count family
combinations. It additionally compares five pairs of separate Python statsmodels
0.14.6 Poisson component fits (largest coefficient difference 2.49e-5). The
installed 0.14.6 joint regularized hurdle API raises NotImplementedError; the
0.15 joint class was not executed directly. The reference tests cover scalar and
vector penalties, explicit raw dispersion penalties, all-zero active sets,
unpenalized fits, predictors and controls, predictions, combined offsets and
exposures, invalid arguments, and the selected covariance. The 46 NB datasets
also converge from automatic initialization. 73 penalized coefficients were
selected to be exactly zero. The 100,000-observation test trims every coefficient
under a sufficiently large penalty.

GNU Fortran 14.2 runtime-checked and optimized (`-O3 -march=native`) builds passed
83,644 numerical and selection checks, with maximum scaled discrepancy 3.99e-8
(the numerical Hessian reference is approximate). The prior `test_hurdle` and
`test_hurdle_zero_nb` suites passed. Three changed/dependent source units were
recompiled and linked with 247 previously built library objects; the entire
library was not rebuilt from scratch. The umbrella-module example compiled and
ran; it retained three of six regression coefficients. An existing executable
stack linker warning in unrelated conditional code remains. FPM was unavailable.
A full earlier runtime regression run was not performed.

Reproduction helper: `python tools/verify_hurdle_regularized_gfortran.py --regressions`
(with `--optimized` for an optimized build and a separate default build directory).
The fixture is included in both archives. The helper is based on the prior
hurdle verification script and can build from source without cached objects.

## Next upstream translations

One-sided proportion and Poisson confidence intervals, then Krippendorff's alpha,
Dunnett's T3, the one-sided Hodrick–Prescott filter and general ARMA innovations.
See `UPSTREAM_TRANSLATION_GAPS.md`. Supplementary extensions remain deferred.
