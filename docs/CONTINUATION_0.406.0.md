# v0.406.0 — GLM Student-t coefficient and prediction inference

## Scope and public API

The seven ordinary GLM families and `glm_fit_constrained_general` now
accept optional `use_t` and `df_correction` keywords appended to their
existing argument lists. This includes the older `glm_gamma_log`,
`glm_inverse_gaussian_log` and `glm_tweedie_log` wrappers. Existing calls
retain normal inference by default. Student-t p-values are calculated
from the existing Wald statistics (`zvalues`, numerically also the t
statistics), without changing coefficient estimates, scale or covariance.
`df_resid_inference` stores the selected reference degrees of freedom;
`df_resid` continues to store the actual (possibly fractional) residual df.

```fortran
fit = glm_poisson(y,x,add_intercept=.true.,cov_type='cluster', &
    groups=firm,use_t=.true.,df_correction=.true.)
ci = fit%conf_int(alpha=0.05_dp)
pred = fit%get_prediction(newx,statsmodels_compat=.false.)
```

`conf_int(alpha)` returns a k-by-2 matrix of coefficient confidence limits;
alpha defaults to 0.05. Invalid fits or significance levels return an empty
matrix. Undefined standard errors propagate as NaN; fixed coefficients
with zero standard errors have point intervals. The existing statistic and
p-value conventions for zero standard errors remain unchanged.

For noncluster covariance, reference df equals residual df. For one-way
clustering, the default is G-1; for two-way clustering it is
min(G1,G2)-1. Explicit `df_correction=.false.` restores the residual df.
The adjustment is independent of `use_correction`, which multiplies the
sandwich covariance by a finite-sample correction factor. Normal inference
is unchanged even when the cluster reference df is stored. Student-t
inference requires finite positive reference df; invalid requests return
nonzero status. All distribution calculations reuse the bundled scifort
Student-t survival function and inverse survival function.

## Prediction conventions

Fitted ordinary `get_prediction` and generalized constrained
`get_prediction` inherit `use_t`. With the default
`statsmodels_compat=.true.`, individual conditional-mean and linear
predictor intervals use ordinary residual df, matching statsmodels 0.14.6,
even when coefficient inference uses cluster df. The generic ordinary
variance-function and aggregated-mean prediction paths use normal intervals,
matching upstream's generic delta-method object. The previously implemented
linear-aggregation extension uses the same reference as linear predictions.

Explicit `statsmodels_compat=.false.` uses the fitted coefficient reference
(`use_t`, `df_resid_inference`) consistently for all supported predictions,
including ordinary aggregation. This choice is a documented convenience
extension, not a distinct upstream algorithm. The standalone
`glm_prediction_from_params` accepts `use_t` and `df_resid_inference`;
there the explicitly supplied distribution applies to all statistics.
Prediction results expose the actual reference flag and df. Mean inverse-link
interval endpoints remain sorted and domain-checked; delta-method intervals
and standard errors have their existing interpretations. Confidence intervals
concern estimated quantities, not new individual outcomes.

The generalized constrained fitter applies the inference distribution after
covariance reconstruction, with reference df based on the number of free
coefficients. The prediction method continues to calculate covariance in the
free coefficient space. The older canonical constrained fitter and selected-
model regularized refit interfaces do not yet accept these options. Marginal
effects and score tests retain their existing reference distributions.

## Verification

`tools/generate_glm_t_inference_reference.py` uses Python statsmodels 0.14.6
and SciPy to generate references for 102 deterministic weighted/unweighted
datasets across 34 family/link combinations. Seven covariance/inference
configurations per dataset cover ordinary, HC0, HAC, one-way cluster,
nested two-way cluster with both df-correction settings, and normal clustered
inference. Zero frequencies are retained in nonrobust tests and replaced
by positive fractional weights in robust comparisons to avoid upstream
zero-frequency observed-Hessian division. Direct reference comparisons
include coefficients, standard errors, p-values, coefficient intervals,
linear and mean predictions, variance-function and aggregated predictions.
The consistent reference option is checked with independent SciPy quantiles.

`test/test_glm_t_inference.f90` passed all 714 ordinary configurations and
34 constrained-model internal consistency configurations, including 3,570
valid inverse-link endpoint intervals, 72,080 numerical comparisons and
invalid-reference-df checks. Maximum scaled numerical error was
8.0275346785185388e-8. The constrained checks verify the reference df,
coefficient p-values and intervals, and projected prediction confidence
intervals; they are not additional direct upstream fit comparisons.

The clean GNU Fortran 14.2 build compiled all 254 library source units with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
All 54 previous targeted regression programs and 34 examples passed;
the new suite and example also passed using the same compiled static library.
Run `python tools/verify_glm_t_inference_gfortran.py` for a reproducible clean
build and targeted regression verification. FPM, optimized builds, Windows
and the complete historical runtime suite were not tested. The existing
executable-stack linker warning and omitted historical QIF fixture remain.
