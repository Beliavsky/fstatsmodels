# v0.409.0 — Student-t inference for selected-model GLM refits

## API

`glm_binomial_fit_regularized` (both response overloads),
`glm_poisson_fit_regularized`, `glm_negative_binomial_fit_regularized`,
`glm_power_fit_regularized`, `glm_gaussian_fit_regularized` and
`glm_tweedie_fit_regularized` accept two appended optional logical arguments:
`use_t` and `df_correction`. Both require `refit=.true.` when supplied.
Existing positional arguments and the penalty objective are unchanged.

```fortran
fit = glm_poisson_fit_regularized(y, x, add_intercept=.true., &
    alpha_vector=[0.0_dp, 0.02_dp, 10.0_dp], l1_wt=0.8_dp, &
    refit=.true., cov_type='cluster', groups=firm, &
    use_t=.true., df_correction=.true.)
ci = fit%conf_int()
contrast = fit%t_test([0.0_dp,1.0_dp,0.0_dp])
pred = fit%get_prediction(newx, average=.true., statsmodels_compat=.false.)
```

The selected model has residual df equal to the sum of frequency weights
minus the selected coefficient count, including the selected intercept if
present. `df_correction` defaults to true; for clustered inference reference df
is the smaller cluster count minus one (the sole count for one-way clustering).
It is independent of `use_correction`, which controls covariance scaling.
`use_t` defaults to false. The fitted `df_resid_inference` is now populated
for all successful selected refits, even if normal inference is requested.
Student-t inference with nonpositive or nonfinite reference df is rejected.

Selected-coordinate covariance is expanded into the original coefficient
coordinates as before; excluded coefficients have zero standard errors and
undefined Wald statistics and p-values. Inherited coefficient confidence
intervals, contrasts, Wald/F tests, term tests and prediction methods use the
new reference metadata. Predictions retain v0.406.0 conventions: compatible
individual mean/linear intervals use residual df, generic aggregated means
and variance predictions use normal inference, and `statsmodels_compat=.false.`
uses the fitted reference distribution consistently. These are confidence
intervals for estimated quantities, not prediction intervals for outcomes.
An empty nonrobust refit is supported, with all coefficient tests undefined.
The existing restrictions on robust empty models and estimated-scale Gaussian
ridge are unchanged. No inference is offered for penalized-only estimates.

## Verification

`tools/generate_glm_refit_t_reference.py` reuses the 102 independent
reduced-model statsmodels 0.14.6 datasets from v0.400.0 (34 family/link
combinations, three weighting and scale modes). It calculates independent
reference p-values, confidence intervals, contrast t/F statistics and
prediction delta intervals with SciPy and upstream inverse-link derivatives.
The eight configurations per dataset cover nonrobust, HC0, two HAC kernels,
one- and two-way clustered covariance, and both cluster df adjustments disabled.
The Fortran test additionally checks default normal inference, unchanged
penalized coefficients and objectives, fractional residual df, excluded
coefficient NaNs, selected-model covariance, prediction distributions and
cluster correction independence (including disabled sandwich correction),
empty models, invalid non-refit options and Gaussian generic-wrapper forwarding.

`test/test_glm_refit_t.f90` passed all 816 reference refit configurations,
4,080 prediction configurations and 816 contrast configurations, with 46,482
finite numerical comparisons and maximum scaled error 3.61880e-8.
The complete targeted v0.408.0 clean build compiled 255 source units with GNU
Fortran 14.2 and `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`; all 57 previous regression programs
and 37 examples passed. The new test and example were compiled and run against
that same checked static library. The combined reproducer is
`python tools/verify_glm_refit_t_gfortran.py` (58 regression programs and 38 examples).
The existing executable-stack linker warning remains. FPM, optimized builds,
Windows and the complete historical runtime suite were not tested. The
historical QIF fixture remains absent from the reduced archive.

## Scope and next work

The combined selected-refit interface is a convenience extension of ordinary
upstream Student-t inference: statsmodels 0.14.6 does not expose these options
through `fit_regularized`. The reference distributions are conditional on the
selected model and do not adjust for model selection. This does not add distinct
upstream algorithm coverage. Next: remaining upstream GLM prediction aggregation
and inference options, before further supplementary extensions.
