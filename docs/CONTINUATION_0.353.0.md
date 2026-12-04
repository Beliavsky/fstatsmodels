# v0.353.0 — deterministic robust MM regression

This release translates the core numerical algorithm of upstream statsmodels
0.15+ `statsmodels.robust.resistant_linear_model.RLMDetSMM`, not a supplementary
statistical extension. Sources:

- https://www.statsmodels.org/stable/generated/statsmodels.robust.resistant_linear_model.RLMDetSMM.html
- https://www.statsmodels.org/devel/_modules/statsmodels/robust/resistant_linear_model.html
- https://www.statsmodels.org/dev/generated/statsmodels.robust.resistant_linear_model.RLMDetSMM.fit.html

The Python source and its parameter documentation disagree with its Notes about
`scale_binding`; the Fortran implementation follows the executable Python code:
true fixes the scale, false (default) additionally attempts adaptive-scale
refinement and selects it if its positive scale is strictly smaller. The
Fortran code also retains the fixed-scale fit if the adaptive path fails.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: rlm_det_smm, rlm_det_smm_results, detcov_success
! In a procedure or program with y(:), x(:,:) already supplied:
type(rlm_det_smm_results) :: fit
fit = rlm_det_smm(y, x, efficiency=0.95_dp, breakdown_point=0.5_dp, &
    scale_binding=.true.)
```

`x` is a full-rank design matrix including a constant if an intercept is
wanted. `y` is a finite vector. There must be more observations than parameters;
1–128 design columns are supported. The module `statsmodels_resistant_linear_model`
exports the same API. The default efficient M-stage target is 0.95, with
supported values from 0.75 to 0.999999 (the existing numerical tuning range).
The default breakdown point is 0.5; it must be in (0, 0.5]. Optional
`h`, `s_maxiter`, `s_maxiter_step`, `col_indices`, `include_endog`, and
`start_params_extra` are passed to the existing `rlm_det_s` first-stage fit.
Both `start_params` (vector in original coefficient units) and `start_scale`
(positive scalar in response units) may instead be supplied together, skipping
that stage. An external start need not have the S-estimator's robustness.
`maxiter` limits each M-stage path (100 by default); `tol` is shared with the S
stage (1e-7 by default). The S-stage iteration limit defaults to 100, its short
candidate refinement to 5. No other external library dependencies are added.

The result has `%params`, `%scale`, `%resid`, `%fittedvalues`, `%weights`,
`%cov_params`, `%bse`, `%zvalues`, `%pvalues`, and `%predict(x)` as in the S
regression API. `%initial` is the full allocatable S result when the S-stage was
run; it is unallocated with supplied starts. `%start_params`, `%start_scale`,
`%fixed_params`, `%fixed_iterations`, and `%fixed_converged` describe the first
and fixed-scale M stages. `%adaptive_attempted`, `%adaptive_valid`,
`%adaptive_converged`, `%adaptive_iterations`, `%adaptive_params`,
`%adaptive_scale`, and `%used_adaptive` describe the optional adaptive M path.
Only use adaptive estimates when `%adaptive_valid` is true. `%scale_binding`
records the option. `%converged`, `%iterations` describe the selected path;
check the convergence of the preliminary S fit separately when applicable.
`%tuning`, `%scale_tuning` and `%efficiency` record the two Tukey cutoffs and
normal-model location efficiency. `%rho_mean` and `%initial_rho_mean` are
normalized Tukey losses at the final and starting scales, respectively; they
are not directly comparable as a fixed objective if the scale changes.

## Numerical algorithm and differences from upstream

First fit the deterministic S-regression estimator using its existing robust
scale solver and candidate subsets. With M cutoff c, residual r, scale s,
set v=min((r/(c*s))^2,1). The M-stage weights are (1-v)^2. Iteratively solve
weighted least squares by SVD. The fixed stage holds the initial scale
exactly unchanged. Its normalized Tukey objective is mean(1-(1-v)^3).

In the adaptive stage start from the same coefficients, solve the high-breakdown
S-scale equation using the S cutoff (not the efficient M cutoff), and update
that scale after each weighted fit. Choose the adaptive result only when it
has a valid positive scale strictly below the initial scale. Return fixed
scale on adaptive failure. Full numerical rank is required, including in
weighted least squares. A fixed-stage failure is reported rather than silently
claiming an MM estimate. A finite iteration-limit result is available with
`converged=.false.`. The M-stage stops on relative fitted-residual and scale
changes. All fits use scaled coordinates for robustness to different units.

Efficiency tuning reuses `detmm_tuning(1,efficiency)`, based on truncated
chi-square moments, rather than upstream's norm-specific tuning API. This
calculates the scalar Tukey normal-model efficiency for regression, under
appropriate independent normal errors. Covariance uses the standard RLM H1
formula with the selected M cutoff and scale; `%inference_valid` indicates
numerical availability, not a guarantee of valid inference or convergence.
Custom norms, H2/H3 and Python formula interfaces remain untranslated for this
estimator. The adaptive path is optional and is not the standard fixed-scale
MM estimator. Robustness and efficiency guarantees require the assumptions of
the underlying statistical method, appropriate starts and convergence.

## Verification

GNU Fortran 14.2, runtime checks (`-O0 -fcheck=all,no-array-temps`) and optimized
(`-O3 -march=native`):

- 60 independent reference datasets in each of two modes (120 fits); independent
  S estimates or supplied starts, clean and contaminated observations, leverage
  outliers, several efficiencies and breakdown points, extreme units and short
  iteration limits. 12 of 60 optional adaptive fits were selected.
- 40,998 numerical and validation checks per build, including both paths,
  selected coefficients, convergence, S-scale equation when applicable,
  exact fixed-scale preservation, objective descent and H1 inference. Maximum
  scaled discrepancy: 1.346281e-11 checked and 1.346032e-11 optimized.
- 100,000-observation intercept-only sample, invalid-input cases, exact-fit
  adaptive failure with fixed-scale fallback, and constant-column permutation.
- Previous RLMDetS (60 datasets), DetMM (90 tuning cases and 54 datasets), DetS
  (54 datasets), and DetMCD (96 datasets) suites pass unchanged in both modes.
- Integrated example recompiles the umbrella module and links 250 library
  objects, reusing unchanged compiled units. The fixed MM estimate gives
  coefficients (1.001312, 1.999683, -0.499922) versus planted (1, 2, -0.5),
  converges and assigns zero weight to all ten planted outliers.

The reference generator uses independent NumPy least squares, SciPy quadrature
and Brent root solving, with S results from the prior independently generated
fixture. The newer Python class was not executed directly because installed
statsmodels is 0.14.6. FPM is unavailable; a clean whole-library rebuild and the
entire older runtime suite were not rerun. An existing executable-stack linker
warning in `conditional.o` persists.

To regenerate and verify from the root of the repository:

```sh
python tools/generate_rlm_det_smm_reference.py
bash tools/verify_rlm_det_smm_gfortran.sh --regressions
```

Without `--regressions` the script runs only the new MM tests. The reference
requires the included `test/data/rlm_det_s_reference.txt` fixture.

## Next development

Translate upstream `HurdleCountModel.fit_regularized`, including the two
component-specific penalized likelihoods and L1 coefficient selection. See
`UPSTREAM_TRANSLATION_GAPS.md`. Supplementary extensions remain deferred.
