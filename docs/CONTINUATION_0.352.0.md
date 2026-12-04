# v0.352.0 — deterministic robust S regression (RLMDetS)

## Scope and provenance

Core numerical translation of `statsmodels.robust.resistant_linear_model.RLMDetS`
from statsmodels 0.15+, not a supplementary extension. The algorithm combines
Fast-S regression with deterministic robust covariance starting sets.

- https://www.statsmodels.org/dev/generated/statsmodels.robust.resistant_linear_model.RLMDetS.html
- https://www.statsmodels.org/dev/_modules/statsmodels/robust/resistant_linear_model.html
- Salibian-Barrera and Yohai (2006), A Fast Algorithm for S-Regression Estimates,
  Journal of Computational and Graphical Statistics 15(2), 414–427.
- Hubert, Rousseeuw and Verdonck (2012), A Deterministic Algorithm for Robust
  Location and Scatter, JCGS 21(3), 618–637. DOI: 10.1080/10618600.2012.672100.

## API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: rlm_det_s, rlm_det_s_results, detcov_success

type(rlm_det_s_results) :: fit
fit = rlm_det_s(y, x, breakdown_point=0.5_dp, include_endog=.true.)
if (fit%status == detcov_success) then
    print *, fit%params, fit%scale, fit%converged
    if (fit%inference_valid) print *, fit%bse, fit%pvalues
end if
```

`y` is a finite length-n real(dp) vector; `x` is a finite n-by-p design,
including an explicit constant column if desired. Require n>p and 1<=p<=128,
full numerical rank, and a positive estimable residual S-scale. Optional
arguments:

- `breakdown_point`: (0,0.5], default 0.5. The Tukey cutoff solves the
  standard-normal normalized rho expectation equation.
- `h`: starting subset size, p<h<=n. Default max(n/2+1,p+1).
- `maxiter_step`: initial refinement iterations per start (5).
- `maxiter`: final refinement iterations from the best start (100).
- `tol`: relative residual/scale convergence tolerance (1e-7).
- `col_indices`: one-based distinct nonconstant design columns to use for
  starting distances. Default detects all nonconstant columns, unlike the
  upstream default that excludes the first column. These indices do not
  restrict the columns used in the regression. The zero-column case uses
  three quantile starts for a constant-only regression; otherwise provide
  extra starts or select at least one conditioning column.
- `include_endog`: include y among the starting distance variables (false).
  Conditioning dimension must not exceed 128 for internal starts.
- `start_params_extra`: p-by-m matrix of additional starting coefficient
  vectors in the original measurement units.

Results: `%params`, `%resid`, `%fittedvalues`, `%weights`, `%scale`, `%tuning`,
`%rho_mean`, `%nobs`, `%nparams`, `%df_resid`, `%h`, `%converged`, `%iterations`,
`%status`, `%message`. `%predict(new_design)` evaluates the fitted coefficients;
returns a zero-length array on invalid shape or unsuccessful fit.

Starting diagnostics: `%start_indices` (one-based; zero for quantile or extra
starts), `%start_methods`, `%start_params`, `%start_scale`, `%candidate_params`,
`%scale_all`, `%start_iterations`, `%start_valid` and `%idx_best`. Invalid
candidate estimates use NaNs and must not be used. Near-identical minimum
scales select the first candidate deterministically. `%iterations` counts the
selected short refinement plus final refinement, not work for every start.

`%cov_params`, `%bse`, `%zvalues`, `%pvalues` provide the upstream default RLM
H1 asymptotic covariance and normal inference. `%inference_valid` indicates
numerical availability, not statistical validity or convergence; check
`%converged` separately. Extremely ill-conditioned or unrepresentable inference
can yield NaNs even if a coefficient estimate is available. Other RLM covariance
choices, custom robust norms, and Python formula interfaces are not implemented
for this new estimator.

## Method and numerical differences

The DetMCD start generator is reused, with robust marginal standardization of
conditioning columns (RMS fallback for nonconstant zero-MAD columns). There
are 22 possible multivariate starts, two for scalar conditioning, or three
response quantiles for intercept-only fitting. Candidate subsets can be invalid
or rank deficient and are skipped. User-supplied starts are refined in the
same way. Each valid subset produces an SVD least-squares starting coefficient.
For normalized residual u=r/s and Tukey cutoff c, the S-scale satisfies
mean(1-(1-min((u/c)^2,1))^3)=breakdown_point. The scale root is solved with the
existing safeguarded Newton/log-scale routine. Weighted least squares uses
weights (1-min((u/c)^2,1))^2, then solves the scale equation again. Short
refinements are followed by final iterations from the smallest candidate scale.
Full numerical rank is required; exact-fit subsets found during refinement
with enough zero residuals to preclude a positive S-scale are reported as
singular rather than assigned a spurious tiny scale.

Design columns and response are scaled before SVD and residual calculations.
The method is deterministic but not a guaranteed global optimizer. Results can
vary from upstream because of the automatic detection of constant columns,
more accurate scale solution, corrected shared start generator, rank checks,
and relative residual/scale stopping rule. A nonconverged iteration-limit
estimate is returned with success status and `converged=.false.`; do not
interpret this as certified convergence. The usual high-breakdown robustness
properties require a suitable design and starting sets.

## Verification

GNU Fortran 14.2, checked (-O0 -fcheck=all,no-array-temps) and optimized
(-O3 -march=native):

- 60 independent NumPy/SciPy reference datasets with clean and contaminated
  responses, leverage contamination, 1–6 coefficients, several breakdown
  points, subset sizes, iteration limits, selected conditioning columns,
  response-inclusive starts, additional starts and extreme units.
- 22,270 numerical/validation checks passed per build, including all candidate
  scales, selection, final coefficients, residuals, H1 covariance, normal
  inference, scale descent and the S-scale constraint. Maximum scaled error
  1.819391e-13 in the checked build.
- A 100,000-observation intercept-only case passed. Constant-column permutation,
  singular and nonfinite input, exact-fit and majority exact-fit cases tested.
- Previous DetMM (90 tuning cases, 54 datasets, 12,154 checks), DetS (54 datasets,
  12,994 checks) and DetMCD (96 datasets, 29,013 checks) passed in both builds.
- Integrated example rebuilt the umbrella module and linked 250 library objects
  (reusing unchanged previously compiled objects). Its coefficients were about
  (1.01519,1.99642,-0.49415), against planted values (1,2,-0.5), with convergence
  and all ten planted outliers rejected. The example requests 1000 final steps.

Run the new tests from the repository root:

```sh
python tools/generate_rlm_det_s_reference.py
bash tools/verify_rlm_det_s_gfortran.sh
```

The reference generator uses independent deterministic starts, NumPy SVD least
squares, SciPy Brent scale roots and the RLM H1 formula. The newer Python class
was not run directly (installed statsmodels 0.14.6). FPM was unavailable; a
clean whole-library rebuild and all earlier runtime suites were not rerun.
An existing executable-stack linker warning from `conditional.o` remains.

## Next development

Translate upstream `RLMDetSMM`, combining the deterministic S initializer with
an efficiency-tuned M step and fixed or adaptively reduced robust scale.
Supplementary extensions remain deferred.
