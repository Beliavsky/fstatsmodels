# Continuation 0.341.0 — Fixed-design refitted wild-bootstrap MDDM tests

This independent extension adds `var_mddm_test`, `mddm_refit_test`,
`mddm_refit_results`, `mddm_mean_refit` and `mdd_refit_failure` to
`statsmodels_martingale_difference`, with re-exports from `statsmodels`,
`statsmodels_tsa` and `statsmodels_dist_dependence`. No new dependencies.
It is not a translation of an existing Python statsmodels API.

Reference: Wang, G., Zhu, K. and Shao, X. (2022). Testing for the Martingale
Difference Hypothesis in Multivariate Time Series Models. Journal of Business
& Economic Statistics 40(3), 980–994. https://doi.org/10.1080/07350015.2021.1889568
Section 4 (fixed-design wild bootstrap) of the authors' preprint:
https://publish.illinois.edu/xshao/files/2021/02/MDDM_testing.pdf

## Method

Version 0.340.0 implements lag-specific, weighted pairwise and joint-lag
MDDM statistics (see `CONTINUATION_0.340.0.md`). Its known-mean bootstrap
is not a parameter-estimation correction for residuals from fitted models.
The new routines keep both the model's regression design and the diagnostic
lag vectors fixed across all draws. Let Y be the fit-sample response matrix,
F the fitted conditional mean and E=Y-F the original **raw** residuals.
For each draw, form Y*=F+diag(w) E using a common mean-zero unit-variance
multiplier per time point across all response columns. Refit the original
model to Y* using the **same original predictors**. Compute the MDDM
statistics from the resulting residuals on the original diagnostic sample.
The refit is performed on the entire original fit sample, including any
rows excluded from the diagnostic sample. Center each residual column for
the MDDM calculation, not before forming pseudo-data. The same refitted
residual draw is used for every lag and aggregate statistic.

For fixed-design least squares, a factorization of the original design X
produces an orthonormal basis Q spanning the retained column space. With
P=I-QQ^T, E=PY and E*=P diag(w) E, exactly equivalent (up to floating-point
roundoff) to fitting each pseudo-response Y* by least squares. There is no
need to form P, to recompute a factorization, or to simulate a new VAR path.
The implementation applies Q's orthogonal projection using two passes.
Rank-revealing twice-reorthogonalized pivoted modified Gram–Schmidt and
separate column scaling handle redundant predictors and different units.
If a nonzero constant design column exists, centering other columns and
responses improves stability. No intercept is implicitly inserted otherwise.
The default relative rank cutoff is 64*epsilon*max(nfit,nregressors) on
normalized design columns. A zero-column design is supported. A saturated
model without residual degrees of freedom is rejected (`mdd_degenerate`).
A rank-deficient design estimates the mean in its retained column space;
individual redundant coefficients are not identified. The underlying
inference theory still requires suitable identified model regularity.

## API

```fortran
use statsmodels, only : var_mddm_test, mddm_refit_test, mddm_refit_results, mdd_success

type(mddm_refit_results) :: fit
! Fit VAR(2) with a constant, then diagnose the first five lags.
fit = var_mddm_test(y,lags=2,max_lag=5,nresamples=199,seed=12345,wild='mammen')
if (fit%status == mdd_success) print *, fit%pvalue
! Equivalent fixed-design interface using an independently constructed
! regression design (including a constant column when desired):
fit = mddm_refit_test(y,design,max_lag=5,nresamples=199)
```

Signatures:

- `var_mddm_test(y,lags,max_lag,trend,hold_back,first,joint,nresamples,seed,wild,rtol)`
- `mddm_refit_test(y,design,max_lag,refit,first,joint,nresamples,seed,wild,rtol)`

Arguments after `max_lag` are optional. `y` can be a vector or a matrix
with observations in rows. `lags` is the VAR order (>=0), and `max_lag`
is the diagnostic order (>=1). They need not coincide. `trend` accepts
`'n'`, `'c'` (default), `'ct'` and `'ctt'`; `hold_back` defaults to `lags`
and must be at least `lags`. Time indices for the trend are one-based
original observation indices. Unlike `var_fit`, the diagnostic OLS solver
also accepts redundant regressors, singular residual covariance, and a
zero-parameter VAR(0) with no intercept. It does not estimate likelihoods
or coefficient standard errors.

For `mddm_refit_test`, design rows correspond to the last `size(design,1)`
observations of `y`. Use a zero-column design for a known zero mean;
include the desired deterministic columns explicitly. This allows custom
linear regressions, exogenous predictors and nonlinear basis expansions.
The diagnostic conditioning variables are still lagged values of `y`.
`first` is a one-based diagnostic start index at least
`max(max_lag+1,fit_first)`. All lag and joint statistics use the same
common sample with N>=max(4,max_lag). Model fitting includes earlier rows
if `first` is larger than `fit_first`.

`nresamples` defaults to 999 (zero requests statistics only). `seed` defaults
to 12345 and `wild` to `'rademacher'`; `'mammen'` follows the other bounded
multiplier distribution in the paper; `'normal'` is an optional unbounded
multiplier extension, not covered by the bounded-support assumption of
the original theorem. `joint=.false.` skips the joint diagnostic;
`rtol` customizes the linear-model numerical rank cutoff. Seeds use a
local Park–Miller stream and do not change the Fortran global RNG.

### User-defined mean model callback

Pass a procedure matching this public abstract interface:

```fortran
subroutine mean_refit(design,response,residuals,status)
    use, intrinsic :: iso_fortran_env, only : dp => real64
    implicit none
    real(dp), intent(in) :: design(:,:)
    real(dp), intent(in) :: response(:,:)
    real(dp), intent(out) :: residuals(:,:)
    integer, intent(out) :: status
    ! Fit the chosen conditional-mean model to response, keeping the
    ! supplied design fixed; write raw residuals in original data units.
    ! Set status=0 only if successful.
end subroutine mean_refit
```

`fit=mddm_refit_test(y,design,max_lag=3,refit=mean_refit,nresamples=199)`
calls the procedure once on the original response and once per bootstrap
draw. The procedure receives the original design on every call, including
lagged or otherwise transformed regressors. The caller may supply a module
procedure or compatible procedure; it must fill the entire residual array
and return a status. This supports nonlinear parameter estimation with
fixed predictors as long as the caller implements the same fit on every
pseudo-response. Do not re-create lags from the pseudo-responses or carry
state forward from one draw to the next in ways that change the estimator.
For example, `test/test_mddm_refit.f90` implements an independent callback
for an intercept and a sine-transformed predictor, and checks that the
original design is passed unmodified and each refit is performed.
Callback data are in physical units; the callback is responsible for
its own numerical scaling and model-specific identification and regularity.

### Outputs and errors

`mddm_refit_results` extends `lagged_mddm_test_results`. All inherited
fields retain their previous meaning. `known_mean` is false; the new
routine supplies the estimated-model inference correction. `statistic`,
`pvalue`, `mcse`, `n_extreme` are ordered pairwise Frobenius, pairwise
spectral, joint Frobenius, joint spectral. `lag_statistic` and `lag_pvalue`
are shape (2,max_lag) and ordered Frobenius then spectral. Plus-one
p-values use the same numerical tie allowance as v0.340.0. They are
individual p-values and do not account for selecting lags/models or
examining multiple statistics. Use `status` before inspecting results.

New fields: `fit_nobs`, `fit_first`, `design_columns`, `design_rank`,
`rank_deficient`, `residual_df`, `rank_rtol`, `custom_model`, `var_lags`,
`trend`, `completed_refits`, `failed_draw`, `callback_status`, `residuals`,
`scaled_residuals`, `residual_exponent`, `residuals_overflow`. The residual
arrays cover all fit rows (not just diagnostic rows). Multiply scaled
residuals by 2^residual_exponent to restore units. Callback rank and df
are unknown (-1). `var_lags=-1` indicates non-VAR interface. `failed_draw`
is -1 if no refit failure, 0 for the original fit and >=1 for a failed
bootstrap draw. `mdd_refit_failure=5` signals a failed callback or
nonfinite callback outputs or an unrepresentable pseudo-response. The
callback's returned nonzero status is preserved. No bootstrap p-values
are issued for a partial failed run. Other statuses are `mdd_success=0`,
`mdd_invalid=1`, `mdd_degenerate=2`, `mdd_budget=3`, `mdd_eigen_failure=4`.

MDD matrices and norm statistics share a common binary scaling exponent
across the original and refitted draws. A scaled statistic is restored
by multiplying by 2^scale_exponent. The scaled quantities remain useful
when the physical results overflow or underflow. A very wide dynamic
range across arbitrary custom callback outputs can still lose relative
precision. Unused early observations may be nonfinite if neither the
fit nor any diagnostic uses them. The previous `lagged_mddm_test` API
and its known-mean guard are unchanged.

## Resource limits and inference scope

The residual draws are cached once, and the existing lag-kernel code
reuses each dense distance matrix (or sorted scalar distance identity)
for all draws before freeing it. The computation is exact, not an FFT
or approximate kernel. Guard limits include at most 128 response columns,
1 million draws, 10 million cached residual elements, 10 million dense
kernel elements, and about 4e8 estimated work units (including linear
refitting). Scalar conditioning retains the O(N log N) preparation and
O(N) per-draw distance identity for a fixed response dimension. Large
multivariate samples or many lags/draws may return `mdd_budget`; reduce
`nresamples`/`max_lag`, or use pairwise-only diagnostics where appropriate.
The residual cache can use two copies during scaling (roughly 160 MB at
its limit), in addition to other arrays. Callback work itself cannot be
bounded by the library. This implementation does not recursively generate
new VAR paths, select the lag order during bootstrap, correct for model
selection, implement automatic diagnostic lag selection, or formally test
an arbitrary nonlinear model's validity. The paper's asymptotic theory
requires stationarity, moments, dependence and regular parameter-estimation
conditions; the numerical tests here do not establish finite-sample
calibration. Nonstationary/trending models or dependent multipliers
require additional theoretical care. The deterministic trend options are
conveniences for fitting and do not establish validity of inference in
nonstationary data. The core implementation is an independent extension
of statsmodels, not an upstream API.

## Verification

```
python tools/generate_mddm_refit_reference.py
python tools/verify_mddm_refit_gfortran.py --all --regressions --jobs 4
fpm run --example mddm_refit_example
```

The independent generator uses SVD projection and explicitly forms each
pseudo-response before refitting. It calculates dense double-centered
Euclidean kernels in long-double arithmetic and norms from NumPy
eigenvalues. Tested 100 datasets, 1,188 refitted draws (including 204
custom-callback draws), 17 rank-deficient designs, the three multipliers,
all four VAR trend settings, fit/diagnostic alignment, extremes of scale,
fixed design invariance, RNG isolation, failure handling, one-dimensional
and multivariate inputs, and the 100,000-observation scalar path. Both
checked and optimized GNU Fortran 14.2 builds passed 14,933 checks.
Maximum scaled numerical discrepancy: 5.77e-15 checked, 3.11e-15 optimized.
The integrated example matches the existing VAR model's residuals and
reproduces draws/p-values through all three public modules. All 247
library units and 707 test/example sources compiled (unchanged compilation
units were reused); 23 earlier runtime suites passed. FPM was not installed
in this environment. GNU linking reports pre-existing executable-stack
warnings for unrelated modules, including `glm_power_enet`.

The reduced archive retains all code and the fixtures needed for these
24 runtime suites; the same 307 older reference files are omitted as in
v0.340.0. The incremental archive includes all changed/new files.

## Suggested next development

Implement simultaneous inference over multiple candidate diagnostic lag
orders, using the shared refitted draws to account for lag selection.
Report the best-supported lag order and an adjusted global p-value rather
than treating a data-selected lag's individual p-value as pre-specified.
