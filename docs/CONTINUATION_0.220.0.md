# v0.220.0 — Censored nonparametric kernel regression

## New statistical algorithm

This release adds an independent Fortran translation of the *local-linear*
`statsmodels.nonparametric.kernel_regression.KernelCensoredReg` estimator,
plus a censoring-aware local-constant alternative. It introduces a distinct
nonparametric regression family rather than changing the AR estimators from
v0.218.0–0.219.0.

The estimator supports Gaussian-product kernels for **continuous** explanatory
variables (one or more), independently specified positive bandwidths, point
predictions with local slopes, leave-one-out least-squares cross-validation,
and coordinate-wise golden-section search for automatic bandwidth selection.
Unlike the existing `kernel_regression` implementation, this estimator
computes the observation weights from a Kaplan–Meier construction and accounts
for censoring in local regression.

For time-ordered response values `y_(i)` with event indicators
`d_i=1[y_(i) != L]`, the weights are

\[
S_0=1,\qquad w_i=S_{i-1}d_i/(n-i+1),\qquad
S_i=S_{i-1}(1-d_i/(n-i+1)).
\]

These weights are returned in the **original observation order**.
For a local prediction point `x0`, the Gaussian-product kernel factor is
`K_i(x0) ∝ exp(-1/2 * sum_j ((x_ij-x0_j)/bw_j)^2)`.
With `v_i=(1,x_i-x0)`, the local-linear coefficient vector minimizes
`sum_i w_i*K_i*(y_i - v_i^T b)^2` and its first component estimates the
conditional mean; the remaining components are local slope estimates.
The linear system uses the package's existing small symmetric
pseudoinverse solver. The local-constant method uses a kernel-weighted
mean and its **actual derivative**; unlike the legacy Python 0.14.6
implementation, it incorporates censoring weights in both quantities.

The docs for Python `KernelCensoredReg` call this "left censored", but
specify the observation rule `observed=min(latent,L)`, conventionally
*right censoring*. The Fortran routine follows the implemented Python
rule: observations **equal to** `censor_value` are treated as censored.
When `censor_value` is omitted in Fortran, all responses are treated as
uncensored. This differs from Python's default threshold of zero, and avoids
silently marking legitimate zero outcomes as censored.

## Public API and example

The module `statsmodels_kernel_censored_regression` exposes:

- `censored_kernel_fit(y, x, bw, censor_value=..., reg_type='ll', xvals=...)`
  — fit at supplied query points or at training points;
- `censored_kernel_cv(y, x, bw, censor_value=..., reg_type='ll')`
  — leave-one-out mean squared prediction error;
- `censored_kernel_bandwidth(y, x, censor_value=..., initial_bw=..., max_iterations=...)`
  — choose bandwidths by CV;
- `censored_kernel_fit_auto` — choose bandwidths and produce predictions;
- `censored_kernel_weights` — censoring masses independently of fitting.

The functions have generic real64 vector and matrix predictor interfaces.
They are also exported through `statsmodels` and `statsmodels_nonparametric`.
The fitted `censored_kernel_results` has `mean(:)`,
`marginal_effects(:,:)`, `censor_weights(:)`, `bandwidth(:)`,
`censor_value`, `status`, and `message`.

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : censored_kernel_fit, censored_kernel_results
type(censored_kernel_results) :: fit
real(dp) :: observed(100), predictor(100)
! Fill observations and predictor, supplying the exact censored value L.
fit = censored_kernel_fit(observed, predictor, 0.6_dp, &
    censor_value=1.5_dp, reg_type='ll', xvals=[0.0_dp,1.0_dp,2.0_dp])
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%mean, fit%marginal_effects(:,1)
```

## Reference verification

`tools/generate_censored_kernel_reference.py` uses installed Python
statsmodels **0.14.6** and NumPy to generate
`test/fixtures/censored_kernel_reference.dat`. This tests 48 deterministic
two- and three-predictor examples with varied kernel bandwidths, censoring
fractions, local-linear means and slopes, KM masses and leave-one-out CV
values. The initial focused stand-alone check passed all **48/48 cases**
and **4,763 scalar comparisons**, maximum scaled error **5.0933e-13**.
A separate Fortran check covers single-predictor affine regression,
local-constant censoring weights, CV-selected bandwidths, and invalid inputs.

To regenerate and compile using GNU Fortran:

```bash
python tools/generate_censored_kernel_reference.py
python tools/verify_censored_kernel_gfortran.py --all --jobs 6
python tools/verify_censored_kernel_regressions.py
```

Or with FPM:

```bash
fpm build
fpm test --target test_censored_kernel_regression
fpm run --example censored_kernel_regression_example
```

## Scope and limitations

- Continuous predictors with Gaussian kernels only. Mixed ordered and
  unordered categorical kernels remain future work.
- Kernel weights are computed with the original sample. Leave-one-out CV
  omits each observation from the local regression but **does not** refit
  Kaplan–Meier weights for every held-out observation, matching statsmodels.
- Python statsmodels 0.14.6 squeezes the independent-variable matrix down
  to one dimension for a single predictor, causing an exception in its
  local-linear fit. Fortran supports this case; its one-predictor tests are
  therefore validated by independent analytic identities.
- The legacy Python `KernelCensoredReg._est_loc_constant` ignores KM weights;
  the Fortran local-constant estimate intentionally corrects that oversight.
  Direct Python parity comparisons are for local-linear predictions.
- Censoring assumes a single *exact observed code* `censor_value`, as in the
  referenced statsmodels API. General observation-specific censoring times,
  interval censoring and competing risks are not supported.
- Bandwidth search uses a different optimizer than statsmodels; tests check
  the criterion and improvement rather than requiring identical selected
  bandwidths. `aic` and alternative kernels have not been translated.
- No confidence bands or significance tests for nonparametric effects.
- No new external Fortran library dependencies; the existing package's
  symmetric pseudoinverse solver is reused and made public.

**Recommended next development:** Translate another distinct missing
statsmodels algorithm instead of refining these kernels.
