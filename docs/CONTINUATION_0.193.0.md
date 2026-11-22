# Statsmodels-to-Fortran continuation: v0.193.0

Date: 2026-11-20

## New algorithm: Gaussian state-space news and revisions

This release adds an independent Fortran 2018 implementation of the *fixed-parameter*
Gaussian news decomposition used in `statsmodels.tsa.statespace.news` and the
`KalmanSmoother.news` calculation. It decomposes changes in smoothed signal
forecasts into the effects of **revisions to previously observed data** and
**newly observed data** (news). This is a new algorithm family, not an
extension of the model's parameter optimizer.

The source is `src/news.f90`, with re-exports in `src/statsmodels.f90`
in both the standard BLAS/LAPACK and portable FPM variants.

### Public functions

- `statespace_news(previous, updated, prior_mean, prior_covariance, impact_times, &
  impact_variables=, measurement_covariance=)` accepts unconditional observation
  means and joint covariances. The covariance has shape `(nobs*k_endog,
  nobs*k_endog)`, where index `(t-1)*k_endog + j` denotes variable `j` in
  1-based period `t`.
- `statespace_news_from_system(previous, updated, impact_times, design, transition,
  state_cov, obs_cov, initial_mean, initial_covariance, impact_variables=,
  state_intercept=, obs_intercept=)` creates those moments for a **time-invariant
  linear Gaussian state-space model**. The initial mean/covariance are the
  *predicted* state distribution in the first period, not the unconditional
  distribution before an additional transition. Additive state intercepts
  apply from period 2 onward.
- `dynamic_factor_mq_news(fit, previous, updated, impact_times,
  impact_variables=)` is an adapter for the existing
  `dynamic_factor_mq_results`. It reads the fitted state-space matrices and
  predicted first-period state moments from the model. **The estimated model
  parameters remain fixed** when computing effects of the data release.

`statespace_news_results` contains `status`, `message`, counts, time/variable
indices, old/revised/new forecasts, aggregate revision and news impacts,
update surprises, and detailed update and revision weights/impacts. All dates
and variables are 1-based integers. Without `impact_variables`, all variables
are reported for each requested date. NaN marks unavailable observations;
finite values are observations. New data may add observations or revise old
values, but cannot delete old observations. Pad the old data matrix with NaNs
if the release extends the time horizon: both input matrices need the same
shape.

### Mathematics

Let `O` be observations present in the old release, `R` those with revised
values in the new release, and `N` observations that newly appear. For
Gaussian vector `Y` with mean `mu` and covariance `Sigma`, the old conditional
forecast of any target signal `S` is

```
E[S | O] = mu_S + Sigma_SO Sigma_OO^{-1} (Y_O - mu_O).
```

At fixed parameters, revisions affect this mean linearly. After conditioning
on the revised old values, the new observation forecast is `E[Y_N | O_revised]`
and its surprise is `news = Y_N - E[Y_N | O_revised]`. The update weights are

```
W = Cov(S,Y_N | O) Var(Y_N | O)^{-1}.
update_impacts = W * news.
new_forecast = old_forecast + revision_impacts + update_impacts.
```

The code uses portable Cholesky solves and stores the full observation
covariance; no system BLAS/LAPACK is needed for these routines.

**Smoothed signals versus noisy observations:** statsmodels' reported estimates
and forecast updates concern `Z*state + observation_intercept`, *excluding*
measurement noise. `statespace_news` therefore accepts
`measurement_covariance=H`, which removes same-period `H` from the target
signal-to-observation cross-covariance. If `H` is omitted, the direct
covariance API instead targets the noisy observable itself. The system and
DynamicFactorMQ adapters always use smoothed signals.

### Verification

- Python statsmodels 0.14.6 generated 120 fixed-parameter news/reference
  datasets (`test/data/news_reference_0193.txt`) with diagonal measurement
  error covariance. These include multivariate and univariate state systems,
  ragged edges, partial missingness, past data revisions, updates within and
  beyond the observed period, separate variables, and nonzero state and
  observation intercepts.
- A second set of 36 datasets (`test/data/news_correlated_reference_0193.txt`)
  has **correlated measurement errors**. The old, revision-only, and final
  signal estimates are verified against three independently smoothed
  statsmodels models; surprise definitions and detailed weights are verified
  by independent Gaussian conditional-covariance calculations. See the
  compatibility note below.
- `test/test_news.f90` checks 41,160 assertions on the first set and 25,468
  on the second set, using both the system and direct-covariance interfaces.
  It separately tests the DynamicFactorMQ adapter, invalid inputs, empty
  releases, variable selection, and forecast reconciliation.
- The new `example/news_example.f90` demonstrates how a single release can
  include both new data and a revision.
- Both FPM variants passed the new and retained runtime regression suites;
  all library modules and all example/test sources compiled or reused
  previous verified object files (see `BUILD_VERIFICATION_0.193.0.md`).

Reproduce with:

```sh
cd statsmodels-fortran-portable
python tools/generate_news_reference.py
python tools/generate_news_correlated_reference.py
python tools/verify_news_gfortran.py --all
```

Optionally specify `--reuse /path/to/previous/verified/build` to avoid
recompiling unchanged sources when using an ABI-compatible GNU Fortran.
The standard variant also needs its usual BLAS/LAPACK at link time.

### Limitations and next work

- These news impacts hold the state-space **parameters fixed**. They do not
  re-estimate parameters, optimize states, or attribute forecast changes to
  parameter revisions. This matches the core fixed-parameter news method but
  does not reproduce every option of Python's `MLEResults.news` user interface.
- The system constructor is limited to **time-invariant** design, transition,
  and covariance matrices and a known *proper* Gaussian initial covariance.
  Exact-diffuse initialization, time-varying matrices, state subsets, and
  parameter re-estimation are not covered.
- Dense unconditional observation covariance and Cholesky solves require
  `O((nobs*k_endog)^2)` storage and up to cubic work, so long economic panel
  releases should use a future Kalman smoother-based implementation.
- **Correlated-measurement-error compatibility:** in statsmodels 0.14.6,
  `NewsResults.news` / detailed news weights can differ from exact
  conditional-observation surprises when one series is newly observed in a
  period where another is already observed and observation errors are
  correlated. This implementation uses the mathematically consistent full
  Gaussian conditional distribution instead. The independent smoothed-forecast
  comparisons verify the corresponding total and revision/news forecast
  differences without relying on that upstream detailed-news convention.
- `dynamic_factor_mq_news` uses zero state and observation intercepts, matching
  the current Fortran DynamicFactorMQ model; custom intercepts should use
  `statespace_news_from_system` directly.
- Native Windows `fpm build` has not been run; validation uses `gfortran`.

Recommended next development: extend the news engine to time-varying matrices
and efficient Kalman-smoother covariance extraction, then integrate additional
fitted state-space families without duplicating their filtering algorithms.
