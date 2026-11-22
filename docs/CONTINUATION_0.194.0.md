# Statsmodels-to-Fortran continuation: v0.194.0

Date: 2026-11-20

## Added: time-varying Gaussian state-space news decomposition

This release extends v0.193.0's fixed-parameter Gaussian nowcast / news
engine to **time-varying design, transition, state-noise covariance,
measurement covariance, and intercepts**. It also implements a new
**Kalman filtering and Rauch–Tung–Striebel (RTS) smoothing** path that
obtains historical-revision sensitivities and simultaneous update/news
weights without forming the full, unconditional observation covariance.

The source is `src/news_timevarying.f90` in both FPM packages.
The previous `src/news.f90` has a backward-compatible extension
allowing the optional `measurement_covariances` argument on the direct
joint-Gaussian interface (rank-3 time-varying measurement noise).
Both new routines are exported through the umbrella `statsmodels` module.

### Public interfaces

`statespace_news_from_time_varying_system(previous, updated, impact_times, &
    design, transition, state_cov, obs_cov, initial_mean,
    initial_covariance, impact_variables=, state_intercept=,
    obs_intercept=, method=)`

- `previous`, `updated`: real arrays `(nobs,k_endog)`; use NaN for unavailable
  observations, and never remove a formerly observed cell.
- `design`: `(k_endog,k_states,1 or nobs)`.
- `transition`: `(k_states,k_states,1 or nobs-1)`.
- `state_cov`: state disturbance covariance of the same shape as `transition`.
- `obs_cov`: `(k_endog,k_endog,1 or nobs)`.
- `initial_mean`, `initial_covariance`: **predicted state distribution at the
  start of the first sample period**, not the state before an additional
  transition; the initial covariance must be proper.
- Optional `state_intercept`: `(k_states,1 or nobs-1)`; optional
  `obs_intercept`: `(k_endog,1 or nobs)`. For convenience transition,
  state covariance and state intercept may also have `nobs` slices; the
  last slice is unused.
- `impact_times`: 1-based sample periods. Without `impact_variables`,
  all series are returned at each requested period. With it, specify one
  1-based variable per requested period.
- `method='auto'` (default): use the Kalman/RTS path for diagonal
  observation-error covariance (i.e., no within-period measurement-error
  correlations), otherwise exact dense Gaussian conditioning.
  `method='kalman'` enforces the diagonal requirement; `method='dense'`
  always uses the dense reference path.

`statespace_news_kalman(...)` has identical arguments except `method`,
with the Kalman path always selected. Both return the existing
`statespace_news_results` type, including updated forecasts, aggregate and
individual revision/news impacts, observation surprises, weights, and indexes.

### Time-varying indexing convention

For each sample period `t` (1-based):

```
y(t)     = Z(:,:,t) * alpha(t) + d(:,t) + v(t)
alpha(t+1) = T(:,:,t) * alpha(t) + c(:,t) + w(t)
Cov(v(t))  = H(:,:,t)
Cov(w(t))  = Q(:,:,t)
```

Thus `T(:,:,1)` and `Q(:,:,1)` propagate from sample period 1 **to period 2**.
The state covariance `Q` is the *effective* state disturbance covariance,
including any upstream state-selection matrix (`R Q R^T` in common notation).
A third dimension of 1 broadcasts the same matrix to every period.

### Efficient Kalman / RTS algorithm

1. Run a forward Kalman filter on the **previous** dataset, allowing missing
   cells independently by period and series.
2. Run a backward RTS smoother to obtain old smoothed states, marginal
   state covariances, and state smoothing gains.
3. Differentiate the fixed Kalman filter and smoother mean updates with
   respect to each revised historical observation using the **same** Kalman
   and RTS gains. This yields detailed revision weights without refitting a
   model for each revision.
4. Use the RTS cross-time covariance recursion to obtain conditional
   covariance matrices involving only the **new observations** and requested
   forecast targets. Obtain simultaneous news weights from a positive-definite
   solve over the new-observation covariance matrix.
5. Reconcile previous estimates, revision impacts, news impacts and updated
   estimates. Smoothed targets represent the **signal** `Z*alpha+d`, excluding
   measurement noise, as in the previous release.

When measurement errors are uncorrelated across series at each time, the
Kalman path does not allocate a `(nobs*k_endog)**2` matrix. Its main storage
is `O(nobs*(k_states**2 + k_states*nrevisions) + nupdates**2 +
 nimpacts*nupdates)`. Full dense conditioning remains available for
measurement-error correlation cases, and for reproducible comparison.

### Numerical testing

- `tools/generate_news_timevarying_reference.py`: **180** reproducible
  independently drawn time-varying Gaussian systems. Includes time-varying
  observation loadings, transition matrices, innovation covariance matrices,
  observation covariance matrices and intercepts; different state dimensions,
  correlated/independent contemporaneous errors, missing observations,
  ragged edges, empty news/revision sets and multiple news values.
- Each reference dataset is independently checked by *three* statsmodels
  0.14.6 Kalman smoother calls (old release, revised-old release and updated
  release). The detailed news and revision weights are independently
  computed from full NumPy Gaussian conditional moments.
- `test/test_news_timevarying.f90`: **24,672 comparisons** in each package
  variant; the maximum scaled discrepancy is **3.4076e-15**. Both automatic
  and explicit dense results are checked; when observation errors are
  independent, the Kalman result is also separately checked.
- Additional checks: time-invariant agreement with the legacy constructor,
  invalid inputs and algorithm selection, and an **1,800-period** two-series
  Kalman-smoothing case with no historical-sized dense covariance.
- Existing **120** original news reference datasets and **36** correlated-H
  news datasets also continue to pass with the extension to the direct
  `statespace_news` interface, as do retained state-space, DynamicFactorMQ,
  VARMAX, regression, deterministic-process and factor-rotation tests.
- Checked **148** portable and **149** standard library files, and **409**
  example/test source files per variant. Changed modules were compiled;
  unchanged object files were reused from the verified v0.193.0 build.

Reproduce (portable example):

```sh
cd statsmodels-fortran-portable
python tools/verify_news_timevarying_gfortran.py --all
```

To reuse ABI-compatible build products from v0.193.0:

```sh
python tools/verify_news_timevarying_gfortran.py --all --reuse \
    /path/to/news-build-statsmodels-fortran-portable
```

The standard variant additionally requires BLAS/LAPACK at link time;
the new news code itself requires no external linear-algebra library.

### Scope and limitations

- Fixed model parameters only; updates to estimated coefficients and
  exogenous-data model inputs are not decomposed.
- A known proper first-period state covariance is required; exact diffuse
  initialization and singular predicted state covariances are not supported
  by the Kalman/RTS path.
- The memory-efficient path currently requires **diagonal** within-period
  measurement-error covariance. Full correlated `H` uses exact dense
  conditioning, which can be costly on long datasets.
- The latest observation/transition matrices for out-of-sample impact dates
  must be explicitly provided in the supplied arrays; impact times cannot
  exceed `nobs`.
- The algorithm describes fixed-parameter **signals**, not noisy future
  observation realizations. Results can differ from the detailed
  `NewsResults.news` convention in statsmodels 0.14.6 when measurement errors
  are correlated within a period (the same limitation as v0.193.0).
- Native Windows `fpm build` has not been performed. GNU Fortran 14.2.0 was
  used for the library, tests and examples.

Suggested next work: build on this engine with adapters for additional
fitted state-space model families, or move to other unimplemented statsmodels
algorithms if extending these adapters provides less new numerical coverage.
