# v0.419.0 — Distance-based nongrid autoregressive GEE

## New functionality

All seven standard GEE families now support nongrid association estimation at
the already translated links. `gee_ar1_fit` adds two optional arguments at the
end of its existing argument list: `time` (real(dp), rank 1) and
`statsmodels_compat` (logical). Existing grid calls and positional arguments
are unchanged. Include an intercept in `x` explicitly, if desired.

```fortran
fit = gee_ar1_fit(y,x,groups,family='gamma',time=time, &
    cov_type='bias_reduced')
fit = gee_ar1_fit(y,x,groups,family='gamma',time=time, &
    statsmodels_compat=.true.)
con = gee_fit_constrained(y,x,groups,r,q,family='gamma', &
    cov_struct='autoregressive',ar1_time=time)
```

Times are finite scalar observations in the same order as `y`, strictly
increasing within each group. Groups may be interleaved. With a time argument,
the solver iteratively estimates nonnegative association via the upstream
pairwise weighted nonlinear least-squares method. If the current association
is `rho`, the next association minimizes

```
sum_ij [(z_i - a**d_ij * z_j)**2 / (1-rho**(2*d_ij))], 0 <= a < 1
```

where `d_ij = time_i-time_j > 0` for all within-group pairs and `z` is the
Pearson residual. The common scale factor cancels. For numerical stability,
the objective's constant part is subtracted, its coefficients are normalized,
and the selected minimum is refined with a bracketed derivative root. The
right bracket is moved together with its center, correcting upstream's
potential failure to bracket a legitimate interior minimum. Near-zero
association follows the upstream zero-boundary convention. A solution too
close to one or a failed bracket returns nonzero fit status instead of silently
claiming convergence.

## Actual-distance versus upstream compatibility

The docstring of statsmodels 0.14.6 `Autoregressive(grid=False)` describes
correlation `a**distance`, and its association update does use actual distances.
However, `covariance_matrix` and `covariance_matrix_solve` in that release use
integer row positions regardless of the supplied time vector. By default the
Fortran solver implements the documented correlation `a**abs(t_i-t_j)`.
Its Markov structure permits an O(n) tridiagonal precision multiplication
using the adjacent correlations and innovation variances. Setting
`statsmodels_compat=.true.` instead uses upstream's index-based covariance
with the same distance-based association update. Both modes are tested.

The `gee_results` type records `ar1_nogrid`; `ar1_time` is allocated for actual
distance covariance and retains the original row order, allowing score tests to
use the same working precision. Constrained fits pass through `ar1_time` and
the compatibility option; their restrictions and score tests use the same
reduced model. All three covariance choices, prediction, and unweighted QIC
and score tests remain available. Precision-weighted ordinary fits use the
existing symmetric precision-weight convention; the nongrid association
update ignores observation weights, as upstream does. Weighted QIC, score and
constrained estimation remain unsupported.

## Limits and classification

- Only scalar real-valued times are supported, not multidimensional distance
  functions or arbitrary distance matrices. Times must increase within each
  cluster. Actual-distance covariance requires a minimum gap of 1e-8 time units.
- At most two million within-cluster pairs are stored. The association update
  has quadratic pair complexity; covariance precision multiplication is linear
  in cluster size. Nongrid association cannot be negative.
- The documented actual-time working covariance corrects the upstream
  implementation discrepancy and is not counted as a distinct translated
  upstream algorithm. The precision-weight convention remains an extension.
- Existing domain restrictions, fixed NB2 alpha and compound-Poisson Tweedie
  powers between one and two are retained.

## Reproducibility

Run `python tools/generate_gee_ar1_nogrid_reference.py` with statsmodels 0.14.6,
NumPy and SciPy to generate the fixture. It uses independently solved dense
cluster estimating equations and direct upstream compatibility fits. Three
upstream fitting attempts encountered the documented right-bracket error; the
independent reference and Fortran results succeeded. The script distinguishes
these from the successful direct comparisons.

Run `python tools/verify_gee_ar1_nogrid_gfortran.py` for a clean checked build and
the targeted suite; use `--regressions` after extracting the separately
packaged v0.413.0 historical GEE fixtures. No external BLAS/LAPACK is required.
