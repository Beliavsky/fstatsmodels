# Continuation 0.340.0 — Multivariate time-series MDH statistics

This independent extension adds `lagged_mddm_test` and
`lagged_mddm_test_results` to `statsmodels_martingale_difference`, with
re-exports from `statsmodels`, `statsmodels_dist_dependence` and
`statsmodels_tsa`. It implements the joint-lag and weighted pairwise
statistics (equations 2.4–2.5) of:

Wang, G., Zhu, K. and Shao, X. (2022). Testing for the Martingale Difference
Hypothesis in Multivariate Time Series Models. Journal of Business &
Economic Statistics 40(3), 980–994.
https://doi.org/10.1080/07350015.2021.1889568

Preprint: https://publish.illinois.edu/xshao/files/2021/02/MDDM_testing.pdf

This is a new econometric extension, not a translation of an upstream
statsmodels API. No additional Fortran dependencies are required.

## Statistics and sample alignment

The martingale difference hypothesis is that the conditional mean of
model errors given the past is zero. The statistics here measure
conditional-mean dependence on a selected finite set of past observations;
they do not test independence of the full conditional distribution or a
nonzero constant error mean. For `y` with T rows and `residuals` with E
rows (E <= T), residual row i corresponds to y row T-E+i. The caller
must supply a contiguous residual array ending at the final observation.
For M=`max_lag`, the common effective sample starts at
`first=max(M+1,T-E+1)` (one-based). An explicitly supplied `first` may be
larger, e.g. to discard initialization or burn-in observations. The
common number of observations is N=T-first+1. All terms use exactly
those N response rows. Each input may independently be a rank-one
vector or rank-two matrix, with observations in rows; the response and
conditioning dimensions need not coincide.

Let e_t be the supplied residuals, r_t=e_t-mean(e), and D_j the Euclidean
distance matrix of the N observations y_(t-j). Define

    A_j = -R^T D_j R / N^2
    L_j^F = N ||A_j||_F
    L_j^S = N ||A_j||_2
    omega_j = (N-j+1)/(N*j^2)
    T_w^F = sum_j omega_j L_j^F
    T_w^S = sum_j omega_j L_j^S

The paper's weight numerator N-j+1 does not change the common sample
size in each individual lag matrix. The joint-lag distance matrix D_J
is computed from rows [y_(t-1),...,y_(t-M)], so the joint statistic is
N times the norm of A_J=-R^T D_J R/N^2. This is a norm of the joint-lag
MDDM, not a norm of the sum of individual MDD matrices. Likewise, the
weighted pairwise statistic sums *norms*, not matrices. The Frobenius
norm and spectral norm (largest eigenvalue for a PSD matrix) are returned.
For one lag, the corresponding joint and pairwise statistics coincide.
A constant input or residual sample produces zero matrices/statistics.

## API

```fortran
use statsmodels, only : lagged_mddm_test, lagged_mddm_test_results, mdd_success

type(lagged_mddm_test_results) :: fit

! Externally estimated model with right-aligned residuals:
fit = lagged_mddm_test(y, residuals, max_lag=5)
if (fit%status == mdd_success) then
    print *, fit%statistic
    print *, fit%lag_statistic
end if

! Known zero conditional mean (e.g. raw returns under that null):
fit = lagged_mddm_test(y, y, max_lag=5, known_mean=.true., &
                       nresamples=999, seed=12345, wild='mammen')
if (fit%status == mdd_success) print *, fit%pvalue
```

Signature: `lagged_mddm_test(y,residuals,max_lag,first,joint,nresamples,seed,wild,known_mean)`.
The last six arguments are optional. `joint` defaults to true; false
skips the joint calculation and leaves corresponding statistics and
p-values NaN. `nresamples` defaults to zero, `seed` to 12345, `wild` to
`'rademacher'` (alternatives `'mammen'`, `'normal'`), `known_mean` to
false. Asking for resampling without `known_mean=.true.` is invalid,
to avoid treating p-values from fitted residuals as corrected for
parameter estimation. Supplying a shorter residual array does not
cause the last input row to be used as a predictor for itself.

Outputs:

- `statistic(4)`, `pvalue(4)`, `mcse(4)` and `n_extreme(4)` are ordered
  weighted pairwise Frobenius, weighted pairwise spectral, joint
  Frobenius, joint spectral. `lag_statistic(2,M)` gives each lag's
  N-scaled norm statistics, ordered Frobenius then spectral; `lag_pvalue`,
  `lag_mcse` and `lag_n_extreme` have that same shape. Individual p-values
  are not adjusted for examining several lags or statistics.
- `lag_weights(M)`, `lag_matrices(m,m,M)`, `joint_matrix(m,m)` are the
  lag weights and unmultiplied sample MDD matrices. The joint matrix
  is unallocated if joint=.false.
- `scaled_statistic`, `scaled_lag_statistic`, `scaled_lag_matrices`,
  `scaled_joint_matrix`, `scaled_draws(4,B)`, `scaled_lag_draws(2,M,B)`
  use a common binary scaling exponent. Multiply by 2^scale_exponent
  to restore physical units, when representable. Physical outputs
  can be NaN on overflow (units_overflow=true), or round to zero on
  underflow; the scaled quantities remain available.
- `first`, `nobs`, `max_lag`, `nseries`, `nresponse` describe sample
  alignment and dimensions. `completed_resamples` counts completed
  common draws. Draw arrays are unallocated and p-values/MCSE are NaN
  when nresamples=0. Inspect `status` before using the results.

Status values are shared with earlier MDD routines: `mdd_success=0`,
`mdd_invalid=1`, `mdd_budget=3`, `mdd_eigen_failure=4`. Requires
N>=max(4,M), 1<=M<T, nonempty predictor/response columns and finite
entries in the used rows. Unused leading rows and the final predictor
row (not a lagged conditioning value) need not be finite.

## Bootstrap scope

The optional known-mean bootstrap is a restricted fixed-design
multiplier approximation motivated by the cited paper. The predictor
lag vectors are kept fixed. One independent, mean-zero, unit-variance
multiplier per effective time point multiplies the centered residual
vector, shared across all response dimensions, all individual lag
matrices and the joint matrix. Every weighted response is recentered.
The same local Park–Miller random stream is replayed at each lag rather
than storing all weights. It does not alter Fortran's global RNG state.
The plus-one tail correction is p=(1+#(T*>=T))/(B+1), and
MCSE=sqrt(p*(1-p)/(B+1)); a small relative tolerance protects numerical
ties. A zero matrix and zero bootstrap statistics give p=1.

For known conditional means, the null requires martingale difference
errors, and appropriate stationarity, moment, and dependence regularity
conditions still apply. Volatility dependence is not by itself a
violation of the martingale difference hypothesis. This procedure is
not an exact finite-sample test, and no simulation calibration study
is included. For fitted conditional-mean parameters the full Wang–Zhu–Shao
procedure accounts for their estimation by bootstrap re-estimation;
that step is intentionally not included in this version. Use the
statistics without resampling for fitted models until v0.341.0 or an
appropriate external bootstrap. The current method is not a generic
bootstrap for arbitrary non-martingale, nonstationary or clustered errors.

## Implementation and resource limits

The existing `normalize_columns`, `mddm_boot_matrix`, `mddm_norms`,
`mdd_order` and multiplier helpers are reused. A common power-of-two
scale for all original conditioning variables and another for residuals
preserve relative coordinate units. The one-dimensional distance
identity reduces scalar individual-lag preparation to sorting and
subsequent weighted products to cumulative sums. For fixed response
dimension m this requires O(N log N) preparation and O(N) per draw.
For multidimensional conditioning the dense negative distance matrix
is built once per term and reused. Only one such cache is retained at
a time. Dense evaluation costs O(N^2*m+N*m^2+m^3) per draw, in addition
to distance preparation, and O(N^2) kernel storage. Joint conditioning
on several scalar lags is multidimensional. Use joint=.false. to
retain the sorted path at all lags for long scalar series.

Resource checks limit response dimension to 128, draws to one million,
dense distance entries to 10 million, stored lag matrix/draw elements
and working input sizes conservatively, and estimated work to 4e8.
These are implementation heuristics, not mathematical limits. No FFT
approximation or approximate joint distance kernel is used.

## Verification

```sh
python tools/generate_lagged_mddm_test_reference.py
python tools/verify_lagged_mddm_test_gfortran.py --all --regressions --jobs 4
fpm run --example lagged_mddm_test_example
```

The independent Python generator forms dense double-centered distance
matrices in NumPy long-double arithmetic and obtains norms from NumPy
eigensystems. It verifies lag alignment, both aggregate statistics,
individual lag matrices and weights, all three multiplier distributions,
shared draws, all four overloads, scale/translation/rotation invariance,
constant and rank-deficient inputs, invalid input and resource guards,
plus local RNG isolation. A 100,000-observation sorted case checks a
closed-form result, and the long scalar pairwise-only path is exercised.
The checked and optimized GNU Fortran 14.2 builds each passed 105
reference datasets, 1,678 shared bootstrap draws, and 23,033 checks;
maximum scaled discrepancy 8.98e-13. The example verifies all three
public module interfaces and returns p-values 0.005 for the deliberately
predictable known-mean example (199 draws).

The integrated GNU Fortran build covered 247 library units and 705 test/
example sources; 22 earlier runtime regression suites passed. Unchanged
compilation units were reused. FPM was unavailable. The existing linker
executable-stack warning from `glm_power_enet.o` remains.

## Suggested next development

Implement model-refitting fixed-design wild-bootstrap inference for fitted
multivariate time-series conditional-mean models, starting with VAR/OLS
regression and the Wang–Zhu–Shao procedure. Reuse the common lag
statistics and distinguish fixed-design refitting from recursive
simulation. Consider a general user-supplied refitting callback once
the concrete VAR method is verified. Later extend the MDDM tests to
automatic lag selection and nonconsecutive conditioning lags.
