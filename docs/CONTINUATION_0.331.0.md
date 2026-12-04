# v0.331.0 — MDD matrices, fast scalar MDD and screening

Adds `mddm_fit`, `mdd_statistics_fast`, `mdd_screen`, `mddm_results`,
`mdd_screen_results` and `mdd_eigen_failure` to `statsmodels_martingale_difference`;
all are reexported by `statsmodels_dist_dependence` and `statsmodels`. Existing
v0.330.0 scalar statistics and inference are unchanged. The new functionality
is an independent statistical extension, not a literal translation of a
Python statsmodels API. The existing portable SciFort symmetric Jacobi eigensolver
is reused, with no new external dependencies.

## Usage

```fortran
use statsmodels, only : mddm_fit, mddm_results, mdd_statistics_fast, mdd_results, &
    mdd_screen, mdd_screen_results, mdd_success
! x is (n,p), y_matrix is (n,m), and y is (n), all real(real64).
type(mddm_results) :: f
type(mdd_results) :: s
type(mdd_screen_results) :: screen
f = mddm_fit(x, y_matrix, n_components=2)
s = mdd_statistics_fast(x(:,1), y)
screen = mdd_screen(x, y, top=5)
if (f%status == mdd_success) print *, f%eigenvalues, f%loadings
if (s%status == mdd_success) print *, s%mdc, s%mdc2_unbiased
if (screen%status == mdd_success) print *, screen%selected
```

At least two finite, aligned observations are required. `mddm_fit` also
accepts a vector predictor, and the response must be a rank-two array.
`mdd_screen` requires a rank-two predictor matrix and a scalar response.
`mdd_statistics_fast` takes two vectors; its result type and units are the
same as the original scalar `mdd_statistics`. It is an explicit separate
API so existing calls, including resampling and the original work guard,
retain their behavior.

## Divergence matrix

Reference: Lee and Shao (2018), *Martingale Difference Divergence Matrix
and Its Application to Dimension Reduction for Stationary Multivariate Time
Series*, JASA 113, 216–229, https://doi.org/10.1080/01621459.2016.1240083.
For row observations x_i, y_i, let R_i = y_i - mean(y) and A_ij = ||x_i-x_j||.
The empirical biased divergence matrix is

    M = -R^T A R / n^2.

It is symmetric positive semidefinite in exact arithmetic. Its diagonal
contains the biased squared MDD of each response coordinate. The population
null space characterizes the linear combinations of the response whose
conditional mean is constant. The matrix measures response-side, not
predictor-side, dimension reduction. `matrix` is the empirical M; the
columns of `eigenvectors` correspond to descending `eigenvalues`. The largest
absolute coordinate of each eigenvector is made nonnegative for reproducibility;
repeated eigenvalues need not have a unique eigenbasis. Tiny negative numerical
eigenvalues are clamped to zero, while a materially non-PSD matrix or failure
to converge returns `mdd_eigen_failure=4`.

`rank` is the number of eigenvalues strictly exceeding `rtol*largest_eigenvalue`;
`rtol` defaults to 64 machine eps times the response dimension. It is a
numerical rank, NOT a statistically consistent dimension-selection procedure.
`n_components` defaults to that rank; supply any integer between zero and m
explicitly to retain that many leading eigenvectors. `loadings` is m by
n_components; `scores` is the centered response times those loadings (n by
n_components). Scores are returned in original response units. Responses
are not individually standardized; changing their relative scales changes
M and its eigenspaces. Standardize columns explicitly if desired. Similarly,
separate scaling of predictor columns changes their Euclidean distance.

The input is shifted and normalized using common power-of-two exponents for
predictor and response blocks. `scaled_matrix` and `scaled_eigenvalues` are
in internally scaled units, with physical units recovered by multiplying by
2**scale_exponent. Eigenvectors do not depend on that common scale. Overflow
in an individual physical result produces NaN and sets `units_overflow`,
leaving the dimensionless loadings and scaled eigensystem available. Very small
values may underflow. The Jacobi solver receives a unit-scale matrix to avoid
its absolute convergence tolerance affecting results at small scales.

For multiple predictor dimensions the implementation accumulates pairs without
constructing A: O(n^2*(p+m^2)) time and O(n*(p+m)+m^2) extra memory, including
scores. For a scalar predictor, sort x, let g_k = x_(k+1)-x_(k), and let
C_k = sum_{i<=k} R_(i). The equivalent formula is

    M = 2/n^2 * sum_{k=1}^{n-1} g_k C_k C_k^T.

This is a sum of positive semidefinite outer products. Prefix sums for the
first half and suffix sums for the second half reduce endpoint cancellation.
Time is O(n log n + n*m^2 + m^3), including eigendecomposition, and memory
is O(n*m+m^2). `used_sort` identifies this path. Budget guards limit the
response dimension to 128, n*(p+m) to 10 million, and the appropriate
pair or sorted work estimate to 200 million. These are conservative resource
limits, not mathematical limitations of the estimator.

## Fast scalar estimates

Reference: Shao and Zhang (2014), *Martingale Difference Correlation and Its
Use in High-Dimensional Variable Screening*, JASA 109, 1302–1318,
https://doi.org/10.1080/01621459.2014.887012. The U-centered conventions are
as in v0.330.0. The fast method uses the decomposition of the absolute
predictor distance into nonnegative gaps times binary split-distance matrices.
For split k, D-centering is equivalent to a rank-one outer product of centered
split indicators. For nested splits k<=l, the unnormalized D-centered
inner product is 4*k^2*(n-l)^2/n^2. The U-centered inner product is
4*k*(k-1)*(n-l)*(n-l-1)/((n-1)*(n-2)). These factorizations permit the
predictor distance variance and its bias-corrected counterpart to be calculated
with prefix sums over the sorted gaps, instead of a quadratic pair loop.

For U-centered cross products, the split's within-left, within-right and
cross-group entries are respectively -2*h*(h-1)/D, -2*k*(k-1)/D and
2*(k-1)*(h-1)/D, where h=n-k and D=(n-1)*(n-2). The singleton split matrices
are zero. The U-centered response matrix is equivalent to U-centering the
zero-diagonal matrix of negative pair products of shifted responses, because
U-centering annihilates additive row/column effects. Prefix/suffix sums and
pair-product sums compute all split cross products in linear time after
sorting. The response shift excludes the most extreme observation when
computing the U-centered response norm, avoiding cancellation in a nearly
singleton sample. The biased scalar statistics use the same gap identity
as the matrix. Samples of size <=32 use the original direct estimator.
The method is exact in real arithmetic, not an approximate distance sketch.
The fast algorithm uses O(n log n) time and O(n) extra memory and supports
up to two million observations. It computes estimates, not bootstrap tests.
The old `mdd_test` still uses the original quadratic algorithm.

## Screening

`mdd_screen(x,y,top=...,unbiased=...)` computes marginal squared MDC for every
predictor column using the fast algorithm. By default it uses the nonnegative
biased score; `unbiased=.true.` instead uses the signed bias-corrected squared
MDC, requiring n>=4. Constant or U-degenerate pairs have score zero, as in
`mdd_statistics`. `scores` is in original predictor order; `order` is the
one-based descending-score ranking (stable for exact ties), and `selected`
contains its first `top` elements. `top` defaults to all predictors and may
be zero. Screening uses O(p*n log n + p log p) time, O(n+p) temporary
memory, and is guarded at n*p<=20 million and n<=2 million. It is a marginal
ranking method, not a multiple-testing or false-discovery-control procedure;
it can miss joint-only effects and does not correct for collinearity.

## Verification

```text
python tools/generate_mddm_reference.py
python tools/verify_mddm_gfortran.py --all --regressions --jobs 4
bash tools/verify_dist_dependence_gfortran.sh
fpm run --example mddm_example
```

GNU Fortran 14.2.0: 102 independent dense scalar cases and 90 dense matrix
cases, 2,883 total numerical/metadata/validation checks, maximum scaled
discrepancy 8.9817e-13. The independent NumPy generator uses long-double
explicit D/U-centered distance matrices and direct matrix products, and
NumPy eigenvalues. Cases include ties, constant/near-singleton designs,
large common offsets, scales of 2**(+/-200), rank deficiency, zero retained
components, and overflow of physical units. Tests also exercise closed-form
100,000-row scalar and rank-one matrix calculations, screening, and invalid
arguments. The optimized standalone build `-O3 -march=native` passed the same
2,883 checks with the same reported maximum scaled discrepancy.

Integrated `-std=f2018 -Werror=implicit-interface -fcheck=all` build passed:
247 library compilation units and 687 test/example files, with identical
unchanged compilation units reused from the preceding verified build. The
integrated example recovered a rank-one direction with loading proportional
to (1,2). Thirteen preceding runtime suites passed (MDD, distance dependence,
Dominguez–Lobato, serial dependence, extended variance ratios, Chow–Denning,
multiple breaks, long memory, ARFIMA, stability, breakvar, block jackknife,
Diebold–Mariano). The standalone distance-dependence suite passed 4,989 checks
and strict count-callback compilation passed. FPM was not installed; existing
unrelated compiler/linker warnings remain. There is no formal size/power
study, cumulative lagged MDDM for time series, or inference for matrix rank.

## Suggested next development

Implement partial martingale difference correlation (Park, Shao and Yao),
including U-centered projection onto a control distance matrix, bias-corrected
partial dependence measures, degeneracy diagnostics, and carefully documented
resampling tests. Partial MDC is not in general equivalent to testing
conditional-mean independence given the control variables.
