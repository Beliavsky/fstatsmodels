# v0.332.0 — cumulative and joint-lag MDD matrices

Adds `lagged_mddm_fit` and `lagged_mddm_results` to
`statsmodels_martingale_difference`, reexported by `statsmodels_dist_dependence`,
`statsmodels_tsa`, and `statsmodels`. This independent extension of the
statsmodels time-series functionality implements principal conditional-mean
component analysis (PCMC) as described by Lee and Shao (2018), *Martingale
Difference Divergence Matrix and Its Application to Dimension Reduction for
Stationary Multivariate Time Series*, JASA 113, 216–229,
https://doi.org/10.1080/01621459.2016.1240083. See also section 2.4 of Lee's
2017 dissertation for both pairwise and joint constructions.

## Usage

```fortran
use statsmodels, only : lagged_mddm_fit, lagged_mddm_results, mdd_success
! y is a real(real64) vector or an (n,p) matrix, with observations in rows.
type(lagged_mddm_results) :: f
f = lagged_mddm_fit(y, max_lag=5, n_components=3)
if (f%status == mdd_success) print *, f%eigenvalues, f%loadings, f%scores
f = lagged_mddm_fit(y, max_lag=5, n_components=3, joint=.true.)
```

Required: finite observations, n>=3, p>=1, 1<=max_lag<=n-2. `joint` defaults
false, `n_components` defaults to the numerical rank (not statistical rank),
and may explicitly be any integer in [0,p]. `rtol` defaults to
64*epsilon*p and must be finite in [0,1). Status codes are `mdd_success=0`,
`mdd_invalid=1`, `mdd_budget=3`, and `mdd_eigen_failure=4`. Constant series
have zero matrix and zero rank, not an error.

## Estimators

For a single lag j, use the n-j aligned pairs (X_i,Y_i) = (y_i,y_{i+j}),
center the response over those pairs, and form

    M_j = -R_j^T A_j R_j/(n-j)^2,
    (A_j)_{ab} = ||y_a-y_b||_2.

The pairwise cumulative matrix is the unweighted sum of M_j over j=1,...,k,
where k=max_lag. Each lag uses its own aligned sample size and response
mean. This is the explicit finite-sample convention used here; it is also
consistent with the v0.331.0 cross-sectional `mddm_fit` API. In joint mode
there is one matrix, constructed from n-k pairs with response y_t and
predictor (y_{t-1},...,y_{t-k}) concatenated, for t=k+1,...,n. All predictor
distances are Euclidean, with no implicit standardization of variables or
lags. Both matrices are positive semidefinite in exact arithmetic. The
pairwise population null space concerns each included lag separately; joint
conditioning can detect interactions invisible to the pairwise measure.
Neither finite-lag method automatically proves mean independence given the
entire infinite past. Stationarity and suitable moment/weak-dependence
conditions are needed for the associated population interpretation.

## Result fields

`lagged_mddm_results` extends `mddm_results`. The inherited `nobs` is the
original n, `nresponse` is p, `ndim` is p (pairwise) or p*k (joint), and
`max_lag`, `joint`, `nterms`, `term_nobs` identify the estimation design.
`matrix`, `eigenvalues`, and `eigenvectors` describe the cumulative or joint
matrix; eigenvalues are descending. `term_matrices(:,:,j)` is the individual
lag contribution in pairwise mode; in joint mode `nterms=1` and its sole
matrix is the joint matrix. `loadings` and `scores` have shapes (p,nc) and
(n,nc). `remainder_loadings` and `remainder_scores` have shapes (p,p-nc) and
(n,p-nc). Scores project the full-series centered responses, including the
initial observations omitted from lag-pair estimation. Concatenating the two
loading/score arrays yields an orthogonal decomposition of the entire centered
sample; discarding the remainder is a modeling choice, not a formal test.
The convention for eigenvector signs is identical to v0.331.0. Repeated
or close eigenvalues can have nonunique or unstable eigenvectors.

`scaled_matrix`, `scaled_eigenvalues`, and `scaled_term_matrices` use one
common binary exponent, `scale_exponent`. Physical results equal scaled
results times 2**scale_exponent within representable range. The implementation
normalizes each term independently, then aligns all nonzero terms at a
common scale before summation. This preserves the dominant eigenspace even
when physical matrices overflow or underflow. Physical term results are
recovered separately so a smaller representable term is not lost solely
because another term overflows. A term far below the common scale can
underflow in the scaled representation. Individual unrepresentable
physical values are NaN and set `units_overflow`; very small values may
underflow to zero. Scores use the scale of the original responses.

## Algorithm and limits

The v0.331.0 matrix code is factored into internal matrix accumulation and
eigendecomposition routines. The existing cross-sectional APIs retain their
algorithms and result conventions. For a scalar series, pairwise terms use
the sorted-gap method, O(k*n log n) time for k fixed or small relative to n.
For a multivariate series, direct pair accumulation avoids constructing any
n-by-n distance matrix, with O(k*n^2*(p+p^2)) worst-case time. Joint mode
uses one direct matrix accumulation with O((n-k)^2*(p*k+p^2)) worst-case
time except the scalar single-lag case, which sorts. A single eigensolver
call is used for the aggregate, not one per lag. Pairwise extra memory is
O(n*p+k*p^2) including all scores and returned terms; joint mode needs
O((n-k)*p*k+n*p+p^2) for the lag design, scores and matrices. The implementation
is limited to p<=128, n*2*p<=10 million, term count*p^2<=10 million, and in
joint mode (n-k)*p*(k+1)<=10 million. The cumulative work estimate cannot
exceed 200 million (sum of n_j*p^2 for scalar/sorted terms or
n_j*(n_j-1)/2*(predictor_dimension+p^2) for direct terms). The work limit is
a resource safeguard, not an estimator assumption.

## Verification

```text
python tools/generate_lagged_mddm_reference.py
python tools/verify_lagged_mddm_gfortran.py --all --regressions --jobs 4
fpm run --example lagged_mddm_example
```

GNU Fortran 14.2.0: 132 independent dense NumPy reference cases and 4,343
checks, maximum scaled discrepancy 4.2216e-13. References use extended
precision direct distance matrices and NumPy eigenvalues. Cases cover
several lag counts, n=3, rank deficiency, repeated observations, unequal
component scales, offsets, and common scales of 2**(+/-250). Additional
checks verify a 100,001-observation scalar series, joint dependence in an
XOR-type design, orthogonal decomposition and full-series reconstruction,
physical overflow/underflow including mixed term scales, and invalid inputs.
The checked and optimized `-O3 -march=native` standalone builds both pass;
the previous scalar and matrix MDD suite also passes under both builds.
The integrated example recovers the normalized direction (1,2,-1) with
maximum complementary score about 2.22e-16. Integrated build passed with `-std=f2018 -Werror=implicit-interface -fcheck=all`: 247 library
units and 689 test/example sources, reusing unchanged compilation units from
the previous verified build. Fourteen preceding runtime suites passed (MDDM,
MDD, distance dependence, Dominguez–Lobato, serial dependence, extended
variance ratios, Chow–Denning, multiple breaks, long memory, ARFIMA, stability,
breakvar, block jackknife, Diebold–Mariano). Existing unrelated linker warnings
remain. FPM is unavailable in the verification environment.

## Suggested next development

Implement statistical rank selection using the Lee–Shao eigenvalue-ratio
estimator with documented candidate-rank constraints and safeguards for
zero eigenvalues, and consider additional criteria or time-series bootstrap
inference. There is no statistical rank selection or automatic lag selection
in v0.332.0. Partial martingale difference correlation is a separate later
algorithm, followed by volatility MDD matrices.
