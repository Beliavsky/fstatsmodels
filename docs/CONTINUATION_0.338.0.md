# Continuation 0.338.0 — Multivariate conditional-mean independence tests

This independent extension adds `mddm_test` and `mddm_test_results` to
`statsmodels_martingale_difference`, also exported by `statsmodels`,
`statsmodels_dist_dependence` and `statsmodels_tsa`. Existing APIs are
unchanged. The method is based on the MDD matrix of Lee and Shao (2018)
and matrix-norm testing ideas related to:

Wang, G., Zhu, K. and Shao, X. (2022). Testing for the Martingale Difference
Hypothesis in Multivariate Time Series Models. *Journal of Business &
Economic Statistics*, 40(3), 980–994.
https://doi.org/10.1080/07350015.2021.1889568

This version implements an independent-pairs, fixed-design wild bootstrap
for the unconditional-mean null E(Y|X)=E(Y), not the paper's complete
parametric time-series specification tests with estimated parameters.

## Statistics

Let X have q columns and Y have p columns, with n independent observation
pairs. Write r_i = y_i - mean(y), D_ij = ||x_i-x_j||, and
H = I - 11^T/n. The MDD matrix is the positive-semidefinite V-statistic

    A = -R^T D R / n^2 = R^T (-H D H) R / n^2.

The population matrix vanishes under conditional-mean independence, under
appropriate moment conditions. Three statistics are returned in this order:

    T(1) = n * trace(A)
    T(2) = n * ||A||_F
    T(3) = n * lambda_max(A).

Trace aggregates conditional-mean dependence across response dimensions;
the other norms emphasize larger eigenvalues. The norms coincide for
scalar responses and rank-one matrices. These V-statistics are distinct
from the existing scalar U-centered, standardized `mdd_test` statistic.
The matrix and statistics depend on the relative scales of response
columns; common scaling, shifts, and orthogonal rotations preserve the
bootstrap comparisons. Standardize individual columns beforehand if the
scientific question calls for equal weighting of differently scaled series.

For bootstrap draw b, draw independent mean-zero unit-variance multipliers
w_i and set r_i^* = w_i r_i - mean_j(w_j r_j). Use one common w_i across all
response coordinates, not independent weights per column. Keep X fixed;
compute A^* using the same negative distance kernel, and apply all three
norms to that matrix. The null is imposed through mean-zero multipliers;
response residuals retain their observation-specific scale and cross-response
structure. The empirical tail probabilities are

    p(k) = (1 + count(T^*(k) >= T(k))) / (B+1),
    mcse(k) = sqrt(p(k)*(1-p(k))/(B+1)).

A relative comparison allowance of 512*epsilon is used for numerical ties.
The p-values are marginal tests of the same null, not jointly adjusted
p-values. Choose a norm in advance or apply an appropriate multiplicity
correction when selecting among norms. This is an asymptotic bootstrap,
not an exact finite-sample test, and it assumes independent observations
and the usual moment and regularity conditions. It does not test full
statistical independence or partial/conditional independence given controls.
It is not automatically valid for serially dependent or clustered pairs,
including overlapping lag vectors, or residuals from estimated conditional
mean models. Such applications need additional inference and/or refitting.

## API

```fortran
use statsmodels, only : mddm_test, mddm_test_results, mdd_success

type(mddm_test_results) :: fit
fit = mddm_test(x, y, nresamples=999, seed=12345, wild='mammen')
if (fit%status == mdd_success) then
    print *, fit%statistic, fit%pvalue, fit%mcse
end if
```

Both x and y independently accept a real(dp) vector or matrix. Matrices
store observations in rows, and vectors represent single columns.
At least four observations are required; the row counts must agree.
`nresamples` defaults to 999; zero computes the observed statistics only
and returns NaN p-values/MCSEs with no allocated draws. `seed` defaults to
12345 and must be in [1,2147483646]. `wild` accepts `rademacher` (default),
`mammen` and `normal`. The local Park–Miller random generator uses the
same multiplier implementations as the existing scalar MDD tests and does
not modify the Fortran global random state. Constant predictor vectors
or constant response vectors (all columns constant) return `mdd_degenerate`.
Constant individual columns, duplicated columns, and rank-deficient
responses are allowed. Nonfinite observations, incompatible shapes and
unsupported options return `mdd_invalid`.

Outputs: `nobs`, `ndim`, `nresponse`, `nresamples`, `seed`, `wild`,
`used_sort`, `completed_resamples`, `matrix`, `scaled_matrix`,
`scale_exponent`, `units_overflow`, `statistic(3)`, `scaled_statistic(3)`,
`pvalue(3)`, `mcse(3)`, `n_extreme(3)`, and `scaled_draws(3,B)`.
`matrix` is the unmultiplied sample A; `statistic` includes the sample-size
factor. All scaled quantities share a power-of-two exponent, with original
units equal to `scale(scaled_value, scale_exponent)` when representable.
Bootstrap draws are stored only in scaled units. Original-unit overflows
return NaN and set `units_overflow`; extreme underflows may return zero.
The scaled statistics and p-values remain available. Failed eigensolves
return `mdd_eigen_failure`; any uncompleted draws remain NaN and no p-values
are computed. Always check `status`.

## Computation

Normalize and translate X and Y using common binary scales for each
argument, preserving differences in the presence of large constant offsets.
For scalar X, sort once and cache sorted gaps; use the prefix/suffix identity

    A = (2/n^2) sum_i (x_(i+1)-x_(i)) c_i c_i^T,
    c_i = sum_(j<=i) r_(j).

For multivariate X, cache the symmetric negative distance matrix once and
compute each draw via two matrix products on centered responses. The matrix
is explicitly symmetrized. A scaled Jacobi eigensolve obtains all three
norms, clipping only numerical negative eigenvalues after a PSD check;
the returned observed matrix itself is not projected onto the PSD cone.
Small dependence can be obscured by finite-precision cancellation.

For fixed p, the scalar-X path needs O(n log n) preparation and O(n) work
per draw, with no quadratic sample-size allocation. More generally its
per-draw cost includes O(n*p^2) and the p-by-p eigensolve. Multivariate
predictors require O(n^2*q) preparation, O(n^2) distance storage and
O(n^2*p+n*p^2) matrix products per draw. The response dimension is capped
at 128, cached distances at ten million elements, input elements at ten
million, draws at one million, and the estimated work budget at 4e8; these
limits can return `mdd_budget` before allocation. The work limit is a
heuristic, not a wall-clock guarantee. No external dependency is added.

## Verification

```sh
python tools/generate_mddm_test_reference.py
python tools/verify_mddm_test_gfortran.py --all --regressions --jobs 4
fpm run --example mddm_test_example
```

The independent reference uses NumPy long-double centered dense distance
kernels and `eigvalsh`, with an independently implemented multiplier stream.
129 reference datasets and 2,378 individual draws pass; 12,476 checks in
both checked and optimized GNU Fortran 14.2 builds. Maximum scaled error
8.9817e-13 (including the large-sample analytic test). Tests cover all
three norms and multipliers, scalar/matrix generic interfaces, cross-response
rank deficiency, tied observations, extreme scales and offsets, the existing
MDDM estimator, orthogonal and affine invariance, exact seeded reproducibility,
global RNG isolation, invalid options and resource bounds. A 100,000-row
binary predictor sample with two proportional responses has closed-form
trace, Frobenius and spectral norms of 0.625 before the n multiplier.
The example's three p-values are 0.005 with 199 draws, and it verifies all
three public module exports. The integrated build also compiled all 247 library units and 701 test/example
sources and passed all twenty selected earlier runtime regression suites.
Unchanged compilation units were reused. FPM was unavailable in the verification
environment.

## Suggested next development

Add residual MDD tests of conditional-mean independence with additional
covariates, starting with the linear-control adjustment of Jin, Yan and
Matteson (2018), distinct from partial MDD projection. This would provide
a test of E(Y|X,Z)=E(Y|Z) under explicit conditional-mean assumptions.
Alternatively implement the paper's model-refitting time-series bootstrap
in a separate development, not by treating lagged observation pairs as iid.
