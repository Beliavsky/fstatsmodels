# Continuation 0.339.0 — Linear-control conditional-mean independence (LinMDD)

This independent extension adds `linmdd_test` and `linmdd_test_results` to
`statsmodels_martingale_difference`, re-exported through `statsmodels`,
`statsmodels_dist_dependence` and `statsmodels_tsa`. It implements the
residual-based statistic and predictor-only permutation of:

Jin, Z., Yan, X. and Matteson, D. S. (2018). Testing for Conditional Mean
Independence with Covariates through Martingale Difference Divergence.
Proceedings of the 34th Conference on Uncertainty in Artificial Intelligence,
1–11. https://proceedings.mlr.press/r16/jin18a.html

The fixed-design refitted wild bootstrap is an additional method implemented
here; it is not the published paper's permutation procedure. No upstream
statsmodels API is being translated in this particular extension. No new
external Fortran dependencies are required.

## Hypothesis and statistic

Let X, Y and Z be vectors of additional predictors, responses and existing
controls. Assume that E(Y|Z) is affine in Z. Under that assumption,

    H0: E(Y|X,Z) = E(Y|Z)

is equivalent to E(V|U)=0 for V=Y-E(Y|Z) and U=(X,Z). This is a
conditional-mean hypothesis, not a test of full conditional independence.
It can detect nonlinear additional predictor effects, and is distinct from
`partial_mdd_test`, which projects U-centered distances rather than
regressing the response on the original controls.

The routine always includes an intercept in the null regression. Let Q
have orthonormal columns spanning the (numerically retained) control design
[1,Z]. Compute R=(I-QQ^T)Y. Let D_ij=||(X_i,Z_i)-(X_j,Z_j)|| and
H=I-11^T/n. The statistic is the nonnegative V-statistic

    T = n*MDD_n^2(R|U) = trace(R^T(-H D H)R)/n
      = -2/n * sum_(i>j) D_ij dot(R_i,R_j).

The residuals have zero column means because an intercept was included.
The factor n is optional in the paper's empirical tail comparison and
makes no difference to the resampling p-values. The routine uses ordinary
Euclidean distances, preserving the relative physical units of X and Z.
The response coordinates are likewise not individually standardized;
standardize columns beforehand if equal weighting is appropriate.

## Resampling

- `method='wild'` (default): keep X and Z fixed. Generate one independent
  mean-zero, unit-variance multiplier per observation, shared across the
  response coordinates. For the bootstrap response Y*=fitted+w*R, refit
  the null model using the same controls. By linearity its residuals are
  R*=(I-QQ^T) diag(w) R. The control basis is reused rather than refactored
  for each draw. Compute T* with the original joint distance kernel.
  This is a fixed-design residual wild-bootstrap extension. The conditional
  mean model must be correctly specified under the null; independence of
  observation pairs, moment/regularity conditions and non-dominant leverage
  are important. No HC2/HC3 residual correction is applied. This is an
  asymptotic approximation, not an exact finite-sample test or a proof of
  uniform validity over arbitrary control designs.
- `method='permutation'`: permute X only, leaving paired Y and Z (and the
  fitted null residuals) unchanged. Recompute the joint distances for
  every permutation. This is the paper's LinMDD permutation scheme.
  Valid permutation inference requires the relevant exchangeability;
  conditional-mean independence alone does not generally justify
  shuffling X when X and Z are dependent or residual distributions depend
  on X. Use the fixed-design bootstrap in preference to the permutation
  when exchangeability is doubtful and the bootstrap assumptions are met.

Both procedures report p=(1+count(T*>=T))/(B+1), a plus-one correction
rather than the uncorrected empirical proportion in the paper, and
mcse=sqrt(p*(1-p)/(B+1)). Comparisons include a relative tolerance of
512*epsilon and an absolute summation allowance of 128*epsilon times the
larger absolute-term sum. This protects ties, including a kernel with no
variation left after projection onto the residual space. It also means
signals below numerical resolution cannot be distinguished reliably.

Serially dependent or clustered samples, overlapping lag vectors,
nonlinear control models not represented by a supplied basis, large
adaptive control-model selection, and model misspecification are not
handled by these inference methods. A rejection can reflect a misspecified
control conditional mean, not solely additional predictor dependence.
Supplying a fixed polynomial/spline basis as Z extends the affine model in
those columns, but automatic sieve selection is not implemented.

## API

```fortran
use statsmodels, only : linmdd_test, linmdd_test_results, mdd_success

type(linmdd_test_results) :: fit
fit = linmdd_test(x, y, z, nresamples=999, seed=12345, wild='mammen')
if (fit%status == mdd_success) then
    print *, fit%statistic, fit%pvalue, fit%mcse
    print *, fit%control_rank, fit%residual_df, fit%max_leverage
end if
```

All eight vector/matrix combinations of x, y and z are available.
Matrices have observations in rows, and vectors are single columns.
At least four observations and one column per input are required; row
counts must agree. No missing or nonfinite values are accepted.

Optional inputs:
- `nresamples` defaults to 999; zero returns observed statistics and
  residuals only, with NaN p-value/MCSE and no draws.
- `seed` defaults to 12345; valid range 1 through 2147483646. The local
  Park–Miller stream does not modify the Fortran global RNG state.
- `method` is `wild` or `permutation`.
- `wild` is `rademacher` (default), `mammen` or `normal`, ignored for
  permutation sampling.
- `rtol` is the pivoted QR rank tolerance relative to unit-norm control
  columns, default max(n,k)*epsilon. Must lie strictly between 0 and 1.

The result includes `nobs`, `ndim`, `nresponse`, `ncontrols`, `method`,
`wild`, `seed`, `nresamples`, `completed_resamples`, `control_rank` (including
intercept), `residual_df`, `rank_deficient`, `rank_rtol`, `max_leverage`,
`residuals(n,m)`, `scaled_residuals(n,m)`, `statistic`, `scaled_statistic`,
`scaled_draws(B)`, `n_extreme`, `pvalue`, `mcse`, `scale_exponent`,
`residual_exponent` and `units_overflow`. Recover original units using
`scale(scaled_statistic,scale_exponent)` and
`scale(scaled_residuals,residual_exponent)` where representable. Overflows
return NaN and set `units_overflow`; underflows may return zero. Scaled
results and p-values remain available in these cases.

Status codes are shared with MDD: `mdd_success`, `mdd_invalid` (invalid
input), `mdd_degenerate` (constant predictor or response, saturated control
span or essentially exact fit), and `mdd_budget` (resource limit). Constant
and exactly collinear individual controls are allowed; redundant columns
are removed numerically, not by changing the joint distance geometry.
If rank truncation removes a substantively relevant direction, the null
model and inference change; inspect the reported rank and leverage.

## Implementation and complexity

Use individually scaled, centered control columns and a twice-
reorthogonalized pivoted modified Gram–Schmidt QR basis with an explicit
intercept. The fitted-value projection is stable for redundant columns
and for very different units across columns. A common binary scale for
joint distances preserves relative units and handles large offsets;
a separate common binary scale is used for response residuals. Use a
packed triangular distance cache and compensated summation for the trace.
Permutation mode caches separate predictor/control distances and fixed
response inner products, avoiding repeated regressions. Negative roundoff
in the mathematically nonnegative V-statistic is clipped to zero.

For n observations, p additional predictors, k controls and m responses,
preparation is O(n*k^2+n*k*m+n^2*(p+k+m)); storage is
O(n^2+n*(p+k+m)). Each wild draw costs O(n*k*m+n^2*m) and each permutation
O(n^2). The resource limits are 256 control columns, 10 million total
input elements, four million packed pairs, one million draws and an
estimated work budget of 4e8. Limits are conservative heuristics and
may reject large problems before allocation. There is no fast general
multidimensional distance algorithm in this version.

## Verification

```sh
python tools/generate_linmdd_reference.py
python tools/verify_linmdd_gfortran.py --all --regressions --jobs 4
fpm run --example linmdd_example
```

The generator independently uses NumPy SVD for regression residuals and
long-double dense centered distance matrices for the statistic and each
resampling draw. The suite verifies all eight overloads, all three wild
multipliers and predictor permutations, exact and near rank deficiency,
constant controls, saturated models, extreme common and mixed units,
large offsets, affine and orthogonal invariance, exact controlled ties,
local random stream reproducibility, invalid inputs, and resource limits.

The checked and optimized GNU Fortran 14.2 builds each passed 143 reference
cases, 2,625 draws, 28 rank-deficient designs and 4,919 checks. Maximum
scaled discrepancy was 6.11e-15 (checked) and 6.44e-15 (optimized) for
ordinary cases. The deliberately truncated near-collinear case differed
by 4.64e-10 as pivoted QR and truncated SVD retain slightly different
subspaces; both return the intended rank. The example's two illustrative
p-values are 0.005 with 199 draws. These are numerical verification and
illustration, not a Monte Carlo study of statistical size and power.

The integrated build compiled all 247 library units and 703 test/example
sources, and all 21 selected earlier runtime regression suites passed.
Unchanged compilation units were reused from the previous checked build.
FPM was unavailable, so GNU Fortran was invoked directly. The existing
linker executable-stack warning from `glm_power_enet.o` remains.

## Suggested next development

Implement multivariate martingale difference hypothesis tests for fitted
time-series models, following Wang, Zhu and Shao (2022), with lag-specific
and aggregate MDD matrix statistics. Then implement model-refitting
bootstrap inference for serially dependent fitted time-series models as a
separate development. Do not apply the independent-pairs LinMDD bootstrap
to overlapping time-series lag vectors without further justification.
