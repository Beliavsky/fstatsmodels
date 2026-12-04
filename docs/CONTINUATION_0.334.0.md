# v0.334.0 — partial martingale difference divergence and correlation

Adds `partial_mdd_statistics`, `partial_mdd_results`, `partial_mdd_test`
and `partial_mdd_test_results` to `statsmodels_martingale_difference`.
All four are reexported by `statsmodels`, `statsmodels_dist_dependence`,
and `statsmodels_tsa`. This is an independent extension to statsmodels,
not a translation of a Python statsmodels API. The estimator and the
upper-tail permutation procedure follow Park, T., Shao, X., and Yao, S.
(2015), *Partial martingale difference correlation*, Electronic Journal
of Statistics 9(1), 1492–1517, https://doi.org/10.1214/15-EJS1047,
Definition 4.2 and Section 5. No external library is required.

## API

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : partial_mdd_statistics, partial_mdd_results, &
    partial_mdd_test, partial_mdd_test_results, mdd_success
! x: predictors, y: response, z: controls. Each may be a vector or
! matrix, with n observations in rows and at least one column.
type(partial_mdd_results) :: s
type(partial_mdd_test_results) :: t
s = partial_mdd_statistics(x,y,z)
t = partial_mdd_test(x,y,z,nresamples=999,seed=12345)
if (s%status == mdd_success) print *, s%pmdd, s%pmdc
if (t%status == mdd_success) print *, t%statistic, t%pvalue
```

All eight combinations of rank-1 and rank-2 arguments are accepted by
both routines. Observations must match across arguments, with at least
four observations, at least one variable in each group and all values
finite. Matrices may contain tied and constant variables. Inputs are not
mutated. `nresamples` defaults to 199; `seed` defaults to 12345 and must
be in [1,2147483646]. A local Park-Miller generator and Fisher-Yates
shuffle leave Fortran's global random number generator untouched.

## Estimators and geometry

Let B_ij = ||y_i-y_j||^2/2, C_ij = ||z_i-z_j|| and
D_ij = ||(x_i,z_i)-(x_j,z_j)||. All norms are Euclidean. For a symmetric
zero-diagonal distance matrix A, its U-centered form for i != j is

    U(A)_ij = A_ij - (A_i.+A_j.)/(n-2) + A_../((n-1)(n-2)),

where A_i. and A_.. are row and grand sums. Its diagonal is set to zero.
Define the inner product of U-centered matrices as

    <A,B> = sum_(i!=j) A_ij B_ij / (n(n-3)).

The sample projection is beta = <U(B),U(C)>/<U(C),U(C)> and
R = U(B) - beta U(C). If the control norm vanishes, use beta=0. Then

    pmdd = <R,U(D)>,
    pmdc = pmdd / (sqrt(<R,R>) sqrt(<U(D),U(D)>)).

Only the response matrix is projected. The denominator uses the full
joint distance matrix U(D), not its residual after projection onto U(C).
This distinction matters: ordinary partial correlation algebra applied
to separate X, Y and Z distance matrices is not the published pMDC.

The names `pmdd` and `pmdc` denote the signed sample measures in the
paper (the U-centered analogs of squared MDD and MDC, not their square
roots). Neither is clipped at zero; pmdc is bounded by [-1,1] with
roundoff clipping. U-centering corrects distance-inner-product bias,
but the projected ratio estimator is not claimed to be exactly unbiased.
A zero population partial MDD is not in general equivalent to full
conditional-mean independence given Z. This is a projection-based
measure, not a conditional independence test or a causal effect.

A constant Z reduces the sample pMDD/pMDC to the existing unbiased
squared MDD and bias-corrected squared MDC respectively. With a
numerically vanishing control norm, use the unprojected response and
set `control_degenerate`. With a numerically vanishing response residual
or joint norm, return zero pMDD and pMDC and set `residual_degenerate`
or `joint_degenerate`. Numerical degeneracy uses a threshold of 128
machine epsilons relative to the relevant raw-distance scale. A sample
may be degenerate even with nonconstant observations, particularly at
small n. Estimator status remains successful for these defined zeros;
inspect flags before interpretation. Permutation inference returns
`mdd_degenerate` and a NaN p-value for degenerate response residuals
or joint matrices. A degenerate control alone does not prevent testing.

## Numerical and computational details

The routine subtracts a per-column origin and uses power-of-two scaling
for each group, preserving relative column units within each group. The
joint X,Z distance calculation has a common scale for both groups: it
does not independently standardize X and Z, which would change the
estimand. The separately scaled control matrix is used for projection.

The residual is formed directly to avoid subtracting nearly equal
squared norms. When the control is nondegenerate, R is orthogonal to
U(C); the numerator can equivalently be calculated as <R,U(D-C)>.
Compute each D-C distance as dx*(dx/(hypot(dx,dz)+dz)), where dx and dz
are the X and Z distances in joint units. This rationalization prevents
loss of a small joint-distance increment when controls dominate. The
joint norm used for pMDC remains the norm of U(D).

The result fields include:

- `nobs`, `ndim`, `nresponse`, `ncontrols`, `status`;
- `pmdd`, `pmdc`, `projection_beta` in original units (pmdc dimensionless);
- `scaled_pmdd`, `scale_exponent`: physical pMDD equals
  `scale(scaled_pmdd,scale_exponent)` when representable;
- `scaled_projection_beta`, `scaled_control_norm`, `scaled_residual_norm`,
  `scaled_joint_norm` in the internally normalized units;
- `control_degenerate`, `residual_degenerate`, `joint_degenerate`,
  `units_overflow` (an unrepresentable original-unit result is NaN).

Underflow to zero, and loss of information if relative scales are beyond
the binary64 representable range, remain possible. The input variables'
measurement units affect the joint distance geometry. Translate inputs
or multiply all predictor/control distances by the same positive factor
without changing pMDC; changing their relative units can change pMDC.
Consider standardization explicitly when appropriate for an application.

The estimate requires three passes over unique pairs: row sums,
projection coefficient, and final inner products. It uses O(n^2(p+q+r))
time and O(n(p+q+r)) memory for p predictors, q responses and r controls.
The permutation method caches four packed triangular arrays, then does
O(n^2) work per draw. Work and allocation guards return `mdd_budget` for
large requests (up to four million pairs for resampling, 200 million
estimated pair operations and one million resamples; actual permitted
sample size depends on all arguments). Invalid input returns `mdd_invalid`.

## Inference and limitations

`partial_mdd_test` holds Y,Z fixed and permutes X rows. Each draw
recomputes the joint X,Z distance geometry and U-centering; the projected
response is reused. The test statistic and `draws` are in scaled pMDD
units (same positive scale across permutations). The upper-tail Monte
Carlo p-value is `(1+n_extreme)/(1+nresamples)`, with a small relative
tolerance for numerical ties. `mcse` is the estimated Monte Carlo
standard error using the adjusted p-value and nresamples+1. Set
`nresamples=0` for the statistic without a p-value or allocated draws.
`statistics` contains the full original-sample estimate.

This implements the permutation procedure studied in Section 5 of the
paper. Its randomization justification requires exchangeability of X
relative to the paired Y,Z observations under the null. The general
composite null of zero partial MDD, or conditional mean independence
given Z with X associated with Z, does not in itself imply such
exchangeability. The procedure should not be interpreted as an exact
conditional test under arbitrary dependence. Serial dependence is not
handled by ordinary row permutation; a valid time-series/conditional
resampling method remains separate future work. There is no wild or
conditional bootstrap in this version.

## Verification

```sh
python tools/generate_partial_mdd_reference.py
python tools/verify_partial_mdd_gfortran.py --all --regressions --jobs 4
fpm run --example partial_mdd_example
```

The independent NumPy reference constructs dense U-centered matrices
and checks the orthogonalized numerator against the direct definition.
The included fixture covers 181 datasets and 2,085 seeded permutation
statistics, including 84 negative pMDC estimates. Checked and optimized
GNU Fortran 14.2 builds both pass 11,207 checks. Maximum scaled error is
1.84130e-12 in the checked build and 1.53411e-12 under `-O3 -march=native`.
Tests cover all argument ranks, multivariate responses, constants, ties,
small samples, exact degeneracy, extreme scales, large offsets, signed
estimates, reduction to ordinary MDD with constant controls, affine
scaling, invalid inputs, resource guards, RNG isolation and defaults.
The integrated example reports pMDD=0.16619797, pMDC=0.44796396 and
permutation p-value=0.001 with 999 permutations. This is a constructed
illustration, not empirical evidence for the validity of permutation
inference with dependent data.

The integrated checked build compiled all 247 library units and 693
test/example sources, reusing unchanged units from the verified v0.333.0
build. All 16 selected earlier runtime regression suites passed. The
preexisting unrelated GNU linker executable-stack warnings remain. FPM
was unavailable in the verification environment.

## Suggested next development

Implement the volatility martingale difference divergence matrix
(VMDDM) for conditional-variance dependence, then cumulative lagged
VMDDM for multivariate volatility dimension reduction. Formal MDDM
rank hypothesis tests and conditional resampling for pMDD remain
separate potential extensions.
