# Continuation v0.114.0 — Knockoff regression false-discovery-rate control

Date: 2026-11-16. Complete successor to v0.113.0. Includes both full FPM
package trees and all previous statistical algorithms.

## New algorithms

`src/knockoff.f90` adds fixed-design regression knockoffs,
corresponding to `statsmodels.stats._knockoff.RegressionFDR` and
`statsmodels.stats.knockoff_regeffects` in statsmodels 0.14.6:

- `knockoff_equi_design(exog, seed, noise)` produces unit-norm original
  predictors `exog1`, knockoff predictors `exog2`, and diagonal knockoff
  parameters `s`. The inputs are **scaled, not mean centered**, matching
  Python statsmodels. It requires `n>=2*p`, full column rank, finite values,
  and nonzero predictor norms. No intercept is added by the routine.
- The standardized design uses the equicorrelated construction with
  `s=min(2*lambda_min(X'X),1)`, residual Gram `A=2*s*I-s*s*inv(X'X)` and
  `X_tilde=X-X*inv(X'X)*s+U*sqrt(A)`. `U` is a matrix of orthonormal
  random directions orthogonal to the input X. The algorithm uses a Jacobi
  symmetric eigensolver plus two-pass modified Gram-Schmidt, without BLAS.
- `regression_fdr_fit(endog,exog,effect,seed,noise)` centers the response
  and computes either marginal-correlation effect statistics (`effect='correlation'`,
  default) or difference of absolute ordinary least-squares coefficients
  (`effect='ols'`) from the augmented design `[X,X_tilde]`.
- `regression_fdr_from_stats(stats)` computes FDR estimates for externally
  supplied signed antisymmetric feature scores without generating a design.
  Fitted types are `knockoff_design_results`, `regression_fdr_results`.
- `fit%fdr(j)=#{i:W(i)<=-W(j)} / #{i:W(i)>=W(j)}` and
  `fit%fdr_plus(j)=(1+#{i:W(i)<=-W(j)}) / #{i:W(i)>=W(j)}`. Counts include
  equal values, exactly as in statsmodels. `fit%stats` stores the W vector.
- `fit%threshold(target_fdr,plus)` returns the smallest **positive** W
  threshold with estimated FDR <= target; default `plus=.true.` implements
  the knockoff+ rule that controls FDR under the knockoff assumptions.
  `fit%selected(target_fdr,plus)` returns a logical mask. If no threshold
  qualifies, it returns +Infinity and an all-false selection mask.
- `fit%statsmodels_threshold(target_fdr)` reproduces the statsmodels 0.14.6
  legacy `threshold` method using ordinary FDR estimates, which may return
  a negative W and **must not** be substituted for the knockoff+ rule when
  controlling the conventional FDR.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : regression_fdr_fit, regression_fdr_results
real(real64) :: x(100,12), y(100)
type(regression_fdr_results) :: fitted
! Fill x and y with observed predictors and responses.
fitted = regression_fdr_fit(y,x,effect='correlation',seed=1234)
if (fitted%status/=0) error stop 'Knockoff regression failed'
print *, fitted%stats
print *, fitted%selected(0.10_real64)  ! knockoff+ at FDR 10%
```

An executable complete example is in `example/knockoff.f90`.

## Numerical behavior and limitations

- `seed` is a deterministic *local* Park-Miller/Box-Muller generator seed
  (default 104729); it does not alter the Fortran global `random_number`
  stream. A supplied `noise(n,p)` overrides the seed and is projected
  onto the orthogonal complement of X. This makes cross-language testing
  possible without matching Python's global RNG internals.
- The symmetric square-root of the knockoff residual Gram matrix clips
  roundoff-scale negative eigenvalues to zero. At `s=2*lambda_min`, the
  augmented design can be exactly rank deficient. OLS uses a direct,
  one-sided Jacobi SVD and truncates singular values below `1e-7` relative
  to its largest singular value. This stabilizes near-singular OLS effects,
  but may differ from statsmodels' default pseudoinverse tolerance,
  which can amplify roundoff in nearly-null singular directions.
- These are *fixed-design* knockoffs for quantitative regression responses.
  They are not model-X knockoffs and do not support p>n/2, p>=n,
  non-Gaussian outcomes, LASSO path statistics, forward-stepwise effects,
  covariate-name metadata, or the optional semidefinite-programming (SDP)
  knockoff design (which statsmodels delegates to CVXOPT).
- `status`: 0 success, 1 bad input, 2 rank deficiency, 3 numerical failure.
  No silent pseudo-valid model is returned on invalid inputs.
- Theoretical FDR control depends on the exchangeability and response-model
  assumptions; the method is not a guarantee on each realized sample.

## Numerical reference verification

`tools/reference_knockoff.py` produces 180 deterministic reference datasets,
802 predictor columns, and includes the exact `RegressionFDR` correlation
and FDR statistics from statsmodels 0.14.6. The regression-design
construction is given a user-supplied deterministic Gaussian `noise` matrix;
the Python statsmodels design constructor is patched **only** to supply this
known design, allowing the actual `RegressionFDR` and its regression-effect
classes to calculate their own reference outputs.

For OLS, 67 cases with well-conditioned augmented designs are compared
directly against statsmodels OLS. In 113 near-rank-deficient cases,
we compare against an independently stabilized NumPy pseudoinverse with
`rcond=1e-7` using the statsmodels RegressionFDR FDR computation. Because
FDR counts are discontinuous when signed W values nearly tie, the direct
FDR and threshold comparisons in the 113 ill-conditioned cases use the
Fortran scores and validate the exact count identities rather than requiring
agreement of the unstable near-tie Python counts.

All 180 cases pass in both package variants; the maximum absolute/scaled
numeric discrepancy in the current fixtures is 2.87e-8. Each case also
checks both knockoff Gram-matrix identities. Additional checks cover
reproducible seeded RNG, invalid shapes, NaNs, rank deficiency, tie treatment,
missing thresholds, and a nonempty knockoff+ selected-variable example.

Run:

```sh
bash tools/verify_knockoff_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

## Source provenance

Original Fortran implementation of published Barber–Candès knockoff
constructions and test statistic formulas. The Fortran Jacobi eigensolver is
adapted from this project's MIT-licensed `cancorr.f90` code.
Python statsmodels (BSD-3-Clause) is used only as a numerical reference.

## Recommended next new algorithm family

Consider `statsmodels.multivariate.multivariate_ols` (multivariate linear
hypotheses beyond the existing MANOVA interface), or additional diagnostics
from `statsmodels.stats.diagnostic` such as the White specification test and
Andrews' conditional-moment tests. Prefer a new statistical algorithm family
over further infrastructure refinements.
