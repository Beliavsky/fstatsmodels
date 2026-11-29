# v0.268.0: Global odds-ratio categorical GEE

This checkpoint extends v0.267.0 with the global odds-ratio working covariance
structure corresponding to `statsmodels.genmod.cov_struct.GlobalOddsRatio`
(Heagerty and Zeger 1996; Lumley 1996). It extends the existing ordinal and
nominal independence GEE implementation in `src/categorical_gee.f90`.
This is a common-odds-ratio moment estimator, not a general alternating logistic
regression implementation with pair-specific association covariates.

## Public API

```fortran
use statsmodels, only: ordinal_gee_global_odds_fit, nominal_gee_global_odds_fit, &
    categorical_gee_results

type(categorical_gee_results) :: fit
fit = ordinal_gee_global_odds_fit(y, x, groups)
! Alternatively, fit = nominal_gee_global_odds_fit(y, x, groups)
! Hold the association parameter fixed:
fit = ordinal_gee_global_odds_fit(y, x, groups, odds_ratio=2.0_dp)
```

Both functions accept integer category and cluster labels; observations need not
be sorted. Ordinal models automatically add cumulative-logit intercepts (do not
include a constant in the design); nominal models use the highest category as
reference and do not insert an intercept. The binary-response case is supported
as a two-category ordinal or nominal model. Optional arguments are `max_iter`
(default 200), `tol` (default 1e-9), `start_params`, `odds_ratio` (fixed if supplied),
and `statsmodels_compat` (default false). The fixed odds ratio must be in
[1e-6,1e6]; the estimated odds ratio is constrained to this same numerical range.
The existing independence fits and prediction interfaces are unchanged.

The result type retains all previous fields and additionally exposes
`cov_struct`, `odds_ratio`, `crude_odds_ratio`, `expected_odds_ratio`,
`max_shrinkage`, `pair_count` (64-bit number of within-cluster observation pairs),
`corrected_tables`, and `association_estimated`. The last is false for fixed
ratios or if every cluster contains a single observation. `max_shrinkage` is the
maximum across clusters at the final fit, not an iteration-history maximum.
`loglike` is the summed marginal category log likelihood, not a joint cluster
likelihood. `bse` is based on the cluster-robust sandwich covariance; `cov_naive`
is inverse sensitivity (unit categorical dispersion). `predict_prob` returns
probabilities for the original categories. The status codes are 0 success,
1 invalid input, 2 nonconvergence (with the last usable estimates if available),
3 invalid probabilities or singular sensitivity. At least two independent
clusters are required. Check status before using inference.

## Algorithm

For each original observation, expand the ordinal responses to nested indicators
or the nominal responses to mutually exclusive indicators (excluding the
reference category). Let p and q be two marginal indicator probabilities,
and let t denote their joint success probability. For indicators belonging to
different observations, solve

```
t (1-p-q+t) / ((p-t)(q-t)) = theta
```

using the rationalized quadratic root where appropriate, and clamp rounding
errors to the Frechet bounds. The within-observation blocks retain their exact
nested or multinomial covariance. Between-observation covariance is t-p*q.

The association update pools within-cluster 2x2 tables separately for each
indicator pair, weights their log odds ratios by inverse estimated variance,
and updates log(theta) by log(observed OR)-log(expected OR). The expected
OR uses the raw pairwise moments at the current fitted means and theta, not the
positive-definite working covariance. By default, both orientations of each
observation pair are averaged; this makes the pooled estimator invariant to
within-cluster observation order, unlike statsmodels' one-direction lower-
triangle convention. `statsmodels_compat=.true.` selects the upstream pooling
convention. In either mode, zero-cell tables receive a 0.5 continuity correction
and the estimated association is 1 if there are no within-cluster pairs.
The compatibility flag does not disable these numerical safeguards.

The coefficient update solves the GEE sensitivity system. Backtracking reduces
the norm of the preconditioned score with theta held fixed, and a centered-
difference Jacobian of the score is a fallback if Fisher scoring does not
provide descent. Iteration convergence checks both the coefficient step and the
association equation. Coefficients are initialized by the existing independent
categorical fit, or the supplied start vector. The nominal estimator retains
the existing statsmodels 0.14.6 block-diagonal mean-derivative convention,
not the full multinomial-logit derivative. This is deliberate for consistency
with the existing categorical GEE interface.

The global odds ratio does not ensure that all raw pairwise moments form a
positive-definite covariance or define a globally coherent joint distribution.
Let V0 be the exact block-diagonal within-observation covariance. The working
matrix is `(1-lambda)*V + lambda*V0`, with lambda in [0,1] selected by Cholesky
bisection so the working matrix is bounded below by `0.1*V0` in positive-
definite ordering. This continuous policy leaves well-conditioned matrices
unmodified and avoids jumps between discrete shrinkage amounts. The amount
used is reported. Coefficients and both covariance estimates use the same
adjusted matrices. This is a safeguard for working covariance rather than an
assertion that the raw global odds ratio defines a multivariate distribution.

## Verification and limitations

The independent Python reference generator solves the complete estimating
system using SciPy root finding and dense covariance calculations; its
shrinkage calculation uses generalized eigenvalues, independently of the
Fortran Cholesky bisection. The 45 fixtures cover binary, ordinal and nominal
models, two pooling conventions, estimated and fixed positive/negative
association, 27 direct statsmodels comparisons, and four shrinkage cases.
Additional checks include reversal of observation order and relabeling of
clusters, independence equivalence, singleton clusters, zero-cell correction,
a binary intercept-only analytical OR of 5329, and fixed ratios at 1e-6, 1e6
and near 1. See `docs/BUILD_VERIFICATION_0.268.0.md` for results.

Dense cluster matrices are intentionally limited to 512 expanded binary
indicators per cluster. Time and storage are cubic and quadratic in that
cluster size, respectively. No observation weights, pair-specific association
covariates, association standard errors, bias-reduced categorical covariance,
regularization or ordinal/nominal offsets are provided. The algorithm is an
iterative estimating-equation solver; convergence is not guaranteed,
particularly with nearly separated categories or strong association. Marginal
category probabilities below 1e-13 are rejected, following the existing
categorical fitter. Native Windows execution has not been verified.

## Reproduction

```text
python tools/generate_gee_global_odds_reference.py
python tools/verify_gee_global_odds_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_gee_global_odds
fpm run --example gee_global_odds_example
```
