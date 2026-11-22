# v0.47.0: Null-constrained wild-weighted likelihood bootstrap for count regression

This release builds on v0.46.0's one-way score-multiplier bootstrap. It adds
**one-way cluster-weighted nonlinear likelihood refits under a specified null**
for ZIP, ZINB-2, hurdle Poisson, and hurdle NB2, including censored-NB2 hurdle
zero processes. The new module is `src/count_restricted.f90`.

Existing estimators, model predictions, covariance choices, and the fast
`fit%wild_bootstrap(...)` approximation remain available without API changes.

## API and examples

First fit with `cov_type='cluster'`, supplying integer one-way cluster IDs.
The fit retains the counts, actual design matrices, combined offset plus log
exposure, fitted cluster memberships, and coefficients needed for refits.

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: zero_inflated_negative_binomial_fit, &
    count_restricted_wild_results
integer, parameter :: dp=real64
! y, x, z and firm_id should already be defined.
fit = zero_inflated_negative_binomial_fit(y, x, exog_infl=z, &
    cov_type='cluster', groups=firm_id)
boot = fit%restricted_wild_bootstrap(parameter_index=4, null_value=0.0_dp, &
    n_reps=999, seed=20261114, statistic='score')
if (boot%status == 0) then
    print *, boot%observed_score, boot%pvalue
    print *, boot%critical_deviation, boot%n_success, boot%n_failed
else
    print *, trim(boot%message)
end if
```

`parameter_index` is the **1-based position in `fit%params`**, not a column
number. For ZIP/ZINB, `fit%params = [inflation gamma, count beta, alpha]`,
with the last alpha only for ZINB. For hurdles, the order is `[zero gamma,
optional zero alpha, count beta, optional count alpha]`. Both NB2 dispersion
parameters and null hypotheses are specified on the **positive original alpha
scale**; their logarithms are used internally by the optimizer.

Arguments:

- `parameter_index` (required): tested parameter position in `fit%params`.
- `null_value` (required): hypothesized coefficient/dispersion value.
- `n_reps`: number of multiplier replications (default 199, minimum 19).
- `seed`: Park–Miller reproducible RNG seed (default 20261114, allowed range
  1 through 2147483646); does not modify Fortran global random state.
- `confidence_level`: requested absolute-statistic quantile (default 0.95).
- `max_iter`: maximum nonlinear BFGS iterations per fit (default 180).
- `tol`: gradient convergence criterion (default 1e-5).
- `statistic`: `'score'` (default), or experimental `'coefficient'`.

The model must have been fitted with `cov_type='cluster'` and at least two
independent clusters. `cov_type='cluster2'` is deliberately unsupported for
this method, even though two-way covariance estimation remains available.

## Algorithm

For a specified null `H0: theta_j = theta_{j0}`, first maximize the original
log-likelihood with tested coefficient fixed at its null value, obtaining
`theta0` and the original score `S0 = sum_i s_i(theta0)`. The null fit and each
subsequent weighted fit use a damped BFGS optimizer with analytic scores.

For each replication `b`, draw independent cluster Rademacher signs `w_bg`
from `{-1,+1}` and assign each observation the nonnegative likelihood weight
`a_bi = 1+w_{b,g(i)}`. Each cluster is therefore either absent (0) or doubled
(2), with the same weight for all observations in that cluster.

**Default profile-score test:** Reoptimize **nuisance parameters** under the
constraint `theta_j=theta_{j0}` using the weighted objective

`L_b(theta) = sum_i a_bi * ell_i(theta)`.

At that weighted null fit `theta_b0`, compute the centered profile-score draw

`T_b = sum_i a_bi * s_ij(theta_b0) - S0_j`.

The observed statistic is `T = S0_j`. The two-sided, continuity-corrected
bootstrap p-value is `(1 + sum_b I(|T_b| >= |T|))/(1+B_success)`.
`critical_deviation` is the empirical `confidence_level` quantile of
`|T_b|` and is in **score units**. `observed_deviation` is `abs(T)` for this
mode. `bootstrap_sd` is the sample standard deviation of the score draws.

**Experimental coefficient test:** Starting at `theta0`, maximize the
weighted objective with a **linear null-score correction**

`L_b(theta) - (theta-theta0)' S0`.

All parameters are free in these bootstrap refits. Compare
`|theta_bj - theta_j0|` with the observed original
`|theta_hat_j-theta_j0|`; the same continuity correction yields a p-value.
`critical_deviation` is in **coefficient units** for this option.
`bootstrap_params` contains the successful coefficient draws; in score mode,
`bootstrap_scores` contains the centered profile-score draws.

### Results and failure handling

`count_restricted_wild_results` (public through `use statsmodels`) provides:
`estimate`, `null_value`, `parameter_index`, `statistic`, `restricted_params`,
`restricted_llf`, `observed_score`, `observed_deviation`, `bootstrap_scores`,
`bootstrap_params`, `pvalue`, `critical_deviation`, `bootstrap_sd`,
`confidence_level`, `n_groups`, `n_reps`, `n_success`, `n_failed`, `status`,
and `message`.

A constrained or weighted BFGS nonconvergence is recorded, not silently
substituted by a fixed number or a zero score. If fewer than
`max(10, ceiling(0.9*n_reps))` draws succeed, `status` remains nonzero and
no bootstrap p-value should be used. With a smaller failure fraction the
reported p-value is **conditional on convergence**, and the message warns of
failed draws. `n_success` and `n_failed` should be inspected for every fit.
Failures can be caused by low effective sample size, separation in the
zero-inflation equation, extreme dispersion, or numerical flatness.

`confidence_level` controls an *absolute-statistic critical value*, not a
confidence interval. Valid hypothesis-inversion intervals would require
repeating this test on a grid of hypothesized null values; they are not
implemented in this release.

## Implementation details

- The optional observation-level log-likelihood output `ll_obs(:)` was added
  at the end of the internal ZIP/ZINB and hurdle likelihood-score routines.
  It leaves existing callers and total log-likelihood/score calculations
  unchanged.
- A separate callback-based optimizer keeps the zero-inflated and hurdle
  distribution equations in their owning modules, without duplicate models.
- The full model-fitting data are cached **only** for successful one-way
  cluster fits, to limit memory overhead on other covariance types.
- Both package variants include `src/count_restricted.f90`,
  `test/test_count_restricted.f90`, and
  `example/count_restricted_wild.f90`; build-script dependency order is updated.

## Verification

`test/test_count_restricted.f90` covers all six specifications: ZIP, ZINB,
hurdle Poisson and hurdle NB2 with either censored-Poisson or censored-NB2
zero processes. It checks convergence and consistent result bookkeeping,
reproducible random multipliers, a null matching the unrestricted estimate,
true restricted log-likelihood and dispersion scale, offset/exposure
retention in the cached fitting design, coefficient mode, and invalid
null/parameter input.

An independent Python/SciPy reference is provided at
`tools/reference_count_restricted.py`. It reimplements the ZIP likelihood
and analytic observation scores separately from the Fortran program, refits
the null-constrained ZIP model and the first 19 weighted draws with the same
local Park–Miller cluster signs, then verifies the null parameters, restricted
log-likelihood (-301.318513), observed profile score (-5.906038), the first
eight bootstrap scores (maximum discrepancy under 4e-3), and the two-sided
bootstrap p-value (0.45). Run `python tools/reference_count_restricted.py`.
NumPy/SciPy are optional developer/test dependencies, not FPM runtime
requirements.

The new example uses fixed data for ZINB and hurdle Poisson and prints null
log likelihood, successful draw counts, p-value, and critical score. Run:

```
cd statsmodels-fortran-portable
fpm test
fpm run --example count_restricted_wild
# Or without FPM:
bash tools/verify_gfortran.sh
```

## Statistical limitations

This is a **cluster-weighted-likelihood, null-constrained wild-score bootstrap
with nonlinear refits**. It is distinct from both the v0.46.0 linearized
score-multiplier procedure and a conventional **restricted, studentized
wild-cluster bootstrap-t with synthetic response generation**. It does not
simulate or resample count outcomes, repeat a data-generation model under the
null, construct bootstrap t-statistics using refitted cluster-robust standard
errors, or currently support simultaneous hypotheses or two-way clustering.

The 0-or-2 likelihood weights can make a zero-inflated likelihood poorly
identified for some replications. For very few independent clusters, the
Rademacher distribution has at most `2**G` distinct weight patterns and the
finite-sample reference may be badly discrete. No general small-cluster
size/coverage guarantee is claimed for this implementation. With any failed
refits, conditional inference may be selective. Use it with those caveats,
prefer reporting its diagnostic counts, and verify applied inference against
appropriate model-specific simulation studies.
