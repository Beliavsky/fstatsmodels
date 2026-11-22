# Statsmodels → Fortran continuation v0.84.0

Date: 2026-11-15. Predecessor: `docs/CONTINUATION_0.83.0.md`.

## New statistical family: `statsmodels.stats.meta_analysis`

This release implements three new interfaces and an independent Fortran 2008
numerical core in `src/meta_analysis.f90`:

- `combine_effects`: fixed- and random-effects pooling, using DerSimonian–Laird
  (`method_re='dl'` or `'chi2'`) or iterated Paule–Mandel (`'pm'` or `'iterated'`,
  the default) between-study variance estimators.
- `effectsize_smd`: bias-corrected standardized mean differences, with the
  variance estimator from statsmodels 0.14.6.
- `effectsize_2proportions`: risk difference, log risk ratio, log odds ratio,
  and arcsine-square-root difference from two independent binomial groups.

Public types: `meta_analysis_results` and `meta_effects`. All five identifiers
are exported from the package's public `statsmodels` umbrella module in both
FPM variants. No new external dependencies are introduced.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : combine_effects, meta_analysis_results, &
    effectsize_smd, effectsize_2proportions, meta_effects
implicit none
type(meta_analysis_results) :: pooled
type(meta_effects) :: individual

pooled = combine_effects( &
    [0.2_real64, -0.1_real64, 0.8_real64, 0.7_real64], &
    [0.04_real64, 0.05_real64, 0.07_real64, 0.08_real64], &
    method_re='pm', alpha=0.05_real64, use_t=.true.)
if (pooled%status /= 0) error stop 'meta-analysis failed'
print *, pooled%mean_effect_re, pooled%ci_hksj_re, pooled%tau2
```

`combine_effects(effect, variance, method_re, alpha, use_t, atol, maxiter,
truncate_dl)` requires two or more independent study-level effects, each with
strictly positive *within-study variance* (not standard error). Optional
`alpha` defaults to 0.05, `use_t` to `.false.`, Paule–Mandel `atol` to 1e-5,
and `maxiter` to 50. `truncate_dl` defaults to `.false.`.

`meta_analysis_results` reports:

| Member | Interpretation |
|---|---|
| `status`, `message` | 0 on success; descriptive nonzero error code otherwise |
| `k`, `df` | Number of studies and k−1 degrees of freedom |
| `mean_effect_fe`, `mean_effect_re` | Fixed and random pooled means |
| `weights_fe`, `weights_re` | Unnormalized inverse-variance study weights |
| `weights_rel_fe`, `weights_rel_re` | Weights normalized to sum to 1 |
| `var_eff_w_fe`, `var_eff_w_re` | Variances of the pooled means |
| `sd_eff_w_fe`, `sd_eff_w_re` | Their standard errors |
| `tau2`, `tau_iterations`, `tau_converged` | Between-study variance and PM convergence information |
| `q`, `pvalue_q`, `i2`, `h2` | Cochran's Q, chi-square homogeneity p-value, I², H² |
| `scale_hksj_fe`, `scale_hksj_re` | Estimated Hartung–Knapp–Sidik–Jonkman/WLS residual scales |
| `var_hksj_fe`, `var_hksj_re` | Scale-adjusted pooled variances |
| `ci_fe`, `ci_re` | Nominal fixed-scale confidence interval endpoints (2) |
| `ci_hksj_fe`, `ci_hksj_re` | Scale-adjusted confidence interval endpoints (2) |
| `effect`, `variance` | Copies of input study effects and variances |

## Mathematical methods

For observed study effect `y_i` and within-study variance `v_i`:

- Fixed weights `w_i = 1/v_i`, fixed pooled mean `mu_FE = Σw_i*y_i/Σw_i`.
- Cochran's `Q = Σw_i*(y_i−mu_FE)^2`, with chi-square upper-tail p-value
  using k−1 degrees of freedom. `H²=Q/(k−1)` and `I²=max(0,1−(k−1)/Q)`.
- DerSimonian–Laird: `tau² = (Q−(k−1)) /
  (Σw_i−Σw_i²/Σw_i)`.
- Paule–Mandel: solve `Σ_i (y_i−mu(tau²))²/(v_i+tau²) = k−1` with a
  nonnegative Newton iteration and boundary `tau²=0` if heterogeneity is
  insufficient; the code follows statsmodels' iterative update and defaults.
- Random weights `w_i* = 1/(v_i+tau²)`, random pooled mean
  `mu_RE=Σw_i* y_i/Σw_i*`.
- Fixed-scale variance of a pooled mean: `1/Σw`. HKSJ/WLS variance is
  `Σw_i(y_i−mu)² / ((k−1)Σw_i)` in the applicable weighting scheme.
- Normal critical values, or Student-t critical values with k−1 degrees of
  freedom if `use_t=.true.`. Fortran independently evaluates the normal
  survival quantile, regularized incomplete beta, and chi-square survival
  function; no SciPy or numerical libraries are called.

The **raw** DL estimator in statsmodels can yield a negative `tau²`. To match
it, this release uses the raw value by default. If any `v_i+tau²` becomes
nonpositive, the Fortran function returns `status=3` rather than propagating
invalid weights. Set `truncate_dl=.true.` to impose `tau² >= 0`; this changes
statsmodels' default result. The HKSJ estimated scale is **not** forced to a
minimum of one, to preserve the statsmodels 0.14.6 convention.

`effectsize_smd` computes pooled within-group standard deviation, applies
`1−3/(4*(n1+n2)−9)` bias correction to the mean difference, and uses
`(n1+n2)/(n1*n2) + g²/(2*(n1+n2−3.94))` for the effect-size variance, matching
statsmodels 0.14.6. All group sizes and moments are supplied as real64 arrays.

`effectsize_2proportions` accepts `statistic='diff'/'rd',
'risk-ratio'/'rr', 'odds-ratio'/'or', 'arcsine'/'arcsin'/'as'`.
Log effects are on the **log** scale. `zero_method='tac'` selects the
arm-size-dependent continuity correction; `zero_method='clip'` clips estimated
proportions to `clip_bounds` (default `[1e-6,1−1e-6]`); alternatively set
`zero_correction` to a positive real64 value (such as 0.5). Corrections are
optional. For exact statsmodels 0.14.6 compatibility, numeric/TAC corrections
are added to numerators even for studies without a zero cell, while the
correction is added to denominators **only when** either arm has a zero or
all-event cell. Invalid or undefined log ratios return a nonzero status.

## Tests and reproducibility

From either package directory:

```bash
bash tools/verify_meta_analysis_gfortran.sh
```

The isolated GNU Fortran verification script compiles the numerical module
with `-std=f2008 -O2 -fcheck=all -Wall -Wextra`, runs the test program, and
compiles a public-API example. Deterministic Python reference fixtures were
generated independently by `tools/generate_meta_analysis_reference.py` using
NumPy and statsmodels **0.14.6**:

| Cases | Coverage |
|---|---|
| 30 pooled-effects cases | DL/PM/alias methods, 2–19 studies, Q, p-value, tau², FE/RE weights, means, scales, normal and t confidence intervals |
| 9 SMD cases | Bias-corrected Hedges-style effects and variances over diverse study sizes |
| 64 two-proportion cases | Four effects × four correction options × four different study configurations |

The test also exercises invalid arrays, negative variances, nonfinite inputs,
undefined odds ratios, raw DL infeasibility, the optional DL boundary
truncation, and PM's zero-heterogeneity boundary.

Fixture files: `test/data/meta_analysis_combine.txt`,
`test/data/meta_analysis_smd.txt`, and
`test/data/meta_analysis_proportions.txt`.
Example: `example/meta_analysis_example.f90`.

## Current limitations and next priorities

This is a study-summary-only, inverse-variance-weighted meta-analysis; it does
not implement multilevel meta-regression, individual-participant data,
robust variance estimation for dependent effects, publication-bias tests,
forest plots, or subgroup/meta-regression inference. It does not provide
formal prediction intervals for a future study. The original statsmodels
meta-analysis API is experimental; public options may change.

Both FPM package variants retain the pre-existing modules and dependencies;
this release has not reworked unrelated optimizers. A full `fpm test` and
independent clean whole-library build should still be performed in an FPM
environment.

**Suggested next new algorithm family:**
`statsmodels.stats.contingency_tables` (2×2 and stratified contingency-table
inference, Mantel–Haenszel pooling, and homogeneity tests). This is distinct
from the meta-analysis pooling just added.

Reference documentation:
[statsmodels 0.14.6 meta-analysis API](https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.meta_analysis.combine_effects.html)
and [meta-analysis example](https://www.statsmodels.org/v0.14.6/examples/notebooks/generated/metaanalysis1.html).
