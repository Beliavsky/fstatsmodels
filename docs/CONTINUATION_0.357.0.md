# v0.357.0 — Dunnett's T3 multiple comparisons

## Classification and sources

This is an upstream numerical translation, not a supplementary extension.
The public upstream method is `MultiComparison.dunnett_t3`, added in 0.15.1.
The existing Fortran `statsmodels_multicomp` module and umbrella `statsmodels`
now expose the procedure and the studentized maximum-modulus distribution.

- Upstream documentation: https://www.statsmodels.org/devel/generated/statsmodels.sandbox.stats.multicomp.MultiComparison.dunnett_t3.html
- C. W. Dunnett (1980), Pairwise Multiple Comparisons in the Unequal Variance
  Case, JASA 75(372), 796–800.
- Independent Fortran implementation of the documented formulas, with the
  existing repository license; no third-party source was copied.

## API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: tukey_hsd_results, dunnett_t3, pairwise_dunnett_t3

type(tukey_hsd_results) :: r
r=pairwise_dunnett_t3(y, groups, alpha=0.05_dp)
r=dunnett_t3(y, groups, alpha=0.05_dp)
r=dunnett_t3(means, counts, variances, alpha=0.05_dp)
```

Raw input supports integer and character labels, sorted as in the existing
multiple-comparison interface. Summary input preserves the caller's order.
`pairwise_tukeyhsd(...,use_var='dunnett-t3')` is an additional Fortran convenience
interface. `tukey_hsd_results` is reused, with `method='dunnett-t3'`.
`std_pairs` stores the **Welch standard error** (not the range-scale SE used
by Games–Howell); `q_statistics` stores absolute Welch t, `df_pairs` the fractional
degrees of freedom, `q_critical` the pair-specific t-scale critical value.
The scalar `q_crit` is NaN because there is no single critical value. All pair
indices are one-based, and differences are group j minus group i. A singleton
or a pair of zero sample variances is undefined; its p-value, confidence limits,
SE, statistic, degrees of freedom and critical value are NaN and `reject` is
false. Undefined pairs still count toward multiplicity, as in upstream.
Input nonfinite observations are rejected; a singleton summary variance may be
NaN. No plotting, table rendering, or custom group ordering API is added.

For `m = g*(g-1)/2` comparisons, Welch t uses SE = sqrt(s_i^2/n_i+s_j^2/n_j)
and the Welch–Satterthwaite degrees of freedom. The SMM distribution is the
maximum absolute value of m independent standard normals divided by a common
independent sqrt(chi_square(df)/df). Given that scale s, the conditional CDF
is erf(q*s/sqrt(2))**m. Integrating over the common scale gives the SMM CDF,
not a Sidak product of marginal t CDFs. The T3 calibration approximates the
joint distribution of correlated Welch comparisons and is intended to be
conservative; family-wise control is approximate, not exact in every finite
sample. Two groups reduce to the ordinary two-sided Welch test.

The public scalar distribution functions `studentized_maximum_modulus_cdf`,
`studentized_maximum_modulus_sf`, `studentized_maximum_modulus_ppf` and
`studentized_maximum_modulus_isf` take (q or p, m, df). The supported df range
is df >= 1 (including positive infinity), sufficient for all valid Welch pairs;
invalid distribution inputs return -1, and quantiles require 0 < p < 1.
The numerical integration is performed in log chi scale around the mode of the
requested tail, using adaptive Gauss–Legendre panels and a stable density
normalizer. Direct survival integration and direct ISF inversion avoid
subtracting nearly equal probabilities. For very large normal arguments the
log-erfc asymptotic series is used. The degrees of freedom are not rounded.
The pairwise algorithm requires O(g^2) output space and performs numerical
integration for each valid comparison. Raw sample variances must be representable
in double precision. The raw grouping mechanism is the existing sorted-label
Welford accumulator; this release does not change its complexity.

## Regression fix

The existing raw character-label Tukey interface incorrectly ignored
`use_var='unequal'`, computing pooled Tukey instead of Games–Howell. The branch
now dispatches correctly; integer-label behavior remains unchanged. The pooled
variance calculation is guarded when all groups are singletons.

## Verification

GNU Fortran 14.2.0, checked `-O0 -fcheck=all,no-array-temps` and optimized
`-O3 -march=native`, with `-Werror=implicit-interface`. Python statsmodels 0.14.6
(lacks the new API), SciPy 1.17.0, NumPy 2.3.5. Independent references use
SciPy QUADPACK adaptive integration of the log-chi mixture, direct Student t
survival/beta CDF for m=1, and Brent quantile inversion. The newer Python T3
method was not executed directly.

- 248 distribution cases (m up to 1000, df from 1 to 1e6 and infinity, q up to
  1e6), 49 quantile cases (alpha down to 1e-20), 36 datasets (three input APIs,
  extreme scales 1e-140 and 1e140, 39 undefined pairs), 5164 checks in each build.
- Maximum scaled discrepancy 1.4148e-11; maximum relative probability discrepancy
  3.88045e-11 for reference probabilities between 1e-280 and 0.999.
- Previous Tukey HSD: 120 datasets, 10249 comparisons; Games–Howell: 12 datasets,
  392 comparisons; subset multicomp: 264 cases, 100 extra decision graphs,
  93505 checks. All passed in both builds. Two omitted fixtures were restored.
- Integrated example and umbrella module compiled and ran in both builds.
  Recompiled multicomp, subset_multicomp and statsmodels and linked with the
  remaining previously verified 247 objects (250 total library objects).
- FPM unavailable; clean full build and entire historical regression suite were
  not rerun. Existing unrelated executable-stack linker warning persists.

```sh
python tools/generate_dunnett_t3_reference.py
bash tools/verify_multicomp_gfortran.sh
# or fpm test test_dunnett_t3
```

## Next upstream work

Translate `confint_proportions_paired` (paired-proportion difference confidence
intervals), then the one-sided HP filter and other confirmed upstream gaps.
Supplementary extensions remain deferred.
