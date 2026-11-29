# Continuation v0.244.0 — multiple-sample proportion chi-square tests

Added `proportions_chisquare`, `proportions_chisquare_allpairs`, and
`proportions_chisquare_pairscontrol` corresponding to statsmodels 0.14.6
`statsmodels.stats.proportion`. The public entry points are available from
`statsmodels_proportion` and the umbrella `statsmodels` module. The existing
SciFort upper incomplete gamma function and `statsmodels_multitest` module
are reused; no new external dependency is required.

## Public interfaces

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : proportions_chisquare, proportions_chisquare_allpairs, &
    proportions_chisquare_pairscontrol, proportion_chisquare_result, &
    proportion_pairwise_result, multitest_results
integer, parameter :: dp=real64
integer :: c(3)=[20,32,45], n(3)=[100,120,110]
type(proportion_chisquare_result) :: fit
type(proportion_pairwise_result) :: pairs
type(multitest_results) :: adj

fit=proportions_chisquare(c,n)                   ! Equality of unknown proportions
fit=proportions_chisquare(c,n,value=0.25_dp)     ! All against a specified value
fit=proportions_chisquare(c,n,[0.2_dp,0.3_dp,0.4_dp]) ! Group-specific nulls
fit=proportions_chisquare(20,100,0.25_dp)        ! One sample, specified null
pairs=proportions_chisquare_allpairs(c,n,multitest_method='holm')
pairs=proportions_chisquare_pairscontrol(c,n,alternative='larger',control=2)
adj=pairs%adjust(method='fdr_bh',alpha=0.10_dp)
```

`proportion_chisquare_result` contains `status` (0 success), `message`,
`statistic`, `pvalue`, integer `df`, logical `pooled`, logical
`small_expected`, and real `table(k,2)` and `expected(k,2)` arrays. The first
column is successes, the second is failures. Counts and trial totals are
matching default-integer arrays with `0<=count<=nobs` and `nobs>0`. The
single-sample overload requires a specified `value`. The array overload
accepts either a shared scalar null probability or a vector of null
probabilities (one per group), including 0 or 1. There is no Yates
continuity correction or exact small-sample test.

For an unknown common proportion, with totals C successes and N trials,
`p=C/N` and the Pearson statistic is the sum of
`(count(i)-nobs(i)*p)**2 / (nobs(i)*p*(1-p))`; its reference distribution
has `k-1` degrees of freedom. With prespecified null probabilities,
substitute the group-specific p and use one degree of freedom per
nondegenerate null. The implementation computes both pooled success and
failure probabilities directly, accumulates counts in 64-bit integers,
and uses exact integer residual numerators when products fit in int64.
For larger products, it subtracts expected from observed counts in the
rarer outcome column to limit floating-point cancellation. The test uses
`erfc` for df=1 and the direct upper incomplete gamma tail for larger df.

Degenerate pooled tables (all successes or all failures) have no
identifiable difference: return statistic=0, df=0, pvalue=1. A specified
probability of 0 or 1 is deterministic; it contributes no degrees of
freedom and a contradiction returns an infinite statistic and pvalue=0.
An overflowing Pearson statistic is also represented as infinity with
pvalue=0. These conventions avoid the NaNs returned by upstream for
zero expected cells. `small_expected` is true if any expected cell is
less than 5; asymptotic p-values in such cases should be treated cautiously.

## Multiple comparisons

`proportions_chisquare_allpairs(count,nobs,multitest_method,alpha,maxiter)`
compares every unordered pair, in lexicographic order `(1,2),(1,3),...`.
`proportions_chisquare_pairscontrol(count,nobs,multitest_method,alternative,
alpha,control,maxiter)` compares every other group with the control
(default index 1), in ascending non-control group order. The default
alternative is `two-sided` (`2s`); `larger` (`l`) and `smaller` (`s`) use
the signed pooled two-sample z test, with the alternative referring to
**treatment minus control**, not control minus treatment. Upstream only
implements two-sided control comparisons; its `value` option is not
implemented here either. Use the existing two-sample proportion score
procedure for nonzero risk-difference nulls. This is not classical
Dunnett testing based on the joint distribution of the comparisons.

`proportion_pairwise_result` contains:

- `status`, `message`, `ngroups`, `control` (0 for all pairs), `method`,
  `alternative`, `alpha`, and `maxiter`.
- `pairs(m,2)` with 1-based group indices; `difference(m)` is the second
  group's proportion minus the first group's. Cross-products of default
  32-bit counts and trial totals are computed exactly in int64 before
  conversion to real64, including for nearly identical proportions.
- `statistic(m)` holds the unsigned Pearson chi-square statistic, even
  for directional tests; `pvalues_raw(m)`, `pvalues_corrected(m)`,
  `reject(m)`, `informative(m)`, and `small_expected(m)`.
- If a pair is all-success/all-failure, its raw p-value is 1, statistic
  is zero, and `informative` is false; it remains in the testing family.
- `%adjust(method,alpha,maxiter)` returns the existing `multitest_results`
  type, reusing the raw probabilities and the original settings for any
  omitted arguments. The pairwise result is not modified.

Corrections are delegated to `multipletests`, default `hs` (Holm-Sidak)
with alpha=0.05. All eleven canonical methods and existing aliases are
supported: Bonferroni, Sidak, Holm-Sidak, Holm, Simes-Hochberg, Hommel,
Benjamini-Hochberg, Benjamini-Yekutieli, two-stage BH and BKY, and GBS.
Two-stage FDR `maxiter` defaults to 1, -1 means full iteration. Dependence
among pairwise tests matters: Holm/Bonferroni control familywise error
under arbitrary dependence; BY controls FDR under arbitrary dependence;
other corrections require their respective assumptions. The routines do
not estimate the joint covariance of comparisons. Pairwise output is
limited to one million comparisons to bound memory, and Hommel is
quadratic in the number of comparisons. Use an appropriate correction
for very large families. Counts use default integers, not int64 input
arrays; aggregate totals are int64. No clustering, survey weights,
overdispersion or matched-pair designs are supported.

## Verification and reproducibility

```sh
python tools/generate_proportion_chisquare_reference.py
python tools/verify_proportion_chisquare_gfortran.py --all --regressions --jobs 4
bash tools/verify_proportion_gfortran.sh
```

The fixture uses exact rational Pearson statistics, SciPy distribution
probabilities and statsmodels multiple-testing adjustments. It includes
180 omnibus cases and 280 pairwise families. Of these, 175 omnibus cases
and 134 pairwise families also match the upstream proportion routines
directly; remaining references cover structural zeros, one-sided and
non-first-control comparisons, and extreme counts. The test additionally
checks exact-equality behavior, invalid inputs, extreme probabilities,
reordered groups, complement invariance and a 44,850-comparison family.
The old standalone proportion verification script now also compiles the
existing `multitest.f90` dependency.

```sh
fpm build
fpm test --target test_proportion_chisquare
fpm run --example proportion_chisquare_example
```

## Recommended next development

Implement `statsmodels.stats.correlation_tools.kernel_covariance` for
kernel-smoothed covariance estimation from independent groups of
observations at spatial or temporal locations. This introduces a new
nonparametric covariance estimation algorithm, distinct from the
existing nearest-correlation-matrix and factor approximation routines.
