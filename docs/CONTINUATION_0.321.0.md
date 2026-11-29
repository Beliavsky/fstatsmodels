# v0.321.0 — Rank-based multiple comparisons

This release extends the experimental `MultiComparison.kruskal` method in
`statsmodels.sandbox.stats.multicomp` with an independently implemented
Kruskal–Wallis omnibus test, Dunn, Conover–Iman and Nemenyi pairwise tests.
The upstream statsmodels 0.14.6 method returns after its first pair and applies
a tie adjustment to repeated group mean ranks rather than the pooled ranks;
it also divides the untied variance by that adjustment. The new implementation
uses the actual variance of pooled midranks and evaluates every pair.
It does not reproduce the erroneous upstream pairwise probabilities.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : dp=>real64
use statsmodels, only : kruskal_wallis, kruskal_wallis_results, &
    dunn_test, conover_test, nemenyi_test, rank_multiple_comparisons, &
    rank_multicomp_results, rank_multi_success
! Supply y(n) and integer groups(n).
type(kruskal_wallis_results) :: omnibus
type(rank_multicomp_results) :: fit
omnibus=kruskal_wallis(y,groups)
fit=dunn_test(y,groups,p_adjust='holm',alpha=0.05_dp)
if (fit%status/=rank_multi_success) error stop 'Check group data'
fit=conover_test(y,groups,p_adjust='fdr_bh')
fit=nemenyi_test(y,groups)
```

`rank_multiple_comparisons` selects the procedure with `method='dunn'`
(default), `'conover'` or `'nemenyi'`. Dunn and Conover default to Holm
adjustment, support `p_adjust='none'`, and otherwise use the existing
`multipletests` methods. Nemenyi already uses the studentized-range reference;
it rejects an additional `p_adjust` other than `'none'`. The significance
level defaults to 0.05. `make_labels=.false.` skips compact group labeling.
All tests are two-sided except the upper-tail omnibus test. Pairwise tests
are computed irrespective of the omnibus decision; the caller can impose a
preliminary omnibus rejection if required by the analysis plan.

## Algorithms and outputs

A stable mergesort of group identifiers and of observations yields group
memberships and pooled midranks in O(n log n) time, with O(n+g) working
storage. All group summaries are computed from centered pooled ranks. If
N is the sample size, g the number of groups, V the sum of squared centered
ranks, B the between-group sum of squares and W the within-group sum of
squares, the pooled rank variance is s²=V/(N-1), the tie factor is
12s²/[N(N+1)], and Kruskal–Wallis H=(N-1)B/V. The omnibus p-value is the
chi-square upper tail with g-1 degrees of freedom.

- Dunn uses pairwise mean-rank differences divided by
  sqrt(s²(1/n_i+1/n_j)), with standard normal calibration.
- Conover uses sqrt([W/(N-g)](1/n_i+1/n_j)) and Student-t calibration with
  N-g degrees of freedom. Direct computation of W avoids subtraction of
  nearly equal sums of squares in almost separated groups.
- Nemenyi uses the Dunn standardized difference, multiplies its absolute
  value by sqrt(2), and calculates the range survival probability of g
  independent standard normals. Composite Gaussian quadrature integrates
  the positive upper-tail integrand directly, with log scaling; this avoids
  cancellation from subtracting a near-unit CDF. For two groups the range
  survival reduces to the two-sided normal tail.

The omnibus object includes group codes in ascending order, counts,
observation-level midranks, mean ranks, tie correction, rank variance,
within-group sum of squares, statistic, df and p-value. Pairwise indices
refer to positions in `fit%omnibus%groups`; `differences` is mean rank j
minus mean rank i. `statistics` is the signed standardized difference for
all methods, including Nemenyi; its range statistic is sqrt(2)*abs(statistics).
`pvalues_raw` contains the pairwise normal/t probability; `pvalues` is the
adjusted probability, and `reject` gives the decision. `rejected` is a
symmetric decision matrix. Compact group labels reuse the subset-comparison
implementation from v0.314.0. Groups sharing a label are not rejected as
different by this procedure; nonrejection does not establish equivalence.

Status codes: `rank_multi_success=0`, `rank_multi_invalid=1`,
`rank_multi_degenerate=2`, `rank_multi_budget=3`. Inspect `message` when
status is nonzero. All-tied data are degenerate. Conover additionally requires
positive pooled within-group rank variance and residual degrees of freedom.
All-pairs methods support up to 256 groups, while the omnibus test has no
such fixed group-count limit. The input requires finite numeric observations
and integer group codes; missing observations must be filtered by the caller.

## Limitations

The procedures are for independent groups and use asymptotic rank inference;
exact or permutation calibration is not provided. Nemenyi uses the normal
range calibration with pooled tie correction; for unequal group sizes it is
an approximate simultaneous procedure. Strong control of the familywise
error rate for individually valid marginal tests can be sought with Holm or
Bonferroni; other adjustments have their own assumptions. Compact displays
are not equivalence tests and need not use the minimum possible number of
letters. No treatment-specific covariates, matched/blocked ranks, or sample
weights are supported. The pairwise outputs require quadratic storage in g.

## Verification

`tools/generate_rank_multicomp_reference.py` uses SciPy pooled ranks,
Kruskal–Wallis, normal and Student-t tails, independent range-tail quadrature
and statsmodels multiple-testing corrections. The generator additionally
checks 98 SciPy studentized-range comparisons and characterizes the
first-pair behavior of the upstream experimental method in 56 cases.
The corrected implementation is verified against independent references.

The runtime tests passed 57 omnibus cases, 729 pairwise method/adjustment
cases and 91,582 numerical/decision checks, including ties, unequal group
sizes, ordering invariance, degenerate input, and a 200,000-observation
case. Maximum scaled discrepancy: 8.56204e-13; maximum relative probability
discrepancy: 2.77598e-12. The smallest positive reference probability was
6.27336e-286. The example also ran successfully.

`python tools/verify_rank_multicomp_gfortran.py --all --jobs 4 --regressions`
compiled or reused 242 library source units and 667 test/example sources
using GNU Fortran 14.2.0 (`-std=f2018`, `-fcheck=all`). Four earlier runtime
regression suites (multitest, rank_compare, subset_multicomp, contrast_tools)
passed. The multitest and rank_compare fixtures were temporarily restored
from a previous full archive; they remain omitted in the reduced-size ZIP.
FPM was unavailable. The linker emitted the existing executable-stack warning.

## Suggested next development

Extend the nonparametric inference family to matched and blocked designs:
Friedman omnibus tests with ties, Iman–Davenport calibration, Kendall's W,
Quade tests, Skillings–Mack tests for incomplete blocks, and post-hoc
comparisons with adjusted p-values. These would be independent extensions
of the rank and multiple-comparison infrastructure, not direct translations
of an existing statsmodels implementation.
