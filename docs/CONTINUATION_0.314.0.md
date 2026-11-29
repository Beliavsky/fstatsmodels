# v0.314.0 — Subset-based multiple comparisons

Independent Fortran implementations of the subset traversal algorithms in
`statsmodels.sandbox.stats.multicomp` (statsmodels 0.14.6), extending
`homogeneous_subsets`, `StepDown`, `set_partition` and `set_remove_subs`.
The public interfaces are available in `statsmodels_subset_multicomp` and
in the umbrella `statsmodels` module. Earlier Tukey HSD, Games–Howell and
simultaneous contrast routines are unchanged.

## Ordered homogeneous subsets

```fortran
fit = homogeneous_subsets(means, dcrit)
fit = homogeneous_subsets(means, critical_matrix, max_subsets=100000)
```

`means` is a finite nonempty real vector. Critical distances must be finite
and nonnegative. `dcrit` is a scalar or an n-by-n matrix; the upper triangle
in the original input order is authoritative, and its diagonal and lower
triangle are ignored. The means are sorted stably, so ties retain their
input ordering. All result matrices and subset memberships use original
one-based group indices. The traversal tests the extreme pair of the full
sorted interval. If its absolute difference is strictly greater than its
critical distance, the interval is rejected and both intervals formed by
removing an endpoint are visited. Otherwise it is an accepted terminal
subset. Singletons are always accepted. Each reachable interval is tested
once; the state matrix avoids the exponential duplication of recursive
calls in upstream. The largest supported ordered problem has 1,024 groups.
For a constant critical distance, the pair decisions coincide with direct
pairwise thresholding. Arbitrary pair-dependent critical distances do not
necessarily have this property: endpoint testing can miss interior pairs,
and terminal subsets can overlap or conflict.

## General all-subsets step-down traversal

```fortran
fit = stepdown(distance, critical, max_subsets=100000)
```

`distance` is a finite symmetric nonnegative n-by-n matrix with exactly
zero diagonal. `critical` is either a scalar or an n-vector, indexed by
subset cardinality. The full subset is tested by comparing its maximum
pairwise distance with the applicable critical value. A rejected subset of
size greater than two generates all leave-one-out children. Accepted
subsets stop descent along that path. Rejected pairs are terminal, so
singletons are not generated from them. The singleton input case returns
one accepted subset. The implementation stores a bitmask-indexed state
cache, fixes the upstream broken return reference and never repeats an
already tested subset. This traversal does not check all partitions of
hypotheses, and is not a general closed-testing procedure. In the worst
case it is exponential, with a hard limit of 20 groups. Both traversal
routines default to at most 1,000,000 visited subsets, and the accepted
membership output has a 20,000,000-element limit. Budget exhaustion
returns status `subset_budget` without partial decision or membership
matrices, so incomplete searches cannot be mistaken for valid decisions.

## Studentized-range step-down tests

```fortran
fit = range_stepdown(means, nobs, mse, alpha=0.05_dp, method='tukey')
fit = range_stepdown(means, nobs, mse, alpha=0.05_dp, df=40.0_dp, method='snk')
```

`nobs` is a vector of positive integer group sizes; `mse` is the positive
pooled within-group mean square. The optional residual degrees of freedom
(default `sum(nobs)-size(nobs)`) must be at least one. This implementation
uses the existing studentized-range quantile routine and the
Tukey–Kramer standard errors `sqrt(mse/2*(1/ni+1/nj))`.

* `method='tukey'` (default): a constant critical range based on the full
  number of groups. Pair decisions are the same as single-step Tukey or
  Tukey–Kramer decisions. Under the usual independent normal common-variance
  assumptions, Tukey's balanced procedure controls familywise error;
  Tukey–Kramer is its unequal-size counterpart. Balanced designs use ordered
  intervals; unequal-size designs use the general all-subsets traversal.
* `method='snk'` (alias `'newman-keuls'`): Student–Newman–Keuls comparisons,
  with a separate range quantile for each subset size. Requires equal group
  sizes. Uses ordered intervals. **SNK does not provide strong familywise
  error control**, and is not a replacement for Tukey when such control is
  required.

`subset_comparison_results` contains `%status`, `%message`,
`%tested_subsets`, `%order` (sorted original indices, or identity for the
all-subsets procedure), `%rejected`, `%tested_pair`, `%accepted` and
`%conflicting_subsets`. The range wrapper also returns `%critical`, indexed
by subset size (entry 1 is zero). In interval traversal `%tested_pair`
identifies tested endpoint pairs; in all-subsets traversal it identifies
visited two-element subsets. A false `%rejected` entry means not rejected,
not proof of equality. A false `%tested_pair` entry may mean the pair was
not reached. `%accepted(:,j)` indicates membership of terminal subset j,
not a disjoint partition. Ordered subsets are returned in decreasing size,
then increasing sorted start index; general subsets are returned in
decreasing bitmask order. `%conflicting_subsets` counts accepted terminal
subsets containing at least one rejected pair elsewhere in the search.
This can happen with arbitrary critical matrices or size-dependent rules;
these subsets must not be interpreted as pairwise nonrejection cliques.

## Set utilities and compact group labels

```fortran
maximal = set_remove_subs(fit%accepted)
partition = set_partition(maximal)
labels = compact_group_labels(fit%rejected)
```

All subset matrices are logical, with elements along rows and subsets along
columns. `set_remove_subs` removes empty, duplicate and contained subsets,
returning the inclusion-maximal sets largest first, breaking ties by input
column order. Its cost can be quadratic in the number of candidate subsets.
`set_partition` selects a greedy largest-first collection of disjoint
nonempty subsets, with stable column-order ties. It returns the original
selected column indices in `%selected`, unassigned row indices in `%missing`
and assignments in `%group` (0 for missing, 1..size(selected) otherwise).
This is not a globally optimal partition.

`compact_group_labels` instead constructs a deterministic greedy clique
cover of the graph of final nonrejected pairs. It does not simply label
terminal subsets, since those may overlap or conflict. For every distinct
pair of groups, they share at least one token if and only if the pair was
not rejected. All groups receive at least one token, including isolated
groups. `%membership(:,j)` identifies membership of clique j; `%labels(i)`
is its human-readable, space-separated list of tokens, using `a` through
`z`, then `aa`, `ab`, etc. This is a valid display, not necessarily one with
the minimum number of tokens. A shared token represents failure to reject,
not evidence that group means are equivalent. Input must be a symmetric
logical rejection matrix with false diagonal and at most 256 groups.
Use the labels only after successful completion of the underlying test.

Status constants: `subset_success=0`, `subset_invalid=1`, `subset_budget=2`.
Always check status before using allocatable result components.

## Verification

* `tools/generate_subset_multicomp_reference.py`: independent recursive
  Python set traversal and SciPy studentized-range quantiles, plus 455
  checks of working upstream routines (`StepDown.stepdown` is initialized
  directly because `StepDown.run` references an undefined global).
* `test/test_subset_multicomp.f90`: 264 subset reference cases (including 24
  Tukey/SNK range cases), 100 further arbitrary decision graphs, and 93,505
  decision/numerical checks. Maximum scaled range-critical discrepancy:
  5.384461e-12. Twenty-five reference cases have conflicting terminal sets,
  correctly flagged. Checks also cover ties, unsorted data, upper-triangle
  matrix semantics, exact critical equality, invalid inputs, budget
  exhaustion, overlapping cliques and a 400-group complete interval traversal
  (80,200 distinct intervals).
* `example/subset_multicomp_example.f90`: Tukey groups with overlapping
  nonrejection labels and largest-disjoint partition selection.
* `tools/verify_subset_multicomp_gfortran.py --all --regressions --jobs 3`:
  GNU Fortran 14.2 with `-std=f2018 -Werror=implicit-interface -fcheck=all`.
  All 235 library units and 653 test/example sources compiled or were reused
  from the verified previous build. All four earlier runtime suites passed
  (factorial contrasts, Tukey HSD, simultaneous contrasts, exact runs).
  The old Tukey fixture, omitted from the reduced archive, was temporarily
  restored from v0.302.0 for regression testing. FPM was unavailable.
  The linker reports a pre-existing executable-stack warning from
  `glm_power_enet.o`.

## Suggested next development

Implement two-level nested logit choice models, starting from the
experimental `statsmodels.sandbox.regression.runmnl` and `RU2NMNL` work.
Provide alternative-specific utilities, availability masks, nest-specific
inclusive-value parameters, stable probability calculations and maximum
likelihood fitting. This would add a distinct discrete-choice estimator;
the existing upstream tree-walking class is experimental and incomplete.
