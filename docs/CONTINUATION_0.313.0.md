# v0.313.0 — Exact runs distributions and tests

Independent Fortran implementations of the mathematical models in
`statsmodels.sandbox.stats.runs.RunsProb` and `TotalRunsProb` (0.14.6).
The existing `runstest_1samp`, `runstest_2samp`, `sign_test` and
`median_test_ksample` interfaces are unchanged. The new routines are available
from `statsmodels_runs_exact` or from the umbrella `statsmodels` module.

## Conditional total number of runs

```fortran
use statsmodels, only : runs_distribution, total_runs_prob, &
    exact_runs_test_results, runstest_exact
! ... declarations ...
law = total_runs_prob(n0,n1)
fit = runstest_exact(n0,n1,n_runs)
```

`total_runs_prob(n0,n1)` constructs the exact distribution conditional on
nonnegative fixed counts of zeros and ones, under a uniformly random ordering.
A run is a maximal consecutive block of equal values. If both counts are
positive, the support begins at 2 and ends at twice the smaller count,
plus 1 if counts differ. A single category gives one run, and the empty
sequence gives zero runs. The conditional probabilities are calculated from
combinatorial counts. For r=2k the unnormalized weight is
`2*C(n0-1,k-1)*C(n1-1,k-1)`. The ratio of consecutive even weights is
`(n0-k)*(n1-k)/k**2`. For r=2k+1 the ratio to its preceding even weight is
`(n0+n1-2*k)/(2*k)`. The recurrence is anchored near the mode, propagated
in both directions in log space and normalized, rather than evaluating huge
binomial coefficients. Time and memory are linear in the size of the support.
Counts individually may reach the default integer limit; the combined count
need not fit in a default integer. The support must not exceed 2,000,001 runs.

## Exact Wald–Wolfowitz tests

`fit = runstest_exact(binary,alternative,two_sided)` accepts a nonempty
integer vector with values 0 and 1. The overload
`fit = runstest_exact(n0,n1,n_runs,alternative,two_sided)` accepts the
sufficient counts. Both categories must occur, and the observed run count
must be feasible. A sample with one observation from each group is valid
but its conditional distribution is degenerate and its p-value is 1.
The exact test assumes exchangeability under the null (uniform ordering
conditional on the group counts), and does not itself dichotomize continuous
observations or resolve ties in a two-sample ordering. The asymptotic tests
retain their prior cutoff and tie-handling behavior.

* `alternative='two-sided'` (default), `'less'` (too few runs), or
  `'greater'` (too many runs).
* `two_sided='probability'` (default): sum masses at counts whose null mass is
  no larger than that of the observed count. A roundoff-scale comparison
  tolerance includes numerically equal masses; extremely close but distinct
  masses may be treated as tied. `'doubled'`: twice the smaller inclusive
  tail, capped at one. Discrete two-sided conventions can differ.
* `%pvalue`, `%logpvalue`, `%p_less=P(R<=r)`, `%p_greater=P(R>=r)`.
* `%n0`, `%n1`, `%n_runs`, `%statistic` (the unstandardized number of runs),
  `%expected_runs`, `%variance_runs`, `%alternative`, `%two_sided`,
  `%status` and `%message`.

## Bernoulli success-run counts and longest runs

`law = success_runs_prob(n,k,p)` (alias `runs_prob`) returns the distribution
of the number of distinct maximal success streaks of length at least `k`
in `n` independent, identically distributed Bernoulli trials. One streak
longer than `k` counts once, not as multiple overlapping windows. The
largest possible count is `floor((n+1)/(k+1))`. The parameter `p` is the
success probability, including 0 and 1. Empty samples and k>n give zero
runs; all-success samples with n>=k give one run. This distribution matches
the classical run-count definition used in Muselli's formula in upstream
`RunsProb.pdf`, but replaces the alternating binomial sum with a positive
finite-state recurrence. The state is the number of qualifying streaks and
current streak length capped at k. A new qualifying run is counted only when
the current streak first reaches k. Computations use log-sum-exp, so log
probabilities remain available when ordinary probabilities underflow.

`out = longest_run_probability(n,k,p)` returns `%prob_less=P(L<k)`,
`%prob_at_least=P(L>=k)` and their logs `%log_prob_less` and
`%log_prob_at_least`. Here L is the longest success streak (zero for the
empty sequence). The absorbing-state recurrence accumulates first-hit
probabilities separately from no-hit probabilities, so rare upper tails
are not obtained by subtraction from one. The smaller tail is retained and
the larger tail recovered from its complement. The function evaluates
analytically reducible k=1 and k=n cases directly. Scalar convenience
functions `longest_run_cdf(n,r,p)` and `longest_run_sf(n,r,p)` give
`P(L<=r)` and `P(L>r)`, respectively. These return NaN on invalid input
or budget exhaustion; use the result type to inspect diagnostics.

For the full success-run distribution with maximum count m, the general
recurrence costs O(n*k*m) time and O(k*m) memory; for a longest-run
probability the cost is O(n*k) time and O(k) memory. A single possible
nonzero success-run count reduces to the longest-run calculation. To avoid
unbounded work, general recurrence calls reject a nominal work budget above
30 million state updates and a success-run state array above two million
entries. Exact boundary cases bypass these restrictions. These limits are
compile-time constants in `src/runs_exact.f90`.

## Common distribution result

`runs_distribution` provides `%lower`, `%upper`, `%status`, `%message`, and
pure elemental scalar or array methods `pmf(r)` (alias `pdf`), `logpmf(r)`,
`cdf(r)`, `logcdf(r)`, `sf(r)`, and `logsf(r)`. The CDF is inclusive and
SF is strict. Probability outside the support is zero; logs of zero are
negative infinity. Both tails are cached separately and near-one results
are obtained from the complementary small tail. Invalid or over-budget
objects return NaN when evaluated. Floating-point underflow of ordinary
probabilities is expected for extremely rare outcomes; logarithms remain
usable within double precision. There is no random variate generation or
quantile interface in this release.

All constructors and tests report `exact_runs_success=0`,
`exact_runs_invalid=1`, or `exact_runs_budget=2`. Check the status before
using the diagnostic or probability fields. Exact refers to the null law
and recurrence, not arbitrary-precision arithmetic.

## Verification

`tools/generate_runs_exact_reference.py` builds exact rational reference
probabilities from integer combinatorial formulas for total runs and
binomial-moment inversion for success runs. It independently enumerates
all binary sequences through length 9 and checks working upstream
`TotalRunsProb` and `RunsProb` calculations. The fixture contains 210
conditional distributions, 405 Bernoulli/longest-run distributions and
5,846 exact conditional test rows. The generator passed 2,576 upstream
`TotalRunsProb` and 351 `RunsProb` cross-checks. `test/test_runs_exact.f90`
passed all 114,125 numerical checks, including probability normalization,
conditional moments, group exchange, both exact two-sided conventions,
rare tails, probabilities below ordinary underflow, probabilities as small
as 1e-310, default-integer-limit counts, a conditional distribution with
225,000 observations, impossible inputs and budget errors. Maximum scaled
absolute probability/moment discrepancy was 3.55e-15, maximum scaled log
discrepancy 5.06e-13, and maximum relative ordinary probability discrepancy
for reference probabilities between 1e-290 and 1 was 8.19e-13.

GNU Fortran 14.2 with `-std=f2018 -Werror=implicit-interface -fcheck=all`
compiled or reused all 234 library units and 651 test/example sources.
`example/runs_exact_example.f90` ran successfully. Four prior runtime
suites passed: runs/sign/median, binomial power, discrete distributions,
and discrete goodness of fit. Five omitted old fixtures were restored
from an older full archive for these regression tests and excluded from
this reduced-size release. FPM was unavailable. Linker executable-stack
warnings were emitted by pre-existing callback-based code.

Run the new verification with:

```
python tools/verify_runs_exact_gfortran.py --all --jobs 4
```

The optional `--regressions` switch requires restoring the corresponding
older fixtures listed in `OMITTED_PREVIOUS_FIXTURES.txt`.

## Suggested next development

Translate the closed subset and homogeneous-group procedures in
`statsmodels.sandbox.stats.multicomp` (`homogeneous_subsets`, `StepDown`,
`set_partition`), building on the existing studentized-range and
simultaneous contrast routines. Provide efficient unique subset traversal,
subset-size-dependent critical values, compact group labels, and explicit
familywise error-control assumptions.
