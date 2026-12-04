# v0.355.0 — one-sided proportion and Poisson confidence intervals

## Classification and source

Upstream numerical translation, not a supplementary extension. Statsmodels
0.15 introduced the `alternative` keyword on `proportion_confint` and
`confint_poisson` (PRs #9249 and #9255). See the
[0.15 release notes](https://www.statsmodels.org/stable/release/version0.15.0.html),
[proportion source](https://www.statsmodels.org/dev/_modules/statsmodels/stats/proportion.html#proportion_confint)
and [rates source](https://www.statsmodels.org/stable/_modules/statsmodels/stats/rates.html#confint_poisson).

## API

An optional final `alternative` argument preserves existing positional and
keyword calls (recompile callers after updating the module interfaces):

```fortran
pc = proportion_confint(count, nobs, alpha, method, alternative)
rc = confint_poisson(count, exposure, method, alpha, alternative)
```

The default `two-sided` uses alpha/2 in each tail. Following upstream's
interval convention (not the hypothesis-test naming convention), `larger`
uses alpha in the upper tail and sets the lower endpoint to zero; `smaller`
uses alpha in the lower tail and sets the upper endpoint to one for a
proportion or positive IEEE infinity for a rate. The finite endpoint is
computed directly, not by doubling alpha and calling a two-sided routine.
The original integer scalar count and result-record interfaces are retained.

Proportions: normal, Wilson, Agresti–Coull, beta (Clopper–Pearson), Jeffreys,
and the existing aliases. One-sided `binom_test` is equivalent to the exact
beta interval and is supported. Two-sided `binom_test` inversion is still
unimplemented. All proportion endpoints are clipped to the unit interval.

Poisson: score, Wald, Wald with variance continuity correction, exact-c/gamma,
Jeffreys, sqrt, sqrt-cent, sqrt-a, sqrt-v, sqrt-centcc and midp-c. The
unbounded endpoint for `smaller` is deliberately excluded from the finite
endpoint check. At very low confidence, a negative upper bound from a rate
approximation is clipped to zero. For a zero count the central mid-P upper
bound is computed analytically as max(0,-log(2*tail))/exposure. The existing
prediction and tolerance interval wrappers now use the new rate API; their
established one-sided alpha < 0.5 restriction remains unchanged.

Beta intervals now invert the smaller probability tail directly using the
existing vendored incomplete-beta evaluator. This avoids the cancellation in
1-alpha for tiny alpha and improves large-count accuracy. No new dependencies.

## Regression correction

During optimized verification, three existing unconditional Poisson E-test
score cases failed in exactly the same way on unmodified v0.354.0. For a
negative null difference, the quadratic discriminant for the constrained rate
can be written as (pooled+value)^2 - 4*value*count1/(exposure1+exposure2).
Both terms are nonnegative. Using this expression on the count grid avoids
cancellation to a negative discriminant under fused multiply-add and restores
the expected rejection probabilities. No reference values or tolerances were
changed for the old E-test suite.

## Verification

GNU Fortran 14.2.0; Python statsmodels 0.14.6 and SciPy 1.17.0. The newer
Python API was not executed directly: the fixture generator calculates the
published formulas with SciPy and cross-checks the old two-sided APIs at twice
the tail probability when applicable. For very large Poisson shapes the
extreme-tail gamma/mid-P references are omitted because the SciPy approximations
are not suitable independent references in those regimes.

- `test/test_one_sided.f90`: 5,874 cases, 27,514 checks, zero failures in both
  checked and optimized builds. Maximum scaled errors 1.39e-14 and 2.90e-13.
- `test/test_poisson_intervals.f90`: 850 cases, 3,423 checks, zero failures.
- `test/test_proportion.f90`: 1,768 cases, zero failures.
- `test/test_rates.f90`: 11,230 cases, zero failures, including the repaired
  E-test cases.
- `example/one_sided_example.f90`: compiled through the umbrella module and ran
  successfully in both builds. Upper Wilson bound for 5/100 at 95%: 0.09916109;
  lower exact bound: 0.01990556; exact upper rate for zero events over 100 units
  of exposure: 0.02995732.
- All three affected library compilation units (`proportion`, `rates`, and
  `statsmodels`) were rebuilt using `-std=f2008 -Werror=implicit-interface` and
  checked with `-fcheck=all,no-array-temps -O0` and `-O3 -march=native`.
  The remaining library objects came from earlier verified builds. FPM is
  unavailable; a fresh full build and the complete previous suite were not run.
  An unrelated preexisting executable-stack linker warning remains.

Fixture regeneration: `python tools/generate_one_sided_reference.py`.
The previously omitted `test/fixtures/poisson_intervals_reference.txt` was
restored from the original attachment, unchanged.

Next upstream target: Krippendorff's alpha in the statsmodels 0.16 development
series. Supplementary extensions remain deferred.
