# v0.364.0: exact two-sided binomial confidence intervals

## Scope

Upstream translation: `statsmodels.stats.proportion.proportion_confint` with
`method="binom_test"` and `alternative="two-sided"`. The scalar Fortran API
retains its result type and optional arguments. The previously translated
one-sided exact intervals and other methods are unchanged. No additional
external dependencies. References: [statsmodels documentation](https://www.statsmodels.org/stable/generated/statsmodels.stats.proportion.proportion_confint.html),
[upstream source](https://www.statsmodels.org/stable/_modules/statsmodels/stats/proportion.html),
[SciPy binomtest](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.binomtest.html).

## Numerical algorithm and intentional differences

The probability-ordered p-value sums masses no larger than the observed mass,
with SciPy's relative tie tolerance of 1e-7. Below the observed proportion,
log-concavity of the binomial masses permits a binary search for the opposite
tail; reflection covers the upper side. The p-value thus needs O(log n) mass
evaluations plus incomplete-beta tail calculations, not an O(n) outcome loop.
The log-beta kernel avoids cancellation in large-n log-gamma differences.

For inversion, write z=log(p/(1-p)). The left-tail cutoff j enters the
probability-ordered set at z=(log C(n,j)-log C(n,c)-log(1+1e-7))/(c-j).
Between successive ties the probability is P(X>=c)+P(X<=j), whose derivative
has at most one sign change, from negative to positive. Thus checking the
endpoint limits cannot skip a disconnected acceptance island. The search
starts at a conservative rejection bracket obtained using the bound
(n+1)*(1+1e-7)*P(X=c), then scans breakpoints in order until the first accepted
value. Smooth crossings are bisected and jump crossings are rounded outward.
For the upper bound the count is reflected, with both complementary
probability coordinates retained to avoid loss of tiny tails. Interval search
uses constant extra memory, with at most O(n) breakpoints in the worst case.

The result is the closed interval hull of the accepted set (with numerical
outward rounding), not a representation of all disconnected pieces. It is
conservative relative to the probability-ordered test. It need not always be
contained in the Clopper-Pearson interval. The existing upstream Brent
root-finder can miss an accepted island. For 1 success in 30 trials at alpha
0.05, the Fortran interval is [0.001708315644466,0.177230737463961], versus
[0.001708315644461,0.163230673584083] from Python statsmodels 0.14.6. At
p=0.176 the SciPy exact p-value is 0.05029669537685. At p=0.17 the p-value
is below 0.05; the interval hull includes that gap by design. The independent
reference comparison found 3 of 516 direct upstream 95% interval cases
with endpoint differences larger than 1e-7, all due to missed accepted islands.
Numerical rounding and SciPy's probability tolerance can shift tie endpoints
slightly. No array broadcasting or disconnected-set return type was added.

## Verification

Run `python tools/verify_exact_binomial_ci_gfortran.py` for a clean checked
build or add `--optimized` for a clean optimized build. Generate fixtures
with `python tools/generate_exact_binomial_ci_reference.py`.

Actual release checks: GNU Fortran 14.2, affected proportion and umbrella
modules rebuilt at -O0 -fcheck=all and -O3 -march=native, using unchanged
objects from the existing build. Both modes passed 2,205 independently
enumerated interval cases (3,210 jump endpoints), 423 direct SciPy binomtest
p-value cases, 46,632 total numerical/validation/coverage checks, including
100 million trials, the maximum default integer sample size, and alpha
as small as 1e-200. Maximum endpoint discrepancy 1.3887e-12 and p-value
discrepancy 4.9171e-12. Python statsmodels 0.14.6 and SciPy 1.17.0 used.
Five previous runtime suites passed in both modes: proportion (1,768 cases),
one-sided intervals (5,874), binomial power (2,935), paired proportions
(1,118), proportion chi-square (180 omnibus, 280 pairwise families).
The integrated example passed. FPM unavailable. The full historical suite
was not rerun. Existing unrelated executable-stack linker warning persists.

Next upstream priority: audit treatment-effect target populations and
propensity-clipping controls, and translate remaining supported methods.
Supplementary extensions remain deferred.
