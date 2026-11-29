# Continuation v0.243.0 — exact binomial and normal equivalence-test power

This checkpoint adds four previously missing functions from
`statsmodels.stats.proportion` (reference implementation: statsmodels
0.14.6). They are public in both `statsmodels_proportion` and `statsmodels`.
No external Fortran dependency is introduced: the proportion module now
reuses the bundled SciFort incomplete-beta, logarithmic and normal routines.
The existing one-sided `binom_test` and `binom_tost` also use the improved
tail evaluation. All previous sources and reference fixtures are retained.

## Public interface

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : binomial_rejection_result, binomial_power_result, &
    binom_test_reject_interval, binom_tost_reject_interval, &
    power_binom_tost, power_ztost_prop
integer, parameter :: dp=real64
type(binomial_rejection_result) :: r
type(binomial_power_result) :: b

r=binom_test_reject_interval(0.5_dp,100,alpha=0.05_dp,alternative='two-sided')
! Reject if count <= r%lower or count >= r%upper.
r=binom_tost_reject_interval(0.4_dp,0.6_dp,300)
! Reject nonequivalence if r%lower <= count <= r%upper.
b=power_binom_tost(0.4_dp,0.6_dp,300) ! p_alt defaults to midpoint
b=power_ztost_prop(0.4_dp,0.6_dp,300,0.5_dp,dist='binom')
if (b%status/=0) error stop 'Power calculation failed'
print *, b%power,b%lower,b%upper
```

`binomial_rejection_result`: integer `lower`, `upper`, `status`, string
`message`, logical `outside` and `empty`. For a conventional test
(`outside=.true.`), reject in either outer tail, including the endpoints.
The inactive lower tail is represented by -1 and the inactive upper tail
by nobs+1, including in one-sided tests. This differs from statsmodels'
0 and nobs placeholders, which are valid counts and hence ambiguous.
`alternative` is `two-sided`/`2s`, `smaller`/`s`, or `larger`/`l`. The
two-sided procedure is *equal-tail* (alpha/2 in each tail), not the
probability-ordered two-sided exact p-value in the existing `binom_test`.
For equivalence (`outside=.false.`), reject within the inclusive interval;
`empty=.true.` means no attainable rejecting count.

`binomial_power_result`: `status`, `message`, `power`, `empty`, `dist`,
`discrete`, integer `lower` and `upper`, real `k_low`, `k_upp`, `z_low`,
`z_upp`. `k_low`, `k_upp` are counts for `dist='binom'`, proportions for
`dist='norm'`. Integer limits apply only when `discrete=.true.`; otherwise
both are -1. For extreme continuity adjustments, integer limits are clipped
to the sentinel range [-1,nobs+1], while the real critical limits retain
unclipped values. For binomial power at a degenerate alternative (p_alt=0
or 1), the power is the deterministic indicator and the standardized z
limits are quiet NaNs (undefined). Normal power requires 0<p_alt<1.

## Algorithms and differences from upstream

- For a count K~Binomial(n,p), the lower rejection bound is the largest
  k with Pr(K<=k)<=alpha; the upper bound is the smallest k with
  Pr(K>=k)<=alpha. Monotonic integer bisection uses O(log n) tail
  evaluations and no array of n probabilities. Both tails are inclusive
  at exact probability ties (within rounding tolerance). For the strict
  lower-tail convention used by statsmodels' `ppf(alpha)-1`, pass
  `statsmodels_compat=.true.` to the exact routines. The sentinel
  convention is retained in either mode.
- TOST combines the upper rejection bound under `low` and the lower
  rejection bound under `upp`. Power is the probability of the resulting
  inclusive interval under `p_alt`. Empty intervals return exactly zero,
  unlike statsmodels 0.14.6, which can return a negative difference of
  CDFs. The default alternative is `(low+upp)/2`.
- Binomial tails are evaluated together as the incomplete beta function
  and its complement, supplying p and (1-p) explicitly. Endpoint tails
  use stable log1p/expm1 formulas. The difference of two tails uses the
  smaller side and logarithmic subtraction; singleton intervals use the
  beta-density identity for the binomial mass. This avoids cancellation
  even when the ordinary CDF rounds to one.
- `power_ztost_prop(low,upp,nobs,p_alt,alpha,dist,variance_prop,discrete, &
  continuity,critval_continuity,continuity_upper,statsmodels_compat)`
  constructs the two normal-based critical proportions using the standard
  normal upper quantile and null-limit standard errors. `variance_prop`
  optionally replaces both null variances with a common p*(1-p)/n.
  `dist='norm'` (default) evaluates the normal probability; `dist='binom'`
  uses exact binomial probabilities for the *normal-based rejection region*,
  not the exact TOST test. Discretization defaults to true and is mandatory
  for binomial power. The lower critical count is rounded up and the upper
  down. Statsmodels truncates the upper count toward zero, which can accept
  count zero even when the upper bound is negative; pass
  `statsmodels_compat=.true.` to reproduce truncation. An empty integer
  region is detected before applying normal probability corrections.
- `continuity` is a real-valued multiplier for the usual half-count
  correction in normal probability calculations (default 0); the upper
  correction may be set separately with `continuity_upper`. The separate
  `critval_continuity` shifts the critical counts before rounding and
  affects both distributions in discrete mode. The binomial probability
  ignores the normal continuity correction. For `dist='binom'`, the z
  limits are standardized after converting counts to proportions, rather
  than mixing counts with proportions as in the Python intermediate
  return values.

All four functions return scalar derived types rather than Python tuples
or arrays. The new functions accept 1<=nobs<=100,000,000 and
1e-300<=alpha<1, finite probabilities in [0,1], and low<upp for TOST.
The continuity multipliers must be finite and have magnitude <=1e9.
These are independent Bernoulli-trial calculations with no weights,
clustering or overdispersion. The normal approximation can be poor for
small samples or probabilities close to 0 or 1. Discrete power can have
sawtooth changes as n varies, so a naive monotonic binary search for the
first sample size achieving target power is not generally appropriate.
The probability-ordered two-sided `binom_test` is unchanged and still
has its earlier O(n) algorithm.

## Verification

```sh
python tools/generate_binomial_power_reference.py
python tools/verify_binomial_power_gfortran.py --all --regressions --jobs 4
```

The generator uses Python statsmodels 0.14.6, SciPy and NumPy for test
fixtures only. It constructs 1,524 exact rejection-region cases, 449 exact
TOST power cases and 962 normal-TOST power cases using independent binomial
tail inversion and normal formulas. Tests include exact ties, small and
large n (up to 100 million), alpha as small as 1e-300, tiny alternatives,
empty regions, deterministic probabilities, both distributions and
continuity conventions. The previous standalone proportion verification
script is updated to compile the existing bundled SciFort dependencies.

```sh
fpm build
fpm test --target test_binomial_power
fpm run --example binomial_power_example
```

## Recommended next development

Implement `proportions_chisquare`, `proportions_chisquare_allpairs` and
`proportions_chisquare_pairscontrol` from `statsmodels.stats.proportion`.
These provide omnibus and pairwise tests across independent binomial
samples, with multiple-comparison adjustments using the existing
multiple-testing routines.
