# v0.356.0 — Krippendorff's alpha

## Classification and source

Upstream numerical translation, not a supplementary extension. Implements
[`statsmodels.stats.inter_rater.krippendorff_alpha`](https://www.statsmodels.org/dev/generated/statsmodels.stats.inter_rater.krippendorff_alpha.html),
from the newer statsmodels development series. The generated documentation
consulted labels it 0.16.0, while the development source page consulted labels
its addition 0.15.1. The numerical definition agrees in both sources.
See [upstream source](https://www.statsmodels.org/dev/_modules/statsmodels/stats/inter_rater.html#krippendorff_alpha)
and Klaus Krippendorff (2011), *Computing Krippendorff's Alpha-Reliability*.

## API

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : krippendorff_alpha
real(dp) :: alpha
! ratings is a real(dp) or default-integer subject-by-rater matrix
alpha = krippendorff_alpha(ratings, level='ordinal')
```

The default measurement level is `nominal`; `ordinal`, `interval` and `ratio`
are supported, with case-insensitive names. IEEE NaN entries in real data
are missing ratings. Subjects with fewer than two nonmissing ratings are
excluded from both observed disagreement and the pooled marginal distribution.
Ratio ratings must be nonnegative. Infinities are rejected, including in
otherwise unpaired rows. As upstream, fewer than two usable distinct ratings
(or no pairable subjects) gives NaN rather than artificial perfect agreement.
Invalid level, infinity, negative ratio rating and unsupported index size
also return NaN in the Fortran API instead of Python exceptions. Integer
ratings are supported by a convenience overload; use real data for missingness.
The result is a scalar; negative alpha is permitted. No confidence interval or
hypothesis test is introduced (these are not part of the upstream function).

## Numerical algorithm

For a usable subject with m ratings, accumulate the sum of the squared
pairwise dissimilarities over unordered pairs, divided by m-1. The expected
sum is over all unordered pairs of the pooled usable ratings. If their count
is n, alpha is one minus (n-1) times the ratio of these sums. This is exactly
the upstream ordered-pair coincidence-matrix formula, with its factor of two
cancelled. No dense coincidence matrix is allocated.

- Nominal: compact category counts and accumulate cross-category products.
- Ordinal: sorted category frequency midpoints turn ordinal distances into
  squared differences of real scores. Frequencies exclude singleton rows.
- Interval: compute the unordered squared-distance sum by a two-pass shifted
  variance identity, after power-of-two rescaling of the ratings to protect
  against overflow and preserve small differences near large offsets.
- Ratio: evaluate exact pairwise distance sums over distinct categories in
  the pooled sample and in each subject. Evaluate the squared relative
  difference using `(b-a)/b/(1+a/b)` for `0 <= a <= b`, and zero for two zeros.
  Compensated summation reduces accumulation error.

Let N be the number of input entries scanned, n the number of usable ratings,
K the number of distinct usable values, and K_u the number of distinct
values of subject u. Nominal, ordinal and interval take O(N + n log n) time;
ratio takes O(N + n log n + K^2 + sum_u K_u^2). Extra storage is linear in
n and the number of subjects, not quadratic in K. The integer overload also
uses an input-sized conversion temporary. Very high cardinality ratio data
can still be computationally expensive. No approximate distance is used.
The implementation assumes normal IEEE NaN handling (do not use unsafe
fast-math options that assume all values are finite).

## Verification

GNU Fortran 14.2, NumPy 2.3.5. New and existing inter-rater modules/examples
verified in both `-O0 -fcheck=all,no-array-temps` and `-O3 -march=native` builds.
The 250-object integrated link used unchanged previously built library
objects; FPM was unavailable. The full earlier runtime suite and clean full
library rebuild were not performed. The unrelated pre-existing executable-stack
linker warning from conditional.o persists.

- 206 independent dense coincidence-matrix datasets, 824 reference alpha
  coefficients, 1,876 checks including reversed subject/rater order, default
  level, integer overload, invariances, invalid input, Fleiss relationship,
  missing ratings, extreme scales and large cases. Maximum scaled error
  6.5919e-16 in both builds.
- 100,000 subjects / 200,000 distinct ratings tested for nominal, ordinal and
  interval alpha. Ratio also tested on 100,000 subjects with binary ratings;
  one subject with 100,000 raters tested for the first three scales.
- Existing 381 Cohen, 144 Fleiss/Randolph, 100 raw conversion cases and their
  validation tests passed in both modes. Original three inter-rater fixtures
  restored from the supplied project archive.
- Full umbrella-module example and standalone inter-rater verification script
  passed. Krippendorff's published example gives nominal 0.743421, ordinal
  0.815388, interval 0.849107 and ratio 0.797403.

The installed Python statsmodels 0.14.6 lacks this new API. References use an
independent NumPy dense implementation of its documented formula, with
extended precision for extreme scales; the newer Python function was not
executed directly. The included fixture is portable. Regenerating the
extreme-scale references requires a NumPy longdouble with wider exponent
range than float64 (as in the verification environment).

```sh
python tools/generate_krippendorff_alpha_reference.py
bash tools/verify_inter_rater_gfortran.sh
# or fpm test test_krippendorff_alpha
```

## Next upstream work

Dunnett's T3 unequal-variance multiple comparisons; see the upstream gap
inventory. Supplementary extensions remain deferred.
