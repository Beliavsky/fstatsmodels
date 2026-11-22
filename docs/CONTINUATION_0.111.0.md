# Continuation v0.111.0 — Inter-rater reliability and agreement

Date: 2026-11-16. This complete successor to v0.110.0 includes all previous
algorithms, both original and portable FPM variants, and a new pure-Fortran
2008 module `src/inter_rater.f90` implementing the core functionality
of `statsmodels.stats.inter_rater` (numerical reference: statsmodels 0.14.6).

## New algorithms

* **Fleiss' kappa:** multi-rater agreement with chance expectation from the
  empirical category marginals. Requires equal numbers of raters for each
  subject; subjects are rows and categories are columns. For `m` raters,
  the observed agreement is the average of
  `P_i = (sum_j n_ij**2 - m)/(m*(m-1))` and chance agreement is
  `P_e = sum_j p_j**2`. Returns `(P_bar - P_e)/(1 - P_e)`.
* **Randolph's free-marginal kappa:** same observed agreement, but
  `P_e = 1 / n_cat`. Available as `randolph_kappa` or
  `fleiss_kappa(..., method='randolph'/'uniform')`.
* **Cohen's kappa:** unweighted agreement for two raters, and weighted Cohen's
  kappa with linear or quadratic distances between category scores,
  Toeplitz distance weights, or a directly provided `(k,k)` distance matrix.
  Weighted kappa uses `1 - sum(W * observed_proportions) /
  sum(W * expected_independent_proportions)`. Category-score and Toeplitz
  construction and default normalization follow statsmodels 0.14.6.
* **Cohen's inference:** same asymptotic variance of kappa, variance under
  zero kappa, z statistic, normal upper-tail p-values, and 95% Wald confidence
  intervals as statsmodels 0.14.6. The intervals deliberately are not clipped
  to [-1,1]; this matches the reference. No confidence interval or variance is
  claimed for Fleiss' or Randolph's kappa because statsmodels does not provide
  these in `inter_rater`.
* **Raw-rating helpers:** `aggregate_raters` converts an integer
  `(subjects,raters)` rating matrix to `(subjects,categories)` counts;
  `to_table` converts a `(subjects,2)` matrix to a square two-rater
  contingency table. Automatic categories are sorted and mapped to
  `0,...,k-1` just as NumPy's `unique(..., return_inverse=True)` does.
  With `n_cat`, labels are assumed to be `0,...,n_cat-1`, and unused
  categories are retained.

## Public Fortran API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : rater_counts_results, kappa_results, &
    aggregate_raters, to_table, fleiss_kappa, randolph_kappa, cohens_kappa
integer :: raw(100,3), status
real(real64) :: kf, kr
type(rater_counts_results) :: agg, table2
 type(kappa_results) :: kc
! Populate raw with integer category labels, 0,1,2.
agg = aggregate_raters(raw, n_cat=3)
kf = fleiss_kappa(agg%counts, status=status)
kr = randolph_kappa(agg%counts, status=status)
table2 = to_table(raw(:,:2), n_cat=3)
kc = cohens_kappa(table2%counts, wt='quadratic')
if (kc%status==0) print *, kc%kappa, kc%kappa_low, kc%kappa_upp
```

`fleiss_kappa(table, method, status)` is generic over integer and
`real(real64)` count tables and returns `real(real64)`. `method` is optional,
defaulting to `'fleiss'`; valid alternatives begin `'rand'` or `'unif'`.
`randolph_kappa(table, status)` is a generic alias. An invalid Fleiss estimate
returns IEEE NaN; request `status` to distinguish invalid input (1) from a
chance-agreement denominator of zero (2).

`cohens_kappa(table, weights, wt)` is generic over integer and `real(real64)`
count tables. If neither `weights` nor `wt` is supplied, it computes unweighted
kappa. A rank-one `real(real64)` vector `weights(k)` supplies category scores
for `wt='linear'`/`'ca'` and `wt='quadratic'`/`'fc'`, or the first row of a
Toeplitz penalty matrix for `wt='toeplitz'`. Supplying `wt` without `weights`
uses default scores `[0,1,...,k-1]`; a rank-two `real(real64)` array
`weights(k,k)` is used directly as a disagreement penalty matrix. Kappa's
variance formulas assume the same weight conventions as statsmodels.

`type(kappa_results)` includes `kappa`, `kappa_max`, `var_kappa`,
`var_kappa0`, `std_kappa`, `std_kappa0`, `z_value`,
`pvalue_one_sided`, `pvalue_two_sided`, `kappa_low`, `kappa_upp`,
`weighted`, optional `weights(:,:)`, `status` and `message`.
Successful estimates have `status=0`, invalid shapes/nonfinite/negative
counts or malformed weights return `status=1`, and undefined or degenerate
statistics return `status=2` rather than silently succeeding.

`aggregate_raters(data, n_cat)` and `to_table(data, n_cat)` return
`type(rater_counts_results)`, containing allocated `counts`, `categories`,
`status` and `message`. The `to_table` implementation deliberately accepts
**exactly two raters**, not statsmodels' higher-dimensional histogram output.
Both conversion helpers currently accept **integer categories**, and `to_table`
does not yet implement NumPy's custom real-valued bin-edge tuples. Their
common `n_cat` mode preserves otherwise unused zero-based category levels.

## Reference tests and build verification

The committed reference fixtures were computed with **Python statsmodels
0.14.6** by `tools/generate_inter_rater_reference.py` (deterministic RNG seed):

- `test/fixtures/inter_rater_cohen_statsmodels_reference.dat`: **381**
  cases, including simple, default linear/quadratic/Toeplitz, custom category
  scores and full asymmetric penalty matrices. Checks kappa, maximum kappa,
  both asymptotic variances, both standard errors, both p-values, z statistic,
  and 95% CI. Maximum observed scaled error: **4.92e-14**.
- `test/fixtures/inter_rater_fleiss_statsmodels_reference.dat`: **144**
  subject-by-category count tables with multiple raters and free/fixed chance
  conventions. Maximum observed absolute error: **1.22e-15**.
- `test/fixtures/inter_rater_raw_statsmodels_reference.dat`: **100**
  raw integer rating arrays with negative, sparse, or repeated category labels.
  Both `aggregate_raters` and `to_table` match statsmodels exactly.
- Additional tests cover explicit `n_cat` and empty categories, non-square
  tables, negative counts, missing raters, unknown methods, degenerate kappa,
  constant weights, incorrect weight matrix shapes and integer/real overloads.

Run from either package root:

```sh
bash tools/verify_inter_rater_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

The shell test compiles with `-std=f2008 -O2 -fcheck=all -Wall -Wextra
-Werror=implicit-interface`. The full topological library build separately
compiles every `.f90` source and links/runs examples against the complete
`statsmodels` umbrella. The portable variant does not link BLAS/LAPACK;
the original links system BLAS/LAPACK and uses Fortran 2018 mode due to other
existing NumPy compatibility code. An actual Windows FPM build has **not**
been run because `fpm` is not available in this environment.

## Attribution

The Fortran module is an independent MIT-licensed implementation of published
statistics. The numerical fixtures use Python statsmodels 0.14.6 under its
BSD-3-Clause license; no statsmodels Python source has been copied. See
`THIRD_PARTY_NOTICES.md` and documentation:

- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.inter_rater.cohens_kappa.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.inter_rater.fleiss_kappa.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.inter_rater.aggregate_raters.html

## Recommended next development

Continue coverage of `statsmodels.stats` with distributional goodness-of-fit
and normality algorithms, especially `statsmodels.stats._lilliefors` (Lilliefors'
normal and exponential tests) and `statsmodels.stats.diagnostic.normal_ad`
(Anderson-Darling normality). These add new algorithm families rather than
revisiting completed covariance or dimension-reduction estimators.
