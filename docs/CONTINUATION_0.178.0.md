# Statsmodels-to-Fortran v0.178.0 — ordinal and binned calibration diagnostics

## New statistical algorithms

Added `src/diagnostic_gen.f90` to the portable and BLAS/LAPACK
FPM variants. This independently implements selected functions from
`statsmodels.stats.diagnostic_gen` in Python statsmodels 0.14.6:

1. `test_chisquare_binning`: Hosmer–Lemeshow-style, multinomial, and ordinal
   binned chi-square calibration diagnostics. Observed frequencies and
   expected counts/probabilities have shape `(nobs,nchoices)`. Observations
   are sorted by optional `sort_var`, then divided into `bins` nearly equal-
   sized groups, with the first groups receiving an extra row when needed.
   The result includes the statistic, chi-square tail probability, degrees
   of freedom, observed and expected binned count matrices, Pearson residuals,
   per-group chi-square contributions, one-based row order and group bounds.
   Defaults: 10 bins, unordered df `(g-2)*(c-1)`. `ordered=.true.` uses
   df `(g-2)*(c-1)+(c-2)`, or the caller may specify `df` explicitly.
   When expected totals do not match observed totals, input values <= 1
   are interpreted as probabilities and rescaled, matching statsmodels.
   Three analytic noncentrality point estimates are provided: zero-truncated
   UMVUE `nc`, `nc_lzd`, and `nc_krs`.
2. `prob_larger_ordinal_choice`: Ordered-category mid-rank CDF and probability
   residuals, available for a single probability vector and for a matrix of
   probabilities with subjects in rows.
3. `prob_larger_2ordinal`: Two-distribution stochastic superiority
   probabilities `P(X1>X2)+P(X1=X2)/2` and its reverse, with scalar,
   row-wise matrix, and vector/matrix broadcast interfaces.
4. `cov_multinomial`: Covariance of one multinomial category indicator,
   `diag(p)-p*p^T`, with vector and row-wise matrix overloads.
5. `var_multinomial`: Elemental `p*(1-p)` variance, supporting any array rank.

The routines are also exported by `use statsmodels`, along with the new
result types. They use `real(real64)`, bounds-checked array operations, explicit
interfaces, and status/message fields to describe invalid input. Invalid
probability vectors are rejected when they contain nonfinite/negative entries
or do not sum to one (within 1e-10).

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : test_chisquare_binning, binned_chisquare_results, &
                        prob_larger_2ordinal, ordinal_comparison_results
real(real64) :: observed(n,k), expected(n,k), predicted_score(n)
type(binned_chisquare_results) :: cal
 type(ordinal_comparison_results) :: odds
cal=test_chisquare_binning(observed,expected,sort_var=predicted_score,bins=8,ordered=.true.)
if (cal%status/=0) error stop 'Calibration test failed'
odds=prob_larger_2ordinal([0.1_real64,0.3_real64,0.6_real64], &
                         [0.5_real64,0.3_real64,0.2_real64])
```

`example/diagnostic_gen_example.f90` is a complete program. The optional
`sort_var` uses **stable** row sorting for equal keys; Python statsmodels
0.14.6 defaults to an unstable NumPy quicksort, so category ties may be grouped
slightly differently. The test rejects empty bins, nonpositive aggregated
expected counts, invalid sample shapes, and nonpositive model degrees of
freedom instead of allowing undefined statistics.

**Scope limitation:** Python's `noncentrality.confint` and `nc_median` from
`_noncentrality_chisquare` (which require noncentral chi-square parameter
inversion) are not implemented. The point estimates `nc`, `nc_umvue`,
`nc_lzd`, and `nc_krs` match statsmodels. This is not a full port of
`statsmodels.stats.diagnostic_gen` or the noncentrality inference API.

## Reference and build verification

`tools/generate_diagnostic_gen_reference.py` uses NumPy and Python statsmodels
0.14.6 to generate a deterministic test fixture. `test/test_diagnostic_gen.f90`
checks **264 independent binned calibration datasets** (including binary,
multinomial, and ordered cases, custom degrees of freedom, sorted and unsorted
rows, and expected count/probability conversions) and **300 ordinal datasets**
with vector, matrix, broadcast and multinomial covariance cases, plus error
validation. **122,398 assertions passed in each FPM variant**. Maximum scaled
reference discrepancy **1.0103e-14** in both variants.

GNU Fortran 14.2.0, `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=bounds -O0`: 134/134 portable and 135/135
BLAS/LAPACK library modules compiled or reused from the verified preceding
release, with changed modules rebuilt. 375/375 example and test source files
compiled or reused in each package variant; new sources were compiled and
linked and executed. Retained regression, ANOVA, repeated measures,
recursive OLS, Oaxaca, sandwich covariance, moments, GOF, multinomial
proportions, and Poisson-rate suites ran successfully. External variant uses
`-llapack -lblas`.

Run from the package root:

```sh
python tools/generate_diagnostic_gen_reference.py
python tools/verify_diagnostic_gen_gfortran.py --all
```

To reuse previously verified objects, pass their directory as the verifier's
first argument. Native Windows FPM was unavailable here, so `fpm build` was
not run. Numerical tests and FPM integration checks do not substitute for
platform-specific builds.

## Next work

Continue translating algorithms not yet present, perhaps the noncentrality
confidence-limit routines in `statsmodels.stats.effect_size` or additional
`statsmodels.tsa` models, rather than polishing the recently added estimators.
