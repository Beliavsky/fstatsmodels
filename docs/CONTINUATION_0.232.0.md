# v0.232.0 — Weighted and stratified survival-distribution tests

Extended the existing `statsmodels_duration::survdiff`, re-exported by
`statsmodels`, to compare two or more survival distributions. Existing calls
with `time`, `event`, `group`, and optional fourth positional `entry` remain
valid. All existing project files are retained.

## Interface

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : survdiff, survdiff_results
type(survdiff_results) :: fit
! time and entry: real(dp) vectors; event (0/1), group and strata: integer vectors
fit = survdiff(time, event, group, entry=entry, strata=strata, &
    weight_type='fh', fh_p=1.0_dp, fh_q=0.0_dp)
if (fit%status /= 0) error stop 'Survival comparison failed'
print *, fit%chisq, fit%df, fit%pvalue
print *, fit%group_labels, fit%score
print *, fit%covariance
```

Weight types (case-insensitive):

| `weight_type` | Event-time weight |
| --- | --- |
| omitted or `logrank` | 1 |
| `gb` (Gehan–Breslow) | Number at risk |
| `tw` (Tarone–Ware) | Square root of number at risk |
| `fh` (Fleming–Harrington) | Pooled pre-event survival to power p times (1 - pooled pre-event survival) to power q |

`fh_p` is required for `fh`; `fh_q` is optional and defaults to zero, matching
statsmodels' one-exponent weights. Both exponents must be finite and
nonnegative; zero exponents contribute a factor of one, even at survival
endpoints. They are not accepted for other weight types. General two-exponent
FH weights are a deliberate extension, with late weighting (p=0,q>0) and
intermediate weighting (p,q>0). Weight choice should be prespecified, not
selected from the smallest observed p-value without multiplicity control.

`group` and `strata` accept arbitrary integer labels. `entry` is optional,
with a subject at risk iff entry < event time <= observed exit; all entries
must be strictly earlier than their corresponding exit. Censored subjects
at the event time remain in that risk set. Times and entries must be finite.
Events must be 0 or 1. The optional `strata` defines independent risk sets;
the pooled Kaplan–Meier curve starts at one in each stratum. Strata with
only one group or no events can be included. At least two groups must exist
globally, and their comparisons must have nonsingular pooled covariance.

## Statistical algorithm

At each distinct event time within a stratum, let R be the total number
at risk, D the total events, r the vector of group risk fractions, and d
the vector of observed events. Add `w*(d-D*r)` to the score and
`w**2*D*(R-D)/(R-1)*(diag(r)-r*r^T)` to the null covariance for R>1.
Times with all at-risk subjects failing (or a single subject at risk)
contribute zero information; the pooled KM curve is still updated.
The score and covariance are summed over strata *before* calculating the
chi-square statistic. The last group (in increasing numeric label order)
is omitted to remove the linear dependence; solve the remaining symmetric
positive definite system and compute `U^T V^-1 U`, with k-1 degrees of
freedom. Tail probabilities use `erfc` for df=1 and the existing vendored
SciFort upper incomplete gamma for df>1. This avoids loss of small p-values
from subtracting a CDF from one.

`group_labels` holds all k sorted labels; `score` and `covariance` cover the
first k-1. For compatibility the scalar `observed_minus_expected` and
`variance` still refer to the smallest label (the first component and its
variance), even with more than two groups. Other result fields: `df`, `nobs`,
`nstrata`, `weight_type`, `fh_p`, `fh_q`, `chisq`, `pvalue`, `status`, `message`.
`status=0` is success, 1 invalid input, 2 zero/singular/numerically unusable
covariance or statistic. Do not use the chi-square or p-value on failure.
The solver does not silently reduce degrees of freedom via a pseudoinverse.
Asymptotic chi-square inference is not exact for sparse risk sets. There is
no permutation test, frequency-weight support, or automatic weight selection.
Very large FH exponents can underflow the weighted covariance, leading to
status 2. The covariance is dense; this is intended for moderate numbers of
groups. Sorting by stratum/time and group label costs O(n log n); the risk
set sweep costs O(n*k + m*k^2), bounded more tightly by O(n + b*k + m*k^2)
for b distinct exit batches and m distinct event batches; the final solve
costs O(k^3). Working storage is O(n+k^2). No additional runtime dependency
was introduced beyond already vendored SciFort; two older focused build
scripts now compile its small gamma dependency chain.

## Differences from statsmodels 0.14.6

- The upstream public `survdiff` does not subset `entry` within the stratum
  loop, making simultaneous strata and entry unreliable. The Fortran sweep
  sorts both entry and exit by stratum and correctly uses local risk sets.
- Upstream FH weights compute the KM factors on an entry/exit union grid;
  an empty risk set can produce 0/0 and propagate NaNs. Fortran evaluates
  KM updates only at observed event times and leaves survival unchanged over
  an empty risk interval. It does not restart survival within a stratum.
- Upstream uses the smallest label as reference; Fortran omits the largest
  label to preserve the previous scalar O-E sign. The quadratic statistic
  is invariant to this choice. `fh_q` is an extension. Chi-square p-values
  use the upper tail directly rather than `1-cdf`.

## Verification

`tools/generate_survdiff_reference.py` creates 96 deterministic cases
(16 base datasets times six weight choices) with 2, 3, 4 or 6 groups,
continuous or tied times, no entry or delayed entry, no strata or multiple
strata, absent groups within strata, and separated enrollment waves.
All 96 have independently calculated NumPy hypergeometric risk-mask
moments and SciPy chi-square tails. The compatible 44 cases additionally
agree with statsmodels' public statistic and transformed score/covariance.
The Fortran test checks the same moments and statistics, observation-order
and reference-label invariance, analytic weights, strict entry boundary,
per-stratum FH reset, invalid and singular inputs, a 30,000-subject case,
and a representable p-value around 4.72e-20. All **3,187 scalar comparisons**
passed with maximum scaled error `1.79884e-15` in the focused optimized run.

```sh
python tools/generate_survdiff_reference.py
python tools/verify_survdiff_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_survdiff
fpm run --example survdiff_example
```

## Recommended next development

Implement Cox model residual diagnostics and group-robust sandwich
covariance following `PHRegResults` (`martingale_residuals`,
`schoenfeld_residuals`, `score_residuals`, and `PHReg.robust_covariance`).
This adds the model-diagnostic and clustered survival-inference algorithms
currently missing from the Fortran duration module.

## Attribution

Independent implementation of the weighted hypergeometric risk-set
comparison and interface documented and implemented in statsmodels 0.14.6
`duration/survfunc.py` (BSD-3-Clause). No upstream Python source was copied.
Reference generation uses statsmodels, NumPy and SciPy; they are not Fortran
runtime dependencies. See `licenses/statsmodels-BSD-3-Clause.txt`.
