# v0.229.0 — Kernel-adjusted survival under dependent censoring

## New algorithm

Added `statsmodels_kernel_survival`, independently implementing the
covariate-adjusted `statsmodels.duration.survfunc.SurvfuncRight(exog=...)`
algorithm (Zeng 2004). Ordinary Kaplan–Meier assumes independent censoring.
This method instead estimates a marginal survival curve using measured
covariates sufficient for conditional independence of event and censoring
times. It complements, and does not change, the existing ordinary
`survfunc_right`, `cumincidence_right`, and `phreg_fit` APIs.

```fortran
use statsmodels, only : kernel_survfunc_right, kernel_survival_results
! time(n): observed event/censor times; event(n): 1 failure, 0 right censor
! x(n,k): covariates, with no intercept
fit = kernel_survfunc_right(time, event, x, bw_factor=1.0_dp)
if (fit%status /= 0) error stop 'Survival estimation failed'
print *, fit%surv_times, fit%surv_prob
print *, fit%predict([1.0_dp, 2.0_dp, 3.0_dp])
```

The function fits two Breslow-tie Cox proportional-hazards regressions to
the observed times, one with `event` and one with `1-event`. Their fitted
log relative hazards form two risk scores per subject. It uses the exact
upstream additive Gaussian kernel (not the multivariate product kernel):

    h = n**(-1/3) * bw_factor
    K(i,j) = sum_l exp(-((score(j,l)-score(i,l))/h)**2)

For each subject i and distinct event time t, the local risk and event
weights are

    R_i(t) = sum_{j: time(j)>=t} K(i,j)
    D_i(t) = sum_{j: time(j)==t, event(j)==1} K(i,j).

The local survival curve multiplies `max(1e-12, 1-D_i(t)/R_i(t))` over
successive event times. A risk weight below `1e-15` is treated as an
unavailable local hazard (zero increment), matching the upstream numerical
convention. The marginal curve is an average across subjects. Optional
nonnegative `freq_weights` alter only this outer average, not Cox fitting
or the local risk sets, as in statsmodels. The default is equal weighting.

The result includes `surv_times`, `surv_prob`, `event_params`,
`censor_params`, `scores` (in original input order), `bandwidth`, `nobs`,
`status`, `message`, and right-continuous `predict(query_times)`.
`max_iter` and `tol` optionally control both Cox fits. Status 1 denotes
invalid data, 2 an unsuccessful event Cox fit, and 3 an unsuccessful
censoring Cox fit. Always check status before consuming results.

For externally fitted risk scores or directly supplied covariates, use
`kernel_survival_from_scores(time,event,scores,bw_factor,freq_weights)`.
It supports one or more score columns and returns the same survival result,
without allocating the two Cox coefficient arrays. This permits alternate
first-stage regression models without changing the Fortran kernel code.

## Deliberate differences from Python statsmodels 0.14.6

- **Tied times:** the Python implementation updates local hazards one
  observation at a time after sorting, which can depend on how event and
  censor observations are ordered within a tie. This port groups all tied
  events and censored observations into one risk set before each update,
  as in a weighted Kaplan–Meier estimator. The result is invariant to
  input permutation up to floating-point roundoff. Continuous-time results
  agree with the Python implementation.
- **Frequency-weight order:** in the upstream kernel implementation,
  times, indicators and scores are sorted but the optional averaging
  weights are not reordered. This port attaches each weight to its
  original subject, so weighted results agree with Python when its
  weighted input is sorted first. These are intentional corrections,
  not exact reproduction of the problematic upstream cases.
- Invalid inputs (including negative/nonfinite times, absent observed
  events, invalid bandwidths or weights) return a nonzero status rather
  than NaN estimates or Python exceptions.

## Verification and complexity

`tools/generate_kernel_survival_reference.py` writes 48 deterministic
fixtures with 36–90 observations, one to three Cox covariates, and four
bandwidth multipliers (0.4, 1, 1.8, 4). There are 36 continuous-time cases
compared against statsmodels 0.14.6 (12 unweighted, 12 sorted weighted,
12 shuffled weighted checked against sorted Python input), plus 12
weighted tied-time cases checked against an independent NumPy calculation
using a full pairwise kernel matrix and explicit risk-set masks. The
Fortran tests compare both Cox fits, risk scores, event grid, survival
curve, step predictions, direct score estimates, default bandwidth and
permutation invariance, and check invalid inputs and a hand-calculated
tied Kaplan–Meier example.

All 48 datasets pass, with **13,358 scalar comparisons** and maximum
scaled discrepancy `7.890e-10` (`abs(actual-reference)/(1+abs(reference))`).
The kernel stage uses O(n^2 p) operations for p score columns and O(n p)
working memory; it does not store an n by n pairwise kernel matrix. The
Cox fits have their own computational cost. Sorting uses a stable merge
sort. The existing duration and cumulative-incidence tests still pass.

```sh
python tools/generate_kernel_survival_reference.py
python tools/verify_kernel_survival_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_kernel_survival
fpm run --example kernel_survival_example
```

## Limitations and next development

The Cox regressions require identifiable covariates (no intercept) and
sufficient observed failures and censorings; the direct-score API can
be used when alternative first-stage estimates are available. The
method does not provide standard errors, confidence intervals, left
truncation, or a competing-risk cumulative-incidence curve. The
bandwidth rule is a fixed upstream heuristic with a user-controlled
multiplier, not automatic bandwidth optimization. As with upstream,
conditional independence given measured covariates is an assumption,
not a guarantee that dependent censoring has been eliminated.

Recommended next development: kernel-adjusted cumulative incidence for
competing risks, from `statsmodels.duration.survfunc.CumIncidenceRight(exog=...)`,
with carefully defined simultaneous risk sets and probability conservation.

## Attribution

Algorithmic reference: Zeng, Donglin (2004), *Estimating Marginal Survival
Function by Adjusting for Dependent Censoring Using Many Covariates*,
Annals of Statistics 32(4), 1533–1555, DOI 10.1214/009053604000000508.
The public API and numerical conventions follow statsmodels 0.14.6
(`duration/survfunc.py`, `duration/_kernel_estimates.py`, BSD-3-Clause).
The Fortran implementation and independent NumPy risk-mask reference
are newly written; the upstream license is retained in
`licenses/statsmodels-BSD-3-Clause.txt`.
