# v0.230.0 — Kernel-adjusted competing-risk cumulative incidence

## New algorithm

Implemented `statsmodels.duration.survfunc.CumIncidenceRight(exog=...)`
in `statsmodels_kernel_survival` alongside the v0.229.0 marginal survival
estimator. The new routines estimate marginal probabilities of competing
causes of failure under covariate-dependent right censoring. The method
assumes censoring and failure are conditionally independent given the
measured covariates (or the estimated risk scores). It does not identify
causal effects or automatically adjust for unobserved confounding.

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : kernel_cumincidence_right, kernel_cumincidence_results
type(kernel_cumincidence_results) :: fit
! t(n): observed follow-up; event(n): 0 censored, 1,2,... failure causes
! x(n,p): covariates, no intercept when dimred=.true.
fit = kernel_cumincidence_right(t,event,x,bw_factor=1.0_dp)
if (fit%status /= 0) error stop 'Kernel cumulative incidence failed'
print *, fit%times, fit%cinc(:,1), fit%survival
print *, fit%predict([1.0_dp,2.0_dp,3.0_dp])
```

By default, the function fits two Breslow-tie Cox regressions: one for
all observed failures versus censoring and one for observed censoring
versus all failures. It standardizes both fitted log-hazard scores
using the population standard deviation. A constant score becomes zero
rather than producing a division by zero. With `dimred=.false.`, it
uses the supplied covariates as-is, without fitting or standardizing.
The separate `kernel_cumincidence_from_scores(time,status,scores, &
bw_factor,freq_weights,min_risk)` entry point also uses the supplied
score matrix as-is, permitting alternate first-stage regressions.

At bandwidth `h = n**(-1/3) * bw_factor`, the additive Gaussian weights
are `K(i,j) = sum_l exp(-((score(j,l)-score(i,l))/h)**2)`. For each
subject i, distinct observed time t, and cause k, define

    R_i(t)   = sum_{j: time(j)>=t} K(i,j)
    D_ik(t)  = sum_{j: time(j)==t, status(j)==k} K(i,j)
    dF_ik(t) = S_i(t-) * D_ik(t)/R_i(t)
    S_i(t)   = S_i(t-) * (1-sum_k D_ik(t)/R_i(t)).

Starting with zero incidence and survival one, the local cumulative
incidence and survival curves are obtained from the grouped
Aalen–Johansen recursion. Both are held constant when the local risk
weight falls below `min_risk` (default 1, matching the upstream
incidence cutoff) or equals zero. Setting `min_risk=0.0_dp` removes
the positive-risk cutoff but retains the zero-risk guard. The marginal
curves are outer averages over subjects. Optional nonnegative frequency
weights change only the outer average; they do not weight the Cox fits
or local hazard risk sets. They are attached to the original subject
and normalized to sum to one, as in the corrected v0.229.0 estimator.

The result has `times` (all distinct observed times, including
censor-only times), `cinc(m,n_causes)` (cause k in column k), `survival(m)`,
`scores` (input order), `event_params`, `censor_params`, `bandwidth`,
`min_risk`, `dimension_reduced`, `first_cause_scores`, `nobs`, `n_causes`,
`status` and `message`. `predict(query_times)` returns incidence and
`predict_survival(query_times)` returns event-free survival, with
right-continuous step interpolation. Predictions before the first time
are zero and one, respectively. Nonfinite query times produce NaN.
The Cox coefficient arrays are unallocated in direct-score mode.

## Deliberate differences from statsmodels 0.14.6

1. The Python docstring describes dimension reduction based on all
   failures and censoring, but the implementation computes kernels
   only from the first cause's Cox scores (cause 1 versus all other
   observations, and the complementary indicator), then reuses these
   weights for every cause. The default Fortran reduction follows the
   documented all-failure/censoring definition and is invariant to
   relabeling causes. Set `first_cause_scores=.true.` to use the actual
   upstream score convention, or `dimred=.false.` for raw covariates.
   The latter two modes match upstream on untied, well-conditioned data.
2. All events and censorings at a tied time use the same pre-time risk
   set. Upstream processes local survival sequentially and uses the
   risk weight at the last observation in each tie for incidence. This
   can yield order-dependent results and overcount probability.
3. The Python code sorts observations but does not reorder optional
   averaging weights. Fortran retains the subject-weight association.
4. Fortran uses the exact grouped survival factor (including zero),
   rather than the Python floor of 1e-10, and freezes both incidence
   and survival when the local risk falls below the cutoff. Thus all
   causes plus event-free survival sum to one, up to roundoff.
   `first_cause_scores` reproduces only the score convention, not these
   upstream numerical problems.

Status 1 indicates invalid data, 2 unsuccessful event Cox regression,
and 3 unsuccessful complementary Cox regression. Inputs require finite
nonnegative times, cause codes between 0 and n inclusive (recode sparse
larger labels), finite score/covariate columns, positive finite bandwidth,
and finite nonnegative averaging weights with positive total. Gaps in
cause codes give zero-incidence columns. All-censored data returns an
empty cause matrix and survival one without Cox fitting. For all-failure
or otherwise unidentifiable Cox models, use direct scores or
`dimred=.false.`. Status must be checked before consuming results.

No standard errors, intervals, left truncation, or automatic bandwidth
selection are supplied; the default rule follows upstream. In particular,
setting a small bandwidth or removing the cutoff can extrapolate
from tiny local risk weights, and retaining the cutoff can leave positive
survival at the last observed event. The algorithm uses O(n²(p+c)) work
for p score columns and c causes, and O(np+nc) memory, including the
output grid. No n-by-n kernel matrix is allocated in Fortran.

## Verification

`tools/generate_kernel_cumincidence_reference.py` generates 72 deterministic
cases (42–94 observations, 1–3 covariates, 2–3 causes, four bandwidths).
Thirty-six are compared with the public statsmodels 0.14.6 API: 12 raw
covariate, 12 first-cause score, and 12 shuffled weighted first-cause
score cases (Python is sorted before evaluation). The other 36 use an
independent NumPy implementation based on the full pairwise weight
matrix and explicit risk masks: 12 all-cause continuous-time cases,
12 weighted all-cause tied cases, and 12 tied direct-score cases without
the positive cutoff. The test compares Cox parameters, standardized
scores, incidence, survival, direct-score fits, predictions, permutations,
and all-cause relabeling; it also verifies monotonicity, probability
conservation, all-censored data, empty cause columns, cutoff behavior,
a hand-calculated tied example, ordinary Aalen–Johansen with constant
scores, and invalid input handling.

All 72 cases passed, **74,170 scalar comparisons**, maximum scaled error
`1.871085e-9` (`abs(actual-reference)/(1+abs(reference))`).

```sh
python tools/generate_kernel_cumincidence_reference.py
python tools/verify_kernel_cumincidence_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_kernel_cumincidence
fpm run --example kernel_cumincidence_example
```

## Next development

Implement elastic-net regularized proportional hazards regression from
`statsmodels.duration.hazard_regression.PHReg.fit_regularized`, including
L1, L2 and mixed penalties, scalar/vector penalty weights and optional
unpenalized refit on selected covariates. This adds a distinct estimation
algorithm while reusing the existing Cox partial-likelihood machinery.

## Attribution

Independent Fortran implementation following the method and public API
of statsmodels 0.14.6 (`duration/survfunc.py`,
`duration/_kernel_estimates.py`, BSD-3-Clause), with the grouped
Aalen–Johansen recursion and covariate adjustment motivated by Zeng
(2004), DOI 10.1214/009053604000000508. See
`licenses/statsmodels-BSD-3-Clause.txt` for the retained upstream license.
