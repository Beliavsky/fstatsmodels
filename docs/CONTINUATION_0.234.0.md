# v0.234.0 — Kaplan–Meier quantiles and simultaneous confidence bands

Extends `statsmodels_duration` and the `statsmodels` public interface with
`SurvfuncRight.quantile`, `quantile_ci` and `simultaneous_cb` from statsmodels
0.14.6. The existing `survfunc_right(time,event,entry)` and `predict` interfaces
and their numerical estimates are unchanged. No new runtime dependency.

## Interface

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : survfunc_right, survfunc_results, &
    surv_quantile_ci_results, surv_band_results

type(survfunc_results) :: fit
type(surv_quantile_ci_results) :: ci
type(surv_band_results) :: band
! time, entry: real(dp) vectors; event: integer 0 (censored) or 1 (failure)
fit = survfunc_right(time, event, entry=entry)
if (fit%status /= 0) error stop 'Kaplan-Meier fit failed'
print *, fit%quantile(0.5_dp)
ci = fit%quantile_ci(0.5_dp, alpha=0.05_dp, method='cloglog')
band = fit%simultaneous_cb(transform='log')
if (ci%status /= 0 .or. band%status /= 0) error stop 'Survival inference failed'
if (ci%estimable) print *, ci%lower, ci%upper
print *, fit%surv_times, band%lower, band%upper
```

### Quantiles

`fit%quantile(p)` returns the first observed event time at which the
right-continuous fitted survival `S(t) < 1-p`. This is the strict SAS and
statsmodels convention (not `<=`, interpolation, or a midpoint of a flat
segment). `p` is a failure probability in [0,1], so `p=0.5` is the median;
`p=0` gives the first event time if any, while `p=1` is never reached by this
strict definition. Unreached quantiles, invalid probabilities or unfitted
results yield a quiet NaN. Floating-point products very close to a quantile
threshold can differ by a few ulps from the upstream log-product estimate.

### Confidence intervals for quantiles

`fit%quantile_ci(p,alpha,method)` returns `surv_quantile_ci_results`. The
optional `alpha` defaults to 0.05; `method` defaults to `cloglog`, with case-
insensitive names. Require 0 < p < 1, with representable interior survival
probability `1-p`, and 0 < alpha < 1. Invert normal tests at distinct event times:

```
abs(g(S(t))-g(1-p)) / (abs(g'(S(t)))*SE(t)) <= norm.isf(alpha/2)
```

| Method | g(s) | Absolute derivative |
|---|---|---|
| `cloglog` | log(-log(s)) | 1/(s*abs(log(s))) |
| `linear` | s | 1 |
| `log` | log(s) | 1/s |
| `logit` | log(s/(1-s)) | 1/(s*(1-s)) |
| `asinsqrt` | asin(sqrt(s)) | 1/(2*sqrt(s*(1-s))) |

The lower limit is the first accepted event time; the upper limit is the
next event time after the last accepted time, or IEEE +Inf if no later
event occurred. This follows the upstream test-inversion convention rather
than interpolation or an independent normal interval on the time scale.
`estimate` is the point quantile; it may be NaN even if a confidence interval
can be computed. `n_accepted` counts accepted event times. `estimable` is
true if that count is positive. If none are accepted, both limits are NaN
and `estimable=.false.`; this is a valid computation (`status=0`), not an
input error. Invalid arguments or unfitted input return `status=1` and a
message. `p`, `alpha`, `method` record the requested valid settings.

The implementation multiplies by the reciprocal derivative instead of
dividing by a potentially tiny standard error, and uses the upper-tail
normal inverse (`scifort_normal`) so small alpha values do not prematurely
round the critical probability to one. Values at zero or unit survival,
nonfinite or nonpositive standard errors are omitted from the inversion.
The existing Kaplan–Meier fit stores zero SE at terminal all-failure risk
sets; the new methods recognize that the transformed inference is undefined
there, instead of falsely accepting these points or changing the stored SE.

### Hall–Wellner simultaneous confidence bands

`fit%simultaneous_cb(alpha,method,transform)` returns `surv_band_results`.
As in statsmodels 0.14.6, only `method='hw'` and `alpha=0.05` (95% nominal
simultaneous coverage) are implemented. `transform='log'` (default) and
`transform='arcsin'` are supported. Let `s=S(t)`, `n=n_risk(t)`,
`v=(SE(t)/s)**2`, and `b=1.3581*(1+n*v)/sqrt(n)`. At 0 < s < 1:

- Log transformation: lower = `s**exp(b/(-log(s)))`, upper =
  `s**exp(-b/(-log(s)))`. The Fortran evaluation in log cumulative-hazard
  space avoids overflow in the intermediate exponent.
- Arcsine transformation: `f=asin(sqrt(s))`, `k=b/2*sqrt(s/(1-s))`;
  lower = `sin(max(0,f-k))**2`, upper = `sin(min(pi/2,f+k))**2`.

`lower`, `upper`, and logical `defined` are arrays aligned with
`fit%surv_times`. Undefined endpoints have NaN bounds and `defined=.false.`.
The all-censored case returns empty arrays and successful status. Bounds
are on the survival scale, not the transformed scale; these are simultaneous
bands, not pointwise confidence intervals. Extreme near-one survival is
handled without overflowing the intermediate exponential.

### Scope and deliberate differences

- Fitting remains ordinary unweighted Kaplan–Meier, optionally with
  delayed entry. Frequency-weighted Kaplan–Meier and kernel-adjusted
  confidence bands are not added by this checkpoint.
- The product-limit estimate stays zero after a risk set with all failures,
  even if later subjects enter observation; upstream log clipping can give
  a tiny nonzero estimate after that point. Inference at zero is undefined.
- Only the two upstream Hall–Wellner transformations at 95% are included;
  arbitrary-alpha simultaneous bands and equal-precision bands are not
  claimed.
- No data or external libraries are required at run time other than the
  existing Fortran library. The Python reference generator is optional.

## Reproduction

```sh
python tools/generate_survival_inference_reference.py
python tools/verify_survival_inference_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_survival_inference
fpm run --example survival_inference_example
```

The reference generator includes 56 datasets and 26,366 frozen scalar
references. Fifty-four datasets are checked against statsmodels 0.14.6;
all are checked against independent direct risk-set and test-inversion
calculations. Quantile comparisons very close to exact thresholds use the
product-limit convention. Coverage includes ties, entry times, varying
censoring, no events, all failures, single subjects, empty and unbounded
intervals, two transformations, three confidence levels, and seven quantile
probabilities. The Fortran test adds input-validation, ordering, exact
threshold, tiny-alpha and extreme near-one band checks.
