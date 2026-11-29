# v0.300.0: Continuous-distribution goodness-of-fit tests

## Scope

`statsmodels_gof_continuous`, exported through the `statsmodels` umbrella,
implements the eight one-sample empirical-distribution-function (EDF)
statistics of `statsmodels.sandbox.distributions.gof_new.GOF` (statsmodels
0.14.6). It also provides `asquare`, exact finite-sample one-sided KS
probabilities, asymptotic null laws, uniform Monte Carlo calibration and a
callback-based fitted-null parametric bootstrap. No new runtime dependencies.
The earlier Lilliefors and normal-specific Anderson-Darling tests are unchanged.

## Interfaces

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : continuous_gof, continuous_gof_uniform, &
    continuous_gof_results, gof_stat_names, gof_nstats, gof_ad, gof_d
! ... user-supplied CDF callback, observed x(:) and declarations ...
fit=continuous_gof(x,cdf=my_cdf,nrep=9999,seed=1234)
print *, fit%statistic(gof_d),fit%pvalue(gof_d),fit%mc_pvalue(gof_d)
print *, fit%statistic(gof_ad),fit%mc_pvalue(gof_ad)
```

`continuous_gof(x,cdf,logtails,nrep,seed,calibrate)` requires at least one
of `cdf` (scalar function `my_cdf(x)` returning a real(dp) probability) or
`logtails` (subroutine `my_logtails(x,lcdf,lsf)` returning log CDF and log SF).
The callback may close over distribution parameters. If both are supplied,
ordinary probabilities are checked against the log tails to absolute tolerance
1e-10; the log tails are authoritative. Log tails are strongly recommended
when the ordinary CDF can round to zero or one. Inputs must be finite. The
caller must provide a valid continuous, monotone, normalized null CDF and
consistent tail calculations. The routines do not globally validate a callback.

`continuous_gof_uniform(u,logcdf,logsf,nrep,seed,calibrate)` accepts precomputed
probability integral transforms, optionally with both vectors of log tails.
It sorts unsorted inputs by log odds, preserving the relative ordering of
small tails even when ordinary probabilities round to zero or one. Probabilities
must lie in [0,1]; log tails must be nonpositive (negative infinity allowed)
and complementary to roundoff. NaNs and inconsistent array sizes are rejected.
Endpoint probabilities are permitted, but produce infinite AD statistics
unless finite log tails were provided. Identical PITs are flagged by
`has_ties`. Ties due to rounded/discrete observations violate the continuous
null assumption; neither uniform MC nor analytical calibration corrects for
that measurement process. For such data use a bootstrap that simulates the
actual null and the same rounding/fitting procedure.

`continuous_gof_results` fields:

- `nobs`, `status`, `has_ties`.
- `statistic(8)`, `pvalue(8)`, `pvalue_method(8)`.
- `nrep`, `exceedances(8)`, `mc_pvalue(8)`, `mc_se(8)`, `mc_method`.

Use the named public indices (one-based) instead of hard-coded indices:

| Index | Upstream name | Statistic | Default analytical calibration |
| --- | --- | --- | --- |
| `gof_dplus` | `d_plus` | KS maximum EDF minus CDF | Exact one-sided |
| `gof_dminus` | `d_minus` | KS maximum CDF minus EDF | Exact one-sided |
| `gof_d` | `d` | Two-sided KS | Asymptotic |
| `gof_kuiper` | `v` | Kuiper V = D+ + D- | Asymptotic |
| `gof_cvm` | `wsqu` | Cramer-von Mises W^2 | MC only |
| `gof_watson` | `usqu` | Watson U^2 | Asymptotic |
| `gof_circular` | `a` | Stephens circular A (not Anderson-Darling) | Asymptotic |
| `gof_ad` | `asqu` | Anderson-Darling A^2 | MC only |

`gof_stat_names` contains the eight upstream names; `gof_nstats=8`.
`calibrate=.false.` skips analytical p-values but still computes statistics
and, if requested, Monte Carlo p-values. Unavailable p-values are NaN and
marked unavailable. The one-sided KS probability uses the positive-term
Smirnov formula in log space with compensated log-binomial recurrence. No
exact two-sided KS CDF is implemented; its asymptotic p-value can be quite
inaccurate at small n. The Kuiper and KS limits use complementary theta
series; Watson U^2 has tail equal to the KS limiting tail at pi*sqrt(U^2).
Stephens circular A is calculated using the integral of squared centered
semicircle counts divided by n, avoiding the upstream O(n^2) pairwise loop
and cancellation. Its limiting law is a sum of independent exponential
variables with coefficients 2/(pi^2*k^2) for positive odd k, equivalent to
the first exit time of a standard Brownian motion from (-1/2,1/2). Both its
small- and large-argument series are used. The one-sided KS calculation costs
O(n); sorting and statistics cost O(n log n) time and O(n) memory.

The upstream Stephens 1970 upper-tail approximations are not copied as
full-range p-values: some are unreliable near the lower end of the statistic
range and can exceed 1. The Cramer-von Mises and Anderson-Darling p-values
are deliberately available via simulation only, rather than those formulas.
`gof_ks_one_sf(d,n)` and `gof_asymptotic_sf(statistic,testid,nobs)` also
expose the above analytical probability calculations directly. The latter
returns NaN for CvM and AD. One-sided asymptotic KS probabilities are
available through the latter as well.

`asquare(cdfvals,logcdf,logsf)` returns the scalar Anderson-Darling statistic
for a rank-one array. The rank-two overload `asquare(cdfvals,axis,logcdf,logsf)`
returns one statistic per column (Fortran `axis=1`, default) or per row
(`axis=2`). These wrappers sort internally and accept optional paired log-tail
arrays. An invalid axis gives a zero-length array; invalid probabilities or
array shapes give NaN results.

## Monte Carlo and fitted nulls

With positive `nrep`, independent samples of nobs uniforms are generated from
an isolated local combined multiplicative PRNG (default fixed seed; set
`seed` to choose a reproducible stream). Each simulated sample computes all
eight statistics once. The local generator never changes the Fortran intrinsic
RNG state. Only exceedance counts are retained; simulation costs O(nrep*n log n)
time and O(n) storage. `mc_pvalue=(exceedances+1)/(nrep+1)`, where equality
counts as an exceedance; `mc_se` is the approximate plug-in binomial Monte
Carlo standard error, sqrt(p*(1-p)/(nrep+1)), not a confidence interval or a
bound (it can be zero at p=1). Choose enough replicates to resolve the tail
probabilities of interest. The smallest reportable p-value is 1/(nrep+1).

These simple-null p-values apply only to independent observations from a
fully specified continuous CDF. They are **not** appropriate if parameters
were estimated on the same sample. To calibrate a fitted null use:

```fortran
observed=continuous_gof(x,logtails=fitted_null_tails,calibrate=.false.)
boot=gof_bootstrap(observed,9999,simulate_and_refit)
print *, boot%mc_pvalue(gof_ad),boot%mc_se(gof_ad)
```

The `gof_bootstrap_callback` signature is `subroutine simulate_and_refit(rep,fit)`
with one-based `rep` intent(in) and `type(continuous_gof_results)` intent(out).
For every replicate the caller must simulate from the fitted null, fit the
model by the same estimation procedure as for the observed data, and compute
the statistics using the replicated fit (normally with `calibrate=.false.`).
The caller manages this simulation's random seed and any model-specific fitting
errors. The wrapper rejects failure statuses, different sample sizes and
invalid statistics, returning no partial calibration if any replication fails.
It clears all analytical p-values. This supports arbitrary fitted continuous
nulls, not only normal and exponential. The example demonstrates normal
location-scale refitting. The bootstrap is approximate when nuisance parameters
are estimated, and validity depends on the model, estimator and simulation.
No simultaneous-testing or multiple-comparison adjustment is applied across
the eight statistics. The tests are one-sample only; two-sample KS is not in
this release.

Status codes: `gof_cont_success=0`, `gof_cont_invalid=1`,
`gof_cont_bootstrap_failed=2`. Failed results have no valid p-values.

## Verification

```sh
python tools/generate_gof_continuous_reference.py
python tools/verify_gof_continuous_gfortran.py --all --regressions --jobs 4
```

Reference calculations use literal EDF formulas, statsmodels 0.14.6,
SciPy 1.17.0, and mpmath high-precision series. The test suite passed 238
EDF statistic cases (1,728 direct upstream statistic cross-checks in the
reference generator), 178 exact one-sided KS probability cases, 370
asymptotic probability cases, four independently reproduced Monte Carlo
exceedance-count tests with 2,600 replications, 4,429 scalar numerical
checks, and additional 4,000-replicate asymptotic/MC agreement, callback,
seed isolation, vector/matrix AD, and fitted-null bootstrap tests. Tests
include rounded endpoints with finite logs, tail logs below -500,000,
ties, invalid inputs, n=1, and a 100,000-observation evenly spaced sample.
Maximum scaled statistic discrepancy 2.65134e-14, maximum relative one-sided
KS discrepancy 4.18485e-13 and asymptotic probability discrepancy 1.13754e-13
(relative errors use a denominator floor of 1e-290). GNU Fortran 14.2 with
runtime checks enabled; FPM unavailable. All 221 library source units and
625 test/example sources compiled or were reused from the checked build;
all 23 earlier runtime regression suites passed. All 2,014 archived files
were checked against the source tree and ZIP decompression integrity.
Executable-stack warnings arise
when linking procedures with internal callback functions.

## Recommended next development

Implement semiparametric regression based on `SingleIndexModel` and
`SemiLinear` from `statsmodels.sandbox.nonparametric.kernel_extras`:
partially linear (Robinson residualization) and single-index models,
identification constraints, kernel bandwidth selection, prediction,
marginal effects and inference. Reuse the existing kernel regression
and least-squares utilities. This introduces regression model families
rather than refining goodness-of-fit tests further.
