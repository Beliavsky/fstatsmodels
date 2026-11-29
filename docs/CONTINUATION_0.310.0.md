# v0.310.0 — Empirical plotting positions and continuous histogram distributions

Implements the methods in `statsmodels.sandbox.stats.stats_dhuard` and
`statsmodels.sandbox.stats.stats_mstats_short` (statsmodels 0.14.6), and completes
the histogram-defined probability distribution proposed but unfinished in
upstream `HistDist`. The original Python modules are BSD-licensed; this is
an independent Fortran implementation of their mathematical formulas.
The previously implemented `ecdf`, `ecdf_discrete`, and weighted quantiles
remain unchanged and are preferable when a step-function empirical CDF
or SAS-style frequency-weighted quantiles are required.

## Public interfaces

All are exported by `statsmodels` and `statsmodels_empirical_histogram`.
Use `real(real64)` inputs. The plotting-position functions return results in
original observation order, not sorted order.

* `empiricalcdf(data, method, ties, masknan)`: Hazen by default, or Weibull,
  California, Chegodayev, Cunnane, Gringorten and Blom (case insensitive).
* `plotting_positions(data, alpha, beta, [axis,] masknan, ties)` and `meppf`:
  `(rank-alpha)/(n+1-alpha-beta)`; alpha and beta independently default to .4.
  Both must lie in [0,1]. Vector and matrix inputs are supported. Matrix axis
  1 (default) operates down columns; axis 2 operates along rows. Tie policies
  are average (default), ordinal (stable input order), min, and max. Average
  ranks give equal plotting positions to equal observations. A singleton with
  alpha=beta=1 returns .5 rather than the undefined 0/0.
* `plotting_positions_w1d(data, weights, alpha, beta, method)`: upstream's
  cumulative-weight rank convention, either `notnormed` (default) or `normed`
  (sum of weights equals sample size), stable ordinal ties. Strictly positive
  finite weights are required. This legacy plotting-position formula can
  produce negative or >1 positions for fractional weights and unsuitable
  alpha/beta; it is not a weighted probability distribution.
* `quantiles(data, prob, alphap, betap, [axis,] limit, masknan)`: vector of
  probabilities, default Cunnane parameters .4/.4, with linear interpolation
  at rank `alpha + p*(n+1-alpha-beta)` clipped to [1,n]. Optional `limit(2)`
  excludes observations at or beyond the given bounds. Matrix overload returns
  one quantile vector per column or row. The probability vector is required.
* `scoreatpercentile(data, percentile, method, masknan)`: Hazen by default;
  scalar or vector percentiles on 0–100 scale. Values beyond the extreme
  plotting positions within this range return sample extrema instead of
  raising the upstream interpolation exception.
* `percentileofscore(data, score, method, masknan)`: scalar/vector scores,
  linearly interpolated 0–100 positions at distinct observations, using
  midranks at ties; returns 0/100 outside sample support. This is not an ECDF
  and need not exactly invert interpolated quantiles when there are ties.
* `edf_normal_inverse_transformed(data, alpha, beta, [axis,] masknan, ties)`:
  inverse normal transform, Blom .375/.375 by default. Honors both alpha and
  beta and axis, unlike the upstream implementation. Endpoint plotting
  positions can produce infinite scores if the caller chooses such parameters.

Where supported, `masknan=.true.` omits NaN observations; rank/normal-score
outputs retain NaNs at their original locations. Infinite observations are
rejected. Invalid vector inputs return quiet NaNs; an invalid matrix quantile
axis returns an empty array. No explicit mask-array argument is implemented.

## Histograms

`h=histdist(data, edges=..., weights=...)` constructs a continuous histogram
from observations, optionally weighted. Alternatively specify `bins=...`,
or `method='freedman'` (default), `'fd'`, or `'scott'` for automatic binning.
`optimize_binning(data,method,max_bins)` returns the ceiling of the range/width,
using upstream Hazen IQR for Freedman–Diaconis or population standard deviation
and the constant 3.49 for Scott. Zero IQR falls back to Scott. Constant data
are assigned one expanded bin; automatic grids may reduce bin count if edges
round to duplicates. Binning rules use unweighted data even with sample weights.
Bins are capped at one million. Explicit edges must include all positive-weight
observations; the final bin includes the rightmost sample edge. Edges must be
finite and strictly increasing, and counts/weights nonnegative with positive
total mass.

`h=histdist_from_counts(edges,counts)` constructs the same object directly from
nonuniform bins and their counts or masses (not density heights). The object
has `status` (0 on success) and `message`, and its methods are:

* `h%pdf(x)`, `h%cdf(x)`, `h%sf(x)`, `h%ppf(p)`, `h%isf(p)` — pure elemental
  scalar or array evaluations. Bin mass is uniformly distributed within each
  bin. Density is right-continuous at internal edges and zero at the upper
  support edge. Forward and reverse cumulative masses preserve small tails
  better than subtraction from 1. Interior inverse probabilities return the
  leftmost crossing on flat CDF intervals; p=0 and p=1 return the specified
  support endpoints. Invalid input returns NaN.
* `h%bin_edges()`, `h%probabilities()` return copies of the bin boundaries and
  normalized masses, and `h%rvs(n)` generates n independent random variates
  with the Fortran RNG. Empty bins contribute no probability.

The constructor needs O(n log B) work for n observations and B bins (automatic
FD binning additionally sorts); a probability evaluation or inversion takes
O(log B). Rank/quantile calculation uses stable O(n log n) merge sort.

## Verification

`tools/generate_empirical_histogram_reference.py` generates 112 rank/quantile
cases and 72 histogram cases using SciPy mstats, rankdata, normal quantiles,
rv_histogram, NumPy interpolation, and 223 direct upstream comparisons.
`test/test_empirical_histogram.f90` passed 32140 numerical and integer checks
with maximum scaled discrepancy 3.3129e-14. Extra tests cover both matrix
axes, missing observations, limits, tie policies, empty bins, inverse-CDF
plateaus, invalid inputs, very wide finite intervals, survival mass 5e-301,
and 100000 random variates. `example/empirical_histogram_example.f90` ran.

A fresh GNU Fortran 14.2 build with `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=all -fbacktrace -O0` compiled all 231 library
units and all 645 test/example sources. Seven prior runtime suites passed:
empirical_distribution, bernstein, weightstats, infotheo, mv_measures,
quantize, arma_fft. Eight older reference files were restored temporarily
from the full v0.302 archive outside the release tree. FPM is unavailable.
The linker emitted pre-existing executable-stack warnings.

Regenerate and verify with:

    python tools/generate_empirical_histogram_reference.py
    python tools/verify_empirical_histogram_gfortran.py --all --jobs 4

Use `--regressions` after restoring the earlier omitted reference fixtures.

## Limitations

Histogram support is finite; there is no fitted tail extrapolation. The
interpolated plotting-position functions are distinct from normalized histogram
distributions. Histogram estimates depend on binning and do not support
weighted automatic bin selection; extreme probabilities and widths are subject
to real64 precision/representability. No parameter uncertainty, confidence
bands, or bias correction is included. Weighted plotting positions use the
upstream cumulative-weight convention, not an arbitrary weighted midrank
estimator. Only vector and rank-two matrix plotting/quantile inputs are supported.

## Next development

Translate `statsmodels.sandbox.stats.contrast_tools`: all-pairs and reference
level contrasts, difference-from-mean contrasts, product and nested dummy
variables, group means and factorial contrast construction. Integrate these
with the existing OLS, ANOVA and Wald-testing routines.
