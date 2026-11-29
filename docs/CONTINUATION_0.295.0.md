# v0.295.0 — Generalized Pareto and peaks-over-threshold tail models

## Upstream and design

Independent Fortran implementation motivated by
`statsmodels.sandbox.distributions.genpareto` in statsmodels 0.14.6.
The upstream experimental `genpareto2` uses a reversed shape parameter
`c = -xi`. The default Fortran parameterization follows SciPy and standard
extreme-value notation, allowing shape zero (the exponential limit).
Reversed-sign `genpareto2_*` wrappers provide compatibility. The upstream
mean-excess demonstration has inconsistent inclusive/exclusive and reversed
conditional-mean ordering; the new routines align all output arrays and
provide strict exceedance and inclusive threshold conventions explicitly.
The new likelihood and risk-measure routines extend the upstream prototype.

## Probability calculations

`genpareto_pdf`, `genpareto_logpdf`, `genpareto_cdf`, `genpareto_sf`,
`genpareto_logcdf`, `genpareto_logsf`, `genpareto_ppf`, `genpareto_isf`
are pure elemental functions with arguments `(x_or_p,shape,scale,loc)`.
Scale and location are optional (1 and 0). For `y=(x-loc)/scale >= 0`,
log survival is `-log1p(xi*y)/xi` or `-y` for xi=0. The upper support
endpoint is `loc-scale/xi` when xi<0. Density at that endpoint is zero
for xi>-1, `1/scale` for xi=-1, and infinite for xi<-1. Outside support,
the density is zero. Invalid parameters/probabilities return quiet NaN.
Quantile formulas use `expm1` and combine scale in log space when needed.

`genpareto_moment(n,shape,scale)` returns the noncentral moment of order n
of the zero-location distribution, with infinity for divergent moments.
`genpareto_entropy(shape,scale)` returns differential entropy in nats.
`genpareto_rvs(n,shape,scale,loc)` samples using Fortran's intrinsic RNG.

## Maximum likelihood

`fit = genpareto_fit(exceedances,shape_lower,shape_upper,fixed_shape)`
requires at least three finite, strictly positive exceedances. Shape bounds
are optional, with defaults -0.9 and 5; both must exceed -1 and be ordered.
`fixed_shape` optionally fits scale only (shape > -1, independent of the
shape search bounds). Constant observations are rejected for free-shape fits.

The likelihood is profiled with the normalized exceedances x (divided by
sample maximum), `t=xi/beta`, and `z=log(1+t)`. At a fixed t,
`beta=mean(log1p(t*x))/t`, `xi=t*beta`, and the mean negative log likelihood
is `log(beta)+1+xi`. The limit at t=0 gives the exponential MLE. A stable
analytic derivative and grid search locate profile stationary minima, with
bisection refinement. Independently optimize scale at both shape bounds;
compare all feasible candidates. The fixed-shape scale score is monotone
for xi>-1; its root is sought in a logarithmic scale-gap coordinate.

Results: `%shape`, `%scale`, `%loglike`, `%nobs`, `%status`, `%converged`,
`%at_boundary`, `%evaluations`, `%message`, `%cov`, `%bse`, `%inference_valid`.
The covariance matrix is ordered (shape, scale) and is based on the expected
Fisher information for independent exceedances. For the two-free-parameter
fit its entries are `(1+xi)^2/n`, `-beta*(1+xi)/n`,
`2*beta^2*(1+xi)/n`; fixed-shape scale variance is
`beta^2*(1+2*xi)/n`. Inference is withheld for nonregular xi<=-0.5,
constrained-boundary solutions, failed searches or invalid covariance.
No uncertainty from choosing the threshold is included.

The grid search spans z in [-32,700], clipped by the specified shape
bounds. The method does not certify a global optimum; `status=2` indicates
a selected artificial search-range endpoint. The finite negative endpoint
is constrained by representable scale/support gaps. The likelihood may be
unbounded for unrestricted xi<-1; such shapes are excluded from fitting,
although probability functions support them. `status=1` indicates invalid
input or no feasible fit. Standard floating-point limits still apply.

## Peaks over threshold

`model = pot_fit(data,threshold,shape_lower,shape_upper,fixed_shape)`
uses strict `data > threshold`, fits excesses above threshold, and stores
`%threshold`, `%nobs`, `%nexceed`, `%exceedance_rate`, `%fit`. It models
only the upper tail, not the distribution below the threshold.

- `model%sf(x)` = rate * GPD survival of `x-threshold` for x>=threshold.
- `model%isf(p)` uses unconditional upper-tail probability p<=rate.
- `model%var(p)` uses confidence probability p>=1-rate.
- `model%expected_shortfall(p)` returns conditional mean above VaR, for
  p<1, or infinity for xi>=1.
- `model%return_level(period)` solves P(X>level)=1/period, with period
  measured in observations, not calendar time. A finite level must be
  in the modeled tail.

`paramstopot(thresh,shape,scale,shape_pot,scale_pot[,legacy_sign])` and
`paramsfrompot` implement the threshold-stability identity
`scale_pot=scale+xi*thresh`; `legacy_sign=.true.` uses upstream c=-xi.
`meanexcess(thresh,shape,scale[,legacy_sign])` gives
`(scale+xi*thresh)/(1-xi)` when xi<1, otherwise positive infinity for valid
thresholds. Outside support the result is NaN.

`call meanexcess_emp(data,threshold,excess,conditional_mean[,counts,inclusive])`
returns allocatable arrays sorted by threshold. Ties share the same result.
Strict exceedances are default; `inclusive=.true.` includes equal values.
No strict exceedance produces NaN and count zero. Nonfinite input is rejected.
`diag=pot_threshold_diagnostics(data,thresholds[,shape_lower,shape_upper])`
returns fitted models, mean excess and modified scale `scale-xi*threshold`
for each candidate threshold. There is deliberately no automatic threshold
selection heuristic; inspect the stability of the fitted shape and modified
scale and the number of exceedances. Serial dependence, declustering,
bootstrap confidence intervals, and return-level uncertainty are not handled.

## Example and verification

See `example/genpareto_example.f90` for numerical threshold diagnostics and
99% VaR/expected shortfall. No plotting or external BLAS/LAPACK is needed.

Rebuild reference data (requires NumPy, SciPy, mpmath, statsmodels and
matplotlib for the upstream import-side-effect demos):

```
python tools/generate_genpareto_reference.py
python tools/verify_genpareto_gfortran.py --all --regressions --jobs 4
```

316 probability cases, 396 pairs of quantiles (792 primary comparisons,
repeated for reversed-sign wrappers), and 57 constrained/fixed-shape MLE
reference fits passed; 5 fits chose a constrained boundary and 46 had
regular inference. 5666 scalar comparisons include the additional POT,
scale invariance, support, covariance, invalid-input and simulation tests.
Tests used 200000 random variates, probabilities down to 1e-300, a sample
range exceeding 80 orders of magnitude, and survival calculations where
standardization overflows. The reference generator made 80 direct upstream
`genpareto2` comparisons against SciPy. Independent fixed-shape profile MLE
references optimize the scale score in log scale and profile over shape.
Maximum probability scaled error 1.8190e-15; quantile relative error
3.7322e-14; fitting scaled error 9.5653e-8. Scaled error means absolute
error divided by max(1,abs(reference)). GNU Fortran 14.2 with runtime checks;
FPM was not installed. Integrated verification compiled or reused 216 library
source units and 615 test/example sources; unchanged sources were verified
against the preceding archive. The new example ran successfully.

## Recommended next development

Implement distributions of order statistics based on
`statsmodels.sandbox.distributions.try_max.MaxDist`. Include maxima, minima,
intermediate order statistics, CDF/survival/log-tail methods, densities,
quantiles and random variate generation using beta transformations of
arbitrary user-defined continuous distributions. This extends the new tail
modeling routines without refining their existing estimators.
