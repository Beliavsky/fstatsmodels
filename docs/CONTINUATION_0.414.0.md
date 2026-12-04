# v0.414.0 — Fixed-alpha negative-binomial and Tweedie GEE

## Numerical functionality

The ordinary `gee_fit` and `gee_weighted_fit` interfaces now accept
`family='negative_binomial'` and `family='tweedie'`, both using the log link.
These complete basic independence/exchangeable GEE coverage of all seven
standard GLM families. The new optional arguments are appended to preserve
existing positional calls. `alpha` defaults to one, and `var_power` defaults
to 1.5. The fitted result retains both parameters, including in constrained
fits. The family-name field is widened to 24 characters so that the full
negative-binomial family name is preserved.

```fortran
fit = gee_fit(y,x,groups,family='negative_binomial',alpha=0.5_dp, &
    cov_struct='exchangeable',cov_type='bias_reduced')
fit = gee_fit(y,x,groups,family='tweedie',var_power=1.5_dp, &
    cov_struct='independence')
```

The mean is `exp(X beta + offset)`, its derivative is the mean, and the
variance functions are `mu*(1+alpha*mu)` for fixed-alpha NB2 and
`mu**var_power` for Tweedie. NB2 uses unit dispersion, while Tweedie uses
Pearson dispersion. In both families the exchangeable association uses the
Pearson moment scale, rather than the reported NB2 unit dispersion. No
likelihood optimization or estimation of the NB2 alpha or Tweedie power is
performed. The existing cluster estimating equations, covariance algorithms,
and weighting conventions are reused. Both integer and noninteger nonnegative
responses are supported by the quasi-score. The log-response initial projection
uses a positive starting surrogate for zero observations only; the actual
response in the estimating equations is unchanged. All-zero responses are
rejected because this initialization cannot supply a positive mean scale.

Robust, naive and Mancl–DeRouen bias-reduced covariance are supported under the
same conditions as for the existing GEE families. The right-weighted
exchangeable option provides robust covariance only. Constrained fitting
reuses the ordinary solver in the free coefficient space. Unweighted joint
added-regressor and restriction score tests use the fitted variance parameter.

## QIC

Both new families support the standalone `gee_qic` and fitted-result `qic`
interfaces for unweighted fits. The analytical quasi-likelihood is minus half
the family deviance divided by scale, normalized at the saturated model. For
NB2, the half-deviance is

`y*log(y/mu) - (y+1/alpha)*log((1+alpha*y)/(1+alpha*mu))`,

with a zero first term when y=0. For Tweedie it is

`y**(2-p)/((1-p)*(2-p)) - y*mu**(1-p)/(1-p) + mu**(2-p)/(2-p)`.

The implementation uses logarithm/exp-minus-one series to improve accuracy
near cancellation. The exact Tweedie zero-response term is
`mu**(2-p)/(2-p)`. Optional quadrature reproduces the upstream truncated
trapezoidal convention; both existing trace conventions are supported. The
NB2 and Tweedie QIC scale used in comparisons must be common across models.
The constrained result forwards the call to its reduced fit.

## Verification

`tools/generate_gee_nb_tweedie_reference.py` generates 56 deterministic dense
reference cases (two families, seven weighting/correlation configurations,
four replications). NB2 alpha values are 0.08, 0.35, 0.9 and 1.7; Tweedie powers
are 1.1, 1.35, 1.65 and 1.9. The generator independently solves the cluster
estimating and association equations. It checks 48 direct upstream fitted
configurations, 48 QIC combinations (three covariance types in 16 unweighted
cases), and 16 added-regressor and 16 constrained-model comparisons against
statsmodels 0.14.6. Weighted upstream checks use fixed association; right-weighted
exchangeable comparisons concern coefficients and dispersion, as in v0.413.0.

`test/test_gee_nb_tweedie.f90` passed 168 ordinary/weighted fits, 16 constrained
fits, 16 added-regressor and 16 restriction score tests, 144 QIC comparisons,
and 20,406 numerical checks. The maximum scaled discrepancy
`abs(actual-reference)/(1+abs(reference))` was 4.3918501578374432e-12.
Tests include zero and noninteger responses, invalid parameters, all-zero
response rejection, unit-weight equivalence, Tweedie response-unit scaling,
common weight scaling and row reordering. Reference regeneration was byte-identical.

GNU Fortran 14.2 compiled all 255 source units with Fortran 2018,
implicit-interface errors and runtime checking enabled. All 15 targeted
regression programs (including the new test and v0.413.0 positive-response
GEE test) and three examples passed. The existing executable-stack linker
warning remains. FPM, optimized builds, Windows and the complete historical
runtime suite were not tested.

```sh
python tools/verify_gee_nb_tweedie_gfortran.py
```

For the complete targeted set, extract the optional v0.413.0 historical GEE
fixture archive over the project tree and run:

```sh
python tools/verify_gee_nb_tweedie_gfortran.py --regressions
```

The reduced archive includes the new fixture but not the historical fixture
bundle, and retains every file from the v0.413.0 reduced archive.

## Remaining limitations and coverage classification

The NB2 alpha is restricted to [1e-8,1e8], and the Tweedie power must be strictly
between 1 and 2. Both families reject log predictors outside [-30,30] rather
than clipping. All-zero responses and difficult boundary correlation/design
cases may fail to converge. Only independence/exchangeable working correlation
and log links are implemented for the two new families. Additional links,
structured working correlations, general-family SCAD, custom dispersion
and association degrees of freedom, separate exposure arguments, weighted QIC,
weighted score tests and fully fixed constrained GEE remain pending.

The new family estimating equations translate upstream statsmodels. The
existing Fortran precision-weight convention and weighted association update
are supplementary; extending them is not distinct upstream algorithm coverage.
