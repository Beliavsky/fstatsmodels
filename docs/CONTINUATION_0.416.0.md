# v0.416.0 — Nested GEE for additional log-link families

## Numerical functionality

`gee_nested_fit` now accepts Gamma, inverse Gaussian, fixed-alpha negative
binomial (NB2), and compound-Poisson Tweedie log-link families. All seven
standard GLM families are covered by the existing nested GEE solver.
Optional `alpha` and `var_power` arguments are appended to the existing
interface (defaults 1 and 1.5, respectively). The constrained GEE dispatcher
forwards them to the reduced nested fit. Existing argument positions and
behavior for the original three families are unchanged.

```fortran
fit = gee_nested_fit(y,x,groups,dep_data,family='negative_binomial', &
    alpha=0.5_dp,cov_type='bias_reduced')
fit = gee_nested_fit(y,x,groups,dep_data,family='tweedie',var_power=1.5_dp)
```

The mean is exp(X beta + offset) and the variance function is mu**2 for
Gamma, mu**3 for inverse Gaussian, mu*(1+alpha*mu) for NB2, and mu**var_power
for Tweedie. The solver reuses shared working moments and weighted
log-response starting projection, with predictor increments limited to two
units per iteration for the new families. The independent starting fit is
followed by alternating mean and nested association updates. The nested
working precision uses the pre-existing bottom-up rank-one updates, without
materializing dense within-cluster correlation matrices.

Gamma, inverse Gaussian and Tweedie use estimated Pearson dispersion; NB2
uses unit dispersion. In all four families the Pearson scale is used to
normalize the nested variance components into correlation fractions, including
NB2 (whose model dispersion and association normalization differ). Robust,
naive and Mancl–DeRouen bias-reduced covariances, prediction, unweighted score
tests, QIC and constrained fits are supported. The result retains raw and
nonnegative feasible variance components, component correlations, residual
variance, 64-bit pair counts and the projection flag. Nested labels are
local to their parent, and pair depth uses common prefixes rather than
counting matching labels regardless of parent. Levels with no identifiable
pairs and the existing positive residual-variance floor remain supported.

## Weighting and classification

The existing supplementary precision-weight convention is retained. With
normalized positive weights w, standardized mean derivatives D and Pearson
residuals z, the cluster estimating equation is D' H R^-1 H z, where H is
diagonal with entries sqrt(w). Pair-product association means use square-root
pair weights, and Pearson dispersion uses normalized observation weights.
Common weight scaling preserves coefficients, association, scale and robust
covariance, with inverse scaling of naive covariance. Upstream statsmodels
0.14.6 does not implement weighted nested association. The weight convention
and existing projection/local-label safeguards are not additional distinct
upstream algorithms.

## Verification

`tools/generate_gee_nested_extended_reference.py` independently solves the
dense cluster equations with explicitly enumerated nested pair products. It
generates 52 reference datasets: 48 ordinary/weighted cases across four
families, six settings and two weight configurations, plus four additional
weighted stress cases that activate the residual-variance floor. Cases
include uneven nested cluster sizes, singleton groups, two/three design
columns, offsets, shuffled rows, locally reused labels, eight no-pair-level
cases, six NB2 alpha values and six Tweedie powers. In comparable unweighted
cases the generator verifies 48 direct statsmodels 0.14.6 fits (all three
covariance types) and 16 direct added-regressor score and constrained-fit
comparisons. It also generates 72 upstream numerical QIC quadrature
references, separate from analytical QIC references because quadrature
error need not be negligible. Fixture regeneration was byte-identical.

The Fortran test passed 226 ordinary/weighted/equivariance fits, 240 QIC
comparisons (including 24 constrained QIC checks), 24 added-regressor and
24 restriction tests, and 119,219 numerical comparisons. The maximum scaled
discrepancy abs(actual-reference)/(1+abs(reference)) was
6.9033239185105366e-12. Tests cover raw and feasible components, model and
Pearson scale, pair counts, projection, selected covariance and inference,
unit weights, common weight scaling, response-unit scaling, row reversal
and invalid family inputs.

GNU Fortran 14.2 compiled all 255 library source units from scratch, using
Fortran 2018, implicit-interface errors and runtime checking. The 17 targeted
regression programs and five examples passed, including the historical
49-case nested suite and its 64-bit large-pair-count check. The four new
projection cases were added and rerun against the same compiled library
(the only subsequent library source edit was removal of trailing whitespace).
The existing executable-stack linker warning remains. FPM, optimized builds,
Windows and the complete historical runtime suite were not tested.

```sh
python tools/verify_gee_nested_extended_gfortran.py
```

For the wider targeted regression suite, first extract the optional v0.413.0
historical GEE fixture archive over the project and run:

```sh
python tools/verify_gee_nested_extended_gfortran.py --regressions
```

All files from the v0.415.0 reduced archive are retained. The new reference
fixture is included, but the historical fixture bundle remains separate.

## Remaining limitations

Only the previously translated links are supported. Gamma and inverse
Gaussian responses must be positive; NB2 and Tweedie allow zeros but reject
all-zero responses. NB2 alpha must be in [1e-8,1e8]; Tweedie variance power
must be strictly between 1 and 2. The new log predictors must lie in
[-30,30]. Existing nested solver input, rank, association floor and convergence
restrictions remain. Weighted QIC and score tests, weighted constrained GEE,
custom dispersion, non-grid AR(1), and general-family SCAD GEE remain pending.
Next: extend stationary and unstructured working correlations to the four
additional families, then address the remaining link functions.
