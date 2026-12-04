# v0.415.0 — Extended grid-based autoregressive GEE

## Numerical functionality

`gee_ar1_fit` now accepts Gamma, inverse Gaussian, fixed-alpha negative
binomial and compound-Poisson Tweedie families with log links. All seven
standard GLM families are therefore covered by the existing grid AR(1) solver.
The new optional `alpha` and `var_power` arguments are appended to the existing
interface; their defaults are 1 and 1.5. The constrained GEE dispatcher forwards
both parameters to the reduced AR(1) fit, which retains the correct family
metadata for predictions, QIC and restriction tests.

```fortran
fit = gee_ar1_fit(y,x,groups,family='negative_binomial',alpha=0.5_dp, &
    cov_type='bias_reduced')
fit = gee_ar1_fit(y,x,groups,family='tweedie',var_power=1.5_dp)
```

The AR(1) solver now calls the shared `gee_working` routine instead of
maintaining its own family-specific mean/variance calculation. It also reuses
the log-response starting projection for the four new families. The existing
three families retain their initial coefficients and scoring algorithm.
For new families, changes in the linear predictor are limited to two units
per iteration, in addition to the existing coefficient-step bound.

The response mean is exp(X beta + offset), and the variance function is
mu**2 for Gamma, mu**3 for inverse Gaussian, mu*(1+alpha*mu) for NB2, or
mu**var_power for Tweedie. The working precision is applied by the existing
tridiagonal AR(1) multiplication, including singleton clusters. Gamma,
inverse Gaussian and Tweedie use estimated Pearson dispersion; NB2 uses unit
dispersion. Robust sandwich, naive and Mancl–DeRouen bias-reduced covariance
are available. Unweighted prediction, score tests and QIC reuse the existing
family-aware methods. Nonzero equality restrictions reuse the reduced-space
solver, with covariance reconstructed in the full coefficient coordinates.

## Association and weights

Observation order within each cluster defines the lag distance. Interleaving
clusters does not change the estimate if within-cluster order is preserved.
For unweighted fits the grid association estimate is the ratio of the sum of
cluster mean lag-one Pearson residual products to the sum of cluster mean
squared Pearson residuals. Singleton clusters are omitted from association
moments. The existing bound [-0.98,0.98] is retained for conditioning.

For positive precision weights, the standardized cluster estimating equation
uses D' H R^-1 H z, where D is the variance-standardized mean derivative,
z is the Pearson residual vector, and H is diagonal with square-root weights.
The lag-one moment uses adjacent square-root weight products, and the variance
moment uses the individual weights. This extends the previously documented
precision-weight convention, not the upstream right-weighted AR(1) equation
or its unweighted association update. Common weight scaling leaves the
coefficients, association, reported scale and robust covariance invariant;
naive covariance scales inversely with the weight multiplier.

## Verification

`tools/generate_gee_ar1_extended_reference.py` independently solves the dense
cluster estimating equations and lag-one association equation. The 48 cases
cover four families, six association-generating settings and two weighting
configurations, with offsets, two or three regressors, unequal cluster sizes,
singletons, interleaved clusters and zero/noninteger count-family responses.
Six different NB2 alpha values and six Tweedie variance powers are tested.

The generator verifies 72 direct statsmodels 0.14.6 fits (three covariance
choices in each of 24 unweighted cases), 72 upstream quadrature QIC calls,
24 added-regressor score tests and 24 nonzero constrained-fit comparisons.
Fortran tests passed 210 ordinary/weighted/equivariance fits, 240 QIC
comparisons (including 24 constrained QIC consistency checks), 24 added-
regressor and 24 restriction score tests, and 47,113 numerical comparisons.
Maximum scaled discrepancy abs(actual-reference)/(1+abs(reference)) was
3.2540806847781169e-11. Tests include common precision-weight scaling,
within-cluster reversal, response-unit scaling, unit-weight equivalence,
and invalid input rejection. Fixture regeneration was byte-identical.

GNU Fortran 14.2 compiled all 255 library source units from scratch using
Fortran 2018, implicit-interface errors and runtime checking. All 16 targeted
regression programs and four examples passed, including the historical 60-case
AR(1) reference suite. The existing executable-stack linker warning remains.
FPM, optimized builds, Windows and the complete historical runtime suite were
not tested.

```sh
python tools/verify_gee_ar1_extended_gfortran.py
```

For the complete targeted set, extract the optional v0.413.0 historical GEE
fixture archive over the project tree and run:

```sh
python tools/verify_gee_ar1_extended_gfortran.py --regressions
```

The reduced archive retains all v0.414.0 files and includes the new reference
fixture, but not the optional historical fixture bundle.

## Remaining limitations and classification

The translated algorithm is upstream grid-based AR(1) with the four additional
families. Extending the existing precision-weight convention is a supplementary
capability. Non-grid distance-based AR(1), additional link functions,
family-specific scale overrides, weighted QIC and weighted score tests remain
pending. NB2 alpha must be in [1e-8,1e8]; Tweedie variance powers must be strictly
between 1 and 2. Gamma and inverse Gaussian responses must be positive; NB2
and Tweedie permit zeros but reject all-zero responses. New log predictors must
lie in [-30,30]. The AR(1) solver retains its full-rank requirement, fixed
association bound and iteration-limit behavior. Next priorities are nested,
stationary and unstructured working correlation for the four new families.
