# Continuation v0.380.0 — weighted Poisson non-log elastic net

This release translates existing statsmodels 0.14.6 `GLM.fit_regularized`
functionality. `glm_poisson_fit_regularized` adds a trailing optional `link`
argument (`'log'`, `'identity'`, `'sqrt'`), preserving the existing positional
and keyword arguments and the default log-link behavior. All three Poisson
links in the installed baseline now have ordinary and elastic-net fitting.

```fortran
fit = glm_poisson_fit_regularized(y, x, add_intercept=.true., &
    link='identity', alpha_vector=[0.0_dp, .08_dp, .2_dp], &
    l1_wt=.8_dp, freq_weights=freq, refit=.true.)
fit = glm_poisson_fit_regularized(rates, x, link='sqrt', &
    alpha=.05_dp, l1_wt=0.0_dp, var_weights=precision, offset=off)
```

## Likelihood and optimization

The penalized objective is minus the unit-dispersion weighted log likelihood
/ physical row count, plus the coefficient-specific L1/L2 penalty. Weights
enter the likelihood as frequency times variance weights. For a positive
predictor eta, the identity link has mu = eta, score multiplier (y-mu)/mu,
and expected information multiplier 1/mu. The square-root link has
mu = eta**2, score multiplier 2*(y-mu)/eta, and expected information
multiplier 4. Both multipliers are scaled by the combined observation weight.
The common proximal Fisher-scoring solver uses coordinate descent in the
quadratic subproblem and a backtracking line search on the exact penalized
likelihood, with unconstrained interior KKT diagnostics.

The non-log links enforce the same domain as v0.379.0 ordinary GLMs: a
strictly positive predictor on all training rows, including zero-frequency
rows, and a mean between exp(-30) and exp(30). The square-root link uses
only the positive branch. Exposure is allowed only for the log link, while
explicit offsets and variance-weighted rates are supported by all links.
If a supplied start is absent, zero coefficients are used when the offset
alone is feasible; otherwise a constant design column is used to construct
a positive mean, or a response-based weighted projection is attempted.
The projection is not a general feasibility solver. A feasible problem may
need a user-provided start. Boundary optima can return nonzero status because
this is an interior stationarity solver, not a general inequality-constrained
optimizer. No clipping is applied to the positive-link likelihood. Ridge can
handle underdetermined designs given a feasible start and adequate penalty.

Selected-model refits hold excluded coefficients at zero, keep L1-free
coefficients, and use inverse expected Fisher information for model-based
covariance in the selected subspace. Existing fixed-scale diagnostics,
fractional effective degrees of freedom, selected-model information criteria,
zero covariance for excluded parameters, and NaN inference for excluded
parameters are retained. Robust covariance for regularized refits remains
unimplemented. Prediction uses the same inherited positive-domain checks.
Post-selection standard errors are conditional on the selected design; they
are not selection-adjusted inference.

## Reference checks

`tools/generate_glm_poisson_links_regularized_reference.py` constructs 48
deterministic datasets (two links, counts/rates, twelve configurations).
An independent split-variable constrained SLSQP solution is polished with
upstream score roots and tested for interior KKT stationarity. All 36 direct
upstream Lasso/elastic-net comparisons agree in coefficients; of twelve
ridge comparisons, two agree within the same coefficient tolerance and ten
have small optimizer-tolerance differences. All twelve agree in objective
value (maximum absolute objective excess 3.7871351e-10). No direct upstream
fit in the reference data left the positive branch. The reference includes
28 nonempty selected-model upstream IRLS refits, plus eight empty-model
refits with strictly positive offsets.

`test/test_glm_poisson_links_regularized.f90` verifies all 48 datasets,
35,609 numerical comparisons, 36 integer-frequency replication checks,
24 rate/count equivalence checks and 36 selected-model refits (eight empty).
The maximum scaled discrepancy is 1.7160750875877540e-8, measured as
absolute error divided by max(1, abs(reference)). The rate/count comparison
scales the design and offset by exposure (identity) or its square root
(square-root link), and adjusts variance weights accordingly; likelihood
constants need not agree across the two representations. Replication
rescales the penalty by original row count / expanded row count. Additional
checks cover automatic projection, invalid links/exposure/starts, boundary
optima, underdetermined ridge, analytic intercept-only fits and explicit
versus default log-link compatibility.

## Build verification

A clean GNU Fortran 14.2 build compiled all 252 library source units with
-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps
-fbacktrace. The new test, 28 previous regression programs and nine examples
passed. Run `python tools/verify_glm_poisson_links_regularized_gfortran.py`
to reproduce the verification (the fixture is included). FPM, optimized
builds, Windows and the complete historical runtime suite were not tested.
The pre-existing executable-stack linker warning and missing historical QIF
fixture remain.

## Next upstream gap

Implement weighted binomial identity, log and log-complement links, with
strict probability-domain constraints and ordinary and robust covariance.
Then extend regularization to these links and address remaining fixed-alpha
negative-binomial GLM gaps. Weighted marginal-effect aggregation remains a
proposed extension, not missing upstream functionality.
