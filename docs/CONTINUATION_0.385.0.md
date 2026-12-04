# v0.385.0 — weighted fixed-alpha NB2 GLM elastic net

This release adds upstream `GLM.fit_regularized` functionality for the
fixed-dispersion NegativeBinomial family (statsmodels 0.14.6). It is not a
supplementary statistical extension. The ordinary and discrete negative-binomial
fitters keep their existing interfaces. The numerical optimization is shared
with the preceding GLM elastic-net implementations.

## API

```fortran
use statsmodels, only: glm_nb_regularized_results, glm_negative_binomial_fit_regularized
! alpha is dispersion, NOT the shrinkage penalty.
fit = glm_negative_binomial_fit_regularized(y,x,alpha=0.6_dp, &
    add_intercept=.true.,alpha_vector=[0.0_dp,0.04_dp,0.08_dp], &
    l1_wt=0.8_dp,freq_weights=freq,var_weights=prec,refit=.true.)
fit = glm_negative_binomial_fit_regularized(y,x,alpha=0.6_dp, &
    penalty_alpha=0.05_dp,l1_wt=0.0_dp,link='power',link_power=-1.0_dp)
```

The `alpha` default is 1, and the scalar shrinkage default (`penalty_alpha`)
is 0.05. Supply either `penalty_alpha` or `alpha_vector`, not both; the vector
must include any inserted intercept. `l1_wt` defaults to one (Lasso), with
zero giving ridge and intermediate values elastic net. The function accepts
real nonnegative frequency weights, positive variance weights, nonnegative
responses, offsets, log-link exposure, feasible starting coefficients and
iteration controls. An unpenalized intercept is specified explicitly with
zero penalty. The log link remains the default. `identity`, `cloglog`,
`negative_binomial` (aliases `canonical`, `nbinom`) and nonzero `power` with
`link_power` obey the same domains and numerical bounds as v0.384.0. The
canonical link uses the same alpha as the variance function. Automatic starts
prefer the feasible origin, otherwise a constant target or weighted projection;
this is not a general feasibility solver. Difficult designs can require a
supplied feasible start.

## Objective and inference

The fitted objective is

    -sum_i(freq_i * var_i * log NB(y_i; mu_i, alpha))/n
      + sum_j a_j * (l1_wt*abs(beta_j) + (1-l1_wt)*beta_j**2/2)

where `n` is the physical row count (not the sum of frequency weights), as in
upstream. The same stable NB2 likelihood used by ordinary fitting is reused.
The exact score uses `(y-mu)*dmu/deta / V(mu)` and Fisher information uses
`(dmu/deta)**2 / V(mu)`, where `V(mu)=mu*(1+alpha*mu)`. Domain-checked proximal
Fisher steps use backtracking on the actual penalized likelihood. Nonconvex
links certify local stationarity only; boundary optima are not handled by a
constrained KKT solver. Numerical tolerances and link bounds apply.

`glm_nb_regularized_results` extends `glm_negative_binomial_results`. The
`regularization` member reports penalized coefficients, selected coefficient
indices, penalties, likelihood/objective, KKT residual and refit status.
The top-level fields contain final coefficients, predictions, fitted NB2
variance (before analytic weighting, as in the ordinary NB2 fitter), zero
probabilities, weighted diagnostics and residuals. With `refit=.true.`, all
nonzero coefficients and coefficients with no L1 penalty are refitted, the remaining
coefficients are fixed to zero, and expected-information covariance is
embedded in the full design. Excluded coefficients have zero standard errors
and NaN Wald statistics and p-values. The effective residual df is
`sum(freq_weights)-number_selected`. Without a successful refit, covariance
and standard errors are not allocated, and AIC/BIC are undefined (NaN).
Log-link marginal effects require a successful covariance-producing refit;
the inherited method now guards against an unallocated covariance.
Non-log marginal effects and robust refit covariance are not implemented.

## Reference verification

`tools/generate_glm_nb_regularized_reference.py` generates 72 datasets using
statsmodels 0.14.6 and independent split-variable constrained SLSQP with
score-root polishing. It covers the five link classes with power exponents
0.5, -1, -2, 1.6 and 0.3, scalar and vector penalties, all three penalty types,
real/fractional/zero frequencies, variance weights, integer and noninteger
responses, offsets, log-link exposure, supplied and automatic starts.
All 54 direct upstream Lasso/elastic-net coefficients agree. The 18 ridge
fits agree in objective value (maximum discrepancy 1.8138886e-9), but do not
all meet the same coefficient tolerance due to optimizer stopping tolerances.
The reference generator also compares 45 nonempty selected-model refits to
upstream IRLS, using expected information for covariance.

The Fortran test passed all 72 datasets, including 54 integer-frequency
replications (rescaling penalty by n/nrep), eight exposure/log-offset
equivalences, 54 selected-model refits (nine empty models), underdetermined
ridge, nine analytic intercept-only checks and invalid-input cases. The test
made 57,774 comparisons with a maximum scaled error of 1.1678469281906079e-7
(abs(error)/max(1,abs(reference))).

A clean GNU Fortran 14.2 build compiled all 252 library source units with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps -fbacktrace`.
The new suite and all 33 previous regression programs passed, along with all
15 examples in the verification script. FPM, optimized builds, Windows and the
complete historical runtime suite were not tested. The existing executable-stack
linker warning and missing historical QIF fixture remain.

Reproduce with `python tools/verify_glm_nb_regularized_gfortran.py`.

## Next upstream gap

Complete noncanonical binomial and negative-binomial GLM marginal effects,
including discrete changes and delta-method covariance for unweighted models.
Weighted marginal effects remain a proposed extension, not missing upstream
functionality.
