# v0.376.0 — weighted elastic-net binomial and Poisson GLMs

## Scope and interface

This release translates the numerical functionality of upstream
`statsmodels.genmod.generalized_linear_model.GLM.fit_regularized` for the
canonical binomial-logit and Poisson-log families. The baseline is statsmodels
0.14.6. The existing unregularized interfaces are unchanged. The new public
functions and result type are exported from `statsmodels` and `statsmodels_glm`.

```fortran
use statsmodels, only : glm_regularized_results, glm_binomial_fit_regularized, &
    glm_poisson_fit_regularized
! ...
fit = glm_binomial_fit_regularized(success_failure,x,add_intercept=.true., &
    alpha_vector=[0.0_dp,0.04_dp,0.08_dp],l1_wt=0.8_dp, &
    freq_weights=freq,var_weights=prec,refit=.true.)
fit = glm_poisson_fit_regularized(counts,x,add_intercept=.true., &
    alpha=0.05_dp,l1_wt=0.0_dp,exposure=expo,freq_weights=freq)
```

Binomial accepts Bernoulli, proportion or grouped integer success/failure
responses; Poisson accepts counts and nonnegative variance-weighted rates.
Both support offsets, fractional and zero frequencies and positive variance
weights. Exposure is supported for Poisson. Scalar `alpha` and `alpha_vector`
are mutually exclusive; vector length matches the design including any added
intercept. Default alpha is 0.05 and default L1 weight is 1, matching the
existing power-family Fortran API (upstream GLM defaults to alpha=0). Set a
zero intercept penalty explicitly to exempt the intercept. L1 weights 0 and 1
are ridge and Lasso, respectively. Default start is zero, default maximum
outer iterations 500, inner coordinate sweeps 3000, and KKT tolerance 1e-9.
Optional `start_params`, `max_iter`, `max_cd_iter`, `tol` override these.

## Numerical details and results

Minimize `-ll(beta)/n + sum(alpha_j*(l1_wt*abs(beta_j) +
(1-l1_wt)*beta_j**2/2))`, where n is the physical row count, not summed
frequencies. The shared proximal Newton / coordinate-descent solver uses
analytic score and Fisher information (observed and expected coincide for
canonical links), soft thresholding, likelihood backtracking and a global
KKT residual test. Binomial log likelihood uses stable log1p expressions;
weighted log likelihood includes normalization constants. Fixed scale is one.
Zero-frequency rows contribute no likelihood/score/information but still
count toward n. Integer-frequency replication requires multiplying alpha by
n/n_replicated to preserve the same optimum. The regularized solver can fit
underdetermined ridge problems and penalized all-equal binary or all-zero
count responses where unregularized intercept estimates may not exist.

`glm_regularized_results` extends `glm_results`. `regularization` contains
penalized coefficients, selected one-based indices, penalty, objective, KKT
residual, iteration counts and refit status. `params`, fitted means, response
residuals, weighted deviance, Pearson chi-square, fitted variance and log
likelihood reflect the final fit. `predict` is inherited. Marginal effects,
if evaluated, retain existing unweighted aggregation and offset restrictions.
Without refit, covariance and standard errors are unallocated, df=-1 and
AIC/BIC are NaN. With `refit=.true.`, refit the selected design without penalty,
retaining all coefficients without an L1 penalty even if they equal zero.
Thus ridge refit is an explicit unregularized refit of all columns, unlike
upstream 0.14.6's separate ridge path which ignores refit. Embed inverse
selected information in a full zero-padded covariance matrix; excluded
standard errors are zero, z and p are NaN. Empty selected models are valid
fixed-predictor fits. Effective df is sum(freq_weights)-m, and AIC/BIC count
m selected coefficients. Inference is conditional on selection, not adjusted
for selection bias. Robust covariance is not yet available for these refits.

The existing canonical GLM inverse-link numerical envelope is retained:
absolute linear predictors must be <=27 for binomial and <=30 for Poisson
throughout accepted iterations, including zero-weight rows. Supply a feasible
start for large offsets. Check status before using results; nonfinite input,
invalid penalties, infeasible starts, failed line search, nonconvergence or
singular refit information are not reported as successful fits.

## Verification

`python tools/generate_glm_regularized_reference.py` creates 80 deterministic
reference datasets (five response representations). It independently solves
the convex weighted objective with SciPy split-variable SLSQP and polishes
with upstream score roots, checking KKT conditions. It compares against 56
selected-column upstream GLM refits; nine additional empty selected-model
refits are checked by their fixed means/covariance (including five deliberately
large-penalty cases). Of 60 direct upstream elastic-net fits, 58 agreed;
two differed with upstream objective excesses of 1.5863346e-5 (Bernoulli)
and 0.0048666477 (Poisson rate). The reference retains the independently
verified optimum rather than reproducing upstream's early zero-coordinate
screening. Ridge is checked by the independent objective/score solution.
Zero-frequency rows are dropped from Python's reference Hessian while
retaining the original n in the penalty.

All 252 library sources compiled with GNU Fortran 14.2, `-std=f2018`,
`-Werror=implicit-interface`, `-O0 -fcheck=all,no-array-temps -fbacktrace`.
The new regression passed all 80 datasets, 60 integer-frequency replication
checks, 32 equivalent grouped/proportion and count/rate representation
checks, nine empty refits and additional edge/invalid-input cases. There
were 42,662 numerical comparisons; maximum element-scaled discrepancy
(abs(error)/max(1,abs(reference))) was 7.39733e-8. All 24 previous regression
programs and five examples in `tools/verify_glm_regularized_gfortran.py`
passed. The build and subsequent tests were run using the same clean object
set. The pre-existing executable-stack linker warning remains. FPM,
optimized builds and the complete historical runtime suite were not tested.

## Next upstream gap

Extend binomial GLMs to probit, complementary log-log, log-log, cauchit
and other supported upstream links, including weighted fitting and inference.
Additional Poisson links and weighted negative-binomial GLM functionality
also remain. Observation-weighted marginal-effect aggregation is still a
proposed extension rather than an upstream translation gap.
