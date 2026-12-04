# Continuation v0.378.0 — noncanonical binomial GLM elastic net

This release translates existing statsmodels 0.14.6 functionality, rather than
an independent statistical extension. Both `glm_binomial_fit_regularized`
overloads accept a trailing optional `link=` argument, with `logit` (default),
`probit`, `cloglog`, `loglog`, `cauchit` (alias `cauchy`). The canonical
binomial and Poisson regularization paths and existing positional arguments
remain unchanged.

```fortran
fit = glm_binomial_fit_regularized(success_failure, x, &
    add_intercept=.true., link='cloglog', &
    alpha_vector=[0.0_dp, 0.04_dp, 0.08_dp], l1_wt=0.8_dp, &
    freq_weights=freq, var_weights=prec, refit=.true.)
```

## Numerical implementation

The objective is minus the weighted binomial log likelihood divided by physical
row count, plus the sum of coefficient-specific elastic-net penalties. Bernoulli
and proportion vectors and two-column grouped successes/failures are supported,
including offsets, fractional and zero frequency weights, variance weights,
optional starts and scalar or vector penalties. If mu is the inverse-linked
mean, d is its first derivative and V=mu*(1-mu), each score contribution is

    x_i * freq_i * var_weight_i * n_trials_i * (y_i-mu_i)*d_i/V_i

The quadratic model uses positive semidefinite expected information, with row
weights freq*var_weight*n_trials*d**2/V. The existing proximal coordinate solver
uses objective backtracking and allows previously zero coefficients to re-enter.
The exact score and elastic-net subgradient determine convergence. In particular,
this is a stationary-point method for the cauchit link, whose likelihood can
be nonconcave; it does not certify a global optimum. The initial means and all
accepted trial means must be within [1e-12,1-1e-12], including zero-frequency
rows, consistent with the unregularized new-link fitter. Invalid starts and
failed line searches are reported via status, not silently clipped. Very extreme
or separated refits may fail. The default start is zero coefficients.

The existing result type reports the penalized coefficients, selected indices,
penalty, objective and KKT norm. With `refit=.true.`, excluded coefficients are
held at zero and the exact unpenalized score is solved for selected coefficients.
As in v0.376.0, zero coefficients with no L1 penalty are retained in the
selected model (including ridge). The refit uses inverse expected information
in the selected block, with zero covariance rows and columns for excluded
coefficients and undefined z/p statistics there. The empty selected model is
supported. Residual degrees of freedom use effective frequency sum minus
selected dimension. Fitted means, residuals, likelihood, deviance, Pearson
statistic, fitted variances and predictions use the chosen inverse link.
Refit inference is conditional on selection, not corrected for selection bias.
Robust refit covariance remains unimplemented. Marginal-effects support retains
existing restrictions, including unimplemented cloglog/loglog/cauchit margins.

## Verification

`tools/generate_glm_binomial_links_regularized_reference.py` generates 96
weighted reference datasets with statsmodels 0.14.6 and independent split-variable
SLSQP with exact upstream scores and root polishing. Four links, three response
representations, Lasso/ridge/elastic net, scalar/vector penalties, four weight
modes, supplied/default starts and refit/no-refit cases are covered. Direct
upstream comparison drops zero-frequency rows with alpha_upstream =
alpha * n_physical / n_active, preserving the unnormalized penalty. All 72
Lasso/elastic-net fits agree at rtol=3e-6, atol=3e-7. Of 24 ridge fits, four
meet those coefficient tolerances; the rest have small BFGS stopping errors,
with objective excess no greater than 3.161e-10. All 59 nonempty selected refits
were compared with upstream IRLS and score-root/expected-information references;
13 empty refits were checked directly. Corrected the inverted zero-frequency
penalty adjustment in the older canonical reference generator as well; rerunning
it produced a byte-identical reference fixture and the same previous 58/60 direct
elastic-net agreement count. No canonical fitting code needed changing for this
reference-generator correction.

`test/test_glm_binomial_links_regularized.f90` passed all 96 datasets, 72
integer-frequency replication checks, 32 grouped/proportion equivalence checks,
underdetermined ridge cases for every new link, alias/error checks and
intercept-only analytic mean checks. 70,724 numerical comparisons passed, with
maximum scaled discrepancy 1.9114353211335811e-8 (absolute error divided by
max(1,abs(reference))). All 252 library source units compiled with GNU Fortran
14.2, -std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps
-fbacktrace. All 26 previous regression programs and seven examples in
`tools/verify_glm_binomial_links_regularized_gfortran.py` passed using the same
compiled objects. FPM, optimized builds and the complete historical runtime
suite were not tested. The existing executable-stack linker warning remains.

## Next upstream gap

Implement remaining Poisson GLM links, identity and square root, with valid
positive-mean fitting and inference. Further gaps include binomial
log/log-complement/identity links, noncanonical margins, and weighted
fixed-alpha negative-binomial GLMs. Weighted marginal-effect aggregation remains
a proposed extension rather than a missing upstream algorithm.
