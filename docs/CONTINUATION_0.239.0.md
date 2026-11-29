# v0.239.0 — Empirical likelihood regression through the origin

Implements `statsmodels.emplike.originregress.ELOriginRegress` and
`OriginResults` (checked against statsmodels 0.14.6) in `src/emplike.f90`.
Independent Fortran implementation, reusing the existing probability dual
solver, reorthogonalized QR, and Nelder–Mead optimizer. No new dependency.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: empirical_likelihood_origin_result, empirical_likelihood_ci_result, &
    el_origin_fit, el_origin_test, el_origin_ci

type(empirical_likelihood_origin_result) :: fit, test
type(empirical_likelihood_ci_result) :: ci
fit = el_origin_fit(y, x)
if (fit%status /= 0) error stop 'Origin fit failed'
test = el_origin_test(y, x, [0.5_dp], param_nums=[2])
if (test%status /= 0) error stop 'Origin test failed'
ci = el_origin_ci(y, x, 2, alpha=0.05_dp)
if (ci%status /= 0) error stop 'Origin confidence interval failed'
```

`y` is a length-n response; `x` is an n-by-k design **without an
intercept**. The full coefficient vector has k+1 entries, with intercept
`params(1)=0`. Indices are one-based in that vector (first slope is 2).
The augmented design must have full column rank and n > k+1. Nonfinite
inputs, constant or duplicate regressors that make the design singular,
and invalid coefficient restrictions are rejected. No observation weights,
missing-data handling, or ordinary covariance matrix are provided.

- `el_origin_fit(y,x[,stochastic_exog])` estimates the origin-constrained
  model. `statistic=absolute_lr` tests the intercept restriction against
  the unconstrained, intercept-containing model, with df=1. `baseline_lr`
  is zero; `baseline_params` is unallocated for a fit.
- `el_origin_test(y,x,beta_null[,param_nums,stochastic_exog,statsmodels_compat])`
  adds slope restrictions to the zero intercept. Supply distinct one-based
  slope indices in `param_nums`, or omit it and supply all k slope values.
  The test statistic is the restricted LR minus the origin baseline LR;
  `absolute_lr` and `baseline_lr` expose both. `baseline_params` is the
  estimated origin coefficient vector under the baseline moment conditions.
- `el_origin_ci(y,x,param_num[,beta_low,beta_high,alpha,stochastic_exog,`
  `statsmodels_compat])` returns the likelihood-ratio interval containing
  the baseline estimate, with cutoff chi-square(1, 1-alpha). Each missing
  bracket is searched automatically. Explicit bounds must strictly
  straddle the estimate and permit a resolved LR at or above the cutoff
  (possibly by searching inward from a failed profile). A failed profile
  is never silently accepted as proof that the LR exceeds the cutoff.
  Returns `empirical_likelihood_ci_result`, including lower/upper weights,
  cutoff, actual endpoint LRs, and iteration counts.

`stochastic_exog` defaults to true. When false, add the sample first and
second raw moments of each supplied regressor to the estimating equations.
The default fixed-regressor inference uses a fixed-regressor baseline as
well. For closer upstream compatibility set `statsmodels_compat=.true.` in
`el_origin_test`/`el_origin_ci`: use the stochastic-regressor origin baseline
and all k slope degrees of freedom for tests regardless of the number
restricted. Confidence intervals always use chi-square with one degree of
freedom, as upstream does. A compatibility-mode fixed-regressor confidence
interval can fail if the upstream baseline estimate is outside the fixed-
regressor acceptance region. Compatibility does not reproduce numerical
errors or optimizer-dependent local minima in upstream code.

All results use original input row order; weights are probabilities that
sum to one. The fitted response is `matmul(x,fit%params(2:))`.
`loglike=sum(log(weights))`, not the log likelihood ratio. `evaluations`
counts objective evaluations for the returned profile, excluding baseline
work for a slope test. Fit/test status 0 = success, 1 = invalid/degenerate
input, 2 = unresolved profile. CI status 0 = success, 1 = invalid input or
brackets, 2 = unresolved profile/interval. Check status before accessing
allocatable fields.

## Algorithm

Write Z = [1, X]. For each trial b = [0, beta], solve

    maximize sum_i log(w_i)
    subject to w_i > 0, sum_i w_i = 1,
               Z' diag(w) (y - Z b) = 0.

If fixed-regressor inference is selected, also require the weighted first
and second raw moments of each slope regressor to equal their ordinary
sample moments. It is essential to retain the intercept estimating
condition even though its coefficient is fixed at zero. Simply performing
empirical likelihood with X alone is a different estimation problem.

Scale response and design columns, compute QR initializations, then profile
unrestricted slopes using deterministic multistart Nelder–Mead. At each trial,
reorthogonalize the uncentered moment columns to remove redundant constraints
(including binary-regressor first/second moments). The existing weighted EL
dual solver calculates the maximum likelihood probabilities in the reduced
basis; verify normalization, positivity and all original scaled moments.
Exact-fit residuals at roundoff scale are zeroed rather than amplified.

Initial profiles use the restricted OLS, unrestricted OLS and either the
midpoint or the origin baseline. A wider one-dimensional grid search is
used when just one slope is profiled; it refines local minima on a grid
spanning +/-2.5 scaled coefficient units around the restricted start. This
is particularly useful for separated feasible regions in fixed-regressor
profiles. It is not a proof of global optimality, particularly for higher-
dimensional, poorly conditioned or strongly nonlinear profiles. Confidence
intervals are based on resolved crossings on either side of the fitted
coefficient, not an exhaustive search for disconnected confidence sets.

## Reference tests

`tools/generate_emplike_origin_reference.py` generates independent primal
references using SciPy SLSQP with probabilities and free coefficients as
joint variables, analytic derivatives, feasibility and first-order
stationarity checks. It uses independent primal likelihood evaluations
and Brent root finding for interval endpoints. It also checks selected
results against statsmodels 0.14.6. The Fortran suite covers 18 generated
samples with 1–3 slopes, both regressor assumptions, coefficient-specific
and joint restrictions, upstream-compatible inference, and 90%/95%
intervals. The 94 fixture cases are 36 fits, 46 tests and 12 intervals;
18 stochastic fits, 34 upstream-convention tests and 6 stochastic intervals
also match statsmodels at the generator tolerances. Other results are
validated by the independent optimizer. The binary regressor case checks
redundant moments; a fixed-regressor profile requires the wider search to
recover a lower local minimum. The Fortran tests additionally check scale
and row-order invariance, explicit brackets, exact fits, and invalid inputs.

Run `fpm test --target test_emplike_origin` and
`fpm run --example emplike_origin_example`, or use the gfortran verifier
(see `docs/BUILD_VERIFICATION_0.239.0.md`).

## Suggested next development

Implement Poisson quantile confidence intervals and tolerance intervals
(`statsmodels.stats.rates.confint_quantile_poisson` and
`tolerance_int_poisson`), using existing Poisson rate confidence intervals
and discrete quantile inversion.
