# Continuation 0.236.0 — empirical likelihood confidence intervals

November 25, 2026. Adds methods analogous to `DescStatUV.ci_mean`,
`ci_var`, `ci_skew`, `ci_kurt` and `DescStatMV.ci_corr` in
`statsmodels.emplike.descriptive`.

## Public interface

```fortran
use statsmodels, only : empirical_likelihood_ci_result, el_mean_ci, &
    el_variance_ci, el_skew_ci, el_kurt_ci, el_correlation_ci
! x and y are real(real64), rank-one arrays with paired observations for correlation.
type(empirical_likelihood_ci_result) :: ci
ci = el_mean_ci(x)
ci = el_variance_ci(x)
ci = el_skew_ci(x)
ci = el_kurt_ci(x, alpha=0.10_dp)
ci = el_correlation_ci(x, y, alpha=0.05_dp)
if (ci%status /= 0) error stop 'Empirical likelihood CI failed'
print *, ci%estimate, ci%lower, ci%upper
print *, ci%lower_weights, ci%upper_weights
```

`alpha` is the significance level (default 0.05); the intervals are
asymptotically calibrated using chi-square(1), not Student t or bootstrap
calibration. Variance is the population-normalized second central moment.
Kurtosis is excess kurtosis. Correlation is Pearson correlation. The
result includes `critical_value`, `lower_lr`, `upper_lr`, `alpha`,
`lower_iterations`, `upper_iterations` (total iterations across starts),
and the probability masses attaining the endpoints in input order.
Inspect numeric results only after successful status (0). Status 1 means
invalid or degenerate inputs, status 2 means numerical failure. The
existing hypothesis-test functions are unchanged.

## Algorithm

For n independent observations, let the empirical likelihood region be

    W(c) = { w_i > 0, sum(w_i) = 1, -2 sum(log(n*w_i)) <= c },

where c is the chi-square(1) upper alpha quantile. The confidence interval
for a moment functional T is the minimum and maximum of T(w) on W(c).
This is exactly equivalent to inverting the profile empirical likelihood
ratio over the statistic. The region is compact and convex, and the
continuous image is an interval when the relevant variances are positive.

Instead of repeatedly evaluating nuisance profiles with root finding,
we solve the endpoint problem directly. This avoids needing user-supplied
brackets and avoids failures caused by infeasible nuisance starting values.
For a linear statistic or linearized objective g, the optimal weights
are proportional to 1/(t-g_i), where t exceeds max(g) and is chosen to
meet the LR cutoff. A log-distance bisection and log-sum-exp normalization
avoid cancellation and overflow near the boundary. This is the gamma
method for the mean; no multistart or nonlinear search is needed there.

For nonlinear statistics, use analytic gradients on the simplex,
conditional-gradient (Frank–Wolfe) steps with exact linear subproblems,
feasible backtracking, and deterministic starts (uniform weights plus
reciprocal weights based on powers and products of scaled observations).
A first-order conditional-gradient gap checks stationarity. Endpoint
probabilities, their normalization and likelihood feasibility are checked
before accepting a solution. An endpoint need not lie at the LR cutoff:
for example, variance for binary support can attain its maximum at equal
mass on the two values strictly inside the region.

Scaling is applied internally, with mean and variance converted back to
original units. Nonfinite, constant, undersized samples and numerically
perfect correlations are rejected. The variance/correlation routines
require at least 4/8 observations respectively; the shape routines require
at least 4 observations. Discrete or nearly degenerate distributions may
have nonregular asymptotic coverage, even if the numerical interval can
be calculated. Very extreme significance levels or unsupported floating-
point scales may fail. The conditional-gradient method is a multistart
local algorithm for nonlinear endpoints, not a proof of global optimality.
Mean endpoints are global; maximum variance is a concave maximization
on a convex region. The other nonlinear extrema are not generally convex.

## Reproduction

```sh
python tools/generate_emplike_ci_reference.py
python tools/verify_emplike_ci_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_ci
fpm run --example emplike_ci_example
```

The frozen fixture can be used without Python. The generator uses
independent SciPy constrained optimization and KKT refinement in primal
probability coordinates; Python statsmodels comparisons use enclosing
brackets and positive sample rescaling where helpful. See the build
verification report for exact numerical results and limitations.
