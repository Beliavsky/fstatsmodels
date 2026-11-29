# Continuation 0.237.0 — empirical likelihood one-way ANOVA

November 25, 2026. Implements functionality analogous to
`statsmodels.emplike.elanova.ANOVA.compute_ANOVA` (statsmodels 0.14.6).

## Public interface

```fortran
use statsmodels, only : empirical_likelihood_anova_result, el_anova
! x is a real(real64) rank-one array; group is an integer rank-one array.
type(empirical_likelihood_anova_result) :: fit
fit = el_anova(x, group)
if (fit%status /= 0) error stop 'Common-mean fit failed'
print *, fit%common_mean, fit%statistic, fit%df, fit%pvalue
print *, fit%group_labels, fit%group_sizes
print *, fit%group_means, fit%group_statistics
print *, fit%weights
! Alternatively, test a prespecified common population mean:
fit = el_anova(x, group, mu=0.5_dp)
```

The data may be in any order and labels need not be consecutive or positive.
At least two groups, each with at least two observations and nonzero
within-group variation, are required. Groups are assumed independent, and
observations within groups independent and identically distributed. No
normality or common-variance assumption is required, but chi-square inference
is asymptotic and may be inaccurate for small or irregular samples.

`group_labels`, `group_sizes`, `group_means` (unweighted sample means), and
`group_statistics` (LR contributions) are in ascending label order. `weights`
are global probability masses in the original input order; each group's
weights sum to its sample fraction. `iterations` counts outer profile
iterations (one for specified mu). `fixed_mean` indicates whether mu was
supplied. `status=0` means success; `1` invalid or degenerate input; `2` no
strictly feasible common mean (infinite statistic, zero p-value, no weights);
`3` numerical failure. Inspect the message on nonzero status. All nonfinite
inputs are rejected. Constant or singleton groups are intentionally rejected
rather than assigning a regular chi-square reference distribution to a
nonregular problem. Extremely narrow support intersections or extreme
within-group scale differences can exceed floating-point resolution.

## Numerical algorithm

For a fixed common mean m, the estimating equations within each group j are

    sum_i p_ji = 1; sum_i p_ji (x_ji-m) = 0.

The global observation probabilities are w_ji = (n_j/n) p_ji. The scalar
conditional EL probabilities are p_ji = 1/[n_j (1+lambda_j (x_ji-m))], with
lambda_j solving the strictly decreasing scalar dual score. The solver
uses bisection in a positive slack from the support pole, with explicit
mass and moment checks. This avoids dense moment matrices, unbounded
multivariate optimizers, and invalid trial likelihoods.

The LR statistic is the sum of the group LRs, equivalently
-2 sum_ji log(n*w_ji). The profile in m is convex: its primal problem has
convex objective -sum log(p) and linear constraints in the joint variables
(p,m). The derivative of the LR profile is -2 sum_j n_j lambda_j. If m is
estimated, bracket its minimum in the common interior of the sample ranges
and between the smallest and largest sample means; solve the derivative
condition using bisection and a relative stationarity check. This selects
the global profile minimum in the regular case to numerical tolerance.
The solver rescales and centers the observations and uses stable integer
merge sorting to group the data. Storage is linear in n+k. Each profile
iteration consists of independent group scalar solves.

If the common interior is empty, or a specified mean is outside it,
there is no finite positive-probability EL solution. The test returns
status 2, not a finite pseudo-likelihood statistic. An empty interior that
is only a single shared endpoint also has no strictly positive solution.

There are k-1 independent mean restrictions when the common mean is fitted,
but k restrictions when it is fixed externally. The default chi-square
degrees of freedom reflect that distinction. Upstream `compute_ANOVA`
uses k-1 in both cases. Use `statsmodels_compat=.true.` to use the upstream
reference distribution in the fixed-mean case (it does not change weights
or statistic). No user-supplied starting mean is needed.

## Reproduction

```sh
python tools/generate_emplike_anova_reference.py
python tools/verify_emplike_anova_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_anova
fpm run --example emplike_anova_example
```

The frozen fixture needs no Python. It uses independent primal convex
optimization with linear equality constraints and KKT refinement for 80
cases and analytic binary-support probabilities for 8 cases. See the build
verification report for numerical results.
