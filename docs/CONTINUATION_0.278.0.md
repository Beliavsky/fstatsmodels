# Continuation 0.278.0 — grouped regression and coefficient equality

Date: 2026-11-26. Base: complete v0.277.0 archive.

## Public interface

The new module `statsmodels_oneway_ls` is re-exported by `statsmodels`.

```fortran
use statsmodels, only : oneway_ls_fit, oneway_ls_results

type(oneway_ls_results) :: fit, robust
fit = oneway_ls_fit(y, x, groups, add_intercept=.true.)
robust = oneway_ls_fit(y, x, groups, add_intercept=.true., &
                       het=.true., cov_type='HC3')
```

`oneway_ls` is an alias for `oneway_ls_fit`. `groups(:)` contains default-kind
integer labels, including negative, noncontiguous or extreme labels. Groups
are ordered by increasing label; the smallest label is the reference group.
Observations can be in arbitrary order and need not have equal group sizes.
`x(n,k)` must include any desired constant unless `add_intercept=.true.`
(default false). When requested, an intercept is prepended unless a nonzero
constant column already exists. A zero-column X is allowed with intercept
insertion (ordinary one-way ANOVA). The design must have full numerical column
rank within every group, with more observations than regressors in every
group; at least two groups are required. Nonfinite data are rejected.

`het=.false.` (default) gives OLS with common residual variance for the joint
model. `het=.true.` estimates each group's variance separately from its OLS
residual sum of squares divided by group residual degrees of freedom, then
uses observation precision weights `1/s_g^2` in both the pooled and joint
regressions. Variances must be positive and the resulting weighted designs
must be full rank. `legacy_weights=.true.` (only with `het=.true.`) reproduces
upstream `OneWayLS` 0.14.6, which supplies the group *standard deviation* as a
weight to WLS. This weights noisier groups more heavily and is not conventional
feasible GLS. It is included for compatibility, not recommended for inference.

`cov_type` can be `nonrobust` (default), `HC0`, `HC1`, `HC2`, or `HC3`.
The chosen covariance convention applies to separate, pooled and joint
regressions, via existing SVD-based OLS/WLS. HC1 uses the residual degrees of
freedom of the regression in question, not the group-specific df in the joint
model. HC2/HC3 reject unit leverage where the correction is undefined.
The implementation creates a dense joint design of size n by (k*ngroups)
and all pairwise contrasts; it is intended for a moderate number of groups.

## Results and tests

The returned `oneway_ls_results` includes:

- `status` (0 successful fits, 1 invalid inputs/options, 2 numerical or
  rank failure), `message`, `nobs`, `nvars`, `ngroups`, `cov_type`, `het`,
  `legacy_weights`, `inserted_intercept`.
- `group_labels(ngroups)`, `group_nobs(ngroups)`, `group_scale(ngroups)`
  (unweighted group OLS residual variances), `group_params(k,ngroups)`,
  `weights(n)` in original observation order.
- `by_group(ngroups)`, `pooled`, `joint`: full `regression_results` objects.
  Group fits use original row order within each group. Pooled parameters
  have length k; joint parameters have length k*ngroups with the coding
  `[beta_1, beta_2-beta_1, ..., beta_g-beta_1]`. Joint fitted values and
  residuals are in original observation order. Custom contrasts can be
  tested with the existing `joint%f_test` and `joint%wald_test` methods.
- `overall_f`, `overall_wald`: F and chi-square Wald tests of the null that
  all groups share a common coefficient vector. Numerator df = k*(g-1).
- `pairs(:)`: `oneway_ls_pair_result` with `group1`, `group2`, `f_test`,
  `wald_test` for every unordered pair in ascending label order. Each tests
  equality of the entire coefficient vector (numerator df=k) using the
  **full** joint model covariance and residual df; no pair-specific refit.
  P-values are unadjusted for multiple comparisons.
- `chow`: nested-model RSS F test, common denominator df = n-g*k.
  Mathematically F = ((SSR_pooled - SSR_joint)/[k*(g-1)]) /
  (SSR_joint/[n-g*k]). The RSS reduction is computed as the squared norm of
  the difference between fitted vectors using the same weights, avoiding
  subtractive cancellation for nearly identical fitted values.
- `lr_test`: concentrated Gaussian log-likelihood-ratio statistic
  `n*log(SSR_pooled/SSR_joint)`, chi-square df=k*(g-1). In WLS this is a
  **working** likelihood ratio holding the estimated weights fixed, not a
  likelihood ratio obtained by reoptimizing unknown variances under both
  hypotheses. With HC covariance selected, this is still the Gaussian
  likelihood ratio, not a heteroskedasticity-robust LR test.
- `variance_test`: Bartlett-style test of homogeneity of the group residual
  variances under independent Gaussian errors. With d_i=n_i-k,
  d=sum(d_i), sbar^2=sum(d_i*s_i^2)/d, statistic is
  `(d*log(sbar^2)-sum(d_i*log(s_i^2))) /
  (1+(sum(1/d_i)-1/d)/(3*(g-1)))`. Chi-square approximation with g-1 df.
  Unlike applying Bartlett's test directly to response values, it accounts
  for each group's estimated regression. Sensitive to nonnormality.

`chow_exact_reference` and `overall_f_exact_reference` indicate whether
an unweighted classical common-variance F reference is being used; they do
not assert that the data satisfy its assumptions. Exact F inference requires
independent Gaussian homoskedastic errors, a fixed full-rank design and groups
specified independently of the outcomes. The two-group case is the ordinary
Chow structural-break test. Tests for a break chosen after searching the data
require different reference distributions. HC Wald tests use asymptotic
chi-square or approximate F references. F and LR results from estimated WLS
weights are approximate working tests; small group samples can give poorly
estimated weights, and HC covariance does not account for their uncertainty.
HC inference assumes independent observations, not within-group correlated
errors. In all modes check each `hypothesis_results%status` before using its
statistic or p-value: singular contrast covariance, zero SSR and other
undefined cases may leave individual tests unsuccessful even when the fits
succeed. No pseudoinverse-based reduction in hypothesis rank is silently used.

## Reference tests

- `tools/generate_oneway_ls_reference.py`: sixteen reproducible datasets,
  240 fits (three weighting conventions x five covariance choices), 32
  comparisons with upstream `OneWayLS` (common and legacy weights) including
  coefficients, RSS, F contrasts and LR tests. Uses NumPy least squares,
  statsmodels 0.14.6 OLS/WLS and SciPy probability references.
- `test/fixtures/oneway_ls_reference.dat`: reproducible numerical references.
- `test/test_oneway_ls.f90`: checks fitted coefficients, covariance, bse,
  p-values, group weights and variances, fitted values, scale and log likelihood,
  overall/pairwise F and Wald tests, Chow, LR and variance tests. Also tests
  reversed row order, ANOVA equivalence, intercept insertion, extreme labels,
  invalid input, rank deficiency and zero-variance cases.
- `example/oneway_ls_example.f90`: comparison of common-variance Chow tests
  with HC3 feasible-WLS Wald tests for three groups.
- `tools/verify_oneway_ls_gfortran.py --all --regressions --jobs 4`:
  full source compilation and selected runtime regression checks.

For FPM:

```sh
fpm test --target test_oneway_ls
fpm run --example oneway_ls_example
```

Verification: GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface`
with `-fcheck=all -O0`. All 240 reference fits passed, maximum scaled error
6.1420e-12 (abs(actual-reference)/(1+abs(reference))). All 199 library
source units and 581 test/example source units compiled. Five earlier runtime
suites (regression, ANOVA, GLS, feasible GLS, Theil GLS) passed. This is not
a complete runtime regression run. FPM was unavailable; GNU ld emitted
existing executable-stack warnings.

## Recommended next development

Implement `statsmodels.sandbox.regression.kernridgeregress_class.GaussProcess`
as kernel ridge regression, distinct from the existing Gaussian process MLE
and kernel smoothing regression. Include built-in positive-semidefinite
kernels, user-defined kernels, prediction, efficient exact leave-one-out
cross-validation and joint selection of kernel scale and ridge penalty.
