# v0.312.0 — Simultaneous maximum-t inference for arbitrary contrasts

Independent Fortran implementation of the mathematical ideas of
`statsmodels.sandbox.stats.multicomp.multicontrast_pvalues` (0.14.6).
Available directly from `statsmodels_multicontrast` or from `statsmodels`.
The upstream routine erroneously uses the full vector of observed
thresholds instead of the scalar threshold in its per-contrast loop,
returns identical adjusted probabilities, and ignores the alternative
argument. This implementation uses a conventional single-step maximum-t
familywise test. The global probability is the adjusted probability at
the largest oriented statistic, not the probability of exceeding an
arbitrary rectangle defined by all observed statistics.

## Public interface

```fortran
use statsmodels, only : simultaneous_contrasts, multicontrast_pvalues, &
    multicontrast_results, max_t_success, max_t_budget, max_t_invalid
```

`out = multicontrast_pvalues(tstat,tcorr,df,dist,alternative,alpha,maxpts,seed,abseps)`
accepts the observed standardized statistics and their correlation matrix.
It returns a `multicontrast_results` object, rather than the Python tuple.
Optional arguments:

* `df`: positive residual degrees of freedom; omit for multivariate normal
  inference, or pass positive infinity. A finite df gives the common-scale
  multivariate Student-t reference distribution. At df >= 1e12 the normal
  limiting distribution is used and `%df` reports positive infinity.
* `dist`: `'normal'`, `'norm'` or `'z'` selects the normal reference even if
  df is supplied. `'t'` requires df. The default is inferred from df.
* `alternative`: `'two-sided'` (default), `'greater'` or `'less'`.
* `alpha`: familywise significance level, default 0.05, strictly between 0 and 1.
* `maxpts`: total integration samples across eight shifted Halton replicates,
  rounded down to a multiple of eight. Default 32768; valid range 64 to
  1048576, subject to a cache limit of 20 million entries. Exact cases
  do not use integration samples. The integration budget is fixed, not an
  adaptive stopping rule. `%evaluations` is the number of cached latent
  draws, not the number of repeated conditional probability evaluations.
* `seed`: local deterministic random shift seed; does not use or alter
  the caller's intrinsic RNG state.
* `abseps`: target absolute probability error, default 5e-4. Used for
  reporting convergence; it does not change the requested integration budget.

The matrix must be symmetric, finite, positive semidefinite, with unit
diagonal. Up to 256 contrasts are supported. A rank-revealing pivoted
Cholesky factorization retains nonzero latent Gaussian directions, using a
roundoff-scale tolerance of 64*epsilon*number_of_contrasts. Redundant
contrasts, duplicate contrasts and perfectly negatively correlated
contrasts are permitted. All marginal variances must be positive. No
artificial jitter is added to singular correlations. Nearly singular
matrices may be approximated by their numerical rank.

For two-sided inference the reference statistic is `max(abs(T))`; for
'greater' it is `max(T)`, and for 'less' it is `max(-T)`. Here `T` has
zero location and the supplied correlation matrix and, for t inference,
a common independent chi-square scale. Adjusted p-values are tail
probabilities of this maximum at each oriented observed statistic. The
unadjusted values are ordinary univariate normal or t p-values. The
critical value is the 1-alpha quantile of the same maximum distribution.
This controls the familywise error under the joint reference model; no
step-down or false-discovery-rate correction is performed.

For rank-one correlations and independent normal statistics, the
maximum's tail and critical value are analytic reductions. Zero
correlation does NOT imply independence in a finite-df multivariate t.
General cases use randomized quasi-Monte Carlo integration, conditioning
on all but one rotated latent Gaussian coordinate and the t scale. The
conditional event that all statistics lie below the threshold gives an
interval in the remaining coordinate, even for singular matrices.
Its complement is evaluated as a sum of normal tail probabilities,
not by subtracting a multivariate CDF from one. The same cached draws
are used for every threshold and the critical-value search. Probability
estimates are constrained to the marginal/union bounds; the magnitude
of any projection is included in the reported numerical error.

## Regression interface

`out = simultaneous_contrasts(params,cov,contrasts,null,df,dist,alternative,alpha,maxpts,seed,abseps)`
accepts the regression coefficient vector, its estimated covariance
matrix, and a matrix with one linear restriction per row. `null` is an
optional vector of null values (zero by default). All input values must
be finite. The covariance must represent a valid covariance matrix;
validation includes symmetry, nonnegative diagonal and the positive
semidefiniteness of the induced contrast covariance, not a separate
full-rank factorization of the original parameter covariance. A common
covariance scale and individual restriction row scales are used to
reduce overflow/underflow. Extremely disparate measurement scales can
still underflow when forming the scaled covariance. Degenerate
zero-variance restrictions are rejected rather than assigned an infinite
statistic. The remaining arguments are the same as for
`multicontrast_pvalues`.

For a restriction matrix R the estimator is R*params, its covariance is
R*cov*R^T, and the statistics are (R*params-null)/standard errors. The
intervals are for the restriction estimates themselves, not the
estimates minus their null values. Two-sided intervals are estimate
+/- critical*standard error. Greater alternatives give lower bounds
and less alternatives upper bounds; the other bound is infinite.
Use the regression's existing covariance and residual df (classical t
inference) or omit df for asymptotic normal inference with robust
covariance. See `example/multicontrast_example.f90` for all-pairs
comparisons of three means, which have rank two.

## Results and limitations

* `%status`: `max_t_success` (0), `max_t_budget` (1), or
  `max_t_invalid` (2). Check before using results. Budget status still
  returns estimates; invalid status does not guarantee allocated arrays.
* `%message`, `%rank`, `%df`, `%alpha`, `%alternative`, `%evaluations`,
  `%exact`, `%converged`: model and integration diagnostics.
* `%statistic`, `%pvalues_raw`, `%pvalues`, `%pvalue_global`, `%reject`:
  standardized statistics, marginal and adjusted p-values, global p-value
  and familywise rejection indicators.
* `%critical`: simultaneous critical value.
* `%errors`, `%global_error`, `%critical_error`: three times the
  between-replicate standard error of the probability estimates, or
  the larger bound-projection difference. `%critical_error` is a
  **probability-scale** error at the estimated critical value, not an
  error in the quantile itself. The error estimates are heuristic, not
  rigorous confidence bounds, particularly for very small tail
  probabilities or many contrasts. For numerical cases the convergence
  flag requires at least 128 draws per replicate and all estimated
  probability errors within the requested tolerance.
* `%estimate`, `%stderr`, `%conf_low`, `%conf_high` are allocated by
  the regression interface only.

For near-boundary decisions, repeat with larger `maxpts` and different
seeds. Marginal/union bounds do not ensure relative tail accuracy. The
method approximates the common-reference law rather than providing
exact finite-sample inference for arbitrary robust covariance or
separate estimated degrees of freedom per contrast. The cache grows
with contrasts times integration samples. Critical values for general
cases use bisection; repeated calls are not always faster than dedicated
Tukey procedures for classical group comparisons.

## Verification

`tools/generate_multicontrast_reference.py` constructs independent
analytical and numerical integration references, using SciPy's normal
and t tails, polar integration for rank-two correlations, common-factor
normal quadrature, and chi-square/common-factor integration for
full-rank multivariate t. The generator also checks the rank-two
all-pairs cases against SciPy's studentized-range distribution.
`test/test_multicontrast.f90` verifies p-values, critical values, ranks,
confidence intervals, numerical diagnostics, reproducible seeds,
rescaling, invalid covariance, and extreme independent-normal tails.

The final reference suite passed 75 cases (27 analytic and 48 numerical),
12 studentized-range comparisons, and 1635 scalar numerical and decision
checks, with a maximum exact probability discrepancy of 3.33e-16,
maximum numerical probability discrepancy of 4.56e-4 and maximum
numerical critical-value discrepancy of 3.04e-3. Of these 75 cases,
66 met the default estimated error tolerance; nine returned budget
status but passed the independent reference comparisons. GNU Fortran
14.2 with runtime checks compiled or reused all 233 library units and
649 test/example files. Four earlier runtime regression suites passed:
contrast_tools, multivariate_probability, tukey_hsd, and mv_elliptical.
Two older omitted fixtures were temporarily restored for these checks
and excluded from the reduced-size archive. FPM was unavailable.
The linker emitted pre-existing executable-stack warnings.

Regenerate and test with:

    python tools/generate_multicontrast_reference.py
    python tools/verify_multicontrast_gfortran.py --all --jobs 4

Use `--regressions` after restoring older omitted fixtures.

## Next development

Translate `RunsProb` and `TotalRunsProb` from
`statsmodels.sandbox.stats.runs`, adding exact total-run distributions
conditional on binary group counts, Bernoulli success-run counts and
longest-run probabilities, stable recurrence calculations, and exact
runs-test p-values. The current `runstest_1samp` and `runstest_2samp`
interfaces already implement normal-approximation testing; the new work
would add the missing exact distribution algorithms rather than duplicate
those tests.
