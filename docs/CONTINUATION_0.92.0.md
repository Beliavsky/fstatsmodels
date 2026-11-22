# Statsmodels → Fortran continuation v0.92.0

Date: 2026-11-15. Previous: [`CONTINUATION_0.91.0.md`](CONTINUATION_0.91.0.md).

## New statistical family: `statsmodels.stats.weightstats`

Both FPM variants add `src/weightstats.f90`, an independent Fortran
2008 implementation of frequency-/case-weighted descriptive statistics,
weighted mean comparisons, and equivalence tests. Reference behavior is Python
**statsmodels 0.14.6** (`DescrStatsW`, `CompareMeans`, `ttost_paired`).
The new module depends only on the existing `statsmodels_power` module for
normal quantiles and F survival probabilities; `normal_ppf` is now publicly
exported there. No new numerical libraries, copied Python code, or external
Fortran dependencies are added.

### Public Fortran API

All routines are accessible through either `use statsmodels_weightstats` or
`use statsmodels` in each package variant.

| Fortran procedure | Python counterpart | Purpose |
|---|---|---|
| `descrstatsw(data[,weights,ddof])` | `DescrStatsW` | Weighted mean, sum of weights, sum of squared deviations, variance, standard deviation, standard error of mean |
| `descrstatsw_matrix(data[,weights,ddof])` | 2D `DescrStatsW` | One set of weights for observations in rows; column means, covariance, correlation |
| `weighted_quantile(data,weights,probs)` | `DescrStatsW.quantile` | SAS-style weighted quantiles, including midpoint at exact cumulative-weight boundary |
| `weighted_mean_test(data[,weights,value,alternative,use_t])` | `ttest_mean`, `ztest_mean` | Weighted one-sample t/z test, with one- or two-sided alternatives |
| `weighted_mean_interval(data[,weights,alpha,alternative,use_t])` | `tconfint_mean`, `zconfint_mean` | One-sample confidence interval, optionally one-sided |
| `weighted_mean_tost(data,low,upp[,weights,use_t])` | `ttost_mean`, `ztost_mean` | One-sample equivalence TOST |
| `weighted_compare(data1,data2[,weights1,weights2,alternative,usevar,value,use_t])` | `CompareMeans.ttest_ind`, `ztest_ind` | Pooled or unequal-variance two-sample t/z test |
| `weighted_compare_interval(data1,data2[,weights1,weights2,alpha,alternative,usevar,use_t])` | `CompareMeans.tconfint_diff`, `zconfint_diff` | Confidence interval on difference of means |
| `weighted_compare_tost(data1,data2,low,upp[,weights1,weights2,usevar,use_t])` | `CompareMeans.ttost_ind`, `ztost_ind` | Equivalence TOST for independent means |
| `weighted_paired_tost(data1,data2,low,upp[,weights])` | `ttost_paired` | Paired t TOST on observation-wise differences |

`use_t` is true by default for inference (Student t); when false, z inference
is used. `alternative` accepts `two-sided`, `larger` and `smaller`, including
statsmodels' short aliases. `usevar` accepts `pooled` (default) and `unequal`
(Welch–Satterthwaite). `alpha` defaults to 0.05; `value`, a null mean or
mean difference, defaults to zero. Equivalence bounds must satisfy `low < upp`.

**Result types:** `weighted_stats_result` has `%status`, `%message`, `%nobs`,
`%mean`, `%variance`, `%std`, `%std_mean`, and `%sumsquares`.
`weighted_cov_result` has `%nobs`, and allocatable arrays `%means`,
`%variances`, `%covariance` and `%correlation`.
`weighted_quantile_result` holds `%quantiles(:)`.
`weighted_test_result` has `%statistic`, `%pvalue`, `%df`, `%difference`,
`%stderr`; `%df=0` is a marker for z tests.
`weighted_interval_result` has `%lower`, `%upper`, with infinite endpoints
for one-sided intervals.
`weighted_tost_result` has `%pvalue` (the maximum of the two one-sided
p-values), both component test statistics and p-values, and `%df`.
**Always check `%status == 0`** before using numerical outputs.

### Computation and statistical assumptions

For observations \(x_i\) and nonnegative weights \(w_i\), let
\(N=\sum_i w_i\) and \(\mu=\sum_i w_i x_i/N\). Weighted sample variance
uses \(\sum_i w_i(x_i-\mu)^2/(N-\mathrm{ddof})\). The standard error
used in tests is \(\sqrt{\sum_i w_i(x_i-\mu)^2/[N(N-1)]}\), independent
of the optional descriptive `ddof`, consistent with statsmodels.
Independent mean tests use pooled-variance or heteroscedastic standard errors;
the latter have Welch–Satterthwaite degrees of freedom.

Weights **represent observation frequencies/case counts**: the sum of weights
is the effective sample size. This is **not** a design-based complex-survey
variance estimator, cluster-robust method, or inverse-propensity estimator.
The Fortran routines accept positive fractional weights for compatibility with
Python statsmodels, but their inferential interpretation requires care.
Observation weights must be finite and nonnegative; total weight must exceed
one for moments and inference. Input values must be finite. A zero-variance
test or a constant covariance column returns a failure status instead of
propagating undefined statistics.

The two-sample tests assume independent samples. The paired TOST applies a
one-sample t test to aligned differences and requires the same number of
observations in each vector. The equivalence interval is on the *difference
of means*, not a relative ratio or standardized effect.

### Independent numerical verification

The deterministic generator `tools/generate_weightstats_fixtures.py` uses
Python statsmodels 0.14.6 and NumPy to write five fixtures:

| Reference category | Cases |
|---|---:|
| Descriptive moments and weighted quantiles | 200 |
| One-sample t/z hypothesis tests, intervals, and TOST | 330 |
| Two-sample pooled/Welch t/z tests, intervals, and TOST | 410 |
| Paired weighted t equivalence tests | 100 |
| Multivariate means, covariance, and correlation | 110 |
| **Total** | **1,150** |

Includes integer and noninteger case weights, zero-weight observations,
repeated observations and tied quantiles, degrees-of-freedom corrections,
unequal group sizes, pooled and unequal variance, alternative hypotheses, and
multiple significance levels. The Fortran regression program also tests
mismatched lengths, negative/all-zero weights, constant observations,
invalid alternatives, alpha outside `(0,1)`, and invalid equivalence margins.

Run from either package root:

```bash
bash tools/verify_weightstats_gfortran.sh
```

This compiles the new module and existing `statsmodels_power` under
`gfortran -std=f2008 -O2 -fcheck=all` with interface warnings, executes the
1,150 independent reference cases and the example through an isolated umbrella
module. In the original package, maximum normalized numerical difference was
approximately **9.72e-14**. The portable variant passed the same suite.

To regenerate fixtures (NumPy, pandas and statsmodels 0.14.6 needed):

```bash
python tools/generate_weightstats_fixtures.py
```

Example: `example/weightstats_example.f90`.

### Scope and limitations

- The optional `weights` argument represents frequency weights, not survey
  sampling weights with a complex design effect. Zero weights can be used;
  weighted quantiles follow statsmodels' tie/cumulative-weight convention.
- Weighted quantile sorting currently uses stable insertion sorting, so this
  initial version favors small and moderate samples over very large ones.
- One-dimensional and 2D descriptive inputs are separate Fortran procedures;
  there is no polymorphic Python-style `DescrStatsW` class or `CompareMeans`
  object. The numerical functionality is exposed through explicit functions.
- Paired equivalence currently uses t inference; the simple named interfaces
  do not expose Python's arbitrary data transformation callback.
- `statsmodels.stats.weightstats` also offers standalone raw-sample `ztest`,
  `zconfint`, `ztost` and `DescrStatsW.asrepeats` conveniences that are not
  individually replicated here. Their weighted inference functionality is
  available through the corresponding `weighted_*` routines, aside from the
  raw standalone functions' independent `ddof` parameterization.
- The complete `fpm test` suite and a fresh whole-library compile remain
  unverified if only the targeted GNU Fortran scripts are run.

### Suggested next new algorithm family

Implement `statsmodels.stats.diagnostic` tests not yet covered, especially
structural stability and specification checks (`breaks_cusumolsresid`,
`breaks_hansen`, `linear_reset`), or advance to `statsmodels.stats.robust_compare`
for Yuen trimmed-mean independent-sample inference and robust scale tests.
Prioritize new algorithms and subpackages over further infrastructure work.
