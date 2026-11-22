# Statsmodels → Fortran continuation v0.89.0

Date: 2026-11-15. Previous: [`CONTINUATION_0.88.0.md`](CONTINUATION_0.88.0.md).

## New family: `statsmodels.stats.proportion`

This release introduces the **standalone, dependency-free Fortran 2008** module
`src/proportion.f90` in both FPM variants. It implements classical
one- and two-sample inference for binomial proportions, including interval
estimation, exact and normal tests, two-sample score methods, and tests of
statistical equivalence. The implementations are independent Fortran code, not
translations of SciPy source and do not require BLAS/LAPACK.

### Public API

The module exports these procedures both directly and through `use statsmodels`:

| Fortran procedure | Python statsmodels equivalent | Supported subset |
|---|---|---|
| `proportion_confint(count,nobs[,alpha,method])` | `stats.proportion.proportion_confint` | `normal`, `wilson`, `agresti_coull`, `beta` (Clopper–Pearson), `jeffreys` |
| `binom_test(count,nobs[,prop,alternative])` | `binom_test` | Exact two-sided binomial and lower/upper one-sided tests |
| `proportion_ztest(count,nobs,value[,alternative,prop_var])` | `proportions_ztest` (one sample) | Scalar one-sample normal test |
| `proportions_ztest(count(:),nobs(:)[,value,alternative,prop_var])` | `proportions_ztest` | One or two independent samples; `nobs` can have length 1 or number of samples |
| `binom_tost(count,nobs,low,upp)` | `binom_tost` | Exact one-proportion two one-sided equivalence tests |
| `proportion_ztost(count,nobs,low,upp[,prop_var])` | `proportions_ztost` | One-proportion normal TOST, `sample`/`null`/`limits` variance conventions |
| `proportions_ztost(count(:),nobs(:),low,upp[,prop_var])` | `proportions_ztost` | One- and two-proportion TOST |
| `test_proportions_2indep(count1,nobs1,count2,nobs2[,value,method,compare,alternative,correction])` | `test_proportions_2indep` | Differences (`wald`, `agresti-caffo`, `score`), risk ratios (`log`, `log-adjusted`, `score`), odds ratios (`logit`, `logit-adjusted`, `score`) |
| `confint_proportions_2indep(count1,nobs1,count2,nobs2[,method,compare,alpha,correction])` | `confint_proportions_2indep` | Differences (`wald`, `agresti-caffo`, `newcomb`, `score`), risk ratios (`log`, `log-adjusted`, `score`), odds ratios (`logit`, `logit-adjusted`, `score`) |
| `tost_proportions_2indep(count1,nobs1,count2,nobs2,low,upp[,method,compare,correction])` | `tost_proportions_2indep` | Two independent proportions, differences/ratios/odds ratios |
| `proportion_effectsize(prop1,prop2)` | `proportion_effectsize` | Cohen's arcsine-difference effect size |

### Results and validation

Interval routines return `type(proportion_interval_result)` with `%lower`,
`%upper`, `%status`, and `%message`. Tests return
`type(proportion_test_result)` with `%statistic`, `%pvalue`, `%variance`,
`%status`, and `%message`. TOST results additionally include
`%pvalue_lower`, `%pvalue_upper`, `%statistic_lower`, and `%statistic_upper`.
A nonzero `%status` indicates invalid or noncomputable results; callers **must
check the status before using numeric fields**. The effect-size function uses
an IEEE NaN return for invalid input instead of the result type.

The module validates counts in `[0,nobs]`, positive denominators, nominal
coverage in `(0,1)`, and known methods/alternatives. Singular standard errors
and undefined unadjusted log risk/odds ratios yield a nonzero status; use
adjusted methods in sparse tables. `score` confidence intervals may fail when
one proportion is at a boundary or numerical root bracketing is not possible.

The two-sample score calculations follow statsmodels **0.14.6**'s particular
Miettinen–Nurminen formulas, including its nonzero difference cubic branch and
finite-sample variance correction `N/(N-1)` (unless `correction=.false.`).
For a risk difference, the Newcombe interval combines two Wilson intervals.
`beta` uses a regularized incomplete-beta continued fraction and bisection;
exact binomial tests use binomial tail probabilities. The implementation's
binomial exact-test convention sums all outcomes no more likely than the
observed outcome, following SciPy's binomial-test definition.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : proportion_confint, proportion_interval_result
implicit none
type(proportion_interval_result) :: ci
ci = proportion_confint(34, 100, alpha=0.05_real64, method='wilson')
if (ci%status/=0) error stop 'Proportion confidence interval failed'
print *,ci%lower,ci%upper
```

See `example/proportion_example.f90` for exact one-proportion tests, score tests,
independent-proportion differences and Newcombe intervals, and TOST.

### Verification

From **either package root**:

```bash
bash tools/verify_proportion_gfortran.sh
```

The script uses fresh GNU Fortran 2008 builds with `-fcheck=all` and strict
implicit-interface checks. `tools/generate_proportion_fixtures.py` regenerates
**1,768 deterministic Python statsmodels 0.14.6 reference cases** into
`test/fixtures/proportion_reference.txt`. The reference set includes 260
single-proportion CIs, 198 exact binomial tests, 270 z-tests, 210 normal
TOST cases, 55 exact-binomial TOST cases, 275 two-sample confidence intervals,
315 two-sample hypothesis tests, 140 two-sample TOST cases, and 45 effect-size
cases. Both package variants pass all cases with a maximum normalized absolute
numerical difference of approximately **9.81e-9**. The suite also checks
invalid inputs and exercises the public API via a small standalone facade.

These standalone checks do **not** establish a clean full-project FPM build.
The complete `fpm test` suite and all unchanged legacy modules are not
recompiled by this script.

### Current limitations

- No inversion-of-exact-binomial-test (`method='binom_test'`) confidence
  interval, multinomial-proportion simultaneous intervals, or advanced
  pairwise/multigroup chi-square procedures.
- Not all experimental statsmodels two-proportion methods are implemented;
  in particular, `logit-smoothed` and large-sample small-sample power routines
  are left to later releases. Score CIs near boundary counts can fail cleanly.
- `prop_var` for the normal TOST interface uses the documented string choices
  `sample`, `null`, or `limits`, rather than Python's additional scalar option.
- Small-sample coverage properties depend on the selected method; a normal
  approximation is not a substitute for exact inference for sparse counts.

**Suggested next algorithm family:** `statsmodels.stats.rates` — one- and
 two-sample Poisson rate tests, confidence intervals for rate ratios and rate
 differences, and equivalence tests for event rates with differing exposures.

### References

- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.proportion.proportion_confint.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.proportion.proportions_ztest.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.proportion.test_proportions_2indep.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.proportion.confint_proportions_2indep.html
