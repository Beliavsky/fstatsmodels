# Statsmodels → Fortran continuation v0.90.0

Date: 2026-11-15. Previous: [`CONTINUATION_0.89.0.md`](CONTINUATION_0.89.0.md).

## New statistical family: `statsmodels.stats.rates`

Both FPM variants gain `src/rates.f90`, an independent,
**dependency-free Fortran 2008** implementation of a broad scalar subset
of Python statsmodels 0.14.6's Poisson rate inference methods.

### API

All new names are exported both from `use statsmodels_rates` and
from the public `use statsmodels` umbrella module.

| Fortran routine | Python equivalent | Implemented methods |
|---|---|---|
| `test_poisson(count,exposure,value[,method,alternative,dispersion])` | `test_poisson` | `score`, `wald`, `waldccv`, `sqrt`, `sqrt-a`, `sqrt-v`, `exact-c`, `midp-c` |
| `confint_poisson(count,exposure[,method,alpha])` | `confint_poisson` | `score`, `wald`, `waldccv`, `gamma`/`exact-c` (Garwood), `jeffreys`/`jeff`, `midp-c`, `sqrt`, `sqrt-a`, `sqrt-v`, `sqrt-cent`, `sqrt-centcc` |
| `test_poisson_2indep(count1,exposure1,count2,exposure2[,value,method,compare,alternative])` | `test_poisson_2indep` | Ratios: `score`, `wald`, `score-log`, `wald-log`, `sqrt`, `exact-cond`, `cond-midp`, `etest`/`etest-score`/`etest-wald`. Differences: `score`, `wald`, `waldccv`, `etest`/`etest-score`/`etest-wald` |
| `confint_poisson_2indep(count1,exposure1,count2,exposure2[,method,compare,alpha,method_mover])` | `confint_poisson_2indep` | Ratios: `score`, `waldcc`, `wald-log`, `score-log`, `sqrtcc`, `mover`; differences: `score`, `wald`, `waldccv`, `mover` |
| `etest_poisson_2indep(count1,exposure1,count2,exposure2[,value,method,compare,alternative])` | `etest_poisson_2indep` | Unconditional joint-Poisson enumeration, with score or Wald rejection statistic |
| `tost_poisson_2indep(count1,exposure1,count2,exposure2,low,upp[,method,compare])` | `tost_poisson_2indep` | Two one-sided equivalence tests for rate ratios or differences |

- `compare='ratio'` is the default; set `compare='diff'` to test the rate difference.
- `alternative` is `two-sided` (default), `larger`, or `smaller`.
- The default null value is 1 for ratios and 0 for differences.
- Rates represent **counts divided by total exposure**, not counts divided by the number of individuals; unequal person-time is supported.
- One-sample `dispersion` changes the variance of the `score`, `wald`, and `waldccv` tests, as in Python statsmodels.

### Result handling

`type(poisson_rate_test_result)` contains `%status`, `%message`,
`%statistic`, `%pvalue`, `%rate1`, `%rate2`, and `%null_value`. Equivalence
results additionally contain `%pvalue_lower`, `%pvalue_upper`,
`%statistic_lower`, and `%statistic_upper`.
`type(poisson_rate_interval_result)` contains `%status`, `%message`,
`%lower`, and `%upper`.

Check `%status==0` before using numeric results. The `exact-c`, `midp-c`,
`exact-cond`, and `cond-midp` test statistics are IEEE NaN, as in statsmodels;
only their p-values are meaningful. Invalid exposure, negative counts,
unsupported methods and singular statistics return a nonzero status.

### Numerical methods

Garwood and Jeffreys intervals invert the regularized incomplete gamma
function using a series/continued fraction and monotone bisection. Exact
Poisson p-values use gamma-function tails. Conditional two-sample tests
condition on the combined event count and use the binomial null distribution;
the mid-p version subtracts half the observed probability mass. Score-ratio
interval endpoints have a closed-form quadratic solution. Score-difference and
score-log intervals use bracketed inversion. The unconditional E-test
calculates a two-dimensional joint-Poisson null distribution on a truncated
count grid and returns the probability of statistics at least as extreme as
observed; the truncation tolerance is 1e-13. Normal-tail tests use ERFC.

### Validation

The script `tools/generate_rates_fixtures.py` regenerates **11,230**
deterministic cases with Python statsmodels **0.14.6**. They cover
single- and two-rate tests, confidence intervals, one-sided hypotheses,
conditional exact tests, unconditional E-tests, equivalence TOST,
zero events, varied counts/exposures and multiple significance levels.

From either package root:

```bash
bash tools/verify_rates_gfortran.sh
```

The verifier compiles the new module using `gfortran -std=f2008 -fcheck=all`,
compares reference statistics and p-values, checks errors, and compiles/runs
a small public-API example. The largest normalized absolute discrepancy in
the accepted reference suite is approximately **4.7e-9**. The reference
fixture generator is pinned to statsmodels 0.14.6.

### Important limitations and compatibility differences

- statsmodels 0.14.6 uses an unconstrained Nelder–Mead search to invert some
  confidence intervals. With zero events or low counts, it sometimes returns
  duplicate bounds or endpoints that *do not* satisfy the requested p-value.
  These numerically inconsistent cases are **excluded from the numerical
  equality fixture set**, while the Fortran interval routines use bracketed
  roots and return a nonzero status where no requested root exists.
  In particular, the Fortran mid-p lower bound for zero events is 0 rather
  than statsmodels 0.14.6's occasional duplicate upper bound.
- Two-sample score-ratio interval inversion with a zero denominator count
  currently returns a nonzero status rather than an infinite upper bound.
- Unconditional E-test grids are restricted to constrained mean counts at
  most 3,000, and no user-supplied `y_grid` parameter is implemented.
- Only scalar rates are implemented; NumPy-style vectorization is omitted.
- Tolerance/predictive quantile intervals, negative-binomial rate power,
  and the remaining `statsmodels.stats.rates` power routines are not included.
- Very large event counts, extreme tails, and the completely fresh whole
  package FPM build have not been exhaustively tested.

### Next development

Implement a distinct inference family, such as `statsmodels.stats.oneway`
(Welch and Brown–Forsythe heteroscedastic one-way ANOVA, multiple-group
contrast tests and equivalence), rather than refining existing estimators.
