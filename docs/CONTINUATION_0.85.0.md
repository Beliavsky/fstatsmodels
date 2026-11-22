# Statsmodels → Fortran continuation v0.85.0

Date: 2026-11-15. Predecessor: `docs/CONTINUATION_0.84.0.md`.

## New statistical family: `statsmodels.stats.contingency_tables`

This release adds `src/contingency_tables.f90`, an independent
Fortran 2008 module with **no added BLAS/LAPACK or SciFort dependency**.
It implements a useful subset of the corresponding statsmodels 0.14.6
routines, with interfaces exported by both packages' public `statsmodels`
umbrella modules.

### New procedures

| Procedure | Description |
|---|---|
| `table2x2(table,alpha,shift_zeros)` | Odds ratio, log odds ratio and standard error, risk ratio, log risk ratio and standard error, two-sided normal p-values, confidence intervals and Pearson independence chi-square for a 2×2 count table |
| `stratified_table(tables,alpha,shift_zeros)` | Pooled Mantel–Haenszel odds/risk ratios, Robins–Breslow–Greenland pooled log-OR standard error, confidence interval; Cochran–Mantel–Haenszel null OR test, with or without continuity correction; Breslow–Day equal-OR test, with or without Tarone adjustment |
| `mcnemar(table,exact,correction)` | McNemar's matched-pair 2×2 test; exact two-sided binomial or asymptotic chi-square, optionally continuity-corrected |
| `cochrans_q(data)` | Cochran's Q test for k repeated binary measurements on N matched subjects |
| `squaretable_symmetry(table,shift_zeros)` | Bowker test of symmetry for k×k tables |
| `squaretable_homogeneity(table,method,shift_zeros)` | Stuart–Maxwell or Bhapkar test of equality of row/column marginal distributions |

Associated public result types: `table2x2_results`, `stratified_table_results`,
and `contingency_test_results`. All results return `status=0` and `message='OK'`
on successful evaluation; invalid or numerically singular inputs return a nonzero
status and a descriptive message, rather than silently continuing.

### Examples

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : table2x2, table2x2_results
implicit none
type(table2x2_results) :: fit
fit = table2x2(reshape([35.0_real64,25.0_real64,21.0_real64,58.0_real64],[2,2]))
if (fit%status /= 0) error stop 'contingency table failed'
print *,fit%oddsratio,fit%oddsratio_confint,fit%riskratio
```

`table2x2` arguments: `table(2,2)` counts, `alpha` defaults to 0.05,
`shift_zeros=.true.` by default. Like Python `Table2x2` 0.14.6, when
`shift_zeros` is true, **each zero cell individually** is replaced by 0.5.
The row variable determines the risk ratio; transpose the table to reverse
that reference variable. If `shift_zeros=.false.` and a zero cell prevents
finite log-ratio inference, the Fortran routine returns a nonzero status.

`stratified_table` expects `tables(2,2,k)` with `k>=2`; `shift_zeros` defaults
to `.false.`. If `.true.`, any stratum containing at least one zero has
**0.5 added to all four cells**, the different convention used by Python
`StratifiedTable`. Every stratum must have positive row and column margins
and total count above one. Its result includes:

- `oddsratio_pooled`, `logodds_pooled`, `logodds_pooled_se`,
  `oddsratio_pooled_confint`, `riskratio_pooled`;
- `null_odds_statistic`, `null_odds_pvalue`, and their
  `null_odds_corrected_*` equivalents;
- `equal_odds_statistic`, `equal_odds_pvalue` (Breslow–Day), and
  `tarone_statistic`, `tarone_pvalue`;
- `corrected_tables(2,2,k)`, the cell counts used after optional corrections.

The Breslow–Day fitted 2×2 cell expectation is found by a monotone bounded
root solve. Unlike statsmodels 0.14.6, it **also supports pooled OR exactly
one**, where the older Python implementation can divide by zero. (This
boundary is separately regression-tested.) For very small cells or
asymptotic tests with small expected counts, the resulting chi-square
p-values may be poor approximations even when computed correctly.

`mcnemar` expects a paired (matched) 2×2 table with nonnegative counts;
`exact=.true.` by default, using the exact two-sided Binomial(N,1/2)
calculation where N is the sum of discordant pairs. The exact method
requires *integer discordant cells* and is limited to counts representable
in the default Fortran integer kind. `exact=.false.` uses a 1-df chi-square;
`correction` defaults to `.true.` and only applies to that chi-square.
When there are no discordant pairs, this implementation reports an invalid
chi-square case rather than returning a NaN. Python may produce warnings or
undefined results for such degenerate inputs.

`cochrans_q` expects an `(N,k)` matrix of 0/1 observations, with rows
subjects and columns treatments. Both k>=2 and within-subject variation
are required. The current interface is intentionally binary-only; it does
not map arbitrary pairs of distinct numeric labels onto the two categories.
The result's df is k−1.

`squaretable_symmetry` and `squaretable_homogeneity` accept nonnegative
square arrays k×k (k>=2), and replace individual zeros by 0.5 by default.
The latter takes `method='stuart_maxwell'` by default, or `'bhapkar'`.
It solves the reduced marginal covariance system with partial pivoting
and returns a nonzero status if that matrix is singular.

### Numerical implementation

- 2×2 inference: log OR `log(a)+log(d)-log(b)-log(c)` and variance
  `1/a+1/b+1/c+1/d`, and log risk ratio standard error
  `sqrt(1/a−1/(a+b)+1/c−1/(c+d))`.
- Mantel–Haenszel pooled odds ratio:
  `sum(a_s*d_s/n_s) / sum(b_s*c_s/n_s)`, and pooled risk ratio:
  `sum(a_s*(c_s+d_s)/n_s) / sum(c_s*(a_s+b_s)/n_s)`.
- Robins–Breslow–Greenland variance and Breslow–Day/Tarone are implemented
  using the per-stratum expected first cell conditional on margins.
- Chi-square survival probabilities use the regularized upper incomplete gamma;
  exact McNemar uses the regularized incomplete beta. Normal interval
  critical values use a rational approximation with erfc refinement.
- All calculations are double precision (`real64`), use Fortran 2008 only,
  and require no external linear algebra libraries.

## Verification

```bash
bash tools/verify_contingency_tables_gfortran.sh
```

The script compiles the new module and numerical tests from scratch with
`gfortran -std=f2008 -O2 -fcheck=all`, checks the independent Python
statsmodels 0.14.6 fixtures and the public API example, and uses a fresh
temporary build directory. The fixture generator is included as
`tools/generate_contingency_tables_reference.py`.

**407 Python reference cases**:

| Feature | Cases |
|---|---:|
| 2×2 ratios, intervals and chi-square | 55 |
| Stratified pooled ratios, CMH and Breslow–Day/Tarone | 67 |
| Bowker and Stuart–Maxwell/Bhapkar for square tables | 116 |
| Exact/asymptotic McNemar | 111 |
| Cochran's Q | 58 |
| **Total** | **407** |

An additional test verifies the pooled-OR=1 boundary and tests verify
negative/NaN cell counts, fractional exact-binomial inputs, mismatched
shapes, nonbinary responses, and singular covariance systems. The maximum
absolute difference over the numeric fixture fields was approximately
`6.5e-12` in the original GNU Fortran test run.

## Limitations and recommended next family

This is not yet a complete translation of all `Table` methods (e.g.,
ordinal-association scoring, local/cumulative log odds-ratio arrays, or
marginal probabilities). It does not implement Fisher's exact test, which
is a SciPy contingency-table method rather than a method from statsmodels.
The chi-square tests assume large-sample approximations and independent
samples/strata, except for the explicitly matched-pair tests.

**Recommended next new algorithm family:** `statsmodels.nonparametric` test
utilities or `statsmodels.stats.multitest`, including familywise-error and
false-discovery-rate multiple-testing corrections. Implement new algorithms
rather than tuning the existing categorical-test infrastructure.

## References

- statsmodels 0.14.6 API:
  https://www.statsmodels.org/v0.14.6/contingency_tables.html
- Corresponding 0.14.6 implementation:
  https://www.statsmodels.org/v0.14.6/_modules/statsmodels/stats/contingency_tables.html
