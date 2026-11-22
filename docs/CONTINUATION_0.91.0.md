# Statsmodels → Fortran continuation v0.91.0

Date: 2026-11-15. Previous: [`CONTINUATION_0.90.0.md`](CONTINUATION_0.90.0.md).

## New statistical family: `statsmodels.stats.oneway`

Both FPM package variants add `src/oneway.f90`, implementing
classical one-way ANOVA, Welch's unequal-variance ANOVA, Brown–Forsythe
heteroscedastic ANOVA, robust trimmed-mean ANOVA, scale comparisons, and
Wellek-style equivalence tests. The implementation follows the formulas in
**Python statsmodels 0.14.6** and uses Fortran 2008. It reuses the existing
`statsmodels_power` incomplete-beta and noncentral F numerical calculations;
no new library dependencies are required.

### Public API

Every name below is available through `use statsmodels_oneway` or `use statsmodels`.

| Fortran function | Python statsmodels equivalent | Purpose |
|---|---|---|
| `anova_generic(means,variances,nobs[,use_var,welch_correction])` | `anova_generic` | Summary-statistics ANOVA |
| `anova_oneway(data,groups[,use_var,welch_correction,trim_frac])` | `anova_oneway` | Long-format observations and integer group labels |
| `anova_oneway_matrix(data,nobs[,use_var,welch_correction,trim_frac])` | `anova_oneway` | Column-oriented groups with potentially different lengths |
| `effectsize_oneway(means,variances,nobs[,use_var,ddof_between])` | `effectsize_oneway` | Cohen's f-squared analog adjusted for heteroscedasticity |
| `equivalence_oneway(data,groups,equiv_margin[,use_var,welch_correction,trim_frac,alpha,margin_type])` | `equivalence_oneway` | Equivalence test on raw grouped data |
| `equivalence_oneway_generic(f_stat,n_groups,nobs,equiv_margin,df_num,df_denom[,alpha,margin_type])` | `equivalence_oneway_generic` | Equivalence test from ANOVA statistics |
| `power_equivalence_oneway(f2_alt,equiv_margin,nobs_total,n_groups[,alpha,margin_type,df_num,df_denom])` | `power_equivalence_oneway` | Noncentral F equivalence power |
| `test_scale_oneway(data,groups[,method,center,transform,trim_frac_mean,trim_frac_anova])` | `test_scale_oneway` | Levene-type transformed-data ANOVA |
| `equivalence_scale_oneway(data,groups,equiv_margin[,method,center,transform,trim_frac_mean,trim_frac_anova,alpha])` | `equivalence_scale_oneway` | Equivalence of group spread |

`use_var` / `method` supports `unequal` (Welch; default), `equal` (pooled
variance), and `bf` (Brown–Forsythe with Mehrotra p-value). The BF result
also reports the original 1974 BF p-value as `%pvalue2`, and the alternate
numerator degrees of freedom in `%df_num2`.

Raw-data input for `anova_oneway` uses `data(:)` for observations and
`groups(:)` for integer labels, with groups identified in ascending order.
`anova_oneway_matrix` accepts `data(max_n,k)` and `nobs(k)`, ignoring unused
trailing rows in each column. Both interfaces support unequal sample sizes.

Robust means use `trim_frac` on each side and the Winsorized variance with
the reduced sample-size correction, following statsmodels. Scale tests center
on group `median` (default), `mean` or `trimmed` mean; the transform may be
`abs` (default), `square`, or `identity`. The default centering trim fraction
for `test_scale_oneway` is 0.1, as in statsmodels, and 0 for
`equivalence_scale_oneway`. For equivalence, `margin_type` may be `f2`
(squared Cohen f) or `wellek` (Wellek psi). The returned `%reject` flag
is true when equivalence is established at the chosen alpha level.

### Numerical methods and results

`type(oneway_anova_results)` contains `%status`, `%message`, `%statistic`,
`%pvalue`, `%pvalue2`, `%df_num`, `%df_denom`, `%df_num2`, `%nobs_total`,
`%n_groups`, `%means`, `%variances`, and `%nobs`. `type(oneway_equivalence_results)`
contains `%status`, `%message`, `%statistic`, `%pvalue`, `%effectsize`,
`%critical_f`, `%critical_effectsize`, `%power_zero`, `%df_num`, `%df_denom`,
and `%reject`. Always check `%status == 0` before using numerical values.

The additions to `statsmodels_power` expose
`f_distribution_sf`, `noncentral_f_cdf`, and `noncentral_f_ppf`; these are
shared internal numerical helpers used by the one-way implementation. The
noncentral F CDF uses a Poisson-weighted series of incomplete-beta functions
and a monotone bisection quantile solver.

### Verification

Python `tools/generate_oneway_fixtures.py` regenerates **1,110** deterministic
reference cases from statsmodels 0.14.6:

- 360 summary-statistics/effect-size cases;
- 420 raw and trimmed ANOVA/scale-test cases;
- 130 equivalence tests from summary statistics;
- 105 noncentral F equivalence-power cases;
- 95 equivalence tests on raw means or transformed scale.

Run independently from either package root:

```bash
bash tools/verify_oneway_gfortran.sh
```

The standalone script compiles the new module and its numerical dependency
under `gfortran -std=f2008 -fcheck=all` with interface warnings enabled,
compares the reference values, checks rejected invalid inputs and the
column-major matrix API, and builds/runs `example/oneway_example.f90` with a
minimal public-API surrogate module. Both variants pass the 1,110 cases,
with maximum scaled discrepancy approximately **7.14e-14**.

### Limitations

- The raw data interface accepts **integer group labels** instead of arbitrary
  Python strings/categories. Fortran clients can map group names to integers.
- The summary-statistic API requires positive, finite within-group variances,
  at least two groups and more than one observation in each group. Singular
  zero-variance data are returned as failures instead of propagating NaNs.
- The numeric Wellek equivalence margin describes ANOVA distances, not
  all possible pairwise-mean equivalence hypotheses; users must choose a
  scientifically meaningful margin and justify it.
- No bootstrap, permutation ANOVA, pairwise multiple-comparison procedure,
  contrast-specific equivalence or high-dimensional multivariate test yet.
- The complete `fpm test` suite and clean whole-library build have not been
  verified in this environment. The standalone scripts do not substitute
  for an end-to-end FPM build.

### Suggested next new algorithm family

Implement `statsmodels.stats.weightstats` including two-sample and one-sample
weighted t-tests, confidence intervals, equivalence TOST, and compare-means
functions, or advance to the broader `statsmodels.stats.robust_compare`
family for independent trimmed-mean and robust hypothesis tests.
