# Statsmodels-to-Fortran continuation — v0.122.0

Release date: 2026-11-17. Base: v0.121.0 complete dual-package archive. Both original and portable FPM packages and the previous algorithms are preserved.

## New family: simultaneous multiple comparisons

`src/multicomp.f90` independently implements Tukey's honestly significant difference (HSD), Tukey–Kramer unequal-sample-size adjustment, and Games–Howell unequal-variance comparisons. Group data and summary-statistic interfaces are exported via `use statsmodels`:

- `pairwise_tukeyhsd(y,groups,alpha=0.05_dp)` — integer or character group labels, sorted into ascending integer or lexicographic order; returns a derived type with all pairs in `(i,j)` order, `i < j`. No intercept or design matrix is needed.
- `pairwise_tukeyhsd(y,groups,alpha=0.05_dp,use_var='unequal')` — Games–Howell; `use_var='equal'` selects Tukey HSD (the default), following the statsmodels 0.15 API.
- `tukeyhsd(means,counts,mse,alpha)` — Tukey–Kramer comparisons from group summaries (with pooled within-group MSE).
- `games_howell(means,counts,variances,alpha)` — Games–Howell comparisons from group means, sample sizes and unbiased sample variances.
- `studentized_range_cdf(q,k,df)`, `studentized_range_sf(q,k,df)`, `studentized_range_ppf(p,k,df)` — independently evaluated studentized-range distribution and quantiles.

The `tukey_hsd_results` derived type includes `%status`, `%message`, `%method`, `%nobs`, `%ngroups`, `%alpha`, `%mse`, `%df_error`, `%q_crit`, `%group_labels` or `%group_names`, `%group_counts`, `%group_means`, `%group_variances`, and pairwise arrays `%group1`, `%group2`, `%meandiffs`, `%std_pairs`, `%q_statistics`, `%df_pairs`, `%q_critical`, `%pvalues`, `%conf_low`, `%conf_high`, `%reject`. Indices are one-based. `meandiffs` are **mean(group2) minus mean(group1)**, matching statsmodels' displayed ordering.

### Statistical conventions

For Tukey HSD, `mse` equals within-group residual sum of squares divided by `N-g`. The Tukey–Kramer pair standard error is `sqrt(mse/2 * (1/ni + 1/nj))`; the adjusted p-value is the studentized-range survival function evaluated at `abs(mean_j-mean_i)/se` with `g` groups and `N-g` error degrees of freedom. The simultaneous confidence interval is `mean_j-mean_i ± q_(1-alpha,g,N-g)*se`.

For Games–Howell, each pair uses `v_i=s_i**2/n_i`, `v_j=s_j**2/n_j`, `se=sqrt((v_i+v_j)/2)`, and Welch–Satterthwaite `df=(v_i+v_j)**2 / (v_i**2/(n_i-1) + v_j**2/(n_j-1))`, with the studentized-range critical value and p-value computed at that pair-specific `df`. Groups must have at least two observations. Inputs are checked for nonfinite responses, missing/mismatched counts, invalid significance levels, and degenerate variance. Invalid or degenerate inputs return nonzero status; no statistical quantity is fabricated.

The portable studentized-range distribution uses nested Gauss–Legendre quadrature over the normal sample-range distribution and the chi-scaled error standard deviation. A transformed chi-scale variable removes near-zero endpoint non-smoothness, improving numerical agreement at low/fractional degrees of freedom. All computation is pure Fortran and requires no BLAS/LAPACK, special-purpose distribution library, or interpolation tables. The computation is more expensive than compiled special-function implementations, especially the repeated pair-specific quantiles in Games–Howell.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only: real64
use statsmodels, only: pairwise_tukeyhsd, tukey_hsd_results
real(real64) :: y(12)
integer :: groups(12)
type(tukey_hsd_results) :: fit, gh
! Fill y and groups with values.
fit = pairwise_tukeyhsd(y,groups,alpha=0.05_real64)
gh  = pairwise_tukeyhsd(y,groups,alpha=0.05_real64,use_var='unequal')
if (fit%status == 0) print *, fit%pvalues, fit%reject
if (gh%status == 0) print *, gh%conf_low, gh%conf_high
```

## Reference verification

- **Tukey HSD:** `tools/make_tukey_hsd_reference.py` generates 120 deterministic datasets with 2–8 groups, balanced and unequal group counts, integer labels, several significance levels, and some singleton groups. Direct comparisons with Python **statsmodels 0.14.6** (`pairwise_tukeyhsd`) cover pooled MSE, df, q critical values, group means/variances, all ordered differences, standard errors, adjusted p-values, simultaneous confidence limits, and reject decisions. **120/120 reference datasets and 10,249 numerical comparisons passed per package; maximum scaled error 1.6583e-11**.
- **Games–Howell:** `tools/make_games_howell_reference.py` generates 12 deterministic heterogeneous-variance datasets. The independent reference is `scipy.stats.tukey_hsd(...,equal_var=False)` and `confidence_interval` in **SciPy 1.17.0**, supplemented by its `studentized_range.ppf`. **12/12 datasets and 392 numerical comparisons passed per package; maximum scaled error 1.5172e-11**. The locally installed statsmodels 0.14.6 does not provide `use_var='unequal'`; that API was added in statsmodels 0.15.
- A separate 90-case check of the CDF against SciPy's `studentized_range.cdf` across group counts and real degrees of freedom had a maximum absolute discrepancy of **6.16e-11** in those cases.
- Validation checks cover invalid alpha, one-group inputs, degenerate pooled variance, missing subgroup observations, negative sample variance, character groups, invalid method selection, and invalid quantiles.

Run from either package root:

```bash
bash tools/verify_multicomp_gfortran.sh
fpm build --flag '-Werror=implicit-interface'
```

Reference fixtures are committed under `test/fixtures/` so Python is not required to run the Fortran tests. The Python generator scripts are included under `tools/` for reproducibility.

## Complete-library verification

| Check | Portable | Original |
|---|---|---|
| Strict GNU Fortran 2018 compilation (`-fcheck=all -Werror=implicit-interface`) | 93/93 source files | 94/94 source files |
| Full-library link and `example/multicomp_example.f90` via `use statsmodels` | Passed, no BLAS/LAPACK | Passed with LAPACK/BLAS |
| New Tukey and Games–Howell tests | Both passed | Both passed |
| Prior `multitest`, `inter_rater`, `recursive_ls`, `rolling_incremental`, `ardl` suites | 5/5 passed | 5/5 passed |

**Windows FPM remains unverified.** There was no `fpm` executable in the verification environment; all complete builds were performed by dependency-ordered GNU Fortran commands on Linux. The original package links with LAPACK/BLAS, the portable package does not.

## Explicit limitations

- Simultaneous inference assumes independent groups; Tukey HSD assumes a common within-group variance. Use Games–Howell for heterogeneous variances, but its small-sample calibration remains approximate.
- Group data interfaces support finite real64 responses and integer or character group labels. For complex experiment designs and repeated-measures contrasts, a general-purpose linear-model contrast family is not yet implemented.
- The studentized-range distribution is evaluated by numerical quadrature; extreme upper tails, unusually large group counts, and very small/noninteger df outside the tested ranges warrant further validation. Relative error in very small adjusted p-values may exceed the absolute-error comparisons documented above.
- No plotting or table formatting is included; numerical results are returned as arrays.

## Recommended next new algorithm family

Implement `statsmodels.regression.linear_model.GLSAR`, including iterative feasible generalized least squares with AR(p) regression errors, lag-coefficient estimation, and model diagnostics. This adds a distinct time-series regression estimator rather than further optimizing existing routines.
