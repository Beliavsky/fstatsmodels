# Statsmodels-to-Fortran continuation — v0.129.0

Release date: 2026-11-17. Continues both complete v0.128.0 FPM source packages, retaining all previous statistical algorithms, fixtures, tools and documentation.

## New statistical family: empirical-Bayes local FDR

`src/local_fdr.f90` implements `statsmodels.stats.multitest.local_fdr` and the empirical Gaussian null fitted by `statsmodels.stats.multitest.NullDistribution`, using Python statsmodels **0.14.6** as the reference. All procedures use double precision (`real64`) and require **no external BLAS/LAPACK**.

| Public API | Description |
|---|---|
| `local_fdr(zscores, null_proportion, null_pdf, deg, nbins, alpha, maxiter, tol)` | Estimates local false discovery probabilities using Poisson regression of binned Z-score counts on polynomial terms; optional L2 (ridge) penalty. Returns `local_fdr_results`. |
| `local_fdr_fit(...)` | Equivalent alias of `local_fdr` with the same dummy arguments. |
| `empirical_null_fit(zscores, null_lb, null_ub, estimate_mean, estimate_scale, estimate_null_proportion, maxiter)` | Fits a central-region truncated-Gaussian/binomial empirical null using Nelder–Mead. Returns `empirical_null_results`. |
| `empirical_null_pdf(zscores, fit)` | Evaluates a fitted null Gaussian density at the supplied Z-scores (rank-one vector). |

All arguments after `zscores` in the two fitting procedures are optional. `null_proportion` defaults to 1; `null_pdf` defaults to the **standard normal density**. Instead of the Python callback, Fortran `null_pdf(:)` is a vector of densities evaluated at each input Z-score. `deg=7`, `nbins=30`, `alpha=0` are the reference defaults. `nbins` counts histogram **edges**, so exactly `nbins-1` bins are fitted. Histograms include the upper endpoint in their final bin, in the NumPy convention. The polynomial design uses descending powers, bin-centered Vandermonde columns, and per-column population-standard-deviation scaling. As in statsmodels, columns with `sd<=1e-8` are not scaled. All regression coefficients, including the intercept, receive the L2 penalty when `alpha>0`; the penalty weight is applied to the negative Poisson log-likelihood divided by the number of bins.

`local_fdr_results` includes `fdr(:)`, `marginal_density(:)`, `null_density(:)`, `coefficients(:)`, `bin_centers(:)`, `bin_counts(:)`, `null_proportion`, `ridge_alpha`, `iterations`, `converged`, `status` and `message`. The output preserves the input order, and FDR probabilities are clipped to `[0,1]`. The Poisson objective is optimized with a safeguarded Newton method and a diagonally rescaled Cholesky solver. The unique concave optimum does not depend on the exact Python statsmodels OLS initializer, provided a finite solution exists.

`empirical_null_results` includes fitted `mean`, `sd`, `null_proportion`, `negative_loglik`, `iterations`, `converged`, `status` and `message`. The empirical-null defaults are `null_lb=-1`, `null_ub=1`, `estimate_mean=.true.`, `estimate_scale=.true.`, `estimate_null_proportion=.false.`. Mean and log standard deviation are unconstrained optimization parameters; if the null proportion is estimated, it is parametrized with a logistic link.

### Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : local_fdr, local_fdr_results, &
    empirical_null_fit, empirical_null_pdf, empirical_null_results

type(local_fdr_results) :: fit
type(empirical_null_results) :: null_fit

! Assume z(:) is a nonconstant rank-one real(dp) Z-score array.
fit = local_fdr(z, deg=7, nbins=30, alpha=0.02_dp)
if (fit%status /= 0) error stop 'Local FDR failed'
print *, fit%fdr

null_fit = empirical_null_fit(z, estimate_null_proportion=.true.)
if (null_fit%status /= 0) error stop 'Empirical null failed'
fit = local_fdr(z, null_proportion=null_fit%null_proportion, &
    null_pdf=empirical_null_pdf(z, null_fit))
if (fit%status /= 0) error stop 'Empirical-null local FDR failed'
```

A complete runnable example is `example/local_fdr_example.f90`.

### Testing and numerical results

- Generator: `tools/make_local_fdr_reference.py` (requires Python statsmodels, NumPy and SciPy **only to regenerate** the fixture files).
- Data fixtures: `test/fixtures/local_fdr_statsmodels_reference.dat` and `test/fixtures/empirical_null_statsmodels_reference.dat`.
- Fortran checks: `test/test_local_fdr.f90`; run `bash tools/verify_local_fdr_gfortran.sh`. This standalone test does **not** require Python packages or BLAS/LAPACK.
- **120** direct `statsmodels.local_fdr` reference cases, with varying polynomial degree (3, 4, 5, 7), ridge penalty, sample size, bin count, null fraction and optional supplied Gaussian null density.
- **64** direct `statsmodels.NullDistribution` empirical-null reference cases, with all eight combinations of the mean, scale and null proportion being fixed or estimated and two central intervals.
- **45,629 checks per package** (numeric, consistency, metadata and invalid-input cases). Both package variants passed the same suite.
- Maximum scaled discrepancy from Python statsmodels' Poisson fits: **2.587456e-5**. The large differences occur in ridge-regularized cases in which Python statsmodels' optimizer stops short of a tightly converged solution.
- Comparison against independently converged SciPy/NumPy Poisson Newton estimates: maximum scaled discrepancy **7.111851e-15**; the independent reference's largest gradient sup norm is **8.25e-14**.
- Empirical-null fitted parameters compared with Python statsmodels' Nelder-Mead optimizer: maximum scaled discrepancy **2.253224e-5**.
- Validation includes constant input, nonfinite Z-scores, invalid polynomial degree/bin count/penalty/null proportion, mismatched or negative null densities, empty empirical-null interval and fixed-null behavior.

### Full-library builds and earlier regressions

Under GNU Fortran 14.2 on Linux with `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`, the **portable package compiled all 99 source files**, and the **original package all 100 source files**. The original retains its pre-existing exception `-w` for bundled `numpy_fortran.f90` and links with `-llapack -lblas`; portable links without BLAS/LAPACK. Both linked and executed the new `local_fdr_example` through the top-level `use statsmodels` umbrella module.

Five earlier regression suites passed in each package: multiple testing, multivariate covariance, Hotelling multivariate mean, GLSAR, and SCAD-GEE / unregularized GEE. See `docs/BUILD_VERIFICATION_0.129.0.md`.

**Native Windows FPM build not run:** FPM is unavailable in the verification environment. Compile and check using:

```bash
bash tools/verify_local_fdr_gfortran.sh
fpm build --flag "-Werror=implicit-interface"
```

### Limitations and next development

- The density model is a degree-bounded polynomial approximation; high degrees or too few bins can become singular, and extreme data may lead to unstable Poisson fits. Inputs with `deg>20`, `nbins<deg+3`, nonfinite Z-scores or degenerate ranges are rejected with status codes instead of being silently fit. Status 0 indicates a successful result; 1 invalid inputs; 2 singular information matrix; 3 convergence/numerical issue.
- The Fortran `null_pdf` interface accepts densities in a vector, not a callback. A fitted `empirical_null_results` can be turned into those densities with `empirical_null_pdf`.
- The empirical-null Gaussian fit assumes test statistics in the designated central interval are null and is sensitive to that interval.
- This is an empirical-Bayes *local* FDR estimate, not a guarantee of familywise or frequentist FDR control. Conventional BH/BY/multistage adjustments remain in `statsmodels_multitest`.

Recommended future addition: `statsmodels.stats.multitest.local_fdr_correction` (the Grenander shape-constrained p-value density algorithm in statsmodels 0.15.x), **if targeting the newer statsmodels API**; otherwise prioritize another uncovered statsmodels algorithm family rather than further polishing existing estimators.
