# Statsmodels → Fortran continuation v0.88.0

Date: 2026-11-15. Previous release: [`CONTINUATION_0.87.0.md`](CONTINUATION_0.87.0.md).

## New algorithm family: `statsmodels.emplike`

This release introduces a **dependency-free Fortran 2008 empirical likelihood** module,
`src/emplike.f90`, in both FPM package variants. It implements
Owen-style nonparametric likelihood-ratio inference by estimating probabilities
on the observed data subject to moment constraints.

| Fortran procedure | Python statsmodels equivalent | Method |
|---|---|---|
| `el_mean_test(x, mu0)` | `DescStat(x).test_mean(mu0)` | One equality constraint, scalar dual Newton solver |
| `el_variance_test(x, var0)` | `DescStat(x).test_var(var0)` | Profile the unknown mean, imposing first and second centered moments |
| `el_correlation_test(x, y, rho0)` | `DescStat(column_stack((x,y))).test_corr(rho0)` | Profile two means and variances, imposing five bivariate moments |
| `el_regression_test(y, x, beta_null[, param_nums, stochastic_exog])` | `OLS(...).fit().el_test` | Regression orthogonality conditions and optional coefficient profiling |
| `el_moment_test(g[, degrees_of_freedom])` | Inner EL solver shared across statsmodels.emplike | General n×k zero-mean estimating equations |

All return `type(empirical_likelihood_result)` with `status` (0 for success),
`statistic` (-2 log EL ratio), `pvalue` (asymptotic chi-square survival),
`weights(:)` (maximizing nonnegative observation probabilities),
`multipliers(:)`, `iterations`, `message`, and, for profiled problems,
`nuisance(:)`. No external libraries are required; `iso_fortran_env` and
`ieee_arithmetic` are intrinsic. On invalid or infeasible inputs, `status` is
nonzero and the message explains the condition. Failed optimizations must not be
interpreted as statistically significant tests.

### API details

- `el_mean_test` tests the population mean against a scalar `mu0`.
- `el_variance_test` tests the *population* variance (second moment about the
  unknown population mean), **not** an n−1-adjusted sample variance. The
  nuisance mean is profiled over the observed range by bounded golden search.
- `el_correlation_test` tests a Pearson correlation strictly inside (-1,1).
  Two means and **positive** variances are profiled by Nelder–Mead; their log
  variances are optimized to maintain positivity.
- For `el_regression_test`, `x` is the full n×p design matrix, including an
  intercept column if required. With `param_nums` **omitted**, `beta_null`
  must contain all p coefficients, giving a p-df joint test. Otherwise
  `param_nums` contains **one-based** tested column indices and `beta_null`
  contains the corresponding hypothesized coefficients; the untested
  coefficients are estimated by profiling. The p-value uses the number of
  tested parameters, as in statsmodels. `stochastic_exog=.false.` adds
  first- and second-moment constraints for all columns after the first,
  following statsmodels 0.14.6's fixed-regressor convention. The default is
  `.true.`. Full-rank design matrices are required when profiling regression
  nuisance coefficients.
- `el_moment_test(g, degrees_of_freedom)` takes an n×k array where rows are
  observations and columns are moment functions; its default reference
  chi-square df is k, but an explicit df is needed when profiling nuisance
  parameters outside the inner solver.

### Algorithm

For estimating equations `g_i(theta)`, maximize `prod(n*w_i)` over strictly
positive probabilities `w_i` subject to `sum_i w_i = 1` and
`sum_i w_i*g_i = 0`. The dual variables solve

    sum_i g_i/(1+lambda' g_i) = 0
    w_i = 1/[n*(1+lambda' g_i)]
    -2 log R = 2 sum_i log(1+lambda' g_i).

The implementation scales moment columns, solves the positive-definite Newton
system by pivoted Gaussian elimination, and backtracks until all dual
*denominators stay positive* and the dual objective increases. Outer
variance/correlation/regression nuisance minimizations use a bounded golden
search or Nelder–Mead, respectively. A result is rejected when the moment
Jacobian is singular, the constraints are infeasible, or the dual solver fails
its convergence test. Probabilities are not forcibly normalized: the dual
first-order conditions enforce the normalization.

### Example

```fortran
use iso_fortran_env, only : real64
use statsmodels, only : empirical_likelihood_result, el_mean_test
implicit none
real(real64) :: data(6)
type(empirical_likelihood_result) :: fit
data = [0.1_real64,0.6_real64,0.4_real64,1.1_real64,0.9_real64,0.7_real64]
fit = el_mean_test(data,0.5_real64)
if (fit%status /= 0) error stop 'Empirical likelihood did not converge'
print *,fit%statistic,fit%pvalue,fit%weights
end
```

For all four inference types together, see `example/emplike_example.f90`.

## Verification

From either FPM package root:

```bash
bash tools/verify_emplike_gfortran.sh
```

This builds the new source and tests *from scratch* using
`gfortran -std=f2008 -O2 -fcheck=all -Werror=implicit-interface`, then builds
a small public-export test module and runs the example. The 90 deterministic
reference cases in `test/fixtures/emplike_reference.txt` were generated by
`tools/generate_emplike_fixtures.py` using Python statsmodels **0.14.6**.
The reference matrix contains 23 mean tests, 23 variance tests, 14 correlation
tests, 12 fully restricted regression tests, 11 profiled-coefficient regression
tests, and 7 regression tests with additional fixed-regressor moments. Each
fixture stores the observed samples, nulls, reference statistic, p-value, and
observation weights. The test also checks invalid parameters, positive weights,
sum-to-one, and support/feasibility failures.

For **one** correlation reference, statsmodels' default Nelder–Mead stops
prematurely (statistic 3.397519 versus the true optimum 3.378810). The Python
fixture generator therefore evaluates the **same statsmodels objective** with
SciPy Nelder–Mead and tighter `xatol` and `fatol` convergence thresholds for
all correlation cases. This is documented rather than hiding an optimizer
mismatch. The maximum normalized statistic discrepancy across the checked
fixtures was about **1.7e-7**. No independent tests of empirical likelihood
confidence interval inversion, skewness or kurtosis are included.

## Limitations and possible next extensions

- These are asymptotic, unadjusted empirical likelihood chi-square p-values;
  small-sample Bartlett corrections and bootstrap calibration are not yet provided.
- Confidence-region inversion, empirical likelihood for skewness/kurtosis,
  multivariate joint mean confidence regions, and general regression nuisance
  constraints beyond statsmodels' OLS parameterization remain future work.
- Convergence for high-dimensional or near-degenerate moment equations can be
  sensitive to initialization; the solver returns a nonzero status on failure.
- Inference assumes the observations are independent and the null moment
  conditions are appropriate; serial dependence requires a different EL method.

These targeted tests and the public export check do **not** constitute a clean
whole-library build or `fpm test`; the latter still needs an FPM-equipped
system with required legacy dependencies.

## References

- https://www.statsmodels.org/v0.14.6/generated/statsmodels.emplike.descriptive.DescStatUV.html
- https://www.statsmodels.org/v0.14.6/generated/statsmodels.regression.linear_model.OLSResults.el_test.html
- https://www.statsmodels.org/v0.14.6/_modules/statsmodels/emplike/descriptive.html
- https://www.statsmodels.org/v0.14.6/_modules/statsmodels/emplike/elregress.html
