# Continuation 0.303.0 — Kernel regression variable significance tests

New module: `src/kernel_regression_significance.f90`. Public umbrella exports:
`test_regcoef`, `test_regcoef_c`, `test_regcoef_d`, `regcoef_results`,
`regcoef_success`, `regcoef_invalid`, `regcoef_degenerate`, `regcoef_budget`.
Based on statsmodels 0.14.6 `nonparametric.kernel_regression.TestRegCoefC`
and `TestRegCoefD` (Racine significance testing). This is an extension,
not an exact reproduction of all upstream bootstrap conventions.

## Usage

```fortran
use statsmodels, only : test_regcoef, test_regcoef_c, test_regcoef_d, regcoef_results
! y(n), x(n,k), h(k) are real(real64).
! For three predictors (continuous, unordered, ordered):
fit = test_regcoef(y,x,[1,2],bw=h,var_type='cuo',nboot=399,seed=123)
fit = test_regcoef_c(y,x,[1],bw=h,var_type='cuo',nboot=399)
fit = test_regcoef_d(y,x,2,bw=h,var_type='cuo',nboot=399,pivot=.true.)
```

The `test_regcoef_c` wrapper requires continuous tested variables, and the
`test_regcoef_d` wrapper takes one categorical variable index. The unified
`test_regcoef` accepts any nonempty set of unique one-based indices, including
mixed joint hypotheses. All predictors and responses must be finite, and
constant predictors must be removed. At least three observations are required.
The data are independent observations; no time-series or cluster resampling is
provided.

### Statistic

For each tested continuous variable j, estimate the local partial derivative
at all observed design points. For each tested categorical variable, evaluate
predictions at each observed level (holding the other columns fixed at their
observed values) and subtract the predictions at the smallest observed level.
The statistic is the sum of the squared derivatives and contrasts divided by n.
The null hypothesis is zero conditional effects for the tested variables.

Unlike upstream `TestRegCoefD`, the reference category need not be zero.
For three or more categories, the statistic depends on which observed level
is the reference. Joint tests sum unscaled components, so relative weighting
can depend on the units of continuous predictors. Reported component metadata
are `component_variable`, `component_level`, and `reference_level`; the latter
two are zero placeholders for continuous effects. `effects(n,ncontrasts)` holds
all fitted derivatives or contrasts, and `component_statistics` holds each
mean square. The sum equals `raw_statistic` up to roundoff.

### Smoother and bandwidth selection

`reg_type='ll'` (default) is local linear; `reg_type='lc'` is local constant.
Gaussian continuous, Aitchison–Aitken nominal, and Wang–Ryzin ordered kernels
are normalized in log space. Nominal labels may be arbitrary finite real
numbers; ordered codes use their numerical distances. The local-linear design
uses continuous slopes only by default. `numeric_categories=.true.` includes
numeric category slopes as upstream KernelReg does, with the associated
sensitivity to nominal label coding. Local-constant continuous derivatives use
the actual gradient of the product-kernel conditional mean rather than the
upstream derivative-product approximation. A small symmetric pseudoinverse
solves the scaled local-linear equations. Singular local designs can yield
minimum-norm slopes; identification of individual effects still requires
adequate independent variation and support.

Supply `bw(k)` to fix bandwidths: continuous >0; nominal in [0,(L-1)/L] for
L observed levels; ordered in [0,1). If omitted, use a normal-reference starting
bandwidth, or default `bw_method='cv_ls'` to search a finite common-multiplier
leave-one-out prediction-error grid. `bw_method='normal_reference'` skips CV.
For continuous/ordered columns the start is 1.06 times population standard
deviation times n^(-1/(4+k)); for nominal columns replace 1.06 times the standard
deviation by the bandwidth cap, avoiding arbitrary label-scale dependence.
Automatic ordered bandwidths are capped at 0.999999. `cv_factors` changes the
default grid [0.5,0.75,1,1.5,2]. The selected bandwidths and CV score are returned
in `bandwidth` and `bandwidth_score`. Bandwidths are held fixed for simulation.
This is not the full upstream continuous bandwidth optimizer.

### Restricted bootstrap and studentization

Fit a reduced kernel regression excluding all tested predictors (or the
sample mean if all are tested). `null_mean` holds the restricted fitted means.
This differs from upstream's categorical restriction based on averaging
predictions over category levels. Center restricted residuals. Generate
bootstrap outcomes as restricted means plus either:

- `bootstrap_method='wild'` (default): independent Mammen multipliers with
  mean zero and variance one, appropriate for independent heteroskedastic errors;
- `bootstrap_method='residual'`: residual draws with replacement, assuming
  identically distributed errors, similar to the upstream continuous test.

The design and all kernel operators are cached; applying them to each
bootstrap outcome is algebraically equivalent to refitting at fixed
bandwidths and avoids repeated kernel calculations. `uniforms(n,B)` may be
supplied to control every bootstrap draw; otherwise a local Park–Miller RNG
uses `seed` (default 104729) without changing global RANDOM_SEED. `nboot`
defaults to 199 or is inferred from `uniforms` when supplied. `nboot=0` computes
the statistic only (pvalue=-1). The p-value is (1+#T_boot>=T_observed)/(B+1),
with a plug-in simulation standard error `mc_se`.

With `pivot=.true.`, write the raw statistic as y' A y, where A = D D'/n and
D is the matrix of cached derivative/contrast columns. The Gaussian working
standard deviation is sqrt(2 sum_ij A_ij^2 e_i^2 e_j^2) using centered restricted
residuals e as plug-in independent error standard deviations. The statistic is
divided by this estimate and the denominator is recomputed for each bootstrap
sample. This is an approximate fixed-design studentization, not the nested
pairs-bootstrap pivot of upstream TestRegCoefC. Zero or nonfinite denominators
are reported as degenerate. Use bootstrap p-values; the pivot has no guaranteed
standard-normal null distribution. The routine returns `raw_statistic`,
`statistic`, `standard_error` and `bootstrap_statistics`.

### Resource use and limitations

Cached operators cost O(n^2 * number of components) storage, plus the reduced
smoother and optional quadratic-form matrix. `max_elements` is an int64
budget for these dense matrices (default 10,000,000 double precision elements);
it excludes other temporary arrays. Studentization adds a matrix multiplication
of cubic order in n. There is no sparse or approximate large-n implementation.
Contrasts at combinations of categories and covariates lacking support may be
unreliable even when nonzero kernel weights exist. Smoothing bias and bandwidth
selection can affect bootstrap size; these are approximate tests, not exact
finite-sample tests. Failed computations return status 2 rather than silently
reporting p-values. Other status codes: 0 success; 1 invalid input; 3 budget.
`failed_replication` identifies a bootstrap sample with undefined statistic.

## Reference tests and reproducibility

- `tools/generate_kernel_regression_significance_reference.py` uses independent
  NumPy weighted-design SVD fits, and statsmodels 0.14.6 for 18 direct statistic
  comparisons with the numeric-category LL convention.
- `test/fixtures/kernel_regression_significance_reference.dat` contains 144
  cases (continuous, mixed, ordered and nominal; fixed and selected bandwidths;
  LC/LL; raw and studentized; wild and residual bootstrap), with 1,296 bootstrap
  outcomes. The Fortran suite checks 11,308 numerical scalars, with maximum
  scaled discrepancy 2.3305e-12. Additional checks cover exact linear
  reproduction, nonzero reference categories, nominal relabeling with
  preserved order, local RNG isolation, memory budget, and invalid inputs.
- `example/kernel_regression_significance_example.f90` demonstrates continuous,
  nominal and joint tests.
- `python tools/verify_kernel_regression_significance_gfortran.py --all --jobs 4`
  compiles the full source tree and all examples/test programs with gfortran.
  `--regressions` runs selected older kernel regression suites; their fixtures
  are needed (some are omitted from the reduced-size archive). FPM is unavailable
  in the verification environment.

## Integrated verification

GNU Fortran 14.2.0, `-std=f2018 -Werror=implicit-interface -fcheck=all`.
All 224 library units and 631 test/example sources compiled (unchanged
objects reused from a fresh build of 0.302.0 in the same environment).
The new reference test and example ran successfully. Eight earlier runtime
suites passed: kernel regression, mixed kernels, multivariate kernels,
automatic bandwidth selection, bandwidth CV, censored kernel regression,
functional-form tests and semiparametric regression. The linker emitted an
existing executable-stack warning. FPM was not installed.

## Suggested next development

Implement multivariate elliptical distributions based on `MVElliptical`,
`MVNormal` and `MVT` from `statsmodels.sandbox.distributions.mv_normal`:
multivariate normal and Student-t log densities, marginal and conditional
distributions, affine transformations, whitening and covariance/moment
queries. Reuse the multivariate rectangle probability and sampling routines
from v0.285.0 rather than reimplementing them. In particular, extend the
upstream multivariate Student-t class with conditional distributions.
