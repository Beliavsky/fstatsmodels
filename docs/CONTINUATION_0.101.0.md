# Continuation v0.101.0 — Multiple imputation by chained equations (MICE)

Date: 2026-11-16. This release adds a standalone Fortran 2008 module,
`src/mice.f90`, implementing a substantial continuous-variable
subset of `statsmodels.imputation.mice` from Python statsmodels 0.14.6. Both the
original NumPy-backed and SciFort-backed portable FPM variants include it.
No new BLAS/LAPACK or other third-party dependencies are introduced.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : mice_data, mice_initialize, mice_fit, mice_pooled_results
implicit none
integer, parameter :: dp=real64
real(dp) :: observations(100,4)
type(mice_data) :: imp
type(mice_pooled_results) :: pooled
! Populate observations; represent missing values with IEEE quiet NaN.
imp=mice_initialize(observations,seed=20261116,k_pmm=5,perturbation='gaussian')
if (imp%status/=0) error stop 'Bad MICE input'
call imp%set_predictors(column=2,predictors=[1,3])
pooled=mice_fit(imp,response=4,predictors=[1,2,3], &
                n_burnin=10,n_imputations=20,n_skip=3)
if (pooled%status/=0) error stop 'MICE failed'
print *, pooled%params, pooled%std_errors
```

`mice_initialize(x,seed,k_pmm,perturbation)` takes an `n`-by-`p` real64 matrix,
where each row is an observation and each column a continuous variable.
Missing values must be IEEE NaNs. Rows missing **all** columns are dropped, as
in `MICEData`; entirely missing columns and infinities are rejected. Initial
missing values are filled with the *observed value closest to the observed
column mean*, matching the statsmodels implementation (not the mean itself).

`mice_data` includes `%values`, `%missing` (original missingness mask),
`%update_order` (ascending original missing count), `%k_pmm`, `%sweeps`, `%status`,
`%message`, and these type-bound methods:

- `%update_column(column)` updates one missing variable by fitting an OLS
  conditional model, perturbing the regression parameters, then performing
  predictive mean matching (PMM) using observed donor values.
- `%update_all(n_iter)` runs zero or more sweeps through variables in ascending
  order of missingness. Default: one sweep.
- `%set_predictors(column,predictors)` specifies the columns included in a
  particular conditional model (the default includes **all other** variables,
  with intercept). The empty array means intercept-only imputation.
- `%completed()` returns an allocatable copy of the current completed matrix.

Three perturbation modes are supported: `gaussian` (default; regression
coefficient draw using estimated OLS covariance), `bootstrap` (refit a
nonparametric bootstrap sample of observed cases), and `fixed` (deliberately
unperturbed coefficients, useful for deterministic tests and diagnostics).
`k_pmm` defaults to 20, with a uniform selection among the closest available
observed donor predictions. Ties may be resolved in a different order from
NumPy's unstable sort, and Fortran uses its own portable Park–Miller RNG.
Therefore matching the *same seed* across Python and Fortran is neither
expected nor claimed to produce equal stochastic imputations.

`mice_ols(completed_data,response,predictors,add_intercept)` returns
`mice_ols_results` with `%params`, `%covariance`, `%scale`, `%df_resid`, and
status/message. The optional intercept defaults to true.

`mice_fit(imp,response,predictors,n_burnin,n_imputations,n_skip,add_intercept)`
performs initial burn-in, then `n_skip+1` chained-equation updates before each
OLS fit. Defaults mirror Python statsmodels `MICE`: 10 initial sweeps, 10
completed data sets, and 3 skipped sweeps. `n_imputations>=2` is required.

`mice_pool(params,covariances)` also allows direct pooling of results computed
by other models. Its inputs are `params(k,m)` and `covariances(k,k,m)` with
coefficient-order consistency across imputations. The result type
`mice_pooled_results` contains `%params`, `%within_cov`, `%between_cov`,
`%covariance`, `%std_errors`, `%fraction_missing`, `%zvalues`, `%pvalues`,
`%ci95(k,2)`, `%imputation_params`, `%imputation_cov`, `%n_imputations`,
status/message. The p-values and 95% intervals use the asymptotic normal
approximation, matching `statsmodels.MICE.combine`, **not** Barnard–Rubin
small-sample degrees-of-freedom corrections.

## Algorithms

The conditional imputation models are Gaussian linear regressions fitted by
reorthogonalized QR, with an intercept by default. In Gaussian perturbation,
if `X=QR` and the fitted residual variance is `s2`, the parameter draw is
`beta_hat + sqrt(s2) * inv(R) * N(0,I)`. The bootstrap alternative fits to
resampled observed rows and retries bootstrap draws that yield rank-deficient
conditional designs (up to 30 attempts). Predictive mean matching calculates
conditional predicted means for observed and missing rows using *the same*
parameter draw, and draws a **real observed target value** from the `k_pmm`
nearest predictions. Observed cells are never changed.

Pooling follows the actual Python statsmodels MICE `combine` formulas:

- `beta_bar = mean(beta_i)`
- `U_bar = mean(U_i)` (within-imputation covariance)
- `B = sum((beta_i-beta_bar)(beta_i-beta_bar)^T)/(m-1)`
- `T = U_bar + (1+1/m) B`
- `FMI_j = (1+1/m) B_jj / T_jj`

The pooled standard errors are `sqrt(diag(T))`. Normal Wald p-values and 95%
intervals are computed directly from those standard errors.

## Verification and fixtures

`tools/generate_mice_fixtures.py` uses the **real Python statsmodels 0.14.6
implementations** to generate the plain-text fixtures. The fixed-coefficient
`k_pmm=1` references monkey-patch only the parameter-perturbation step so the
remaining imputation, model construction, and donor selection run through the
actual `MICEData` methods. The regression and pooling cases use actual
`sm.OLS.fit()` and `MICE.combine()` objects.

| Test family | Independent reference cases |
|---|---:|
| Statsmodels nearest-observed initial imputation and column order | 75 |
| Full chained predictive-mean matching with fixed coefficients, `k=1` | 48 |
| Custom per-variable conditional-model formulas and PMM | 45 |
| Complete-data OLS parameters, residual variance and covariance | 105 |
| Exact statsmodels `MICE.combine` pooling, covariance, FMI, p-values, intervals | 65 |
| **Total** | **338** |

The original and portable variants pass all 338 reference cases with a maximum
scaled discrepancy of approximately `2.2e-15` (GNU Fortran 2008 with runtime
bounds checking). Additional tests check seeded stochastic reproducibility,
bootstrap and Gaussian sampling, observed donor provenance, invalid inputs,
end-to-end pooled inference, and example execution.

Run from either FPM variant root:

```bash
bash tools/verify_mice_gfortran.sh
```

Regenerate the references using the installed Python 0.14.6 statsmodels:

```bash
python tools/generate_mice_fixtures.py
```

## Limitations and next steps

This is an intentionally bounded `MICEData` + `MICE` **continuous-variable,
linear-analysis subset**, rather than a full port of statsmodels' formula,
pandas, and arbitrary-model interfaces. Conditional logistic/Poisson models,
nonlinear formula expressions, interactions and categorical-variable treatment
are not implemented. Currently pooled model analysis is OLS; other Fortran
analysis models can be pooled via `mice_pool`. For rank-deficient imputation
models or too few complete conditional observations, the algorithm reports a
nonzero status; it does not silently regularize. The Park–Miller generator is
portable and reproducible but is not a cryptographic or high-end simulation RNG.

Next suggested *new* algorithm family: `statsmodels.imputation.bayes_mi.BayesGaussMI`,
Bayesian multivariate Gaussian missing-data imputation using posterior draws.
It complements chained equations rather than simply tuning its optimizer.

The stand-alone tests and compiled public-name example do not establish a
clean whole-library build or a complete `fpm test` run; those remain unverified
if FPM is unavailable in the environment.
