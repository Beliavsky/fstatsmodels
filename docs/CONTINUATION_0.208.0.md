# v0.208.0 — Seemingly unrelated regression (SUR)

This release adds an independent Fortran implementation of **seemingly
unrelated regression** (SUR), corresponding to the model in
`statsmodels.sandbox.sysreg.SUR`. It estimates several linear regression
equations jointly when the innovations are contemporaneously correlated.
Equation designs may differ in their number and values of regressors.
There is no new runtime dependency, and no Python source was copied.

## Statistical model

For observations `t=1,...,n` and equations `e=1,...,m`,

```text
y_(t,e) = X_(t,e) beta_e + epsilon_(t,e)
Cov(epsilon_(t,e), epsilon_(s,f)) = sigma_(e,f) if t==s; 0 otherwise

K = sum_e k_e
A_(e,f) = (Sigma^-1)_(e,f) * X_e' X_f
b_e = sum_f (Sigma^-1)_(e,f) * X_e' y_f
beta_SUR = A^-1 b
Cov(beta_SUR | Sigma) = A^-1
```

`A` is a `K×K` block normal-equation matrix. The implementation uses SPD
Cholesky factorization and triangular solves, without inverting the large
`n*m × n*m` observation covariance. It does **not** require BLAS/LAPACK.

Three modes are available:

1. **Known covariance:** supply the symmetric positive-definite cross-equation
   covariance `sigma(m,m)`; solve multivariate GLS with it.
2. **Two-step feasible GLS (default if sigma omitted):** estimate each equation
   by OLS, set `Sigma = residuals' * residuals/n`, then solve SUR once.
3. **Iterated feasible GLS:** if sigma is omitted, use `iterative=.true.` to
   repeat GLS estimation and covariance re-estimation until the coefficient
   changes fall below the requested relative tolerance.

The likelihood is the joint multivariate Gaussian log density evaluated at
`(beta, Sigma)`. `aic` and `bic` use the **number of regression coefficients**
`K` as the penalty, conditional on Sigma. They do *not* add the `m(m+1)/2`
nuisance covariance parameters, and should not be interpreted as fully
penalized likelihood criteria for an estimated-covariance SUR model.

## Public API

`src/sur.f90` defines `module statsmodels_sur`, exported by the umbrella
`use statsmodels`:

```fortran
use statsmodels, only : sur_fit, seemingly_unrelated_fit, sur_results

type(sur_results) :: fit
! y(n,m), X(n,kmax,m) with equation-specific active columns
! k_each(e) = number of regressors in equation e
fit = sur_fit(y, X, k_each, iterative=.true.)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse
print *, fit%sigma, fit%cov_params
print *, fit%llf, fit%aic, fit%bic
print *, fit%iterations, fit%gradient_inf_norm
print *, fit%predict(Xnew)
```

- `y(n,m)`: all equations have the same `n` observations, aligned by row.
- `X(n,kmax,m)`: each equation has its own design in the first `k_each(e)`
  columns; unused columns are ignored. Include constant columns explicitly.
- `k_each(m)`: integer active regressor counts; entries must be positive and
  `n` must exceed each active count.
- `sigma(m,m)`: optional *covariance* (not correlation or precision), strictly
  symmetric and SPD.
- `iterative`: optional logical, default false. Supported only when Sigma is
  estimated. `max_iter` (default 100) counts total GLS solves and `tol`
  (default `1e-9`) is a relative coefficient convergence threshold.
- `fit%offsets(m+1)`: one-based starts for equation coefficient blocks;
  equation `e` uses `params(offsets(e):offsets(e+1)-1)`.
- `fit%predict(Xnew,valid)`: optional `valid` flag for out-of-sample predictions;
  its first dimension may be 1 (a single observation).

The result returns `params`, `bse`, asymptotic normal `tvalues` (z scores),
`pvalues`, full cross-equation `cov_params`, estimated or known `sigma`,
`fittedvalues`, `resid`, `llf`, `logdet_sigma`, `gradient_inf_norm`,
`iterations`, `converged`, `estimated_sigma`, `status`, and `message`.
`status=0` indicates success; other codes distinguish invalid inputs,
non-SPD covariance, singular normal equations, and nonconvergence.

## Numerical verification

`tools/generate_sur_reference.py` writes 42 deterministic regression systems
(2 or 3 equations, different regressor counts, unequal error variances,
correlated disturbances, common and differing designs). Independent NumPy
block normal equations provide the coefficients, standard errors, full
covariance, fitted values, residuals, and Gaussian likelihood. For the first
nine systems, these values are independently checked against Python
`statsmodels.GLS` fitted to the stacked system with covariance
`np.kron(Sigma, np.eye(n))`. This comparison targets the same SUR model
and avoids compatibility problems in the old sandbox SUR implementation
when running under recent NumPy/SciPy.

`test/test_sur.f90` verifies these reference values, single-observation
prediction, the identity **SUR equals separate OLS when all equations have
identical regressor designs**, and rejection of bad covariances, rank-deficient
equations, invalid dimensions, and nonfinite inputs.

```bash
python tools/generate_sur_reference.py
python tools/verify_sur_gfortran.py
python tools/verify_sur_gfortran.py --all
fpm build
fpm test --target test_sur
fpm run --example sur_example
```

The numerical suite passed **42 datasets and 12,889 comparisons** at
maximum scaled discrepancy **5.19e-15** (Linux GNU Fortran; Python
statsmodels 0.14.6, NumPy 2.3.5). The standalone example converges in
four FGLS iterations and reports the joint coefficient vector.

## Limitations and next development

This release assumes complete, aligned observations in every equation,
independent errors over time, full column rank in each equation and a
strictly positive-definite covariance. There is no system formula interface,
observation weighting, heteroskedasticity-over-time correction, robust/
clustered covariance, cross-equation linear hypothesis testing, or joint
missing-data policy. The covariance is unstructured and constant over time;
no restricted parameter constraints are imposed between equations.

The `dfk1` and `dfk2` small-sample covariance correction options in the
Python sandbox SUR class are not translated. Both have implementation
peculiarities in statsmodels 0.14.6. Fortran uses the plain residual
cross-product divided by `n`.

For the next release, prefer a **different missing statsmodels algorithm**
rather than further SUR improvements or infrastructure refactoring.
