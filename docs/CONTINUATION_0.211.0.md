# v0.211.0 — Truncated generalized-Poisson regression

## New algorithm

`src/truncated_generalized_poisson.f90` independently implements
`statsmodels.discrete.truncated_model.TruncatedLFGeneralizedPoisson` (GP-1 and
GP-2) for observed integer responses **strictly exceeding** an integer
threshold `t>=0`. The library does not call Python, and no Python code was
copied. It builds using the existing portable Fortran numerical routines.

For observation `i`, set `mu_i=exp(X_i beta + offset_i + log(exposure_i))`,
`q=p-1`, `a_i=1+alpha*mu_i**q`, `b_iy=mu_i+alpha*mu_i**q*y`.
The generalized-Poisson log mass is

```
log f(y|mu,alpha,p) = log(mu) + (y-1)*log(b_iy)
    - y*log(a_i) - log_gamma(y+1) - b_iy/a_i
```

for admissible `a_i>0` and `b_iy>0`. For observed `y>t`, the conditional
log likelihood is

```
log L(beta,alpha) = sum_i {log f(y_i) - log[1 - F_i(t)]}.
```

The truncation normalization is `P(Y>t)=1-sum_{j=0}^t f(j)`. For `t=0`,
small-tail cancellation is avoided with a short series for `1-exp(-mu/a)`.
The raw dispersion `alpha` may be positive or negative provided that the
observed support is valid. Counts outside the admissible finite support of a
negative-alpha model have zero probability. The implementation refuses
unreliably small truncation-tail probabilities (below `1e-13`).

## Public Fortran API

```fortran
use statsmodels, only : truncated_generalized_poisson_fit, &
    truncated_generalized_poisson_results, &
    truncated_generalized_poisson_loglike_score, &
    truncated_generalized_poisson_information, &
    truncated_generalized_poisson_probabilities

type(truncated_generalized_poisson_results) :: fit
fit=truncated_generalized_poisson_fit(y, X, p=2, truncation=0, &
    offset=offset, exposure=exposure)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%params, fit%bse, fit%llf
print *, fit%predict(X,offset,exposure)      ! E[Y | Y>t,X]
print *, fit%variance(X,offset,exposure)     ! Var[Y | Y>t,X]
print *, fit%predict_base(X,offset,exposure) ! untruncated mean mu
print *, fit%predict_prob(X,[0,1,2,3])      ! P(Y=j | Y>t,X)
```

All predictors must be explicitly supplied. A constant is **not** inserted
by default, matching statsmodels. Use `add_intercept=.true.` to add it if
absent. Starting values may be supplied via `start_params=[beta,alpha]`, in
**raw** dispersion coordinates, not log(alpha). Defaults: `p=2`,
`truncation=0`, `max_iter=250`, `tol=5e-8`. `fit%status` is 0 for success,
1 invalid input, 2 nonconvergence and 3 singular/indefinite final information.

Type-bound prediction methods support an inserted-intercept fit even when a
single new observation is provided. The fitted result has `params`, `alpha`,
`cov_params`, `bse`, `zvalues`, `pvalues`, `main_mean`, `fittedvalues`,
`variance_trunc`, `resid_response`, `llf`, `aic`, `bic`, `gradient_inf_norm`,
`iterations`, `converged`, `status`, `message` and model metadata.

## Optimization and derivatives

The fitting routine starts from a truncated Poisson MLE (or log-count OLS
fallback), and compares positive and negative initial dispersion values.
It then uses safeguarded Newton steps with an analytic score and exact
observed information, diagonal ridge stabilization for indefinite trial
information, and Armijo backtracking. At convergence, standard errors are
from the inverse observed information. No new numerical dependencies are
required.

For a single observation, let `g_y` and `H_y` denote the derivative and
Hessian of the *untruncated* log mass in coordinates `(log(mu),alpha)`.
With `C=sum_{j=0}^t f(j)*g_j`, `B=sum_{j=0}^t
f(j)*(H_j+g_j*g_j^T)` and `S=1-F(t)`, the conditional score is
`g_y+C/S` and the **negative** conditional Hessian is
`-H_y-B/S-C*C^T/S**2`. Chain-rule multiplication by `X` yields the full
regression derivatives. Analytic information is used throughout fitting.

Conditional first and second moments subtract the excluded counts' low-order
raw moments from the base GP moments before renormalization. This matches
the conditional model used in statsmodels.

## Numerical references and known Python bug

Python statsmodels 0.14.6 has a documented **wrong score** for truncated GP-2,
caused by evaluating the truncation probability's score using the default
untruncated GP parameterization. The statsmodels 0.15.1 release notes report
this fix (PR #10736). Thus the test suite relies on the 0.14.6 **log
likelihood** and independently derived analytic scores and numerical
Hessians, not on the erroneous 0.14.6 GP-2 score. For GP-1, statsmodels' own
score is checked directly. Selected GP-1/GP-2 gradients are additionally
verified by fourth-order finite differences of statsmodels log likelihood.

Files:

- `tools/generate_truncated_generalized_poisson_reference.py` (NumPy,
  SciPy and statsmodels 0.14.6 required only to regenerate fixtures).
- `test/fixtures/truncated_generalized_poisson_reference.dat` (24
  deterministic datasets, including underdispersion and thresholds 0–3).
- `test/test_truncated_generalized_poisson.f90` (73,743 scalar comparisons).
- `example/truncated_generalized_poisson_example.f90`.
- `tools/verify_truncated_generalized_poisson_gfortran.py`.

## To build and verify

```bash
fpm build
fpm test --target test_truncated_generalized_poisson
fpm run --example truncated_generalized_poisson_example

# If FPM is unavailable, compile and test using GNU Fortran:
python tools/verify_truncated_generalized_poisson_gfortran.py --all
```

## Limitations

- Only GP-1 and GP-2 powers are supported; the existing statsmodels model's
  documented `p` options are 1 and 2.
- The input threshold is an integer from 0 through 1000; extremely small
  tail probabilities are rejected to avoid numerical loss of precision.
- Negative dispersion has finite-support restrictions, so boundary estimates
  can be sensitive. No regularized inference is implemented.
- The test suite is deterministic and focused; it does **not** demonstrate
  global convergence for all datasets or cover every old module's test.
- Native Windows FPM build/test remains unverified in this environment.

## Recommended next development

Continue adding a distinct not-yet-covered statsmodels algorithm family,
rather than refining the new truncated-count estimator.
