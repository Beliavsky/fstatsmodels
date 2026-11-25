# v0.222.0 — GLM influence and one-step case-deletion diagnostics

## Newly implemented statsmodels algorithm

`src/glm_influence.f90` implements a Fortran counterpart of
`statsmodels.stats.outliers_influence.GLMInfluence`, using the GLM
influence definitions in Python statsmodels 0.14.6. The public interface is:

```fortran
use statsmodels, only : glm_influence, glm_influence_results
result = glm_influence(y, exog, params, 'poisson', &
    observed=.true., scale=1.0_dp)
```

The design matrix must already include any intercept. `params` contains
**previously estimated** model coefficients; this procedure calculates
influence statistics rather than fitting a model.

Supported family/link pairs:

| `family` string | Link | Variance function |
| --- | --- | --- |
| `gaussian` | Identity | 1 |
| `binomial` | Logit | μ(1−μ) |
| `poisson` | Log | μ |
| `gamma` | Log | μ² |
| `inverse_gaussian` | Log | μ³ |
| `tweedie` | Log | μ^p, with 1 < p < 2 |

All family names must be lower case. For Tweedie set `variance_power`
(default 1.5). The optional `offset(n)` and `exposure(n)` arguments reproduce
the fitted model's extra predictor terms; exposure is permitted only for log
links and must be positive. `scale` is optional and defaults to the Pearson
estimate for families with estimated dispersion, or 1 for binomial/Poisson.
The `cov_params(k,k)` argument can override the covariance inferred from
expected information (e.g. if the original fit used a robust covariance).

The `glm_influence_results` type provides:

- `hat_matrix_diag`, the generalized leverage for each observation;
- `resid_studentized`, the internally studentized Pearson residual;
- `cooks_distance` and `cooks_pvalue` (approximate F upper-tail);
- `d_params(n,k)`, one-step changes in coefficients from deletion;
- `dfbetas`, `params_one`, `d_linpred`, `d_linpred_scaled`;
- `d_fittedvalues` and `d_fittedvalues_scaled`;
- `cov_params(k,k)`, `bse(k)`, `fitted_mean(n)`, and the curvature `weights(n)`;
- `status`, `message`, `scale`, `observed`, `nobs`, `k_vars`, `df_resid`.

`status=0` means success. Nonzero statuses identify invalid arguments,
nonpositive observed curvature, singular information, or undefined deletion
statistics. These diagnostics are **one-step approximations** and are not
exact refits after deleting observations. F-test p-values for Cook's distance
are approximate except in classical Gaussian linear regression.

## Mathematical implementation

Let `X` be the full design and `η = Xβ + offset + log(exposure)` for log-link
models. The expected GLM information weights are

`W_i = (dμ_i/dη_i)^2 / (φ V(μ_i))`.

For noncanonical links the default `observed=.true.` replaces expected
weights with the observed negative Hessian contribution (for a log-linked
power-variance GLM, this factor is `(2-p)+(p-1)y_i/μ_i`). Leverage and
the one-step parameter changes use the selected information matrix and
its Cholesky inverse.

`r_i = (y_i-μ_i)/sqrt(φ V_i)`;
`h_i = W_i x_i' (X' W X)^(-1) x_i`;
`Cook_i = r_i² h_i / [k (1-h_i)²]`.

`d_params` follows the weighted pseudoinverse and internally studentized
residual convention of Python `GLMInfluence`.

The version 0.14.6 Python implementation computes the denominator for
`d_fittedvalues_scaled` using a default `get_prediction()` call that omits
model offsets and exposures, even though its numerator includes them. This
translation reproduces that convention for numerical compatibility. For
scientific interpretation, evaluate the model-specific prediction standard
error with the intended offset/exposure explicitly if necessary.

Observed information can be indefinite for the log-linked inverse-Gaussian
GLM. If a nonpositive weight is found, the routine reports an error; use
`observed=.false.` to obtain the expected-information diagnostics. The
routine accepts only **unweighted** observations; frequency weights,
variance weights, grouped binomial outcomes and exact leave-one-out refits
are not yet implemented.

## Numerical verification

`tools/generate_glm_influence_reference.py` creates 72 deterministic
reference datasets from Python statsmodels 0.14.6 (12 cases per family).
The Fortran tests compare fitted means, Hessian weights, leverage,
studentized residuals, Cook distances/p-values, parameter changes,
DFBETAS, linear and response prediction changes and standard errors,
and coefficient covariances. Both observed and expected information are
exercised, plus offsets and exposures. The 72 tests pass **100,296
numerical comparisons**, with maximum relative-scaled discrepancy
**9.3089e−09** using `abs(a-b)/(1+abs(b))`.

```bash
python tools/generate_glm_influence_reference.py
python tools/verify_glm_influence_gfortran.py --all --jobs 8
python tools/verify_glm_influence_regressions.py
```

Or with FPM:

```bash
fpm build
fpm test --target test_glm_influence
fpm run --example glm_influence_example
```

No external numerical dependencies were introduced. Existing SciFort
Cholesky, triangular solves, and incomplete-beta procedures are reused.
The source is independently written Fortran; mathematical conventions
and test oracles are attributed to statsmodels (BSD-3-Clause). See
`THIRD_PARTY_NOTICES.md` and `licenses/statsmodels-BSD-3-Clause.txt`.

**Next development:** Continue implementing a distinct missing statsmodels
statistical algorithm family, not additional GLM influence refinements.
