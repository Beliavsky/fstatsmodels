# v0.384.0 — fixed-dispersion negative-binomial GLM links

This release translates four additional link types listed for
`statsmodels.genmod.families.NegativeBinomial` in statsmodels 0.14.6. The
previous log link remains the default. Alpha is fixed, scale is one, and
the discrete negative-binomial likelihood fitters are unchanged. This is
upstream functionality, not a supplementary statistical extension.

## API and domains

```fortran
fit = glm_negative_binomial(y, x, alpha=0.6_dp, add_intercept=.true., &
    link='negative_binomial', freq_weights=freq, var_weights=prec, &
    cov_type='HC0')
fit = glm_negative_binomial(y, x, alpha=0.6_dp, add_intercept=.true., &
    link='power', link_power=0.5_dp)
```

`glm_negative_binomial` is a generic alias of `glm_negative_binomial_log`.
The old function also accepts the new trailing optional arguments. Existing
positional fitting arguments remain unchanged. Results retain the link and
power for predictions. All links support the previous real frequency and
variance weights, offsets, supplied starting coefficients, residuals,
likelihood diagnostics and covariance options. Exposure is log-only.

| Link name | Mean link | Interior domain |
|---|---|---|
| log | log(mu) | mu > 0 |
| identity | mu | eta > 0 |
| cloglog | log(-log(1-mu)) | 0 < mu < 1 |
| negative_binomial | log(alpha*mu/(1+alpha*mu)) | eta < 0 |
| power | mu**link_power | eta > 0 |

`canonical` and `nbinom` are aliases for `negative_binomial`. The canonical
link uses the same alpha as the NB2 variance; a distinct link alpha as
permitted by the Python link object is not implemented. The power exponent
(default one) must satisfy `1e-6 <= abs(link_power) <= 10`; zero is rejected
(use the explicit log link instead). Both positive and negative exponents
are supported on the positive-predictor branch. Fitted means are bounded to
[exp(-40),exp(40)]; power predictors obey the same positive magnitude bounds,
canonical eta must be at least -120 and strictly negative, and cloglog eta
must be in [-40,log(-log(epsilon))] with mu strictly below one. Counts need not
be below one for a cloglog fit: it is their conditional mean that is bounded.

For non-log links, the automatic start fits a constant interior mean target
minus the offsets by weighted least squares. It is not a general feasibility
solver; difficult designs may require a supplied feasible `start_params`.
Backtracking rejects invalid trial predictors without clipping and tests the
undamped Fisher direction plus the score for convergence. Boundary optima
may return unsuccessful status. Predictions reject out-of-domain inputs.
`get_margeff` is explicitly unavailable for the new links rather than silently
returning log-link effects. The old log-link marginal effects are unchanged.

## Estimation and covariance

Write V(mu)=mu*(1+alpha*mu), d1=dmu/deta, d2=d2mu/deta2 and r=d1/V.
IRLS uses working weights freq*var*d1*r and working response
eta+(y-mu)/d1-offset. The score multiplier is (y-mu)*r. Nonrobust
covariance uses the inverse expected information. Observed row information
for robust inference is freq*var times

    d1*r - (y-mu)*r*(d2/d1-r*(1+2*alpha*mu)).

For the canonical link r=1 and observed and expected information coincide.
For the log link retain the cancellation-free earlier expression. Observed
row information can be negative, so the new links invert the full positive
definite information matrix by Cholesky rather than doing WLS with negative
weights. Non-positive-definite or singular observed information returns
covariance failure. HC/HAC scores use square-root frequencies, while
cluster sums use full frequencies. Excluded rows have zero score and retain
physical HAC order and cluster labels. As in previous releases, robust Wald
inference uses the normal reference distribution; negative estimated
covariance diagonals yield NaN standard errors.

## Verification

`tools/generate_glm_nb_links_reference.py` generates 64 datasets with
statsmodels 0.14.6. Tests span identity, complementary log-log, canonical and
five power exponents (0.5, -1, -2, 1.6, 0.3), eight weighting configurations,
integer and noninteger nonnegative responses, and offsets. The generator
compares 480 direct upstream robust fits; for zero frequencies it computes
upstream sandwich covariance on the active-row limit, with zero scores at
excluded rows. This avoids upstream zero-frequency division by zero.

`test/test_glm_nb_links.f90` passed 64 model-based fits, 640 robust covariance
configurations, 64 supplied starts, 40 integer-frequency replication cases,
16 zero-row deletion cases, and 17 link/API equivalence checks. It checks
invalid domains, non-log exposure rejection and a bounded-mean boundary
optimum. There were 85,558 numerical comparisons with maximum scaled error
(abs(error)/max(1,abs(reference))) of 2.2332345402665999e-11.

A clean GNU Fortran 14.2 build compiled all 252 library source units with
`-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps -fbacktrace`.
The new suite and all 32 previous regression programs passed, as did all 14
examples in the verification script. Reproduce with
`python tools/verify_glm_nb_links_gfortran.py`. FPM, optimized builds, Windows
and the complete historical runtime suite were not tested. The existing
executable-stack linker warning and missing QIF fixture remain.

## Next upstream gap

Weighted elastic-net fitting for the fixed-alpha negative-binomial GLM family,
including selected-model refits. Non-log marginal effects remain incomplete.
