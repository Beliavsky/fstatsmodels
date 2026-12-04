# v0.388.0 — compound-Poisson Tweedie GLM power links

The new `glm_tweedie` interface extends ordinary fitting and inference for the
compound-Poisson Tweedie family (variance function `V(mu)=mu**p`, `1<p<2`).
The existing `glm_tweedie_log` interface is unchanged. `glm_tweedie` returns
`glm_power_results` and accepts `link='log'` (default), `'identity'`, `'sqrt'`,
`'inverse'` (also `'inverse_power'`), `'inverse_squared'`, and `'power'`.
The latter implements `g(mu)=mu**a` for `a=link_power` (default 1). The
variance power and link power are different parameters. For numerical safety,
`0.01 <= abs(a) <= 4` is required for general power links; use the explicit
log link instead of a zero power. Named links set the result's link-power
metadata to the corresponding exponent. The non-log family also supports the
usual Tweedie canonical-power exponent `a=1-p`, within the exponent bounds.

```fortran
fit = glm_tweedie(y,x,1.5_dp,link='power',link_power=-0.5_dp, &
    add_intercept=.true.,freq_weights=freq,var_weights=precision, &
    cov_type='cluster',groups=firm)
fit = glm_tweedie(y,x,1.5_dp,link='sqrt',add_intercept=.true.)
margins = fit%get_margeff()
```

## Estimation and inference

The existing positive-power link solver is reused, but now permits zero
responses for Tweedie. Non-log predictors and fitted means must be strictly
positive; the solver stays on that domain and does not silently clip means.
Supply a feasible `start_params` for difficult designs. Exposure is supported
only with the log link. Automatic starts are weighted; negative responses and
all-zero active responses are rejected. Full-rank design, positive effective
residual df, and positive representable dispersion are required. Positive and
negative power exponents use normalized response and design units. In extreme
cases representability limits apply; a constrained optimum on the boundary
need not report successful convergence. Nonconvex objectives may have local
optima. Existing Gamma/IG link handling and log-link Tweedie behavior are
preserved.

For `eta=mu**a`, the inverse derivative is `mu/(a*eta)`. Fisher scoring
uses `w=freq*precision*mu**(2-p)/(a*eta)**2`. Backtracking is based on actual
Tweedie deviance, and convergence uses the undamped relative scoring step.
The deviance is evaluated with its exact zero-response limit and stable local
series near equality of fitted mean and response. An expm1-style calculation
stabilizes the nonzero-response deviance as p approaches 1 or 2. The dispersion
is the weighted Pearson statistic divided by `sum(freq)-k`; fitted variance
is `scale*mu**p/precision`.

The expected information gives model-based covariance. Robust covariance
uses the existing observed-information formula and score-based sandwich,
including HC0–HC3, Bartlett/uniform HAC, and one-/two-way clustering. The
HC aliases match the statsmodels GLM convention. The Hessian uses full
frequencies; HC/HAC scores carry square-root frequencies and cluster sums
carry full frequencies. Zero frequencies use the active-row limit. Normal
Wald inference is reported; undefined standard errors for negative robust
variance estimates remain NaN. The power exponent is also carried through
prediction and the existing analytical marginal-effects/delta-method engine.
Average marginal effects are unweighted; fixed offsets are an existing
supplementary extension rather than credited upstream functionality.

## Verification

The deterministic generator `tools/generate_glm_tweedie_links_reference.py`
uses installed Python statsmodels 0.14.6. Its 64 datasets cover identity,
square root, inverse, inverse squared, `1-p`, 0.25, 1.5, and -0.75 power links,
with variance powers 1.2, 1.35, 1.5, and 1.8; the responses include zeros.
Eight weight configurations exercise integer, fractional and zero frequencies
and variance weights. It verifies 480 direct upstream robust covariance
comparisons and eight direct zero-offset unweighted upstream marginal-effects
comparisons. For zero-frequency rows, the covariance reference uses the
active-row Hessian and score. All cases include analytical average marginal
changes and delta-method covariance references.

With GNU Fortran 14.2 and `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`, all 252 library source units compiled.
The new test passed 64 datasets, 640 robust covariance configurations and
61,032 numerical comparisons; the maximum scaled discrepancy
`abs(actual-reference)/(1+abs(reference))` was 4.29755e-10. There were 64
successful automatic starts and 64 supplied-start cases, 40 literal
frequency-replication checks, 16 zero-frequency deletion checks, 32 named-link
versus general-power checks, and 21 negative robust covariance diagonals
correctly reported as undefined standard errors. Additional tests cover
legacy log compatibility, invalid inputs, positive-mean boundary failure,
response-unit scaling by 100000 and deviance limits near p=1 and p=2.
All 36 preceding regression programs and 18 examples passed against the
cleanly compiled library. The existing executable-stack linker warning from
`conditional.o` remains. FPM, optimized builds, Windows and the entire
historical test suite were not run. The reduced archive retains the existing
omitted-fixture list, including the missing QIF fixture.

To reproduce with GNU Fortran (no external BLAS/LAPACK):

```
python tools/generate_glm_tweedie_links_reference.py
python tools/verify_glm_tweedie_links_gfortran.py
```

## Remaining upstream gaps

As in the existing Fortran Tweedie fitter, the fit uses quasi-likelihood
estimation and reports NaN for `llf`, `aic`, and `bic_llf`: the exact Tweedie
density normalizer has not been translated. In particular, the installed
statsmodels 0.14.6 source implements the compound-Poisson likelihood via
SciPy's Wright Bessel function when available. EQL, other Tweedie variance
power domains, fixed-scale inference, and non-log Tweedie regularization
are not part of this release. The next priority is weighted Gaussian
elastic-net fitting and selected-model refitting, followed by general
Tweedie power-link regularization and density normalization.
