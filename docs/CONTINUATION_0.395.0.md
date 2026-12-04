# v0.395.0 — general GLM joint score tests

## Upstream numerical translation

`glm_score_test_general(y,x,exog_extra,family,link,add_intercept,offset,
exposure,freq_weights,var_weights,n_trials,variance_power,link_power,nb_alpha,
cov_type,observed,statsmodels_compat,max_iter,tol,start_params)` fits the null
GLM and jointly tests omitted predictors without fitting the unrestricted
alternative. Only y, x, exog_extra, family and link are required. All seven
ordinary GLM families and previously translated link classes are supported.
Use binomial response proportions plus `n_trials` for grouped integer counts.
For exposure use a non-binomial log link. Offset and exposure are combined
before fitting; no offset is added to omitted regressors. Default dispersion
comes from the corresponding ordinary fitter (Pearson or one).

`glm_score_test_from_eta(y,eta,nuisance,exog_extra,family,link,scale,...)`
accepts an already fitted restricted linear predictor including the offset
and exposure, and requires an explicit scale. The nuisance design spans the
free directions under the null. The alternative design can be extra columns
or the entire alternative design (including the nuisance span). For a linear
restriction R beta=q, take a particular solution beta0 and a basis Z of ker(R),
fit using XZ and offset+X beta0, then test with the fitted predictor and
nuisance=XZ, exog_extra=X. Both APIs return `glm_score_test_result`, with
status, chi-square statistic, p-value, effective rank/df, fitted means,
score covariance in an orthonormalized/projected basis, and (for the fitting
wrapper) the null coefficients and fit status. The legacy canonical APIs
are unchanged; in particular their default HC0 centering remains unchanged.

## Mathematical definitions

For a restricted mean mu, let d1 and d2 denote first and second derivatives
of the inverse link, V and Vprime the variance function and its derivative,
phi the scale, and f, a and t the frequency weights, variance weights, and
binomial trial counts. Per observation, score factor s and information
factors e and o are

```
s = f*a*t*(y-mu)*d1/(phi*V)
e = f*a*t*d1**2/(phi*V)
o = e - f*a*t*(y-mu)/phi * (d2/V - Vprime*(d1/V)**2)
```

Use observed information by default (`observed=.true.`), or expected
information. The shared inverse-link derivative helper and the original
rank-revealing twice-reorthogonalized QR-like Gram-Schmidt routine are used.
First whiten the nuisance and tested design by sqrt(e), then project away
nuisance columns and identify additional independent directions. Form the
selected information in this stable basis. The efficient score for testing
has projected row contributions `S_extra - S_null H_nn^-1 H_ne`, and
nonrobust covariance `H_ee - H_en H_nn^-1 H_ne`. For HC0 the meat is the
outer product sum of the same projected scores. By default
`statsmodels_compat=.true.` reproduces statsmodels 0.14.6's actual empirical
covariance `n*cov(scores)` (centering, n/(n-1) correction), even though its
public documentation describes uncentered HC0. Set `.false.` for uncentered
HC0. Frequency weights enter each score contribution at full strength;
robust tests are not generally equivalent to replicating observations.
Zero-frequency rows contribute zero to score and information and are retained
in the centered HC0 physical-row convention. The test uses the chi-square
upper tail with the rank of the added directions as degrees of freedom.

## Numerical limitations

The null predictor must satisfy the free-direction score equations within
the stationarity tolerance. Require positive scale, finite inputs, valid
mean/response domains, and positive residual degrees of freedom. Noncanonical
observed information may contain negative individual weights; the score test
accepts those when the full information is positive definite. Nonpositive
information or singular efficient-score covariance returns a failure status;
try expected information when observed information is not positive definite.
Domain and exponent bounds follow the earlier family-specific routines.
The fitted-null wrapper inherits the existing ordinary fitter's convergence
limitations and only exposes its default dispersion convention. The supplied-
predictor API accepts a caller-specified dispersion. Separate-score hypotheses,
cluster/HAC score tests, a new automatic `R beta=q` constrained-fit result
wrapper, and fitted-result methods are not included in this release. The
existing `glm_fit_constrained` and `glm_score_test_constrained` interfaces still
support their original canonical models.

## Reproduction

`python tools/generate_glm_general_score_reference.py` uses statsmodels 0.14.6
and generates 102 added-variable cases across all seven families and links,
with unweighted, fractional frequency/analytic weight and zero-frequency
modes; grouped binomial cases are included. It generates another 34 nonzero
restriction cases using both transformed-design GLMs and upstream
`fit_constrained`. Six configurations per dataset cover expected and observed
information, nonrobust and centered/uncentered HC0. There are 340 direct
upstream added-variable and 136 direct upstream constrained-score comparisons.
The rest use independent Schur-complement score/Hessian calculations, including
zero-frequency observed curvature where the upstream Hessian factor can divide
by zero. The Fortran tests additionally use redundant and rescaled columns,
a signed inverse-link Gaussian case, negative individual observed curvature,
zero nuisance rank, invalid inputs, canonical information equality,
frequency replication (nonrobust), and intercept/exposure/offset equivalence.

`python tools/verify_glm_general_score_gfortran.py` compiles the entire library
and runs targeted regressions and examples. `--optimized` is available but
was not used in this release. FPM and Windows are not part of this verification.
The historical reduced-archive omissions, including the missing QIF fixture,
remain unchanged.

## Verification result

GNU Fortran 14.2.0, `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`: all 252 library source units, 44
regression programs (including the new test) and 24 examples completed with
exit status zero. Across 136 datasets, all 816 supplied-predictor tests,
816 fitted-null tests and 816 redundant-column tests passed, for 4,896
scalar comparisons. Maximum scaled discrepancy was 3.8141e-15 for supplied
predictors/redundancy and 2.6173e-8 for fitted nulls. All additional edge
checks passed. Both original canonical score and constrained-fit suites
passed unchanged. The inherited executable-stack linker warning remains.
