# v0.391.0 — exact compound-Poisson Tweedie likelihood

## API

`statsmodels` and `statsmodels_glm_power` export:

```fortran
ll_obs = tweedie_loglike_obs(y, mu, var_power, scale, var_weight=precision)
ll = tweedie_loglike(y, mu, var_power, scale, &
    freq_weights=freq, var_weights=precision)
```

The first function is elemental (scalar or conformable arrays); the second
returns the frequency-weighted total. The domain is nonnegative finite
response, strictly positive finite mean/scale/analytic weights, and
`1 < var_power < 2`. Zero frequencies are allowed and skip evaluation.
The analytic weight divides dispersion, consistent with
`statsmodels.genmod.families.Tweedie.loglike_obs(eql=False)` in the installed
statsmodels 0.14.6. No external numerical library is required by the Fortran
implementation. Inputs outside the domain return quiet NaN.

`glm_tweedie_log`, `glm_tweedie` (all links), and the regularized power-family
Tweedie functions evaluate exact likelihood at the final fitted mean and
reported dispersion. Ordinary fits and selected-model refits report
`aic = -2*llf + 2*k` and `bic_llf = -2*llf + log(sum(freq_weights))*k`, where
`k` is the fitted/selected coefficient count. These are the existing
coefficient-count conventions (dispersion and variance power are not counted).
For penalized-only fits, `llf` is the unpenalized density at the penalized
estimate, while AIC/BIC remain NaN. The optimized deviance objective,
coefficients, dispersion convention, covariance and marginal effects are
unchanged. In particular, fixed-scale regularized refits retain their
existing fixed scale; ordinary fitting estimates Pearson dispersion rather
than maximizing the likelihood over dispersion.

## Numerical method

Write `q=2-p`, `r=q/(p-1)`, `phi=scale/var_weight`. At a positive observation
`y`, center the compound-Poisson/Gamma series at the saturated mean `y`,
where `lambda=y**q/(phi*q)` and the Gamma argument is `r*lambda`. Let
`bd(j,lambda)=j*log(j/lambda)+lambda-j` and
`S(x)=log_gamma(x)-(x-1/2)*log(x)+x-log(2*pi)/2`.
The saturated density is

```
log f(y;y,phi) = 0.5*log(r)-log(2*pi)-log(y)
                 + log(sum_{j>=1} exp(-(1+r)*bd(j,lambda)-S(j)-S(r*j)))
```

This is algebraically equivalent to the positive Wright Bessel series used
upstream (Dunn and Smyth, series evaluation of Tweedie densities), but
avoids forming the unscaled special function or subtracting huge saturated
exponents. The implementation sums both directions from the rounded
saturated intensity (at least one), with a geometric tail bound from the
log-concavity of the series terms. Stable local Poisson-deviance expansions,
Stirling corrections, and a local mean-deviance series reduce cancellation.
The nonsaturated log density subtracts the scaled half deviance. At `y=0`
there is no density transformation: the log point mass is exactly
`-mu**q/(phi*q)`. This distinction matters for response unit scaling.

Numerical/work guards: saturated intensities above `1e10` are not evaluated
for positive responses; at most one million terms in each direction are
allowed. Each tail targets a relative bound of `2e-15` (truncation, not an
overall floating-point error guarantee). Nonrepresentable intermediate
quantities also produce NaN. An unavailable likelihood does not invalidate
an otherwise successful fit; check `ieee_is_finite(fit%llf)` when comparing
models. This release does not implement arbitrary Wright Bessel functions,
extended quasi-likelihood, variance powers outside (1,2), or likelihood
maximization over scale/power. Repeated large-intensity fits may be expensive.

## Verification

The reference generator `tools/generate_glm_tweedie_likelihood_reference.py`
uses independent arbitrary-precision Poisson/Gamma mixtures, the scaled
modified Bessel I1 formula at p=1.5, and moderate-argument direct mixture
sums for existing fit fixtures. It also compares with installed Python
statsmodels 0.14.6 / SciPy 1.17.0. Sidecar reference fixtures preserve
historical fixture formats. Standalone checks include extreme response
units, near-endpoint powers, zero responses, saturated intensities from
1e-100 to 1e9, derivatives, weighting, invalid inputs and the series budget.
Among 194 fit likelihood references, 193 finite upstream results agree
with the independent series within maximum scaled error 3.35e-7; one upstream
value is nonfinite. Thus the independent series is used for fit references
rather than requiring the Fortran code to reproduce upstream numerical error.

- 225 standalone observation references, including 168 direct upstream
  comparisons; 240 numerical checks, maximum scaled error 5.8563e-11.
- 194 independent fit likelihood references: 18 legacy log-link, 16
  weighted log-link, 64 non-log-link and 96 regularized datasets.
- Updated non-log suite: 64 datasets, 640 robust covariance configurations,
  61,224 numerical checks, maximum scaled error 4.29755e-10.
- Updated regularized suite: 96 datasets, 80 replication checks, 84 power
  aliases, 72 refits, 141,332 numerical checks, maximum scaled error
  7.89667e-8 across all coefficient, inference and likelihood checks.
- Clean compilation of all 252 library source units with GNU Fortran 14.2.0,
  `-std=f2018 -Werror=implicit-interface -O0 -fcheck=all,no-array-temps`.
  The 40 regression programs (39 previously existing) and 20 examples
  passed using those objects. The verification script is
  `python tools/verify_glm_tweedie_likelihood_gfortran.py`.
- FPM, Windows, optimized builds and the full historical runtime suite were
  not tested. The prior executable-stack linker warning remains. The reduced
  archive still omits the historical QIF fixture and other older fixtures
  listed in REDUCED_ARCHIVE_CONTENTS.md.
