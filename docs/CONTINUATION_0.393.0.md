# v0.393.0 — weighted Tweedie power and deviance dispersion

## Upstream translation

`estimate_tweedie_power(y,mu,df_resid,low,high,tol,max_iter,freq_weights,var_weights)`
now has integer and `real(real64)` residual-df overloads. Both weights are
optional; absent weights are one. Let `f_i` be frequency, `v_i` be variance
weight, `w_i=f_i*v_i`, `F=sum(f_i)`, `d=df_resid` and `r_i=y_i-mu_i`.
The statsmodels 0.14.6 estimating equations are

```
phi(p) = sum(w_i*r_i**2/mu_i**p)/d
psi(p) = sum(w_i*(r_i**2/(phi(p)*mu_i**p)-1)*log(mu_i))/F
```

The second term is weighted by **both** weight types, not just frequency.
Use the upstream formula as written, rather than replacing it by a different
estimating equation. The derivative is `-d/F` times the variance of log(mu)
under the normalized residual-square weights. A centered log-domain moment
calculation and bracketed bisection avoid forming huge raw powers or residual
squares. Positive residuals in zero-frequency rows do not affect the root.
The routine retains endpoint, no-root, unidentified-root, iteration-limit and
log-scale overflow status diagnostics. Inputs must be finite, y nonnegative,
mu positive, weights in the existing power GLM bounds and `0 < d <= F`.
The standalone root bracket remains within [-1000,1000].

`glm_tweedie` and `glm_tweedie_log` append optional `scale_type`. Values `X2`
(or `x2`) use the previous Pearson estimate; `dev` (also `DEV`, `Dev`) uses
unscaled deviance divided by effective df. The option is mutually exclusive
with `fixed_scale`. Changing estimated scale does not alter the mean fit.
Nonrobust covariance, fitted variances and likelihood diagnostics use the
chosen scale; robust sandwich covariance remains scale invariant. Existing
positional calls and defaults are preserved.

The existing `glm_tweedie_fit_power` convenience wrapper now passes weights
and scale type to the log-link GLM and uses real residual df for its power
root. Its default bracket is unchanged; supplied bounds may span [0,4], with
strictly positive responses required if the bracket reaches 2. The conditional
power estimate **always** uses Pearson dispersion, even if the GLM uses
deviance dispersion. The alternating wrapper is a convenience extension,
not a separate upstream algorithm. Coefficient covariance is conditional on
the final variance power, not a joint inference calculation.

## Reproduction

`python tools/generate_tweedie_weighted_power_reference.py` uses Python
statsmodels 0.14.6 and an independent SciPy logsumexp/brentq root calculation.
`python tools/verify_tweedie_weighted_power_gfortran.py` builds the library and
runs the targeted GLM suite and examples. The historical reduced-archive
omissions (including the QIF reference fixture) are unchanged.

New tests cover 64 weighted roots (including eight with residual df 0.4),
40 ordinary deviance-scale GLMs (ten variance powers, four links), 40 HC0
covariances, and 16 alternating log-link fits with brackets below 1, between
1 and 2, above 2, and across [0,4]. HC0 references for zero-frequency data
use active-row deletion to avoid the upstream zero-frequency Hessian issue.
Frequency and analytic weights, integer and fractional frequencies, offsets,
exposure, row replication, zero-frequency deletion, scale invariance and
invalid-input rejection are included.

The new regression program passed 9,163 numerical/structural checks, including
32 replication and 16 deletion checks. Maximum scaled errors were
1.08089e-10 for the fixed-mean roots, 3.78844e-9 for ordinary fits and
9.27371e-10 for alternating fits.

## Limitations and next development

The ordinary Tweedie fitter retains its positive-mean/domain limits and
[0,4] variance-power range. Normalized likelihood outside [1,2] is unavailable
as in the baseline upstream implementation. The deviance-scale option is
implemented only for ordinary Tweedie GLMs, not the other GLM families or
regularized selected-model refits. Existing numerical weight bounds and
full-rank design requirements apply; convergence of the alternating wrapper
is not guaranteed. Generalized GLM influence (hat values, Cook's distance,
and parameter-deletion diagnostics) for the remaining family/link
combinations is a useful next upstream translation. Scale-estimating
Gaussian ridge remains another gap.

## Build verification

GNU Fortran 14.2.0 compiled all 252 library source units from the extracted
reduced archive using `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`. Using those objects, all 42 targeted
regression programs (41 previous) and 22 examples (21 previous) compiled and
ran successfully. The full historical runtime suite, FPM, Windows and
optimized builds were not tested. The existing executable-stack linker
warning remains.
