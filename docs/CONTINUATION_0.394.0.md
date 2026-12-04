# v0.394.0 — general GLM influence diagnostics

## Upstream numerical translation

Extend `glm_influence(y,exog,params,family,scale,observed,offset,exposure,
variance_power,cov_params,link,link_power,nb_alpha,freq_weights,var_weights,n_trials)`.
The appended arguments are optional. Previous default links and positional
arguments remain unchanged. For grouped binomial use proportions for `y` and
trial counts for `n_trials`. Gaussian signed inverse means, all eight binomial
links, all three Poisson links, Gamma and inverse Gaussian non-log links,
Tweedie named/general power links and variance powers [0,4], and fixed-alpha
negative-binomial links are supported. The three ordinary result types expose
`fit%get_influence(observed=...)` using stored training data, covariance,
weights, dispersion, link, offset and residuals.

Let `f`, `a`, and `t` denote frequency weights, variance weights and binomial
trials. Let `r=y-mu`, `d1=d(mu)/d(eta)`, `d2=d²(mu)/d(eta)²`, `V=V(mu)`,
`Vprime=dV/dmu`, and `phi=scale`. The expected and observed curvature factors are

```
eim = f*a*t*d1**2/(V*phi)
oim = eim - f*a*t*r/phi * (d2/V - Vprime*(d1/V)**2)
```

With selected factor `w`, `I = X' diag(w) X`, leverage `h_i = w_i*x_i' I^-1 x_i`
and Pearson residual `q_i = r_i*sqrt(a_i*t_i/(phi*V_i))`, statsmodels uses

```
studentized_i = q_i/sqrt(1-h_i)
Cook_i = q_i**2*h_i/(k*(1-h_i)**2)
dparams_i = sqrt(w_i)*I^-1*x_i*q_i/(1-h_i)
```

Note especially that the weighted upstream Pearson residual excludes frequency
weights. The resulting one-step change is not an actual deletion/refit of an
entire weighted row. Cook F upper tails use `sum(f)-k`, now a real-valued
`df_resid` field in `glm_influence_results`. DFBETAS and scaled changes use the
supplied covariance (including robust covariance) when available; otherwise
expected-information covariance is computed. The inherited upstream 0.14.6
prediction-standard-error convention omits offset/exposure in the divisor,
while the response-change numerator includes the training offset/exposure.
The divisor uses the absolute inverse-link derivative. Zero-frequency rows
have zero curvature, leverage and deletion change; this evaluates the limit
of upstream's observed factor, which divides by zero on such rows.

## Numerical limitations

Require finite inputs and positive variance/scale, positive mean where
appropriate, full column rank, nonnegative selected curvature and hat
values below one. Negative observed curvature returns a failure status; try
`observed=.false.`. If prediction without offset is outside the inverse-link
domain, the scaled diagnostic may be undefined and the routine returns a
failure. Regularized and constrained result subclasses are deliberately
excluded from the result-method interface: their active/restricted parameter
covariance requires separate treatment. Numerical power limits are inherited
from the corresponding fitters (Tweedie 0.01 to 4, NB2 1e-6 to 10 in absolute
exponent). No exact case-deletion refitting or rank-deficient pseudoinverse is
implemented here. The zero-frequency limit is a correction to arithmetic, not
an additional statistical algorithm.

## Reproduction

`python tools/generate_glm_general_influence_reference.py` uses statsmodels
0.14.6 and creates 102 direct reference configurations. The three modes cover
unweighted expected information, positive fractional frequency/analytic
weights with observed information and HC0 covariance, and fractional/zero
frequencies with expected information. Grouped binomial cases are included.
`python tools/verify_glm_general_influence_gfortran.py` compiles the complete
library and runs targeted regression programs and examples. The new fixture
includes both raw diagnostics and supplied fitted covariance (upstream IRLS
covariance can differ slightly from curvature at the final parameter vector).
The same data also test the ordinary fitted-result interfaces.

FPM, Windows and optimized builds are not part of this verification. Historical
reduced-archive omissions, including the missing QIF fixture, are unchanged.

## Verification result

GNU Fortran 14.2.0, `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`: all 252 library source units,
43 targeted regression programs (including the new test) and 23 examples
completed successfully. The 102 standalone and 102 fitted-result cases
passed 110,772 numerical comparisons; maximum scaled errors were
4.0093e-15 and 5.1793e-7, respectively. All 34 zero-frequency observed-limit
checks passed. The original 72-case influence test also passed its 100,296
comparisons. The historical executable-stack linker warning persists.
