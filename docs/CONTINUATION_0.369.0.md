# v0.369.0 — Gamma and inverse Gaussian GLM links (upstream translation)

This release fills the numerical family/link gap in statsmodels GLM. It is
not a supplementary statistical extension. The supported links are documented at:

- https://www.statsmodels.org/stable/generated/statsmodels.genmod.families.family.Gamma.html
- https://www.statsmodels.org/stable/generated/statsmodels.genmod.families.family.InverseGaussian.html

## Interfaces

`glm_gamma(y,x,link,add_intercept,offset,exposure,max_iter,tol,start_params)`
accepts `inverse` (default; alias `inverse_power`), `identity`, `log`.
`glm_inverse_gaussian` has the same signature and accepts `inverse_squared`
(default), `inverse` (alias `inverse_power`), `identity`, `log`.
Both return `glm_power_results`. Omitted `add_intercept` is false, as in the
existing Fortran APIs. If an intercept is inserted, `start_params` includes
its leading coefficient. `exposure` is supported only with the log link;
`offset` is additive on the link scale. Existing `glm_gamma_log`,
`glm_inverse_gaussian_log`, and `glm_tweedie_log` interfaces are unchanged.

The result records `link`; `predict`, `variance`, and `get_margeff` use the
fitted link. Prediction with nonpositive identity or reciprocal-power linear
predictors fails with NaN and `valid=.false.`. Identity-link margins for these
positive-response families also reject nonpositive evaluation or discrete
contrast means. The standalone `glm_mean_marginal_effects` has an optional
`positive_mean` flag, default false, preserving general identity-link usage.

## Numerical method

For non-log links, write g(mu)=mu**a where a=1, -1, or -2. Normalize responses
by s=max(y), predictors by their maximum absolute column magnitudes, and
linear offsets by s**a. In the scaled fit, eta=mu**a, inverse-link derivative
is mu/(a*eta), Fisher scoring weights are mu**(2-p)/(a*eta)**2, and working
increments are (y-mu)*a*eta/mu. Here p=2 for Gamma and p=3 for inverse Gaussian.
The existing SVD-based WLS solves each scoring increment. Backtracking accepts
only positive finite means and nonincreasing deviance (up to rounding error).
Convergence uses the undamped relative predictor increment, not a tiny step
forced by the positive-domain boundary. Initial coefficients are projected
from the transformed family starting mean; a constant column can shift an
infeasible projection into the positive domain. Supply a feasible start if
a design without a constant does not yield a positive initial predictor.

Pearson dispersion is chi-square/(n-k); covariance is dispersion times the
inverse expected Fisher information. Results are mapped back to the original
response and design units, including dispersion and the density Jacobian
in the log likelihood. Non-log Gamma deviance uses a local series near y=mu.
Marginal effects and their covariance reuse the existing analytical mean-link
engine. The new log-link dispatch uses the old algorithm unchanged.

## Verification

Run `python tools/verify_glm_links_gfortran.py` (or `--optimized` for a full
optimized build). `tools/generate_glm_links_reference.py` regenerates the
included fixture using Python statsmodels 0.14.6. It fits 120 datasets directly
with Python and analytically transforms selected reference fits to different
response/design units. Offset-free margins are also checked against Python
`get_margeff`; all margins and covariances are computed independently from
inverse-link derivatives. Three additional feasible-start cases require
backtracking of the first scoring step; their coefficients are independently
calculated from Python IRLS. The test includes invalid inputs, canonical-link
defaults, bit-identical legacy log dispatch, and two 100,000-row fits.

GNU Fortran 14.2 clean checked build: 252 library source files compiled.
New suite: 120 reference fits plus 3 difficult starts, 87,986 numerical
comparisons, maximum scaled discrepancy 1.6836e-9 in both checked and
optimized affected-module builds. Both builds also passed eight earlier
suites: glm_mean_margins, glm_power, glm_power_regularized, tweedie_power,
binary_marginal_effects, count_mean_marginal_effects, glm_negative_binomial,
and glm, and the integrated example. The optimized run rebuilt binary_margins,
glm_power, glm_power_enet, tweedie_power and statsmodels at -O3 -march=native
and reused other checked objects. FPM was unavailable; the entire historical
runtime suite was not rerun. Preexisting executable-stack linker warnings
from unrelated modules remain.

## Limitations and next priorities

Full numerical rank and positive residual degrees of freedom are required.
Non-log models require positive means, unlike Python fits that may accept
out-of-domain values or warn. The optimizer can fail to find an interior
solution and noncanonical links need not have a unique global optimum.
A feasible user start may be needed for no-intercept designs. Normalized
means are bounded by exp(+-40), max response log magnitude by 120, normalized
response log range by 120 and column scale log magnitude by 100. Results
must have representable positive dispersion and covariance diagonal. No
frequency or variance weights, robust covariance, custom fixed dispersion,
or non-log-link regularized estimation were added in this release. Next:
translate regularized fitting for the additional links, followed by a
broader GLM weights and family/link audit. Supplementary extensions remain
separately documented and deferred.
