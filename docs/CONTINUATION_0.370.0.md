# v0.370.0 — regularized Gamma and inverse Gaussian links (upstream translation)

This release fills a remaining numerical gap in `GLM.fit_regularized`:
https://www.statsmodels.org/v0.14.6/generated/statsmodels.genmod.generalized_linear_model.GLM.fit_regularized.html
It is not a supplementary extension.

## API

The existing `glm_power_fit_regularized` adds a final optional `link` argument.
The default remains `log` and all existing positional arguments are unchanged.
Gamma accepts `log`, `inverse` (alias `inverse_power`) and `identity`;
inverse Gaussian additionally accepts `inverse_squared`. Tweedie remains
log-link only. Positive-response families require positive observations. The
non-log links require strictly positive linear predictors and do not accept
`exposure`; additive `offset` is supported. The inherited result's `link`,
`predict`, `variance` and `get_margeff` now reflect the fitted link.

````fortran
fit = glm_power_fit_regularized(y,x,'gamma',link='inverse', &
    add_intercept=.true.,alpha_vector=[0.0_dp,0.01_dp,0.1_dp], &
    l1_wt=0.8_dp,refit=.true.)
````

Here x has two nonconstant regressors and the inserted intercept is not
penalized. `start_params`, when supplied, includes the inserted intercept.
`alpha` and `alpha_vector` remain mutually exclusive. The existing default
penalty 0.05 and fixed dispersion 1 are unchanged. Refit uses the selected
columns, retaining zero coefficients with no L1 penalty; a failed/singular
refit returns status 4 with the original penalized fit. Ordinary unpenalized
covariance is not reported for a penalized fit. Refit covariance and margins
inference are conditional on selected columns, with fixed dispersion, not
adjusted for variable selection. Pearson dispersion is available separately
when residual degrees of freedom are positive.

## Algorithm

The criterion in original coefficient units is

    deviance(beta)/(2*n*scale) + sum(alpha_j*(l1_wt*abs(beta_j)
                                    +(1-l1_wt)*beta_j**2/2)).

The log likelihood differs from negative half deviance by a beta-independent
saturated-model constant. For g(mu)=mu**a with a in {1,-1,-2}, eta=X*beta+offset,
log(mu)=log(eta)/a. The score and expected Fisher weights are computed from
those of the existing log-link engine by multiplying by 1/(a*eta) and
1/(a*eta)**2, respectively. The shared proximal-Newton solver performs
coordinate soft thresholding in the local quadratic model, and backtracks
on the actual penalized likelihood, rejecting invalid means. Exact-zero
selection and the unscaled-coefficient KKT residual retain their previous
semantics. Canonical Gamma and inverse Gaussian loss is convex on the
positive predictor domain; noncanonical links need not be convex and
convergence only certifies local stationarity.

A supplied start must be feasible. Otherwise a scaled least-squares
projection of the transformed initial family mean is attempted, with a
constant-column shift to enter the positive domain when necessary. Positive
offsets alone can provide a feasible zero start. Some no-constant designs
require a supplied feasible starting vector; no general feasibility solver
is included. Rank-deficient penalized fits are permitted when the penalty
identifies the coefficients. A singular unpenalized refit is rejected.

The numerical envelope of the prior regularized fitter is retained:
abs(log(mean)) <= 40, abs(log(positive response)) <= 200, fixed scale in
[exp(-20),exp(20)]. Automatic power-link starts additionally require
abs(log(max(response))) <= 40. The optimizer works in physical coefficient
units; poorly scaled designs or very small curvature may require rescaling
predictors and adjusting penalties or providing starting coefficients.

This preserves the port's fixed-scale criterion for all L1 weights,
including pure ridge. Python statsmodels 0.14.6 uses fixed unit scale for
its coordinate elastic-net path, but its separate ridge path can estimate
dispersion internally. Consequently direct ridge/refit results need not
match Python's defaults. No new L1-SLSQP upstream solver, arbitrary link,
frequency/variance weights, robust covariance or selection-adjusted
inference is implemented here.

## Verification

`python tools/verify_glm_power_links_regularized_gfortran.py` performs a clean
checked build and runs ten test programs plus the example. Add `--optimized`
for a full optimized build. Regenerate the included fixture with
`python tools/generate_glm_power_links_regularized_reference.py` using
NumPy, SciPy and Python statsmodels 0.14.6. The reference uses independent
split-coefficient constrained SLSQP followed by active score root solving;
all scores, likelihoods and deviances are checked against statsmodels.
30 of 30 attempted unit-scale Python elastic-net fits agree with the
independent reference coefficients within 3e-6.

Checked and optimized affected-module runs: 80 independent reference fits,
80 supplied and 80 automatic start fits plus 80 fixed-dispersion rescaling
fits, 198 reference coefficients selected as zero, 59,463 numerical checks,
maximum scaled discrepancy 6.07105e-8 in both modes. Tests include all five
new family/link combinations, offsets, no-intercept and rank-deficient
penalized designs, all-zero offset-only solutions, invalid inputs, exact
fits, failed singular refits, fitted marginal effects and two 100,000-row
canonical-link examples. All nine previous GLM suites passed in both builds:
glm_links, glm_mean_margins, glm_power, glm_power_regularized, tweedie_power,
binary_marginal_effects, count_mean_marginal_effects, glm_negative_binomial,
and glm. The new umbrella-module example passed and selected columns 1,2.

GNU Fortran 14.2; recompiled `glm_power_enet` and `statsmodels` in the checked
and optimized v0.369.0 build directories, retaining unchanged compilation
units. The clean build verification script is included but a new complete
clean library compilation was not performed in this release. FPM was not
available; the entire historical runtime suite was not rerun. Existing
unrelated executable-stack linker warnings remain.

Next: frequency-weighted and variance-weighted GLM fitting, initially for
Gamma and inverse Gaussian, then the remaining family/link coverage and
covariance options. Supplementary extensions remain deferred.
