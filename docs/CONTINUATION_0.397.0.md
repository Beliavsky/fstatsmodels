# v0.397.0 — continuous-family GLM dispersion selection

## Public interface and conventions

The existing `glm_gamma`, `glm_inverse_gaussian`, `glm_gamma_log` and
`glm_inverse_gaussian_log` interfaces accept two appended optional arguments:

- `fixed_scale`: a strictly positive finite real dispersion value.
- `scale_type`: `"X2"` (Pearson chi-square divided by residual degrees of
  freedom) or `"dev"` (unscaled deviance divided by residual degrees of freedom).

These options are mutually exclusive. Omitting both preserves the previous
Pearson default. Lowercase `"x2"` and `"DEV"`/`"Dev"` are also accepted.
`glm_gaussian` already accepted `fixed_scale`; it now accepts `scale_type`
as well. For Gaussian the unscaled deviance and Pearson statistic are equal.
The preexisting Tweedie scale interface is unchanged. All earlier positional
arguments retain their positions. No new result type is needed.

The generalized constrained fitter `glm_fit_constrained_general` now forwards
both scale options to Gaussian, Gamma, inverse Gaussian and Tweedie fits.
`eql` remains Tweedie-specific. Discrete-family scale options remain pending.
Residual df is the sum of frequency weights minus the number of identifiable
free coefficients. Analytic weights enter the Pearson and deviance sums but
not the residual df. The fitted variance is phi times the family variance
function divided by the variance weight. Expected-information coefficient
covariance is multiplied by phi. The observed-information sandwich covariance
is independent of phi, because the score and bread scale factors cancel.
The constrained covariance is reconstructed in the original coefficient
coordinates, with zero uncertainty along exactly fixed directions.

The existing normalized-coordinate fits transform phi consistently with
response units before computing inference and likelihood. The log-link path
uses the stable weighted deviance/scoring convergence convention when a scale
option is explicitly supplied, even if observation weights are omitted.
The mean fitting objective remains the same; tiny differences in convergence
roundoff are possible. Positive finite fixed dispersion permits otherwise valid
constant Gamma and inverse Gaussian responses with zero residual deviance.

Gamma and inverse Gaussian likelihoods are evaluated at the chosen dispersion,
including variance-weight adjustments. Gaussian identity retains the upstream
concentrated likelihood even if a fixed scale was requested for covariance.
AIC/BIC retain the existing statsmodels conventions. For a fixed continuous
scale, the constrained comparison uses the same requested scale in the
restricted and unrestricted fits (except for the Gaussian identity profiled
likelihood convention). For other estimated continuous dispersion choices,
likelihood-ratio comparisons are marked approximate unless the Gaussian
identity likelihood is profiled. All likelihood-ratio inference still requires
a correctly specified likelihood, count-like frequency weights, and regularity.

## Verification and reproduction

Run `python tools/generate_glm_continuous_scale_reference.py` using NumPy,
SciPy and statsmodels 0.14.6. The 90 configurations cover all 10 Gaussian,
Gamma and inverse Gaussian family/link pairs, three weight modes (unit,
fractional frequency/analytic, integer frequency with zero rows and analytic
weights), and three scale choices (Pearson, deviance, fixed). Each configuration
has ordinary and constrained references and HC0 covariance. The generator
checks 90 direct upstream `fit_constrained` results against the independent
transformed-design fit and checks 60 direct upstream HC0 estimates. For zero
frequencies it uses active-row scores and observed information to avoid
undefined zero-weight factors in upstream's Hessian. Constrained covariance
references use the free coefficient design.

Run `python tools/verify_glm_continuous_scale_gfortran.py` for a clean build
and targeted regression verification (or `--optimized` for an optimized run).
No FPM or system BLAS/LAPACK is needed for this script. Tested with GNU Fortran
14.2, `-std=f2018 -O0 -Werror=implicit-interface -fcheck=all,no-array-temps
-fbacktrace`. The prior clean build compiled all 252 library source units
and ran 45 existing regression programs and 25 examples successfully; the
new test and example were then compiled against those objects and passed.
The new suite reports 90 ordinary and 90 constrained reference cases,
34,034 numerical comparisons, maximum scaled error 1.52057e-9
(abs(a-b)/(1+abs(b))), 30 row-replication checks, 30 omitted-unit-weight
checks, 18 log-wrapper checks, 10 default Pearson checks, and 30 fixed-scale
likelihood comparisons. It also tests invalid scale combinations and
constant-response fixed-scale Gamma and inverse Gaussian fits. All four
ordinary/constrained model-based/HC0 configurations are checked for every
reference case. The new example demonstrates both dispersion choices.

FPM, optimized builds, Windows and the full historical runtime suite were not
run. The historical QIF fixture remains missing in the reduced archive and
the existing executable-stack linker warning remains. No source files or
reference fixtures from the previous reduced archive were removed.

## Remaining upstream gaps

Default scale-estimating Gaussian ridge is still pending (the current ridge
implementation fixes penalty scale). Discrete-family ordinary scale options,
dispersion conventions for selected-model refits, robust selected-model
covariance, fully fixed general constrained models, and additional score-test
variants are separate future tasks. This release addresses existing upstream
GLM functionality, not a new supplementary statistical method.
