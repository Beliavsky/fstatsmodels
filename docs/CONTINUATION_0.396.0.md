# v0.396.0 — general linear equality-constrained GLMs

## Numerical translation

`glm_fit_constrained_general(y,x,r,q,family,link,add_intercept,offset,exposure,
freq_weights,var_weights,n_trials,variance_power,link_power,nb_alpha,cov_type,
hac_lags,groups,use_correction,groups2,kernel,max_iter,tol,start_params,lr_test,
fixed_scale,scale_type,eql)` returns `glm_general_constrained_results`. Required
arguments are y, x, r, q, family and link. All seven ordinary GLM families and
previously translated links are supported. R columns refer to the original
full design including a possible inserted intercept. For grouped binomial
responses supply proportions and positive integer `n_trials`, as in the general
score-test API. Exposure is folded into the original offset for non-binomial
log links. `fixed_scale` is supported for Gaussian/Tweedie, `scale_type` and
`eql` for Tweedie; other dispersion conventions are unchanged. Supply a full
coefficient vector in `start_params`, which is projected onto the restrictions.
If omitted, the corresponding ordinary fitter chooses its starting point.

The old `glm_fit_constrained` and `glm_constrained_results` APIs are unchanged.
The new result type is intentionally separate, so ordinary-model influence and
marginal-effects methods are not inherited for a restricted model.

## Algorithm

Normalize each nonzero restriction row independently. Use the existing
pivoted twice-reorthogonalized Gram-Schmidt algorithm to find a particular
solution b0 and orthonormal basis Z of the null space of R. Redundant rows are
permitted if consistent. Fit the ordinary GLM with design X Z and offset
`offset + X b0`. If supplied, full starting coefficients b are transformed
as `transpose(Z) (b-b0)`. Reconstruct the restricted coefficients as
`b0 + Z theta` and covariance as `Z C_theta transpose(Z)`. Consequently R C=0;
individual fixed coefficients have standard error zero and undefined z/p.
Residual degrees of freedom and likelihood information criteria use the
number of identifiable free coefficients, not the number of original columns
or restriction rows. The returned null basis, full design and linear predictor
can be supplied to `glm_score_test_from_eta` with nuisance design X Z.

The covariance options of the corresponding ordinary fits are forwarded:
nonrobust, HC0–HC3, Bartlett/uniform HAC, and one-/two-way clustered covariance,
with the existing small-sample corrections in the free-parameter coordinates.
A negative robust covariance diagonal yields an undefined standard error.
`fit%lr_available` indicates a finite nonnegative likelihood difference against
an unrestricted fit, `fit%lr_df` is the restriction rank, and `fit%lr_pvalue`
uses the asymptotic chi-square tail. The unrestricted fit starts at the
restricted coefficients and uses nonrobust covariance. `lr_test=.false.`
skips it. `lr_approximate` specifically flags plug-in dispersion rather than
fixed dispersion or concentrated Gaussian identity likelihood. All LR p-values
are asymptotic and require a correctly specified likelihood and regularity;
frequency weights that are not counts, quasi-count responses, or analytic
weights in discrete models can invalidate likelihood-ratio inference regardless
of this flag. Robust covariance does not make an LR test robust. Interior
Tweedie EQL is not a normalized likelihood; LR is unavailable for it or when
the likelihood is nonfinite, including wider quasi-deviance Tweedie powers.

## Limitations

The generalized fit requires at least one free coefficient, and the reduced
design must be identifiable. The original canonical fitter still supports
fully fixed canonical models. The new general wrapper inherits the underlying
family/link domain bounds, convergence and numerical limitations; a feasible
start may be required and nonconvex models can converge to local optima.
The new result type provides fitted means and predictors, full parameters,
covariance, fit statistics and restriction metadata, but not type-bound
prediction, influence or score-test methods. Only Gaussian/Tweedie currently
expose fixed scale, and only Tweedie exposes deviance dispersion. EQL-based
AIC/BIC values are inherited criterion values rather than true likelihood-based
information criteria.

## Reproduction

Run `python tools/generate_glm_general_constrained_reference.py` with
statsmodels 0.14.6, NumPy and SciPy. It creates 102 datasets covering 34
family/link configurations and three weight modes: unit weights, fractional
frequency and analytic weights with HC0, and zero-frequency nonrobust fits.
One or two nonzero restrictions are imposed, including a fixed coordinate.
For the reference, independently use SciPy's SVD null space and an explicit
transformed-design statsmodels fit. The coefficients and covariance are
also checked against 86 direct `fit_constrained` fits; 16 grouped-binomial
cases use the transformed-design reference rather than risking loss of trial
counts on reconstructing upstream GLMs. Exact interior Tweedie likelihoods
use independent compound-Poisson mixture sums. Additional reference covariances
for HC3, Bartlett HAC, corrected uniform HAC, corrected one-way cluster and
uncorrected two-way cluster are produced for 34 weighted datasets.

`python tools/verify_glm_general_constrained_gfortran.py` compiles all library
sources and runs targeted regression programs and examples. Optional
`--optimized` is available; this release was tested only with GNU Fortran
14.2.0 and `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`. FPM, Windows, optimized builds and the
full historical runtime suite were not tested. The old missing QIF fixture
and executable-stack warning remain.

## Verification

The new test passed 102 restricted fits, 102 redundant/rescaled restriction
and intercept-insertion comparisons, 92 available likelihood-ratio comparisons,
170 additional robust covariance configurations, and 102 score-test
interoperability checks. It also passed offset/exposure equivalence, no
restrictions, inconsistent restrictions, invalid exposure, and EQL LR
rejection checks. 18,417 scalar comparisons passed; maximum scaled error
was 1.39743e-8.

The clean verification run compiled all 252 source units and completed all
45 targeted regression programs (44 previous plus the new test) and 25
examples with no failures.
