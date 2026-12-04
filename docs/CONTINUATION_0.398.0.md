# v0.398.0 — Gaussian GLM ridge with estimated Pearson dispersion

## Public interfaces

`glm_gaussian_fit_regularized` and the generic `glm_power_fit_regularized`
with `family='gaussian'` now accept the appended optional logical argument
`estimate_scale`. The default is false to preserve all existing fixed-scale
calls. To enable estimated-scale ridge, supply `estimate_scale=.true.` and
`l1_wt=0.0_dp` explicitly. Scalar `alpha` and coefficient-specific
`alpha_vector` are supported, with the existing intercept/penalty conventions.
`scale`, `refit_scale`, and `refit=.true.` cannot be combined with this option.
The new result flag `estimates_penalty_scale` identifies this mode.

```fortran
fit = glm_gaussian_fit_regularized(y,x,add_intercept=.true., &
    alpha_vector=[0.0_dp,0.15_dp,0.25_dp],l1_wt=0.0_dp, &
    freq_weights=freq,var_weights=precision,estimate_scale=.true.)
```

All three Gaussian links are supported, including signed inverse predictors
on the feasible starting branch. Offsets, log-link exposure and automatic or
supplied starting coefficients retain the previous interface. Frequency weights
can be fractional or zero. The physical (unweighted) design rank is computed
by SVD, including zero-frequency rows, as in upstream. Effective residual df
must be positive. Rank-deficient designs can be regularized, although without
adequate penalties a stationary coefficient vector need not be unique.

## Objective and upstream numerical distinction

Let n be the physical row count, F the sum of frequency weights, r the
numerical rank of the full design, d=F-r, S=sum_i(f_i*v_i*(y_i-mu_i)**2),
and phi=S/d. The score used by `GLM._fit_ridge` in statsmodels 0.14.6 is the
fixed-scale Gaussian score evaluated at the current Pearson estimate phi.
Its penalized stationarity equation is

    X' [f_i v_i (y_i - mu_i) (d mu_i/d eta_i)] / (n phi) - alpha * beta = 0.

However, the actual upstream BFGS objective evaluates `GLM.loglike(beta)`
with a newly estimated phi at every trial coefficient vector, and its derivative
has F rather than d in the numerator of the log-SSE term. Thus that objective
and the supplied score do not generally match. This release intentionally
solves the upstream score equation by minimizing a consistent working objective
(with parameter-independent constants omitted):

    Q(beta) = d/(2*n) * log(S/d) + sum_j(alpha_j*beta_j**2)/2.

It reuses the domain-constrained shared elastic-net solver with the Gaussian
Fisher information divided by the current dispersion as the search metric.
This is not a literal port of upstream BFGS stopping behavior; it targets the
actual upstream score to the requested tolerance. Convergence certifies local
stationarity, not global optimality. Perfect fits have no finite scale-estimating
likelihood; SSE at numerical interpolation precision is rejected. The usual
Gaussian link-domain and numerical bounds still apply.

`fit%scale` and `fit%pearson_scale` report S/d, `fit%df_resid` reports d,
`fit%fitted_variance` reports phi/v_i, and `fit%llf` reports the actual Gaussian
log likelihood at the final Pearson scale, including analytic weights. In this
mode `fit%regularization%objective` reports Q and its nested likelihood fields
report the corresponding working log likelihood, not the normalized Gaussian
log density. `fit%regularization%kkt_inf_norm` is the upstream score-equation
residual. Coefficient covariance, AIC/BIC and selected-model refits are not
provided for this penalized-only mode. The old fixed-scale ridge and its
selected-model refitting remain available.

## Reference tests

Run `python tools/generate_glm_gaussian_ridge_scale_reference.py` with NumPy,
SciPy and statsmodels 0.14.6. The generator independently minimizes Q and
solves its analytical score equation, and compares all 40 reference roots with
upstream `GLM.score`, `GLM.estimate_scale`, and `GLM.loglike`. The largest
independent score-equation residual is 1.50e-15. The references cover all three
links (including positive, negative and mixed-sign inverse means), unit,
integer, fractional and zero frequencies, analytic weights, scalar and vector
penalties, rank-deficient designs, and columns supported only on zero-frequency
rows. Direct upstream default BFGS fits also run: 21/40 agree within 1e-4 in
maximum absolute coefficient difference, 31 issue an optimizer warning, the
maximum coefficient difference is 0.0012378 and maximum penalized score
residual is 0.00480151. This is why the Fortran references use the consistent
score-equation solution rather than upstream's final BFGS iterate.

Run `python tools/verify_glm_gaussian_ridge_scale_gfortran.py` for a clean
build and the targeted regression suite (optionally `--optimized`). No FPM
or system BLAS/LAPACK is required by the script. The new Fortran tests check
40 reference fits, 25 integer-frequency replication cases with the necessary
physical-row penalty rescaling, 24 automatic starts, 40 analytic-weight
rescaling cases, 40 equivalent fixed-scale score solutions, 10 scalar/generic
API equivalence checks, five physically rank-deficient designs, and invalid
option, zero residual df and perfect-fit rejection. The maximum scaled
numerical error (abs(a-b)/(1+abs(b))) in 11,770 checks is 1.01266e-9.

The clean GNU Fortran build compiled 252 source units, and all 47 selected
regression programs and 27 examples passed. These are targeted tests, not the
entire historical test suite; FPM and optimized/Windows builds were not run.

## Remaining gaps

Fixed-scale and estimated-scale ordinary discrete-family GLMs, dispersion
options for selected-model refits, robust refit covariance, fully fixed general
constrained fits, and additional GLM score-test variants remain separate
upstream translation tasks. The new option targets an upstream score equation;
reproducing the inconsistent upstream BFGS iteration path is not a goal.
