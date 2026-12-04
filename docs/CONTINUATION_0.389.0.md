# v0.389.0 — weighted Gaussian GLM elastic net

`glm_gaussian_fit_regularized` supports the Gaussian family with identity
(default), log and inverse links, scalar `alpha` or coefficient-specific
`alpha_vector`, and `l1_wt` between zero (ridge) and one (Lasso). It returns
`glm_power_regularized_results`, including the nested regularization result,
selected coefficient indices, KKT residual, fitted values, prediction,
variance and marginal effects. It supports `glm_power_fit_regularized` with
`family='gaussian'` as an alternative entry point (variance power zero).
The other power-family interfaces are unchanged.

```fortran
fit = glm_gaussian_fit_regularized(y,x,link='log',add_intercept=.true., &
    alpha_vector=[0.0_dp,0.03_dp,0.12_dp],l1_wt=0.8_dp, &
    freq_weights=freq,var_weights=precision,refit=.true.)
```

## Objective and scale convention

The optimized objective is

```
 sum_i freq_i * precision_i * (y_i - mu_i)**2 / (2*n*scale)
 + sum_j alpha_j * (l1_wt*abs(beta_j) + (1-l1_wt)*beta_j**2/2)
```

where `n` is the physical row count, including zero-frequency rows. The
penalty dispersion `scale` defaults to 1, as in the upstream Lasso and
elastic-net path. This differs from upstream's *default* Gaussian ridge
path, which estimates scale during optimization; the Fortran ridge path
uses fixed dispersion, as in the other translated regularized power GLMs.
The scale-one elastic-net objective can be converted to another fixed
scale by rescaling the penalty. For integer frequency row replication,
rescale the penalty by original physical n / replicated physical n.
The nested `regularization%objective` and `regularization%penalized_llf`
use the constant-free fixed-scale Gaussian log likelihood. The top-level
`llf` is the Gaussian density log likelihood with the normalization terms.

Fisher curvature is positive semidefinite; the shared proximal coordinate
solver uses the exact weighted score and backtracking on the actual
penalized likelihood. Identity means may be zero or negative, and Gaussian
responses may have either sign for every link. Log means must be positive;
exposure is permitted only with the log link. Inverse-link optimization
stays on the sign branch of the initial predictors, preventing steps across
singularities. Automatic starts are based on weighted transformed responses;
use a feasible `start_params` for mixed-sign inverse predictors or difficult
nonlinear fits. Nonlinear solutions are local, not global certificates. The
implementation uses numerical bounds on response/design magnitude and log/
inverse predictors. Difficult cases may reach the iteration limit without
meeting the requested absolute KKT tolerance. In particular, a small
negative-response log-link stress case reached a KKT residual near 5.5e-8
at the default 500 iterations instead of the default 1e-9 tolerance.

`refit=.true.` fits the selected coefficients with the penalty removed.
Coefficients with no L1 penalty remain eligible for refitting, including
ridge coefficients. Covariance uses inverse Fisher information on the
selected design, expanded with zero rows and columns for omitted variables.
By default the refit estimates scale as weighted residual sum of squares
/(sum(freq)-n_selected), as in upstream. With the dedicated Gaussian
interface, `refit_scale` can specify known positive dispersion instead.
`scale` in the returned result is the inference scale after refit;
`pearson_scale` separately reports the estimated scale when defined.
A full-rank known-scale refit can succeed even with nonpositive effective
residual degrees of freedom; an estimated-scale refit requires positive
residual degrees of freedom and positive representable dispersion.
The refit identity-link likelihood uses the concentrated Gaussian scale,
matching ordinary Gaussian GLM results. Without a refit the result has no
ordinary coefficient covariance or likelihood-based AIC/BIC. A degenerate
identity perfect fit has undefined concentrated likelihood. Inference is
normal Wald, not selection-adjusted, and robust refit covariance is not yet
implemented.

## Verification

The deterministic generator `tools/generate_glm_gaussian_regularized_reference.py`
uses installed statsmodels 0.14.6 plus independent constrained split-variable
SLSQP optimization and score-root polishing. It covers 60 datasets across
identity, log, positive inverse, negative inverse and mixed-sign inverse
means; integer, fractional and zero frequency weights, variance weights,
offsets, log exposure and scalar/vector-equivalent penalty configurations.
All 45 direct upstream Lasso/elastic-net coefficient comparisons passed,
rescaling penalties for the fixed scale and deleted zero-weight rows.
All 15 direct upstream ridge objective comparisons passed with the upstream
model's scale type explicitly fixed; maximum absolute objective difference
was 1.79259e-10. The generator verified all 41 nonempty selected-model refits
against ordinary upstream GLMs, including estimated and fixed refit dispersion.
Four empty models were verified analytically.

GNU Fortran 14.2 runtime-checked tests (`-std=f2018 -Werror=implicit-interface
-O0 -fcheck=all,no-array-temps -fbacktrace`) passed all 60 reference datasets,
48 automatic starts, 45 row replication checks, 12 exposure/offset equivalence
checks, 45 selected-model refits, independent KKT checks, and 59,123 numerical
comparisons with maximum scaled discrepancy 6.71172e-9. Additional tests cover
scalar and vector equivalence, the family alias, zero-weight response changes,
log-link negative responses, invalid exposure/weights/scales, singular inverse
starts, underdetermined ridge, known-scale refits with nonpositive effective
residual df, and undefined estimated scale. All 252 library source units compiled, and all 37 previous regression
programs and 19 examples passed. Existing executable-stack linker
warning from `conditional.o` remains. FPM, optimized builds, Windows and the
full historical runtime suite were not tested. The reduced archive retains
the previous omitted-fixture list including the historical QIF fixture.

To reproduce (no external BLAS/LAPACK required):

```
python tools/generate_glm_gaussian_regularized_reference.py
python tools/verify_glm_gaussian_regularized_gfortran.py
```

## Remaining upstream gaps

Non-log compound-Poisson Tweedie regularization is next. Exact Tweedie
likelihood normalization and additional variance-power/scale conventions
remain gaps, as does the scale-estimating upstream Gaussian ridge path.
Observation-weighted marginal effects are still a proposed extension, not
credited upstream functionality.
