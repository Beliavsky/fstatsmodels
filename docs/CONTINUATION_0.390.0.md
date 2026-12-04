# v0.390.0 — weighted Tweedie GLM elastic net

`glm_tweedie_fit_regularized` is a dedicated interface to the existing
`glm_power_fit_regularized` for `family='tweedie'`. Both return
`glm_power_regularized_results`. In addition to the legacy default log link,
these interfaces support identity, square root (`sqrt`), inverse (including
`inverse_power`), inverse squared, and `link='power', link_power=a` for a
nonzero positive or negative exponent satisfying `0.01 <= abs(a) <= 4`.
The variance power is strictly between one and two, independently of the
link exponent. All old positional arguments are preserved; the generic
interface adds `link_power` as its final optional argument.

```fortran
fit = glm_tweedie_fit_regularized(y,x,1.5_dp,link='power', &
    link_power=-0.5_dp,add_intercept=.true., &
    alpha_vector=[0.0_dp,0.03_dp,0.12_dp],l1_wt=0.8_dp, &
    freq_weights=freq,var_weights=precision,refit=.true.)
```

The exact weighted score and Fisher information of the Tweedie family
are used by the shared proximal coordinate solver. The objective is
weighted unit deviance divided by `2*n*scale`, plus scalar or
coefficient-specific elastic-net penalties. At fixed scale, this differs
from the exact negative compound-Poisson log density only by a constant
independent of the coefficients. `n` is the physical row count, including
zero-frequency rows. The penalty scale defaults to one and can be supplied
explicitly. Multiply the penalties by original physical n / replicated n
when replicating or deleting rows. Exposure is accepted only with the log
link; all links support offsets. Frequency and variance weights and zero
responses follow the earlier weighted log-link API.

The solver enforces strictly positive non-log linear predictors and bounded
log means (absolute log mean <= 40). General-power automatic starts also
have a numerical envelope; difficult designs require supplied feasible
starting coefficients. Nonconvex links need not yield global optima, and
boundary optima are not solved by the interior stationarity criterion.
The existing all-zero active-response rejection is retained.

Selected-model refits use the same fixed dispersion as the penalized fit.
The covariance is inverse Fisher information for the selected design,
expanded to the full design with zeros for excluded coefficients. The
Pearson dispersion estimate is reported separately when defined. Prediction,
variance, and unweighted marginal effects with analytical delta-method
covariance use the stored link exponent. Without a refit, ordinary
coefficient covariance is absent. Robust covariance for refits is not
implemented. The result's density `llf`, `aic`, and `bic_llf` remain NaN;
`regularization%objective` is the penalized deviance objective and
`regularization%penalized_llf` uses the constant-free quasi-log likelihood.
Exact Tweedie density normalization and extended quasi-likelihood are
separate remaining upstream translation gaps, as are broader variance-power
ranges and estimated-scale refit/scale-estimating ridge conventions.

## Verification

The deterministic reference generator uses Python statsmodels 0.14.6,
SciPy constrained split-variable SLSQP minimization and active-score root
polishing. It covers 96 datasets (eight link exponents/classes, 12 cases
each), three variance powers (1.2, 1.5, 1.8), zero responses, frequency
weights including fractional and zero weights, analytic weights, offsets,
log exposure, supplied starts, coefficient-specific penalties and fixed
scales. The exact upstream likelihood is used in direct `fit_regularized`
comparisons, with penalties rescaled to match the fixed scale and physical
row normalization; the independent objective uses deviance. All 72 direct
upstream Lasso/elastic-net coefficient comparisons and all 24 fixed-scale
ridge objective comparisons passed (maximum ridge objective difference
1.50799e-9). All 72 selected-model refits agree with ordinary statsmodels
GLMs at the specified fixed dispersion. The generator reproduces the
included fixture byte for byte.

GNU Fortran 14.2 with runtime checking passed 96 datasets, 96 automatic
starts, 80 integer-frequency replication checks, 84 general-power/interface
equivalence checks and 72 selected-model refits. The test checks independent
KKT residuals, predicted variance, marginal effects and their analytical
Jacobian covariance, invalid link exponents and domains, intercept-only
refitting, scalar/vector penalties and zero-frequency deletion. There are
140,642 numerical comparisons; maximum scaled discrepancy 7.89667e-8.
A clean build compiled all 252 library source units and passed all 39
regression programs (the new suite plus 38 previous suites) and 20 examples.
Compiler flags: `-std=f2018 -Werror=implicit-interface -O0
-fcheck=all,no-array-temps -fbacktrace`. FPM, optimized builds, Windows and
the full historical runtime suite were not tested. The existing executable-stack
linker warning from `conditional.o` and omitted historical QIF fixture remain.

To reproduce (no external BLAS/LAPACK or FPM required):

```
python tools/generate_glm_tweedie_regularized_reference.py
python tools/verify_glm_tweedie_regularized_gfortran.py
```
