# v0.231.0 — Elastic-net regularized Cox regression

## New algorithm

`phreg_fit_regularized` in `statsmodels_duration` implements the objective
of `statsmodels.duration.hazard_regression.PHReg.fit_regularized`. It
supports LASSO, ridge and mixed L1/L2 penalties for right-censored survival
data with Breslow or Efron ties, optional delayed entry, strata and fixed
log-hazard offsets. It reuses the analytic Cox likelihood, score and
information matrix from `phreg_fit`, not a Gaussian or Poisson approximation.

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : phreg_fit_regularized, phreg_regularized_results
type(phreg_regularized_results) :: fit
! t(n): observed follow-up; event(n): 0 censored, 1 failure
! x(n,p): covariates, normally without an intercept
fit = phreg_fit_regularized(t,event,x,alpha=0.05_dp,l1_wt=0.8_dp,ties='efron')
if (fit%status /= 0) error stop 'Regularized Cox fit failed'
print *, fit%params, fit%selected, fit%kkt_inf_norm
```

The objective is

    F(b) = -ell(b)/n + sum_j a_j [rho*abs(b_j) + (1-rho)*b_j**2/2]

where ell is the Cox log partial likelihood, n is the number of input
observations (not the number of observed failures), a_j is `alpha` or
`alpha_vector(j)`, and rho is `l1_wt`. All penalty weights must be
nonnegative and finite. `l1_wt=1` is LASSO, `l1_wt=0` is ridge; intermediate
values give elastic-net regression. Zero alpha gives an unpenalized objective.
No automatic scaling or intercept is introduced. Scale predictors before
fitting if equal penalties should correspond to comparable predictor scales.
The default penalty is zero, matching statsmodels. Specify either scalar
`alpha` or `alpha_vector`, not both; a zero element exempts a coefficient.

The optional arguments `ties`, `entry`, `strata` and `offset` have the same
meaning as in `phreg_fit`. The existing risk-set convention is
`entry < failure_time <= observed_time`, so exact entry/event ties can
produce differences from upstream's convention. Entry must strictly precede
observed time. Time must be finite and nonnegative and events must be zero
or one. At least one observed event and two input observations are required.
The penalized fit permits p >= n and rank-deficient covariates; the penalty
must be sufficient for identification if unique coefficients are desired.
In particular, do not include an unpenalized constant column.

### Optimization

Each proximal Newton step constructs a local quadratic approximation to
`-ell/n + sum_j a_j*(1-rho)*b_j**2/2`. Coordinate sweeps solve this quadratic
plus its L1 penalty by soft thresholding. A tiny diagonal stabilization is
used only in the quadratic approximation, not in the actual objective.
A backtracking composite Armijo line search checks the original objective.
Unlike statsmodels' absorbing-zero active set, all coordinates remain
eligible for re-entry. Convergence requires a full KKT/subgradient check:

    g_j = -score_j(b)/n + a_j*(1-rho)*b_j
    r_j = abs(g_j + a_j*rho*sign(b_j))   for nonzero b_j
          max(0,abs(g_j)-a_j*rho)       for zero b_j

`max(r_j)` must be at most `tol`. The optimizer starts at zero unless
`start_params` is supplied; `max_iter=100` is the default outer limit,
`max_cd_iter=3000` is the inner coordinate-sweep limit, `tol=1e-9` is the
absolute KKT tolerance, and `zero_tol=1e-10` is a final coefficient
threshold. The KKT condition is checked again after thresholding; overly
large `zero_tol` can therefore cause a nonconvergence status.

In 12 of the 36 cases compared to the direct upstream API, the upstream
coefficients did not satisfy the stated objective's KKT conditions or agree
with the independently optimized solution (largest upstream KKT residual
0.0647). These cases use independently optimized reference coefficients,
rather than deliberately replicating incorrect active-set solutions.
The upstream solver reports convergence from parameter changes and never
revisits coordinates it has marked zero; the Fortran solver instead checks
stationarity at every coefficient. No claim of bitwise or iteration-count
compatibility is made.

### Results and optional refitting

`phreg_regularized_results` extends `phreg_results`, with the usual
`params`, `llf`, `hazard_ratios`, baseline arrays and methods `predict_hr`
and `predict_survival`. The Breslow cumulative baseline hazard is evaluated
at the reported coefficients, even for Efron coefficient estimates, and
includes the jump at each event time (consistent with existing `phreg_fit`,
not the upstream pre-jump baseline array). For a stratum without failures,
no baseline grid is returned; its survival prediction is NaN. The inherited
prediction routines require representable hazard ratios and baseline hazards.

Additional fields:

- `penalized_params`, `penalized_llf`, `penalty`, `objective` and
  `kkt_inf_norm`: refer to the original penalized estimate, even after refit.
- `selected`: one-based indices of nonzero penalized coefficients.
- `alpha`, `l1_wt`, `iterations`, `inner_sweeps`, `converged`: controls and
  penalized-stage convergence diagnostics.
- `refitted`: whether the optional unpenalized stage succeeded.

`refit=.true.` fits the existing unpenalized Cox estimator on selected
columns only. `params`, `llf`, baseline arrays, hazard ratios, `bse`,
`cov_params`, `zvalues` and `pvalues` then describe the refitted model.
Dropped coordinates have zero coefficients, covariance rows/columns and
standard errors, and NaN test statistics and p-values. If no columns are
selected, the offset-only model is returned with its actual baseline.
Without refit, covariance and inference arrays are intentionally unallocated.
Post-selection standard errors are conditional on the chosen model; they
are not valid selection-adjusted inference. The refit inherits the original
Cox fitter's restrictions: it requires more observed events than selected
columns, nonconstant columns and nonsingular observed information.
If refit fails, the penalized coefficients and diagnostics are preserved.

Status 0 indicates success; 1 invalid input; 2 KKT convergence not achieved;
3 a numerical likelihood or line-search failure; 4 an unsuccessful
unpenalized refit. Always check `status`, even if `converged` is true
(the latter describes the penalized stage). In case of extreme scaling,
separation, or inadequate penalties, the objective may lack a finite unique
minimizer. This is a dense moderate-dimensional solver; the Cox evaluator
uses O(n * m * p^2) work for m distinct stratum-specific event times, and
O(p^2+n*p) working storage including the design. No automatic choice of
alpha, regularization path, cross-validation, robust covariance, or sparse
matrix backend is supplied.

## Verification

The deterministic reference generator exercises 48 datasets with 3–25
predictors, including six p>n cases, correlated predictors, Breslow/Efron
ties, offsets, strata, delayed entry, scalar/vector penalties, zero penalty,
LASSO/ridge/mixed penalties and empty/nonempty refits. A split-variable
constrained SciPy SLSQP optimization, with active-coefficient Newton
polishing using statsmodels likelihood derivatives, provides an independent
optimization reference and KKT check. Baseline hazards are calculated with
an independent NumPy risk-mask calculation. Twenty-four cases use a direct
verified statsmodels 0.14.6 regularized estimate; the other 24 use the
independently optimized result (12 upstream mismatches and 12 additional
correlated/wide designs). Refits are checked against statsmodels' reduced
unpenalized PHReg. The Fortran test also checks different starts, ordinary
Cox agreement at zero penalty, exact-zero selection, analytic two-subject
ridge/LASSO cases, rank-deficient ridge and unsuccessful refit preservation,
invalid arguments and iteration limits.

48 reference datasets, **10,018 scalar comparisons** passed, with maximum
scaled error `1.65153e-8` (`abs(actual-reference)/(1+abs(reference))`).

```sh
python tools/generate_phreg_regularized_reference.py
python tools/verify_phreg_regularized_gfortran.py --all --regressions --jobs 5
fpm build
fpm test --target test_phreg_regularized
fpm run --example phreg_regularized_example
```

## Recommended next development

Extend `survdiff` to weighted and stratified survival-distribution tests,
including the Gehan–Breslow, Tarone–Ware and Fleming–Harrington weight
families supported by statsmodels. The existing implementation is an
unstratified ordinary log-rank test. This adds distinct test statistics
without reworking the regularized Cox solver.

## Attribution

Independent Fortran implementation of the objective and public interface
of statsmodels 0.14.6 `duration/hazard_regression.py` and
`base/elastic_net.py` (BSD-3-Clause), using proximal Newton and coordinate
soft thresholding. No upstream code was copied; its retained license is
`licenses/statsmodels-BSD-3-Clause.txt`. Python, SciPy and statsmodels are
reference-generation dependencies only, not Fortran runtime dependencies.
