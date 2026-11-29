# v0.301.0: Semiparametric regression

## Scope

`statsmodels_semiparametric` implements continuous-predictor versions of
`SemiLinear` and `SingleIndexModel` in statsmodels 0.14.6,
`statsmodels.sandbox.nonparametric.kernel_extras`. It reuses the existing
OLS, symmetric pseudoinverse and SVD routines; no new runtime dependencies.
The two model families are partially linear regression and single-index
regression. The implementation profiles the linear parameters rather than
optimizing them numerically, identifies the index direction, and corrects the
upstream prediction and marginal-effect calculations. The mixed ordered and
unordered categorical kernels of the upstream classes are not implemented
in this module.

## Partially linear regression

For `y = X beta + g(Z) + error`, the Robinson residualization estimator
fits a local regression of each column of `[y,X]` on `Z`. Denoting its linear
smoother by S, solve least squares of `(I-S)y` on `(I-S)X` with no intercept.
The constant belongs to g; do not include an intercept in X. The default
uses leave-one-out S, as in the profiled upstream CV criterion. With
`leave_one_out=.false.`, ordinary in-sample Robinson residualization is used
for the final estimate instead. The estimated nonparametric component is
always a full-sample local regression of `y-X beta` on Z.

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : semilinear_fit, semilinear_results, semiparametric_prediction
! ... declarations and data y(n), x(n,p), z(n,k), xnew(m,p), znew(m,k) ...
fit = semilinear_fit(y,x,z)
! Check fit%status == 0 before reading results.
pred = fit%predict(xnew,znew)
print *, fit%params, fit%linear_fit%bse
print *, pred%mean
```

`partially_linear_fit` is an alias for
`semilinear_fit(y,x,z,bandwidth,local_linear,leave_one_out,cv_factors,cov_type)`.
All arguments after z are optional. A supplied positive `bandwidth(k)` fixes
all bandwidths. Otherwise set `h0(j)=1.06*sd(z(:,j))*n**(-1/(4+k))` (population
SD) and search the common multipliers `[0.25,0.4,0.63,1,1.6,2.5,4]` or the
user-supplied positive `cv_factors` grid. Each candidate profiles beta by OLS
of the leave-one-out residualized data. This gives the exact minimizer over
beta for the upstream leave-one-out **smoothing** objective at that bandwidth.
It is not a fully nested deleted-observation fit that reestimates beta for
every held-out observation. The selected candidate minimizes the profiled
mean squared error; `cv_score` and `cv_scores` report that objective even
when the final beta uses ordinary in-sample Robinson residualization.
`cv_factors` is incompatible with an explicitly supplied bandwidth. Constant
Z columns require a supplied bandwidth; constant or linearly dependent X
columns and numerically absorbed residualized X columns or linear combinations
are rejected. An SVD check on residuals relative to original column scales
prevents estimating effectively unidentified slopes.

`local_linear=.true.` (default) fits local linear regressions. False uses
Nadaraya-Watson (local constant). Gaussian product kernels use shifted log
weights and dimensionless local coordinates; centered local weighted normal
equations are solved with the existing symmetric pseudoinverse. Rank-zero
local covariances give a constant fit. For local-linear fits the returned
nonparametric marginal effects are local slopes (estimators of the derivative
of g, not exact derivatives of the finite-sample smoothed prediction as a
function of its query location). Local-constant marginal effects are the
actual derivatives of the Gaussian-weighted mean. Sparse or extrapolative
local regressions can be unstable, especially at small bandwidths.

`semilinear_results`: `params(p)`, `bandwidth(k)`, `fittedvalues(n)`,
`resid(n)`, `nonparametric(n)`, `marginal_effects(n,k)`, `cv_factors`,
`cv_scores`, `cv_score`, `evaluations`, `nobs`, `leave_one_out`, `local_linear`,
`linear_fit`, `status`, `message`. Failed candidate scores are NaN. The
embedded `linear_fit` is a `regression_results` object for the residualized
regression. It exposes coefficient covariance, standard errors, p-values
and confidence intervals. HC0 with asymptotic normal reference is the default;
other supported OLS covariance choices such as HC1 or nonrobust can be
requested through `cov_type`. These are approximate semiparametric inference
conditional on the smoothing procedure, not exact finite-sample inference or
correction for selection of bandwidth, and rely on the usual assumptions for
Robinson estimation (appropriate smoothing bias and independent data for HC0).
In particular, use of a prediction-optimal bandwidth need not give negligible
bias for inference. No cluster or bandwidth-selection uncertainty correction
is provided here. Do not interpret the embedded OLS fit diagnostics as model
fit diagnostics for the original observations.

## Single-index regression

`single_index_fit(y,x,direction,bandwidth,local_linear,estimate_direction,
max_iter,tol,n_starts)` fits `E[y|X]=g(X beta)`. All arguments after x are
optional. X must have full centered column rank; do not include an intercept.
The index direction is normalized to unit Euclidean length in the original
predictor units, and its largest absolute coefficient is made positive.
The fitted index uses the training-mean-centered X. Centering merely shifts
an unidentified intercept into the link function. The absolute bandwidth is
expressed in units of this normalized index. Supplying a nonzero `direction`
fixes the direction by default; set `estimate_direction=.true.` to use it
as the first starting point instead. A supplied bandwidth fixes it; otherwise
it is optimized. `single_index_cv(y,x,direction,bandwidth,local_linear)`
computes the corresponding mean leave-one-out squared error, returning NaN
on invalid input. It also normalizes the input direction. Changing only its
scale or sign leaves the resulting fitted mean and objective unchanged.

Optimization uses standardized X internally and a deterministic multistart
pattern search on its unit sphere. By default there are `min(k+1,5)` starts
(the OLS direction followed by coordinate axes); `n_starts`, `max_iter`
(default 160 per start) and `tol` (default 1e-4) control the search. Automatic
bandwidth search uses log relative bandwidth in `[log(0.05*rule),
log(8*rule)]`, `rule=1.06*n**(-1/5)`, relative to the index population SD.
The chosen raw direction and bandwidth are transformed back consistently.
A supplied direction with no direction optimization uses one start. There
is no guarantee of a global optimum, and weakly identified directions can
produce different local solutions. `converged` indicates pattern-step
termination for the best start, not proof of identification or global
optimality. A usable best solution at the iteration limit has status zero
and `converged=.false.`. The procedure rejects constant responses when
estimating the direction.

`single_index_results`: `params(k)`, `bandwidth`, `index(n)`, `fittedvalues(n)`,
`resid(n)`, `marginal_effects(n,k)`, `cv_score`, `evaluations`, `nobs`,
`converged`, `direction_estimated`, `local_linear`, `status`, `message`.
There is no analytic or bootstrap covariance for the estimated direction
in this version; identification, weak identification and tuning affect its
sampling distribution. Predictions use the full training sample and apply
`g'(X beta)*beta` for the marginal effects in original X units.

`fit%predict(xnew,znew)` for partially linear regression and
`fit%predict(xnew)` for single-index regression return
`semiparametric_prediction`, including `mean(m)`, `nonparametric(m)`,
`marginal_effects(m,k)` (with respect to Z or X, respectively), and
`linear_effects(m,p)` (allocated only for partially linear prediction,
constant beta across rows). Check status 0 before use. Inputs must be finite,
with matching row and column dimensions. The public fit objects own the
necessary training arrays; prediction does not need a separate copy of the
training data. Time per CV evaluation is quadratic in sample size, plus
small local solves and OLS; this is intended for moderate datasets. The
full matrix of pairwise smoothing weights is not stored.

## Verification

```sh
python tools/generate_semiparametric_reference.py
python tools/verify_semiparametric_gfortran.py --all --regressions --jobs 4
```

Independent references use NumPy weighted least squares, statsmodels 0.14.6
OLS/KernelReg and upstream `SemiLinear.cv_loo` and `SingleIndexModel.cv_loo`
(at explicitly supplied parameters), and SciPy 1.17.0 differential evolution.
The 72 partially linear fits include fixed and grid-selected bandwidths,
both smoother types and both residualization conventions. There are 48
fixed-index fits and six jointly optimized direction/bandwidth reference
fits, with 12 further conditional optimization tests. Reference generator
checks include 42 direct upstream objective comparisons and 60 KernelReg
prediction/marginal effect comparisons. The Fortran tests passed 4,714
scalar checks (maximum scaled discrepancy 1.80578e-13), with maximum excess
of the optimized CV objective over the independent reference 1.11411e-12.
All six jointly optimized cases converged. Tests also cover exact affine
reproduction, absorbed regressors and combinations, translation and sign/
scale invariance, and invalid inputs. The example recovers approximately
(1.4931,-0.8080) for the partially linear coefficients (true 1.5,-0.8), and
(0.79969,-0.60042) for a true single-index direction of (0.8,-0.6).
GNU Fortran 14.2 with runtime checks; FPM is unavailable.
All 222 library source units and 627 test/example sources compiled or were
reused from the checked build; all 24 earlier runtime regression suites passed.
The linker emitted existing executable-stack warnings for procedure callbacks.
The archive contains 2,021 files, retaining every path from v0.300.0.

## Recommended next development

Implement the nonparametric functional-form specification test `TestFForm`
from `statsmodels.sandbox.nonparametric.kernel_extras`, including a
studentized residual-product kernel statistic, user-defined model fitting
and prediction callbacks, Mammen two-point wild bootstrap with null-model
refitting, reproducible Monte Carlo p-values, mixed product kernels and
bandwidth selection. This introduces a specification-testing algorithm
rather than extending the current semiparametric estimators' inference.
