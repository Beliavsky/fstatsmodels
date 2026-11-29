# Continuation 0.306.0 — Finite Gaussian mixture estimation

`src/gaussian_mixture.f90` implements finite mixtures of multivariate Gaussian
components with expectation–maximization (EM), building on the package's
multivariate elliptical distributions. This is an independent extension,
not a direct translation of a statsmodels estimator. No external numerical
library is required to build or use the Fortran module.

## Usage

```fortran
use statsmodels, only : gaussian_mixture_fit, gaussian_mixture_select, &
    gaussian_mixture_results, gaussian_mixture_selection, gmmix_success
! x has shape (nobs, nfeatures), real(real64).
type(gaussian_mixture_results) :: fit
type(gaussian_mixture_selection) :: selection
fit = gaussian_mixture_fit(x, 3, covariance_type='full', n_init=10, seed=42)
if (.not. fit%converged) error stop 'EM did not converge'
print *, fit%weights, fit%means, fit%loglike, fit%bic
print *, fit%predict_proba(xnew) ! row-by-component posterior probabilities
print *, fit%predict(xnew)       ! one-based component labels
selection = gaussian_mixture_select(x, [1,2,3,4,5], 'diag', 'bic', seed=42)
if (selection%status == gmmix_success) print *, selection%selected
! To sample from fit, allocate draws(nsim,nfeatures) and labels(nsim).
call fit%rvs(draws, status, labels)
```

`gaussian_mixture_fit(x,ncomponents,covariance_type,reg_covar,n_init,maxiter,
tol,seed,means_init,covariances_init,weights_init)` accepts finite observations
in rows. The number of components must be between one and the number of
observations. Covariance types are `'full'` (default), `'diag'`, `'tied'`, and
`'spherical'`. Output means have shape (k,p) and all covariance types use
shape (p,p,k); the tied covariance is repeated for each component. Output
weights sum to one, and responsibilities have shape (n,k).

Defaults are `reg_covar=1e-6` in the input's squared measurement units,
`n_init=5`, `maxiter=300`, `tol=1e-6` (absolute change in average observed
log likelihood), and a fixed seed if omitted. The seed is used by a private
Park–Miller RNG; fitting does not modify the Fortran intrinsic RNG state.
Each start uses k-means++ initialization followed by up to 30 Lloyd steps.
Empty hard clusters are filled by moving a point from a cluster with more
than one point. A soft EM start that loses a component or has a nonpositive-
definite covariance is rejected. The final valid start with the greatest
observed likelihood is returned, even if it exhausted its iteration budget.
Multiple starts are not a guarantee of a global optimum.

For controlled initialization, provide all three `means_init(k,p)`,
`covariances_init(p,p,k)` and `weights_init(k)`; the latter must be strictly
positive and are normalized. The covariance matrices must be positive
definite and exactly obey the chosen structure (identical across components
for tied, zero off-diagonals for diagonal, and equal diagonals for spherical).
This mode uses one start, and `n_init` must be absent or one. Set `maxiter=0`
to evaluate the initialization without EM updates.

## Estimation

For a component j, let r(i,j) denote its posterior probability at observation
i. EM alternates between log-sum-exp normalization of component log densities
and the following M-step:

- Effective count: N_j = sum_i r(i,j).
- Mixing weight: pi_j = N_j/n.
- Mean: mu_j = sum_i r(i,j)*x_i / N_j.
- Full covariance: S_j = sum_i r(i,j)*(x_i-mu_j)*(x_i-mu_j)' / N_j.
- Diagonal covariance: retain only the diagonal of S_j.
- Tied covariance: sum_j pi_j*S_j, common to all components.
- Spherical covariance: trace(S_j)/p times the identity.

A nonnegative `reg_covar` is added to each updated covariance diagonal,
including at automatic initialization. This follows scikit-learn's additive
regularization convention; it is not an exact M-step of the unpenalized
likelihood. In particular, likelihood monotonicity is not guaranteed with
positive regularization. With zero regularization the likelihood must not
materially decrease. A Gaussian mixture with unconstrained covariances can
have unbounded likelihood, so positive regularization is usually appropriate.
The code translates and rescales by one common scalar internally to avoid
unnecessary overflow and preserve the spherical constraint. Component log
probabilities reuse scaled Cholesky decompositions from `mvnormal`. No
explicit inverse is needed. Extremely disparate feature scales and values
whose centered differences or covariance matrices cannot be represented
may require manual rescaling before fitting.

## Model selection, prediction and diagnostics

`gaussian_mixture_select(x,counts,covariance_type,criterion,reg_covar,n_init,
maxiter,tol,seed)` tries each supplied positive component count in order.
Criterion is `'bic'` (default) or `'aic'`. Only converged fits are eligible
for selection; the result includes candidate AIC, BIC, log likelihoods and
fit statuses, the selected component count (zero if none), and the best
model. AIC and BIC use the usual nominal Gaussian-mixture parameter counts
including k-1 free mixing weights, k*p means and the covariance degrees of
freedom appropriate to the structure. These are conventional plug-in
criteria, even with regularization; mixture singularities and boundary
parameters mean they are not exact finite-sample model selection guarantees.

`gaussian_mixture_results` contains `status`, `converged`, `iterations`,
`loglike`, `aic`, `bic`, `nparams`, `weights`, `means`, `covariances`,
`responsibilities`, `labels`, `best_start`, `successful_starts`,
`start_status`, `start_loglike` and `loglike_history`. Histories include the
initialization. Successful starts are those with a valid final iterate,
including budget-exhausted starts. Labels are arbitrary up to permutation.
Treat the public fitted parameter arrays and dimensions as read-only because
component factorizations are cached privately.

- `valid()` indicates that there is a usable fitted model.
- `score_samples(xnew)` returns the mixture log density of each row.
- `predict_proba(xnew)` returns posterior probabilities for every component.
- `predict(xnew)` returns maximum-posterior labels (one-based).
- `rvs(draws,status,labels)` generates draws using the intrinsic RNG;
  optional `labels` gives the sampled components. Use `random_seed` to
  control sampling independently of the fit's seed.

Status codes: `gmmix_success=0` (converged), `gmmix_budget=1` (iteration
budget exhausted; a valid fit may still be available), `gmmix_invalid=2`
(invalid input), and `gmmix_singular=3` (no valid start or unrepresentable
covariance). Invalid prediction inputs return NaNs or zero labels. A query
batch that contains a nonfinite value or an unrepresentably small density
for every component at any row is rejected as a whole.

The implementation currently uses dense covariance arrays and generic
multivariate Gaussian factorizations for all four structures. It does not
exploit diagonal/spherical structure for asymptotically faster prediction.
Memory includes O(n*k) responsibilities and O(k*p^2) component storage;
component likelihood evaluation costs up to O(n*k*p^2) per iteration.
Observation weights, missing values, covariance priors and parameter standard
errors are not implemented in this version.

## Verification

`tools/generate_gaussian_mixture_reference.py` generates a fixture using
independent NumPy/SciPy EM and scikit-learn `GaussianMixture` (1.8.0) with the
same explicit starting weights, means and covariances. The 72 cases cover
one to four dimensions, one to three components, all covariance types and
three regularization levels. Scikit-learn's stopping order can produce one
additional EM update; the maximum scaled difference from the independent
EM reference is 8.33322e-6. The Fortran implementation matched the independent
reference on iteration counts, parameters, training and new-point
probabilities, log densities, likelihood histories, classifications and
AIC/BIC: 49,837 scalar checks, maximum scaled discrepancy 8.72006e-15.

Additional tests cover zero-iteration fits, deterministic multistart
initialization, RNG isolation, one-component Gaussian MLE equivalence,
AIC/BIC selection, unregularized likelihood monotonicity, invalid inputs,
singular and constant samples, regularization, unit rescaling by 1e100,
and 80,000 simulated draws. Across 49,883 counted numerical checks the
maximum scaled discrepancy was 1.30892e-13. The example selects three
components by BIC for simulated Gaussian data with three components.

`python tools/verify_gaussian_mixture_gfortran.py --all --jobs 4` compiles
and runs the test and example and checks the full source tree. Add
`--regressions` to check selected related earlier runtime suites (older
omitted fixtures may need to be restored or regenerated). GNU Fortran 14.2
with runtime checking enabled compiled or reused 227 library units and 637
test/example sources. FPM was not available. Six earlier runtime regression suites passed
(elliptical fitting, elliptical distributions, multivariate probability,
multivariate covariance, multivariate mean and copulas). The linker emitted
a pre-existing executable-stack warning. The reduced archive preserves all
files in the v0.305.0 reduced archive; older omitted reference fixtures
remain listed in OMITTED_PREVIOUS_FIXTURES.txt.

## Suggested next development

Translate `statsmodels.sandbox.tsa.movstat` (`movmean`, `movmoment`, `movvar`,
`movorder`), including lagged, centered and leading rolling windows, stable
rolling variance, efficient order statistics, optional endpoint padding or
partial windows, and column-wise processing. Correct upstream handling of
window boundaries, even window lengths and string order specifications.
