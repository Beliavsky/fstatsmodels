# v0.351.0 — deterministic robust MM covariance (CovDetMM)

## Scope and provenance

Core numerical translation of `statsmodels.robust.covariance.CovDetMM` from
statsmodels 0.15+, including the corrected breakdown-point selection in the
newer development implementation. Not a supplementary extension.

- https://www.statsmodels.org/stable/generated/statsmodels.robust.covariance.CovDetMM.html
- https://www.statsmodels.org/dev/_modules/statsmodels/robust/covariance.html
- Hubert, Rousseeuw, Vanpaemel and Verdonck (2015), The DetS and DetMM
  Estimators for Multivariate Location and Scatter, Computational Statistics
  & Data Analysis 81, 64–75. DOI: 10.1016/j.csda.2014.07.013.

## API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: cov_det_mm, cov_det_mm_results, detcov_success

type(cov_det_mm_results) :: fit
fit = cov_det_mm(x, breakdown_point=0.5_dp, efficiency=0.95_dp)
if (fit%status == detcov_success) then
    print *, fit%mean, fit%cov, fit%scale
    print *, fit%converged, fit%initial%converged
end if
```

Inputs: finite real(dp) n-by-p matrix or vector, n>p, 1<=p<=128, positive
marginal MADs and nonsingular feasible starts. `breakdown_point` in (0,0.5]
(default 0.5) controls the first-stage S estimator. `efficiency` defaults
to 0.95; automatic tuning supports the closed interval [0.75,0.999999].
An explicit positive finite `tuning` cutoff overrides `efficiency`, like an
upstream supplied TukeyBiweight instance. Arbitrarily small cutoffs may yield
singular weighted covariance; a custom cutoff smaller than the initial S
cutoff need not preserve the robustness properties of a conventional MM fit.
`maxiter` (100) is the second-stage iteration limit; `tol` (1e-7) is the
standardized-coordinate convergence tolerance for both stages. `h_start`,
`s_maxiter` and `s_maxiter_step` are forwarded to the first-stage S estimator.
The standard DetS defaults apply when those options are absent.

- `detmm_tuning(p,efficiency)` returns a numerically calibrated Tukey cutoff.
- `detmm_location_efficiency(p,tuning)` returns asymptotic *location*
  efficiency under a multivariate normal model, not scatter efficiency.
  The helpers return NaN for invalid inputs or unrepresentable moments.
  For very small custom cutoffs the efficiency diagnostic can be NaN even
  if a fit with that cutoff is possible.
- `fit%initial` contains the full `cov_det_s_results` from stage one.
- `fit%mean`, `%shape`, `%scale`, `%cov`: location, determinant-one shape,
  unchanged S scale, and shape times scale squared, in original units.
- `fit%mahalanobis`: square roots of squared distances computed using the
  actual fitted covariance, not the upstream intermediate shape/scale expression.
- `fit%weights`: final Tukey weights evaluated at those distances.
- `fit%tuning`, `%efficiency`: selected cutoff and its normal location efficiency.
- `fit%initial_rho_mean`, `%rho_mean`: normalized second-stage biweight loss
  before and after M refinement, evaluated with the same cutoff and scale.
- `fit%iterations`, `%converged`: second-stage iteration count and convergence.
  Inspect `fit%initial%converged` separately for first-stage convergence.
- `fit%status`, `%message`: existing detcov status convention. An iteration
  limit returns the available estimate with a false convergence flag; singular
  or invalid problems return nonzero status.

## Numerical method

If R is the radius of a standard p-variate normal observation, the radial
Tukey weight is w(R)=(1-R^2/c^2)^2 for R<c and zero otherwise. The asymptotic
location efficiency is E[R^2 w(R)]^2 / (p E[R^2 w(R)^2]). Equivalently, use
T~chi-square(p+2) and compute E[w(sqrt(T))]^2/E[w(sqrt(T))^2]. Truncated
chi-square moments reduce these integrals to regularized incomplete gamma
functions and a short polynomial. Bisection in c inverts this efficiency.
This replaces the limited dimension/efficiency table in the upstream class.

The existing DetS algorithm supplies location, determinant-one shape and
scale. The new stage keeps that scale fixed while iterating weighted location
and determinant-normalized weighted covariance. Standardized coordinates and
Cholesky distances are reused. The original S APIs and defaults are unchanged;
no round-trip through the original-scale first-stage output is needed for the
MM refinement. The final estimates can differ from Python due to the previous
S-scale root-solver change, continuous tuning rather than rounded tabular
values, and the standardized convergence criterion. Custom norm callbacks
and formal covariance inference remain outside this core implementation.

## Verification

GNU Fortran 14.2, strict explicit interfaces, checked (-O0 -fcheck=all,no-array-temps)
and optimized (-O3 -march=native) builds:

- 90 independent chi-square quadrature/Brent tuning cases (dimensions 1–128).
- 54 dense NumPy MM references initialized from the independently generated
  DetS fixture; contaminated and clean samples, custom cutoffs, different
  S breakdowns, constrained iteration limits, unequal units, scales 1e-100
  and 1e100, and vector/matrix agreement.
- 12,154 numerical and validation checks passed in each build; maximum scaled
  discrepancy 4.39706227e-9 (cutoff near efficiency 0.999999, where inversion is
  ill-conditioned). S scales remain exactly fixed and second-stage losses are
  nonincreasing in the tested datasets.
- A 100,000-observation univariate case passed, as did invalid/collinear cases.
- Previous DetS and DetMCD suites passed in both checked and optimized builds
  (54/12,994 and 96/29,013 datasets/checks respectively).
- The umbrella module was rebuilt against previous verified dependency modules;
  the new integrated example ran and rejected all ten planted outliers.

Reproduce the new tests from the repository root:

```sh
python tools/generate_detmm_reference.py
bash tools/verify_detmm_gfortran.sh
```

The generator uses the existing `test/data/dets_reference.txt` fixture. To
regenerate that first-stage fixture, use `tools/generate_dets_reference.py`.
The newer Python CovDetMM class was not directly executed (installed
statsmodels 0.14.6); the numerical references implement its defining
fixed-scale update with independent SciPy quadrature and NumPy solves.
FPM is unavailable in the verification environment, and a clean full-library
build and the complete earlier test suite were not rerun.

## Next development

Translate the upstream deterministic robust regression `RLMDetS`, reusing
robust scale and deterministic-start infrastructure where appropriate, then
`RLMDetSMM`. Supplementary extensions remain deferred.
