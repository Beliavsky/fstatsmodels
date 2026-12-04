# v0.350.0 — deterministic robust S covariance (CovDetS)

## Scope and provenance

Core numerical translation of `statsmodels.robust.covariance.CovDetS` from
statsmodels 0.15+, including the corrected breakdown-point tuning documented
in the 0.15.1 development source. Not a supplementary extension.

- https://www.statsmodels.org/devel/generated/statsmodels.robust.covariance.CovDetS.html
- https://www.statsmodels.org/dev/_modules/statsmodels/robust/covariance.html
- Hubert, Rousseeuw, Vanpaemel and Verdonck (2015), The DetS and DetMM
  Estimators for Multivariate Location and Scatter, Computational Statistics
  & Data Analysis 81, 64–75. DOI: 10.1016/j.csda.2014.07.013.

## API

```fortran
use statsmodels, only: cov_det_s, cov_det_s_results, detcov_success, dets_tuning

type(cov_det_s_results) :: fit
fit = cov_det_s(x, breakdown_point=0.5_dp, maxiter=100, maxiter_step=5)
if (fit%status == detcov_success) then
    print *, fit%mean, fit%cov, fit%scale
    print *, fit%converged, fit%rho_mean
end if
```

`x` is an n-by-p real(dp) matrix or rank-1 vector. Require finite observations,
n>p, 1<=p<=128, and positive marginal MADs. Options: `breakdown_point` in
(0,0.5] (default 0.5), `h_start` (default max(floor(n/2)+1,p+1)), `maxiter`
(100), `maxiter_step` (5), and `tol` (1e-7). Starting candidate iteration limits
are capped by maxiter; when maxiter_step < maxiter and the winning start has
not converged, it receives up to maxiter additional iterations. Both iteration
limits must be positive, with p < h_start <= n. `dets_tuning(p,breakdown_point)`
returns the normal-consistent Tukey biweight cutoff (NaN on invalid input).

Result fields:

- `mean`, `shape`, `scale`, `cov`: location, determinant-one scatter, positive
  scalar scale, covariance (= shape * scale**2), all in original units.
- `mahalanobis`: distances (square roots of squared Mahalanobis distances)
  calculated under the final covariance; `weights`: Tukey biweight weights.
- `tuning`, `breakdown_point`, `rho_mean`: tuning cutoff, target and achieved
  normalized mean rho (should equal breakdown_point to numerical accuracy).
- `start_indices`, `start_methods`, `start_valid`, `start_iterations`,
  `scale_all`, `idx_best`: starting-set diagnostics. Indices are one-based;
  invalid scale slots are huge(1.0_dp). `scale_all` is before final refinement.
- `tmean`, `tscale`: marginal medians and MADs used for standardization.
- `iterations`, `converged`, `method`, `status`, `message`: convergence and
  validity diagnostics. Iteration exhaustion returns a valid estimate with
  converged=false. Status constants are shared with CovDetMCD: 0 success,
  1 invalid input, 2 singular/failed starting solution, 3 numerical range error.

## Numerical method and API differences

The S estimator seeks the smallest scale of a determinant-one shape matrix
subject to the normalized Tukey loss constraint. For squared distance d and
cutoff c, normalized rho is 1-(1-min(d/c^2,1))^3. The tuning constant satisfies
E[rho(D)] = breakdown_point, where D has a chi-square distribution with p
freedom degrees. The Fortran routine calculates truncated moments via regularized
incomplete gamma functions and bisects on the squared cutoff. The normalization
of rho removes the irrelevant factor c^2/6.

The 22 deterministic starting covariance families (two for a scalar variable)
are shared with DetMCD. Starting subsets supply sample mean and covariance,
converted to determinant-one shape and scale. Each candidate iterates weighted
location and scatter updates; the scatter is renormalized by its determinant
root. The scale constraint is solved using safeguarded Newton steps in log
scale squared. This differs from upstream CovM's truncated inner fixed-point
iteration, and gives an accurately feasible scale at each step. The winning
candidate is the one with the smallest scale, with a relative 1e-12 tie
threshold and stable first-index choice. All estimation runs in columnwise
standardized coordinates; the original units are restored including the
geometric mean of the marginal scales. This also makes convergence tolerances
less sensitive to the units of the data.

Mahalanobis output uses the final covariance, consistent with the S-estimator's
standardized distance convention, rather than copying the older CovM return
expression that uses shape divided by scale. The exact scale root, tighter
standardized convergence criterion, tie rule, and Cholesky rejection of
singular candidates can lead to different finite-iteration estimates or local
optima from Python. Global optimality is not guaranteed. Singular candidate
fits are skipped; a returned nonsingular solution is not a certificate against
exact-fit degeneracy. Custom norm/location/scale callbacks and options_start
are not yet implemented. Nonfinite or unrepresentable shapes/covariances are
rejected, as are standardized magnitudes above 1e50. Only Tukey biweight is
supported, as in the upstream initial S fit. No new external dependency.

## Verification

- GNU Fortran 14.2, `-std=f2008 -Werror=implicit-interface` with runtime checks,
  and optimized `-O3 -march=native`: 54 independent reference datasets, 12,994
  numerical/validation checks per build, zero failures. Maximum scaled error
  1.6841e-12 checked; 1.6701e-12 optimized. Tested p=1,2,3,4,6,8; breakdown
  points 0.2, 0.35, 0.5; contaminated and clean inputs, heterogeneous units,
  uniform scales 1e-100 and 1e100, short iteration limits, all starting scales
  and validity, vector/matrix agreement, invalid inputs and singular data.
  The 100,000-observation scalar case passes, including zero outlier weights.
- Independent NumPy/SciPy reference uses dense Cholesky solves, chi-square
  quadrature for tuning, and Brent root solving for the scale constraint. The
  existing independent DetMCD reference supplies the starting-set algorithm.
  Installed statsmodels is 0.14.6 (MAD used); the newer CovDetS class was not
  executed directly. These tests check the translated algorithm and documented
  numerical changes, not bit-for-bit Python parity.
- Existing DetMCD suite: 96 datasets, 29,013 checks, zero failures in each of
  checked and optimized builds. The public umbrella module was rebuilt and the
  example linked using prior verified library objects. The example converged,
  assigned zero weight to all ten planted outliers, and obtained normalized
  mean rho 0.49999999999997852. Existing unrelated executable-stack linker
  warning from conditional.o. FPM unavailable; a clean full-library build and
  the entire earlier regression suite were not rerun.

Run `bash tools/verify_dets_gfortran.sh` from the repository root; regenerate
references with `python tools/generate_dets_reference.py` (NumPy, SciPy and
statsmodels needed for reference generation only).

Next: `CovDetMM`, reusing the deterministic S fit and its fixed-scale weighted
location/shape iteration; then deterministic robust regression. Supplementary
extensions remain deferred.
