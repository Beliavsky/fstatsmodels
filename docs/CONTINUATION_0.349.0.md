# v0.349.0 — deterministic minimum covariance determinant (DetMCD)

## Scope and provenance

Numerical translation of `statsmodels.robust.covariance.CovDetMCD` introduced in
statsmodels 0.15.0, with the corrected Mahalanobis starting-set ranking and
log-determinant selection described in the newer development source. This is an
upstream algorithm, not a supplementary extension.

- https://www.statsmodels.org/dev/_modules/statsmodels/robust/covariance.html
- https://www.statsmodels.org/dev/generated/statsmodels.robust.covariance.CovDetMCD.fit.html
- https://www.statsmodels.org/devel/release/index.html
- Hubert, Rousseeuw and Verdonck (2012), A Deterministic Algorithm for Robust
  Location and Scatter, JCGS 21, 618–637. DOI: 10.1080/10618600.2012.672100.
- Maronna and Zamar (2002), Robust Estimates of Location and Dispersion for
  High-Dimensional Datasets, Technometrics 44, 307–317.

`src/robust_covariance.f90` is an independent Fortran implementation based on
those published algorithms and the upstream Python algorithm structure. The
statsmodels BSD-3-Clause license is retained in `licenses/`.

## API

```fortran
use statsmodels, only: cov_det_mcd, cov_det_mcd_results, detcov_success

type(cov_det_mcd_results) :: fit
fit = cov_det_mcd(x, h=60, h_start=55, reweight=.true., trim_frac=0.975_dp)
if (fit%status == detcov_success) then
    print *, fit%mean, fit%cov
    print *, fit%mahalanobis, fit%inlier
end if
```

`x` is an n-by-p matrix (rows are observations), or a rank-1 vector. Optional
arguments: `h` (default floor((n+p+1)/2)), `h_start` (default max(floor(n/2)+1,p+1)),
`reweight` (default true), `trim_frac` (default 0.975), `maxiter` (100), and
`maxiter_step` (100). Require `p < h,h_start <= n`, positive iteration limits,
finite data, positive marginal MAD scales, and 1 <= p <= 128. `trim_frac` must
be in (0,1). No missing-data omission. If `maxiter_step < maxiter`, the best
candidate is refined for at most `maxiter` additional steps, as in upstream.

Results:

- `mean`, `cov`: final location and covariance (normal consistency corrected).
- `raw_mean`, `raw_cov`: location and corrected covariance before reweighting.
- `subset_cov`: uncorrected sample covariance (ddof=1) of selected `h` rows.
- `subset`: selected row indices (one-based); `inlier`: final logical mask.
  If not reweighting, the mask denotes the raw selected subset.
- `mahalanobis_raw`, `mahalanobis`: squared distances under corrected raw and
  final estimates; `raw_factor`, `reweight_factor`: consistency multipliers.
- `start_indices`: initial h_start-by-number-of-candidates row indices;
  `start_methods`, `start_valid`, `start_iterations`, `logdet_all`, `idx_best`:
  per-candidate and best-candidate diagnostics. `start_valid` refers to a valid
  completed candidate fit; invalid log determinant slots use `huge(1.0_dp)`.
- `logdet_subset`: uncorrected covariance log determinant, in original units.
- `tmean`, `tscale`: marginal median and normalized MAD of original data.
- `converged`, `iterations`: whether the chosen subset stabilized and its
  completed C-step count (including optional best-candidate refinement).
- `status`: 0 success, 1 invalid input, 2 numerical singularity/exact fit,
  3 numerical range/failure. Iteration exhaustion returns the valid estimate
  with `converged=.false.`; check this flag if convergence is required.

`coef_normalize_cov_truncated(frac,k_vars)` is also public and returns
`frac / F_chi2(k_vars+2)(Q_chi2(k_vars)(frac))`; full fraction gives 1.

## Algorithm and implementation differences

Columnwise median/MAD standardization is followed by 22 multivariate starting
covariance matrices: four radial trimming proportions, each with sample
covariance, Ledoit–Wolf shrinkage, and their respective iterated median-trimmed
variants; raw and reweighted OGK; tanh correlation; spatial signs; Spearman
correlation; and Gaussian-rank correlation. For one variable the two upstream
starting subsets are based on absolute centered residuals and equal-tail trimming.
Each multivariate starting matrix supplies an orthogonal basis, whose coordinates
are MAD-scaled and whitened; distances from the whitened marginal medians select
the initial subset. C-steps alternate unbiased subset covariance/location and
selection of the h smallest squared Mahalanobis distances. Compare log determinants
rather than raw determinants to avoid overflow/underflow in the criterion. After
raw consistency correction, reweighting uses the median-distance-scaled chi-square
cutoff, then the theoretical probability-based correction as in statsmodels.

All C-steps run in standardized coordinates and convergence requires unchanged
subsets, not upstream's absolute covariance-change tolerance. Ties are resolved
by observation order and the first numerically tied candidate is selected. The
covariance distances are evaluated using a diagonally scaled Cholesky factor,
without explicit inversion. Singular starting candidates are skipped, unless a
singular candidate contains at least h rows or an actual h-row evaluation subset
is singular, in which case the fit returns an exact-fit/singularity error. This
is a conservative numerical rule rather than upstream's pseudoinverse treatment
of singular starting matrices. Small invalid intermediate covariance starts
are skipped. Equal eigenvalues may produce different valid starting bases on
different eigensolvers. These choices can change individual starting subsets
or local optima; bit-for-bit upstream parity is not claimed. Custom Python
`mean_func`, `scale_func`, and `options_start` callbacks are not translated.
The algorithm is deterministic but is not a guaranteed global MCD optimizer.

Prescaling protects against overflow in subtraction and handles a wide range of
variable units; inputs with normalized magnitudes above 1e50, unrepresentable
covariances, or zero MAD are rejected. The p<=128 safeguard reflects the cost of
Jacobi eigendecompositions and pairwise robust scales. No new external dependency.

## Verification

- GNU Fortran 14.2 checked and optimized standalone builds pass all 96 independent
  datasets and 29,013 numerical/validation checks each. Maximum scaled errors
  1.8179e-14 (checked) and 9.6512e-15 (optimized). Tests include individual
  candidate validity/log determinants, raw/final means and covariance, distances,
  masks, vector/matrix equivalence, p=1–16, full-sample h, iteration limits,
  scale extremes, exact-fit rejection, small samples and a 100,000-row scalar case.
- References use independent NumPy/SciPy calculations and statsmodels 0.14.6
  MAD, following the newer upstream source formulas. The newer Python
  CovDetMCD class was not executed directly (installed version 0.14.6).
- The new module and umbrella module were rebuilt and the example linked against
  the prior verified library objects. All ten planted outliers were excluded.
  Three prior regression suites passed: robust scale (80 datasets), correlation
  tools (365 cases), empirical histogram (112 rank cases, 72 histograms).
  FPM unavailable; full library clean build and full earlier suite not rerun.
  Existing executable-stack linker warning from conditional.o is unrelated.

Reproduce new tests from the repository root with
`bash tools/verify_detmcd_gfortran.sh`. Regenerate the fixture with
`python tools/generate_detmcd_reference.py` (NumPy, SciPy and statsmodels needed
only for reference generation).

Next: translate deterministic S covariance (`CovDetS`) as the foundation for
`CovDetMM`, then deterministic resistant regression (`RLMDetS`, `RLMDetSMM`).
Supplementary extensions remain deferred.
