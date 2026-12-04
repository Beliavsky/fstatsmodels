# Continuation 0.336.0 — Cumulative volatility MDD matrices and PVCA

This snapshot extends v0.335.0 with `lagged_vmddm_fit` and
`lagged_vmddm_results`. It is an independent statistical extension of
statsmodels, not a direct translation of an existing Python API.

## Definition and interpretation

Lee, C. E. and Shao, X. (2020). Volatility Martingale Difference Divergence
Matrix and Its Application to Dimension Reduction for Multivariate Volatility.
*Journal of Business & Economic Statistics*, 38(1), 80–92.
https://doi.org/10.1080/07350015.2018.1458621
See also Lee (2017), dissertation chapter 3, sections 3.2.2–3.2.3:
https://www.ideals.illinois.edu/items/103489/bitstreams/328897/data.pdf

For a multivariate zero-conditional-mean time series Y(t), the published
cumulative matrix at maximum lag K is

    V(K) = sum_{k=1}^K VMDDM(Y(t) | Y(t-k)).

Its leading eigenspace summarizes conditional second-moment dependence on
individual lags. The implementation also provides a joint-lag extension
that uses a single VMDDM with the concatenated vector of lags 1 through K
as its conditioning variable. The two estimands differ when dependence
involves interactions between lags. Joint conditioning is not an alternative
calculation of the same cumulative pairwise matrix.

For each aligned sample of size N, the finite-sample VMDDM convention is
identical to v0.335.0 (see `docs/CONTINUATION_0.335.0.md`):

    B_i = r_i r_i^T - mean_j(r_j r_j^T)
    V = -sum_{i,j} ||x_i-x_j|| B_i B_j^T / N^2.

Pairwise terms use N=n-k, where k is the current lag. Joint conditioning
uses N=n-K. The matrices are unweighted (a sum, not a mean), and each
uses the aligned sample's mean outer product. With `center=.true.`, the
full-series mean is removed once, before constructing all lag terms and
computing scores. It is deliberately not re-estimated separately at each
lag. The default `center=.false.` uses the supplied residuals as-is.
Distances are Euclidean in the supplied units. No standardization,
whitening, conditional mean model or GARCH model is fitted here.

If conditional means vary, the statistic measures second-moment rather
than covariance dependence. A constant sample mean subtraction cannot
remove time-varying conditional means; supply suitably modeled residuals
when studying conditional variance. A population null direction of VMDDM
requires the conditional cross-covariances with *all* original response
coordinates to be constant, not just its own projected variance. Thus the
complement is not automatically a set of statistically proven conditionally
homoscedastic factors; small sample eigenvalues and finite-lag conditioning
need careful interpretation.

## API

```fortran
use statsmodels, only : lagged_vmddm_fit, lagged_vmddm_results, mdd_success
type(lagged_vmddm_results) :: fit

fit = lagged_vmddm_fit(y, max_lag=5, rank_method='ratio')
if (fit%status == mdd_success) then
    print *, fit%n_components, fit%eigenvalues
    print *, fit%loadings, fit%scores
    print *, fit%remainder_loadings, fit%remainder_scores
end if
```

The same API is exported by `statsmodels_tsa`, `statsmodels_dist_dependence`
and the implementation module `statsmodels_martingale_difference`. The
first argument accepts a scalar series y(:) or a matrix y(:,:) with
observations in rows. At least three observations and one response column
are required. `max_lag` must be in [1,n-2]. Observations must be finite.

Options (after y and max_lag):

- `n_components`: a fixed retained dimension from 0 to p. If supplied,
  the default rank method is `fixed`.
- `joint`: false by default (sum of pairwise matrices); true uses a single
  joint-lag matrix.
- `center`: false by default; true removes the full-series sample mean
  once, in scaled units, as described above.
- `rank_method`: `numerical` by default if `n_components` is absent;
  `ratio` for the published adjacent eigenvalue-ratio method;
  `regularized` for a relative-ridge variant; `fixed` requires a supplied
  `n_components`. A fixed count cannot be combined with another method.
- `max_rank`: optional upper bound for ratio methods. Default p-1 when
  p>1 and 1 for a scalar series. Cannot be supplied with fixed/numerical
  selection.
- `ridge`: relative ridge for regularized ratios (default 0.001, in (0,1]);
  zero is allowed only with unregularized ratios. This argument is only
  available with ratio methods.
- `rtol`: relative numerical rank tolerance, in [0,1); default
  `64*epsilon(1.0_dp)*p`.

The ratio options reuse the v0.333.0 `mddm_select_rank` implementation.
With descending eigenvalues lambda_j, form the normalized spectrum
q_j=lambda_j/lambda_1. Minimize (q_(j+1)+ridge)/(q_j+ridge) over eligible
interior j up to max_rank, skipping denominators at or below rtol.
Ties select the smallest index. A zero spectrum returns rank zero, a
nonzero scalar spectrum returns rank one. In a nonzero multivariate
spectrum the interior ratio rule cannot establish zero or full population
rank. The numerical rank is not a statistical hypothesis test either.
The ratio method can retain fewer directions than the numerical rank.
Bootstrap stability and formal statistical rank inference are not included
in this VMDDM routine.

## Result fields

`lagged_vmddm_results` extends `lagged_mddm_results` and therefore
`mddm_results`. On success:

- `status` is `mdd_success`; `nobs` is the full series length, `nresponse`
  is p, `max_lag` is K, `joint` and `centered` describe the choices.
- `nterms` is K or 1; `term_nobs` contains the aligned sample sizes;
  `ndim` is p for pairwise conditioning or K*p for joint conditioning.
- `matrix`, `eigenvalues`, `eigenvectors` are the cumulative (or joint)
  VMDDM and its full eigensystem in descending order. Eigenvectors are
  orthonormal, and signs are normalized deterministically. Repeated
  eigenvalues do not define a unique individual basis.
- `rank` is numerical rank. `n_components` is the selected dimension;
  `rank_method` records the selection method. `selection` contains a
  complete `mddm_rank_selection` result for ratio methods only.
- `loadings`, `scores` hold the leading directions and the projection of
  the full residual series. `remainder_loadings`, `remainder_scores` hold
  the remaining directions and projections, including zero-width arrays
  for empty subspaces. Together they reconstruct the supplied residual
  series (or full-series centered values).
- `term_matrices(:,:,j)` gives each lag term in original units.
  `scaled_term_matrices` and `scaled_matrix` share `scale_exponent`, so
  their sum is valid in scaled units and the original-unit matrix is
  `scale(scaled_matrix,scale_exponent)` when representable. The same
  convention applies to `scaled_eigenvalues`. `units_overflow` signals
  NaN outputs from original-unit overflow. Underflow may yield zeros
  without setting this flag; use scaled outputs for extreme magnitudes.
- `used_sort` is true if scalar conditioning used the sorted algorithm
  (p=1 for pairwise, K*p=1 for joint).

## Algorithm and limitations

The existing VMDDM kernel uses sorted cumulative outer-product sums for
scalar conditioning and a factored pairwise-distance sweep otherwise.
Each nonzero term is normalized by its actual maximum magnitude and
accumulated on a common power-of-two scale. This avoids losing an entire
cumulative matrix to overflow/underflow; relative contributions smaller
than binary64 resolution can still be lost. Multiplying the entire series
by c changes the VMDDM by |c|^5. The code reuses the shared symmetric Jacobi
eigensolver and never forms an N by N distance matrix.

For fixed p, the scalar pairwise path is O(sum_k (n-k) log(n-k)); general
conditioning with q columns requires O(N^2*(q+p^2)+N*p^3) work per term.
Memory is linear in N for fixed p and q, plus the retained term matrices
and scores. Deterministic resource limits bound p at 128, approximate
working element counts and stored term elements at ten million each,
and total estimated matrix/distance work at 200 million. Large multivariate
samples or joint lag sets can return `mdd_budget`; invalid input returns
`mdd_invalid` and eigensolver failure returns `mdd_eigen_failure`.
The estimates can be weakly identified, especially with nearly constant
second moments or many conditioning dimensions. See the numerical caveats
in the v0.335.0 documentation.

## Verification

```sh
python tools/generate_lagged_vmddm_reference.py
python tools/verify_lagged_vmddm_gfortran.py --all --regressions --jobs 4
fpm run --example lagged_vmddm_example
```

The NumPy reference independently constructs each aligned distance matrix
and centered outer-product matrix, then contracts their columns, using
long-double arithmetic when available. It compares each lag contribution,
the cumulative matrix, eigenvalues, numerical and ratio selection, and
score projections. Tests include 178 datasets (44 fixed, 44 numerical,
46 ratio and 44 regularized cases), vector and matrix interfaces, joint
conditioning, ties, constant outer products, rank-one signals, large
locations, near-constant second moments, extreme units, invalid arguments,
rotation equivariance, and a 100,001-observation exact scalar example.
Both checked and optimized GNU Fortran 14.2 builds pass 3,965 checks, with
maximum scaled discrepancy 1.39582e-12. The integrated example checks the
three public exports and recovers a known rank-one loading direction.
The integrated checked build compiled all 247 library units and 697
test/example sources, reusing unchanged units from v0.335.0. All 18
selected previous runtime regression suites passed. The optimized
lagged VMDDM suite used `-O3 -march=native`. FPM was unavailable;
preexisting unrelated GNU linker executable-stack warnings remain.

## Next development

Implement the vectorized volatility MDD matrix (vecVMDDM) and its
cumulative version for estimation of conditionally uncorrelated components
(CUC) as described in section 3.3 of Lee's dissertation and the Lee–Shao
(2020) paper. The goal is simultaneous approximate diagonalization of
conditional covariance matrices after whitening, distinct from PVCA's
separation of directions with varying and constant second moments.
