# v0.333.0 — automatic MDD matrix rank selection

Adds `mddm_select_rank`, `mddm_rank_selection`, `lagged_mddm_rank_fit`,
and `mddm_rank_results` to `statsmodels_martingale_difference`, reexported
by `statsmodels`, `statsmodels_tsa`, and `statsmodels_dist_dependence`.
These are independent extensions of statsmodels, not translations of an
existing Python API. The adjacent eigenvalue ratio follows Lee and Shao
(2018), *Martingale Difference Divergence Matrix and Its Application to
Dimension Reduction for Stationary Multivariate Time Series*, JASA 113,
216–229, https://doi.org/10.1080/01621459.2016.1240083. See also the discussion
of the ratio estimator in *Macroeconomic forecasting using factor models
with martingale difference errors*, International Journal of Forecasting,
https://www.sciencedirect.com/science/article/pii/S0169207025000718.
The regularized rule and bootstrap mode are explicit practical extensions,
not claims of implementing a formal rank test from either article.

## API and defaults

```fortran
use statsmodels, only : lagged_mddm_rank_fit, mddm_rank_results, &
    mddm_select_rank, mddm_rank_selection, mdd_success
! y: vector or (n,p) matrix, with observations in rows.
type(mddm_rank_results) :: f
type(mddm_rank_selection) :: s
f = lagged_mddm_rank_fit(y, max_lag=3, max_rank=2)
f = lagged_mddm_rank_fit(y, max_lag=3, max_rank=2, &
    method='regularized', ridge=0.01_dp, nboot=99, &
    block_length=12, seed=12345, bootstrap_select=.true.)
if (f%status == mdd_success) then
    print *, f%selected_rank, f%fit%loadings
    print *, f%bootstrap_frequency  ! allocated only when nboot > 0
    s = mddm_select_rank(f%fit%scaled_eigenvalues)
end if
```

`mddm_select_rank(eigenvalues,max_rank,method,ridge,rtol)` requires a
nonempty finite nonnegative spectrum in descending order. All other
arguments are optional. Let p be its length and let L_i = lambda_i/lambda_1
for a nonzero spectrum. Choose the smallest minimizer of

    (L_(i+1) + delta) / (L_i + delta),   1 <= i <= R, L_i > rtol.

For `method='ratio'` (default), delta=0. For `method='regularized'`, delta
is strictly positive and at most 1; the standalone default is 0.001.
`max_rank=R` defaults to p-1 when p>1, and must be in [1,p-1]. There is no
unique published default for R; choosing a smaller cap may be appropriate
when trailing eigenvalues are dominated by estimation noise. `rtol` defaults
to 64*epsilon*p and must be finite in [0,1). The threshold excludes numerical
null denominators, not statistically insignificant eigenvalues. No division
is performed on an all-zero spectrum, for which the selected and numerical
ranks are zero. For p=1, R must be 1; a positive spectrum returns 1 without
computing a ratio. Positive multivariate spectra only permit interior ranks:
these methods cannot distinguish a population rank-zero or full-rank model
from a noisy nonzero spectrum. In particular, p=2 permits only rank 1 for a
positive spectrum. Use the existing `lagged_mddm_fit` with a specified
component count when zero or full rank is desired. The regularized method
can suppress unreliable drops at very small eigenvalues, but neither the
ridge nor the candidate cap is a significance threshold.

`mddm_rank_selection` stores `rank`, `numerical_rank`, `dimension`,
`max_rank`, `method`, `ridge`, `rtol`, `relative_eigenvalues`, `ratios`,
`eligible` and `minimum_ratio`. Ratios are indexed by the candidate rank;
ineligible ratios and the minimum when there are no candidates are NaN.
Ratios and eigenvalue normalization use the input spectrum's relative
scale. For an existing MDDM result, prefer `scaled_eigenvalues` to the
physical `eigenvalues`, which may have underflowed or overflowed.

`lagged_mddm_rank_fit` accepts vector and matrix series with the same data,
lag alignment, joint mode, rtol, resource limits, and status conventions as
v0.332.0 `lagged_mddm_fit`. The optional rank arguments are passed through
to the selector. The wrapper's default ridge for `method='regularized'` is
1/sqrt(n-max_lag), a sample-size-dependent heuristic rather than a published
optimal tuning rule. `ridge` overrides this default. `fit` in the result
is the original full-sample lagged fit with loadings and scores partitioned
at `selected_rank`. The underlying eigensystem and numerical rank are not
changed. No existing calling convention or default has been changed.

## Bootstrap diagnostics

With `nboot=0` (default), only point selection is performed. For nboot>0,
resample the entire vector series using independently drawn circular blocks
of length `block_length`, truncated at n observations. Each block starts
uniformly at one of n rows, wraps around at the end, and preserves the
contemporaneous vector. Recompute the complete MDDM and rank rule on each
replicate. The default block length is min(n-1,max(2*max_lag+1,ceil(n**(1/3))));
valid lengths satisfy max_lag < block_length < n. All draws use the same
selection settings and a local Park–Miller random-number stream with
seed in [1,2147483646], default 12345. The RNG is not shared with other
library calls. The result records `point_rank`, `selected_rank`,
`bootstrap_mode` (-1 if no draws), `bootstrap_ranks`, `bootstrap_counts(0:p)`,
`bootstrap_frequency(0:p)`, `completed_bootstrap`, `nboot`, `block_length`,
`seed` and `bootstrap_select`. Ties for the mode select the smaller rank.
If `bootstrap_select=.true.`, use the mode; otherwise the point rank
remains the selected rank. The frequencies and mode describe bootstrap
stability, not p-values, posterior probabilities, or calibrated confidence
sets for the true rank. Circular resampling creates artificial lag pairs at
block boundaries and the series wrap; choose blocks long relative to the
largest lag, subject to having enough blocks. This can be sensitive to the
block length, especially with high persistence or weakly separated factors.
The mode is an optional heuristic; formal constrained-null rank tests and
statistical identification of endpoint ranks are not implemented.

The spectrum selector is O(p) time and memory. The wrapper makes one
full-sample decomposition and one per bootstrap replicate, retaining only
one replicate at a time. No external libraries beyond the existing portable
Jacobi eigensolver are required. The existing MDDM work and memory limits
apply per fit. With bootstrapping the wrapper also limits nboot to 100,000
and estimated total work (including an n*p^2+p^3 term per replicate) to
300 million. Work limits are safeguards, not theoretical guarantees about
wall-clock time. Excessive requests return `mdd_budget`; invalid parameters
return `mdd_invalid`; other failures propagate the underlying status.
Check status before using the returned arrays. For large problems use point
selection or fewer draws/lags, or a smaller-dimensional series.

## Verification

```text
python tools/generate_mddm_rank_reference.py
python tools/verify_mddm_rank_gfortran.py --all --regressions --jobs 4
fpm run --example mddm_rank_example
```

Independent NumPy references use dense Euclidean distance matrices and
`numpy.linalg.eigvalsh`, not the Fortran accumulation or eigensolver.
The checked GNU Fortran 14.2 build passes 123 standalone spectrum cases,
86 time-series cases, 1,420 exact seeded bootstrap rank comparisons, and
5,094 numerical and validation checks. Maximum scaled discrepancy is
4.66294e-15. The optimized `-O3 -march=native` build passes the same suite
(maximum discrepancy 4.10783e-15). Tests cover zeros, repeated eigenvalues,
small denominators, restricted rank ranges, custom ridges, extreme scales,
rank-deficient series, both lag constructions, mode selection, default
parameters, invalid input, resource limits and reconstruction of centered
observations. Four test cases select a different rank using the bootstrap
mode. The integrated example recovers the normalized (1,2,-1) direction
and rank one in all 99 bootstrap draws, and exercises all three public
module paths.

The integrated checked build passed (`-std=f2018 -Werror=implicit-interface
-fcheck=all`): 247 library units and 691 test/example sources compile, with
unchanged compilation units reused from the verified v0.332.0 build. All
15 preceding runtime regression suites passed. Existing unrelated GNU
linker executable-stack warnings remain. FPM was not available.

## Suggested next development

Implement partial martingale difference correlation as developed by Park,
Shao and Yao (2015), with U-centered projections for multivariate control
variables, signed bias-corrected estimates, degeneracy handling and carefully
documented resampling inference. Continue with volatility MDD matrices and
multivariate volatility dimension reduction thereafter. Formal rank tests
for composite null hypotheses and statistical endpoint rank selection are
separate potential extensions to the current rank-selection API.
