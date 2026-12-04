# Continuation 0.342.0 — Simultaneous diagnostic lag selection for MDDM tests

This independent extension adds `mddm_select_lag` and `mddm_lag_selection`
to `statsmodels_martingale_difference`, with re-exports from `statsmodels`,
`statsmodels_tsa` and `statsmodels_dist_dependence`. No new dependencies.
It extends the weighted pairwise tests in Wang, Zhu and Shao (2022),
implemented in versions 0.340.0 and 0.341.0; the pooled-rank selection rule
is an additional procedure, not a direct translation of an existing
Python statsmodels API or a claim that it is in that paper.

## Method

Obtain one successful `lagged_mddm_test` with `known_mean=.true.` and a
positive number of bootstrap draws, or one successful `var_mddm_test` or
`mddm_refit_test` with positive bootstrap draws. The existing routines
retain lag-specific weighted-statistic ingredients for each common
bootstrap draw and for the observation. For lag order h, form

    T_{r,h}^{(b)} = sum_{j=1}^h w_j S_{r,j}^{(b)},
    w_j = (N-j+1)/(N*j^2),

where r=1 denotes the Frobenius norm, r=2 the spectral norm, and b=0
is the observed data, b=1,...,B are synchronized bootstrap replicates.
All orders use the same diagnostic sample fixed by the original maximum
lag and first index, not different sample sizes at each h. The original
lag weights and scaled statistics are used without modification.

Choose a candidate family C of (r,h) pairs in advance. With M=B+1, form
conservative pooled upper-tail ranks for every candidate c and every row:

    R_{bc} = #{a=0,...,B : T_{ac} >= T_{bc}},
    L_b = min_{c in C} R_{bc}.

Near ties use the relative comparison `T_ac >= T_bc*(1-512*epsilon)`.
The marginal p-value is R_{0c}/M. The single-step adjusted p-value is
`#{b:L_b<=R_0c}/M`. The global p-value is `#{b:L_b<=L_0}/M`, i.e. the
minimum adjusted p-value. The observation is included symmetrically in
all ranks and in the calibration. In particular, no p-value is zero.
For exact exchangeable rows this is a conservative randomization
calibration; in the wild-bootstrap setting it is an approximate
bootstrap calibration under the same null and regularity assumptions as
the original tests. The global null is common conditional-mean
specification. The adjustment is not a proof of strong familywise error
control under arbitrary configurations of true and false individual nulls.

Select the pair with smallest observed marginal rank, breaking ties by
smaller lag and then Frobenius before spectral. A pair is returned even
if the global null cannot be rejected. This is diagnostic selection,
not estimation of the true VAR order or of the true dependence horizon.
Using the same draws preserves the dependence among candidate statistics;
no independent resampling per candidate or second bootstrap is necessary.

The cumulative sums cost O(K B R), followed by sorted ranks costing
O(C B log B), with O(B R+C) extra storage (excluding the original fit
and its bootstrap cache). The existing stable index mergesort and a
monotone pointer implement the upper-tail ranks. The global calibration
uses scaled statistics, so physical-unit overflow does not affect p-values.

## API

```fortran
use statsmodels, only : var_mddm_test, mddm_refit_results, &
    mddm_select_lag, mddm_lag_selection, mdd_success

type(mddm_refit_results) :: fit
type(mddm_lag_selection) :: selected
fit = var_mddm_test(y,lags=2,max_lag=10,joint=.false.,nresamples=999,seed=12345)
selected = mddm_select_lag(fit,candidates=[1,2,5,10],norm='both')
if (selected%status == mdd_success) print *, selected%selected_lag, selected%global_pvalue
```

Signature: `mddm_select_lag(fit,candidates,norm)`. `fit` is polymorphic
`class(lagged_mddm_test_results)`; the derived `mddm_refit_results` is also
accepted. `candidates` is an optional nonempty strictly increasing integer
array within `1:fit%max_lag` (defaults to every order). `norm` accepts
`'both'` (default), `'frobenius'` or `'spectral'`. A single candidate and
single norm give the original cumulative bootstrap test, up to near-tie
comparison rounding. Set `joint=.false.` in the original fit to save
work: joint-stacked statistics are not included in this selection family.
The original fit is unchanged and can be reused with a different family
for exploratory analysis; valid confirmatory interpretation requires that
the entire search family be specified before inspecting results.

Results:

- `status`: `mdd_success`, `mdd_invalid` for missing/incomplete draws or
  invalid candidates or norm, `mdd_budget` for excessive work, or the
  upstream failure status. Do not inspect other outputs on failure.
- `lags(:)`, `norms(:)`: candidate lag orders and actual norm indices.
- `selected_lag`, `selected_norm`: selected order and norm index.
- `pvalue(:,:)`, `adjusted_pvalue(:,:)`, `statistic(:,:)`,
  `scaled_statistic(:,:)`: norm index within `norms` first, candidate
  index within `lags` second.
- `global_pvalue`, `global_n_extreme`: adjusted global probability and
  number of bootstrap minima no greater than the observed minimum rank
  (not counting the observation itself).
- `null_min_pvalue(:)`: pooled minimum marginal p-value for each bootstrap
  draw, in original order. These are dependent through the pooled ranks;
  ordinary binomial Monte Carlo standard errors are not provided.
- `first`, `nobs`, `nresamples`, `scale_exponent` and `units_overflow`:
  inherited diagnostic sample and physical unit information. If a physical
  statistic overflows, that element is NaN but the scaled statistic and
  calibration remain usable.

The selector requires all original pairwise lag draws to be present and
finite. At most 1,000,000 draws are allowed, with explicit candidate/draw
and lag/draw work budgets. The original diagnostic fit has its own stricter
problem-size constraints. This procedure does not correct for data-driven
choice of the fitted regression/VAR order, candidate-family selection
outside the specified family, or selection across joint-lag matrices.
No theoretical guarantee of bootstrap uniformity as the family grows
with sample size is asserted. Small B implies coarse p-values.

## Verification

`tools/generate_mddm_lag_selection_reference.py` creates 144 independent
NumPy brute-force pooled-rank reference cases, covering all norm modes,
noncontiguous candidate orders, tied values, near ties, single draws and
scales from 1e-250 to 1e250. `test/test_mddm_lag_selection.f90` checks
statistics, ranks, marginal, adjusted and global p-values, and each
bootstrap minimum. It also checks the original known-mean and refitted
APIs, single-test equivalence, input errors and 100,000-draw tied and
distinct cases. `example/mddm_lag_selection_example.f90` demonstrates
selection with a refitted VAR. Run:

```
python tools/generate_mddm_lag_selection_reference.py
python tools/verify_mddm_lag_selection_gfortran.py --all --regressions --jobs 4
```

## Recommended next development

High-dimensional multivariate generalized spectral tests, with practical
projection-based or memory-bounded kernel computation and calibrated
multivariate conditional-mean tests.
