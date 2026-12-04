# v0.347.0 — Local projections (upstream statsmodels 0.15.0)

## Scope

This release translates the numerical methods of the new stable statsmodels
0.15.0 `statsmodels.tsa.vector_ar.local_proj.LocalProjections` model and its
results. It is an upstream translation, not a proposed supplementary extension.
The existing 0.14.6-based port remains intact. The audit also examines the
published 0.15.0 release notes and selected additions listed in the development
0.16.0 release notes; see `UPSTREAM_TRANSLATION_GAPS.md`.

Sources:

- https://www.statsmodels.org/stable/release/
- https://www.statsmodels.org/stable/_modules/statsmodels/tsa/vector_ar/local_proj.html
- https://www.statsmodels.org/stable/generated/statsmodels.tsa.vector_ar.local_proj.LocalProjectionsResults.html
- Jordà (2005), Estimation and Inference of Impulse Responses by Local
  Projections, American Economic Review 95(1), 161–182.

## API

`local_projections_fit(endog, shock_idx, lags, horizons, exog, trend, nw_lags)`
returns `local_projections_results`. Available from `statsmodels_local_projections`,
`statsmodels`, and `statsmodels_tsa`. Inputs:

- `endog`: real(dp) `(T,p)` or `(T)` for a univariate series; rows must be ordered.
- `shock_idx`: one-based integer column index or integer vector of distinct
  indices (default first column). For a rank-one series use a scalar index.
- `lags`: nonnegative number of lags of every endogenous variable, default 1.
- `horizons`: nonnegative maximum response horizon, default 12.
- `exog`: optional contemporaneous real(dp) controls `(T,k)`; do not duplicate
  deterministic terms. An empty second dimension is allowed.
- `trend`: `n`, `c` (default), or `ct`; the trend is centered on the common sample.
- `nw_lags`: optional nonnegative bandwidth; default for horizon h is
  `max(h, ceiling(4*(max(h,1)/100)**(2/9)))` with real division.

All regressions use the same `nobs=T-lags-horizons` observations. Responses are
`endog(lags+1+h:T-horizons+h,:)`. The shock is contemporaneous and all other
endogenous controls are lagged. Multiple shocks are entered together, not
orthogonalized. As upstream, the coefficient is a one-unit response, not a
one-standard-deviation response. Structural interpretation requires credible
contemporaneous exogeneity.

`fit%irfs(h,i,j)` and `fit%stderr(h,i,j)` have horizon bounds 0:H and one-based
response/shock indices. `fit%shock_idx(j)` records the column for shock j.
`fit%nw_lags(h)`, `fit%nobs`, `fit%rank`, `fit%nregressors`, `fit%lags`, and
`fit%horizons` report diagnostics. `fit%conf_int(alpha)` returns pointwise normal
confidence intervals of shape `(H+1,p,n_shock,2)` (default alpha 0.05), and
`fit%cumulative_effects()` gives cumulative impulse responses. To preserve
zero-based horizon indexing when assigning a function result, preallocate with
lower bound zero and assign with an explicit array section:

```fortran
fit = local_projections_fit(y, shock_idx=[1,3], lags=2, horizons=8)
if (fit%status == lp_success) then
    allocate(ci(0:fit%horizons,size(y,2),2,2))
    ci(:,:,:,:) = fit%conf_int(0.05_dp)
    print *, fit%irfs(0,:,1)
end if
```

The implementation factors a column-scaled common design once using the
existing SciFort SVD. It evaluates the uncorrected Newey–West Bartlett sandwich
only for requested shock coefficients. For each shock the relevant diagonal is
an exact sum of squared zero-padded rolling score sums divided by window width,
so HAC computation takes O(nobs) time even when bandwidth exceeds nobs. This
avoids repeated OLS factorizations, normal-equation inversion, and full
covariance matrices. No new external dependencies are required. For included
shock responses at horizon zero the exact identity coefficient and zero SE are
returned, avoiding residual floating-point noise.

## Validation and limitations

`lp_success=0`, `lp_invalid=1`, `lp_rank_deficient=2`, `lp_numerical=3`. Invalid
inputs, nonfinite data, repeated shock columns, and rank-deficient designs are
rejected explicitly (upstream's HAC matrix inverse also needs full rank).
The SVD rank is evaluated on the scaled design. Do not use numerical result
arrays when status is nonzero. Confidence intervals are pointwise, not joint or
simultaneous. Cumulative effects are point estimates, not cumulative confidence
bands. Dataframe names, formula wrappers and plotting are deliberately omitted.
The result methods return empty arrays for invalid status; confidence intervals
also return an empty array for invalid alpha. Results must be representable in
real64. Very large dense designs remain constrained by SVD costs and memory.

## Verification

The installed Python is statsmodels 0.14.6, not 0.15.0. Reference data were
constructed from its OLS and uncorrected HAC results using the explicitly
published 0.15.0 LocalProjections common-sample and bandwidth formulas, plus
independent dense Bartlett calculations for bandwidths >= nobs. The generator
also cross-checks the actual upstream class on well-scaled cases when 0.15+
is installed. No claim is made that the 0.15 class itself was executed here.

- 110 reference datasets; 29,536 numerical and validation checks passed in
  checked and optimized builds; maximum scaled error 1.3695e-12 in both.
- Includes multiple and permuted shock indices, all trend settings, exogenous
  controls, zero response, saturated design, extreme scales, and bandwidths
  including the largest default integer. One saturated Python reference
  generated an expected divide-by-zero warning for unused OLS residual scale.
- 100,000-row test with maximum integer bandwidth passed.
- Integrated both public umbrella modules against the 248-unit library using
  unchanged objects from earlier verified builds. Both examples ran with
  identical output. GNU Fortran 14.2; FPM unavailable. Full clean build and
  complete earlier regression suite not rerun. Existing executable-stack
  warning in conditional.o was unchanged.

Reproduce:

```sh
python tools/generate_local_projections_reference.py
bash tools/verify_local_projections_gfortran.sh
fpm run --example local_projections_example
```

The previous v0.346.0 reduced archive is the base. No additional old fixtures
were omitted. Proposed extensions remain deferred.
