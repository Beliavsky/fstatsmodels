# Continuation 0.288.0 — short-panel feasible GLS

Base: complete v0.287.0 archive. All 1923 archived regular files matched the
extracted source tree by CRC before modification. This release adds an
independent implementation of the mathematics of
`statsmodels.sandbox.panel.panel_short.ShortPanelGLS` and `ShortPanelGLS2`.
The balanced case reproduces upstream's iterative residual covariance
estimator. The unbalanced extension uses Gaussian missing-data conditional
second moments and optional covariance regularization.

## Public interface

```fortran
use statsmodels, only : short_panel_gls_fit, short_panel_gls2_fit, short_panel_gls_results
! type(short_panel_gls_results) :: f
! f = short_panel_gls_fit(y,x,entity,time,maxiter=100,shrinkage=0.05_dp,cov_type='cluster')
! f = short_panel_gls_fit(y,x,entity,time,sigma_i=sigma,maxiter=1)
! f = short_panel_gls2_fit(y,x,entity)  ! pooled OLS followed by one covariance update and GLS
```

Required arguments are `y(n)` and `x(n,k)` (real64) and `entity(n)` (integer).
There must be at least one design column (after any intercept insertion),
positive residual degrees of freedom and a numerically full-column-rank
whitened design. Observations need not be sorted. Entities are assumed
independent with a common, unrestricted, positive-definite covariance
matrix indexed by the set of observation times. Repeated observations at
the same time within an entity are not supported.

Optional arguments:

- `time(n)`: arbitrary integer time labels. Covariance rows and columns
  correspond to sorted unique labels, not to elapsed time differences.
  If omitted, the original input order within each entity determines
  ordinal positions 1, 2, ...; specify time labels if any interior periods
  are missing. Global balance means each entity has every time label.
- `sigma_i(T,T)`: initial covariance in sorted time-label order; default
  identity. For a supplied matrix require symmetry and numerical positive
  definiteness. `maxiter=1` uses this covariance without estimation.
- `maxiter`: maximum number of GLS fits, including the initial fit, default
  2 (range 1..10000). With no initial covariance, fit 1 is pooled OLS, fit 2
  is conventional two-step feasible GLS. Larger values perform iterative
  feasible GLS. `short_panel_gls2_fit` is an alias with the same default.
- `tolerance`: default 1e-8; zero disables early stopping. Stop early when
  both the maximum parameter change divided by max(1, old/new maximum
  absolute coefficient) and the maximum covariance change divided by the
  old/new maximum absolute covariance entry are at most this tolerance.
  `status=0` means a valid fit, not necessarily convergence; check
  `converged`, `niter`, `parameter_change`, `covariance_change` and `message`.
  With `maxiter=1`, `converged` is true because there is no covariance
  iteration. With `tolerance=0` and more than one requested fit, the
  requested count is completed and `converged` remains false.
- `shrinkage`: in [0,1], default 0; shrinks an updated covariance toward a
  multiple of the identity. `ridge`: nonnegative relative diagonal loading,
  default 0. Neither changes the supplied initial covariance. Use
  shrinkage or ridge if too few independent groups exist to estimate all
  covariance entries accurately or if the unregularized estimate fails
  the numerical positive-definiteness check.
- `add_intercept`: default false; prepend a constant unless one exists.
- `cov_type`: `'nonrobust'` (default), `'HC0'`, `'HC1'`, `'cluster'`
  (`'cluster_entity'` alias). HC and cluster scores use the whitened
  response and design. `cluster_correction` defaults true and uses
  G/(G-1)*(n-1)/(n-k). Cluster covariance requires at least two entities.
- `use_t`: defaults true for nonrobust and cluster, false for HC0/HC1.
  The reference Student degrees of freedom are G-1 for cluster and n-k
  otherwise. Confidence intervals are available as `f%conf_int(alpha)`.

## Numerical method

For group g, let O be its observed time indices, M the missing time indices,
S the current full T-by-T covariance, and L_g the Cholesky factor of S[O,O].
The regression step solves OLS on L_g^(-1) y_g and L_g^(-1) X_g by a
column-scaled SVD; it does not construct a dense n-by-n covariance matrix
or explicitly invert the group covariance. For balanced panels the same
Cholesky factor is reused for every entity. Internally sorting indices is
O(n log n); outputs are restored to input order.

For balanced panels the covariance update is exactly upstream's
uncentered residual second moment, sum_g(r_g r_g')/G (no degrees-of-freedom
correction). For unbalanced panels, write r_O for the observed residual.
The Gaussian EM covariance step uses

    m_O = r_O
    m_M = S[M,O] S[O,O]^(-1) r_O
    C_MM = S[M,M] - S[M,O] S[O,O]^(-1) S[O,M]
    C_OO = C_OM = C_MO = 0
    A = sum_g(m_g m_g' + C_g) / G.

Missing conditional means/covariances are computed with triangular solves.
If the first covariance is implicit identity and the panel is unbalanced,
its missing conditional covariance is multiplied by the pooled ML residual
variance SSR/n. This initializes the unknown covariance scale in response
units and makes subsequent estimates invariant to rescaling the response.
For a supplied initial covariance the caller supplies its scale. Each
subsequent EM step uses the current full covariance in response units.
The update passed to the next GLS step is

    S_new = (1-shrinkage)*A + (shrinkage+ridge)*trace(A)/T * I.

The reported S is the matrix actually used by the final GLS fit, not a
further residual covariance update. The Cholesky check rejects numerically
singular covariance matrices instead of silently using a pseudoinverse.
No penalty tuning or global maximum-likelihood guarantee is implied.

## Results

- `params`, `normalized_cov_params` (GLS bread), `cov_params`, `bse`,
  `tvalues`, `pvalues` and `conf_int(alpha)` are for the regression
  coefficients in design-column order. Nonrobust covariance follows
  statsmodels GLS: `normalized_cov_params * scale`, where
  `scale=ssr/(n-k)`. Even with supplied S, the scalar dispersion is estimated;
  for absolute known covariance, the bread is the conditional covariance.
- `ssr` is the whitened residual sum of squares. `loglike` is the Gaussian
  profile log likelihood with dispersion SSR/n and the current covariance
  shape. A zero SSR has an unbounded profile likelihood (+infinity).
  The likelihood is a diagnostic; regularized iterations need not increase
  it. Conventional inference for exact fits is not meaningful.
- `fittedvalues`, `resid`, and `whitened_resid` are in original input order.
  The whitened residual corresponds to the lower-triangular Cholesky factor
  in ascending time order within entity, not necessarily the exact row
  transform used by upstream; SSR and covariance estimates agree.
- `sigma_i` is the full common covariance; `time_labels` and `entity_labels`
  are sorted. `pair_counts(i,j)` counts entities with both times observed.
  `complete_pair_coverage` is false if any pair never occurs together.
  Such entries are not identified by the observed-data likelihood and can
  depend on initialization or regularization. This condition is reported
  in the message when a covariance is estimated. Pair coverage by itself
  does not ensure a well-conditioned estimate.
- `params_history(k,niter)` and `loglike_history(niter)` record each fit;
  `covariance_estimated` indicates at least one update.

Limitations: designed for short T, large G; storage includes O(T^2) full
covariance and O(n*k) whitened data plus SVD workspace, and unbalanced
blocks require repeated factorizations. The missing-data covariance update
assumes a common Gaussian residual distribution and an ignorable missingness
mechanism. Model-based inference conditions on the estimated covariance;
HC and cluster covariance and Student reference distributions are approximate.
The routine does not implement entity-specific covariance, penalization
selection, covariance-parameter standard errors, missing-regressor imputation,
or absorbed entity fixed effects (users may supply identifiable dummies).

## Verification

`tools/generate_short_panel_gls_reference.py` generates 276 reference fits
using dense SciPy GLS whitening and independently implemented conditional
Gaussian moments. All 276 have direct statsmodels GLS comparisons, including
robust covariance. The generator also compares 20 balanced iterative fits
against `ShortPanelGLS` and four two-step fits against `ShortPanelGLS2`.
`test/test_short_panel_gls.f90` compares fitted values, residuals, all
coefficient inference results, covariance matrices, log likelihoods,
iteration histories, co-observation counts and convergence flags. It also
checks singularity, regularization, invalid input, permutation invariance,
response-unit invariance, intercept-only and exact-fit cases.

```sh
python tools/generate_short_panel_gls_reference.py
python tools/verify_short_panel_gls_gfortran.py --all --regressions --jobs 4
```

Results: 276 fits; 65165 scalar comparisons; 30 of 36 tolerance-driven
reference fits converged, six exhausted their 100-fit budget. Maximum scaled
error 2.998e-14. All requested fixed-count fits passed. GNU Fortran 14.2,
NumPy, SciPy 1.17.0 and statsmodels 0.14.6 were used. FPM was not installed.
The complete-source compilation and regression check can reuse unchanged
objects; a new build path forces a fresh build. The example is
`example/short_panel_gls_example.f90`.

## Recommended next development

Implement information-theoretic statistics from `statsmodels.sandbox.infotheo`:
Shannon and Rényi entropy, Tsallis entropy, joint and conditional entropy,
mutual information, generalized dependence measures, and discretization for
empirical distributions. Use stable log-sum-exp and correct zero-probability
handling; add tests of identities and independent reference calculations.

Integrated verification: 209 library source units and 601 test/example
sources compiled or reused, and 10 earlier runtime regression suites passed.
The linker emitted the pre-existing executable-stack warning from
`glm_power_enet.o`; no build or runtime test failed.
