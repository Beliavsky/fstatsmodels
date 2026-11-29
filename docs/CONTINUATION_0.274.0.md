# Continuation 0.274.0 — one-way clustered instrumental-variable GMM

Date: 2026-11-26. Base: complete v0.273.0 archive.

## Public API

The existing IV/GMM interfaces in `statsmodels_iv_gmm` and the umbrella
`statsmodels` module now accept optional trailing `groups(:)` and
`cluster_correction` arguments. All previous calls remain valid.

* `iv2sls_fit(y,x,z,cov_type='cluster',groups=groups,cluster_correction=.true.)`
* `linear_ivgmm_fit(y,x,z,nstep=2,weight_method='cluster',groups=groups)`
* `ivgmm_fit(y,x,z,start_params,predictor,nstep=2,weight_method='cluster',groups=groups)`
* `linear_ivgmm_cue_fit(y,x,z,weight_method='cluster',groups=groups)`
* `ivgmm_cue_fit(y,x,z,start_params,predictor,weight_method='cluster',groups=groups)`
* `ivgmm_cue_criterion(y,x,z,params,objective,gradient,status,weight_method='cluster',groups=groups)`

All five fitters return `iv_gmm_results` with new fields `n_clusters` and
`cluster_corrected` (zero and false for nonclustered methods). `groups` is an
integer array of length `size(y)`, with arbitrary signed labels; observations
need not be sorted or contiguous within a cluster. A stable O(n log n) merge
sort builds dense cluster indices once per fit. Moment covariance and derivative
aggregation reuse these indices throughout all subsequent weight updates.

Request the cluster method explicitly; supplying `groups` or
`cluster_correction` with a noncluster method is an input error. `cluster_correction`
defaults to false for every method. The existing `centered` flag applies to GMM
(including CUE), not to 2SLS, which uses uncentered scores. `hac_lags` has no
role in cluster weighting. The interpretation of `nstep`, starting values,
custom initial weights, fitted diagnostics and tolerances is otherwise unchanged.

```fortran
use statsmodels, only: iv_gmm_results, linear_ivgmm_fit, linear_ivgmm_cue_fit
! ... declare and initialize y, x, z, group_id ...
type(iv_gmm_results) :: fit
fit = linear_ivgmm_fit(y,x,z,nstep=2,weight_method='cluster', &
                      groups=group_id,cluster_correction=.true.)
if (fit%status /= 0) error stop fit%message
print *, fit%params, fit%bse, fit%n_clusters
```

## Estimation and inference

Let `m_i = z_i*(y_i - f_i(beta))`, `g = sum(m_i)/n`, and let the cluster
moment sums be `A_c = sum_{i in c}(m_i)`. If `centered=.true.`, replace each
`m_i` in the covariance by `m_i-g` **before** summing within clusters (so
`A_c = sum_{i in c}(m_i) - n_c*g`). The criterion always uses the original `g`.

    S(beta) = F/n * sum_c A_c A_c'
    F = 1                              (uncorrected, default)
    F = G/(G-1) * (n-1)/(n-k)          (CR1, with G distinct clusters)

For 2SLS the coefficients are unchanged by the covariance choice. One-step GMM
uses the existing initial inverse instrument Gram or supplied initial weight;
subsequent weighting stages invert the estimated clustered `S`. The result
retains the actual estimation weight `W` and final covariance `S` separately.
With `D=-dg/dbeta`, the parameter covariance is

    B = inv(D' W D)
    Cov(beta) = B D' W S W D B / n.

For CUE the weight is recomputed at every candidate and `Q=g' inv(S) g`.
With `v=inv(S)g`, the projected cluster sums `a_c=A_c'v` and corresponding
projected derivatives `da_c/db_j` give

    dQ/db_j = -2 D(:,j)' v - (2F/n) sum_c a_c * da_c/db_j.

The derivative of the covariance is evaluated at fixed `v` as required by
the inverse-matrix derivative identity. Nonlinear prediction derivatives use
the same central differences as the preceding CUE implementation. The CR1
factor is constant in beta, so it scales covariance and the CUE objective,
without changing CUE's minimizer. In exact arithmetic the correction also
leaves the fixed-stage GMM coefficients unchanged.

As in earlier versions, the reported objective is `n*Q` (criterion routine:
`Q`), the Hansen J uses `l-k` degrees of freedom when valid and coefficient
inference uses normal tails. J is not valid for 2SLS, one-step GMM, a
just-identified model, or unconverged CUE. Fixed nonlinear IV/GMM now also
suppresses its J-test-valid flag if its final optimizer does not converge;
its existing result/status convention is retained. CR1 changes the numeric
J statistic through scaling the estimation weight; the chi-square reference
is asymptotic and is not a small-cluster exact test.

Cluster labels indicate mutually independent clusters, with arbitrary
within-cluster dependence. Standard errors, p-values and J tests require
an appropriate many-independent-cluster asymptotic regime, identification,
and valid instruments. A minimum of two clusters is enforced, but having
only a few clusters does not ensure reliable inference. The clustered moment
covariance has rank at most G (G-1 with centering). Multistep and CUE fits
reject an insufficient number of clusters or singular moment covariance
(status 2); one-step GMM and 2SLS may use singular cluster meat because their
estimation weight does not require its inverse. Invalid input returns status
1. CUE nonconvergence returns status 3 as previously. No multiway clustering,
wild cluster bootstrap, few-cluster degrees-of-freedom inference, weak-IV
robust tests, or generic moment callback has been added.

## Upstream comparison

Statsmodels 0.14.6's sandbox `GMM.calc_weightmatrix` does not expose a cluster
weight method. This version independently extends the existing translated
IV/GMM algorithms using the cluster meat implemented upstream by
`statsmodels.stats.sandwich_covariance.S_crosssection`. The optional CR1
factor follows `cov_cluster` with the regression parameter count (not the
number of instruments). The existing Fortran column-centering convention
is retained. The cluster meat matches upstream after compressing labels;
when `x=z` the cluster 2SLS covariance also equals `cov_cluster` for OLS.

## Tests and example

* `tools/generate_ivgmm_cluster_reference.py`: NumPy/SciPy reference with full
  covariance derivatives, complex-step checking, independent scalar CUE
  minimization, upstream IV2SLS initialization, `S_crosssection` and OLS
  `cov_cluster` comparisons. 24 data sets, 108 fits, including just-identified
  and overidentified, both centering choices and both correction settings.
* `test/fixtures/ivgmm_cluster_reference.dat`: reproducible reference data.
* `test/test_ivgmm_cluster.f90`: one-, two- and four-stage linear/nonlinear
  GMM, linear/nonlinear CUE, and 2SLS, criterion/gradient, coefficients,
  moments, weights, covariance, fitted values, standard errors, J and
  metadata. Invariance to row order, relabeling and instrument basis, CR1
  scaling, singleton equivalence to HC0/HC1, and invalid/singular input cases.
* `example/ivgmm_cluster_example.f90`: comparison of 2SLS, two-step and CUE
  with 50 clusters.
* `tools/verify_ivgmm_cluster_gfortran.py --all --regressions --jobs 4`:
  compile the full source tree, run the new tests/example and selected prior
  regression suites with gfortran and runtime checks.

Run `fpm test --target test_ivgmm_cluster` or
`fpm run --example ivgmm_cluster_example`. FPM was unavailable in the
verification environment; the supplied Python verifier invokes gfortran directly.

## Next development

Implement general GMM with a user-supplied observation-level moment-condition
callback, extending GMM beyond IV residual moments. Support fixed-weight,
iterative and continuously updated estimation, including clustered and HAC
moment covariance, optional analytic Jacobians and numerical differentiation.
This would open a broader family of econometric estimators rather than only
refining existing IV routines.
