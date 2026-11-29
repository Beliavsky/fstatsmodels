# Continuation 0.277.0 — Theil stochastic-restriction GLS

Date: 2026-11-26. Base: complete v0.276.0 archive.

## Public interface

New module `statsmodels_theil_gls`, re-exported from `statsmodels`:

```fortran
use statsmodels, only : theil_gls_fit, theil_gls_select_pen_weight, theil_gls_results

type(theil_gls_results) :: fit, selected
fit = theil_gls_fit(y,x,r_matrix=r,q_matrix=q,sigma_prior=p, &
    sigma_diag=variances,pen_weight=1.0_dp,cov_type='sandwich')
selected = theil_gls_select_pen_weight(y,x,r_matrix=r,q_matrix=q, &
    sigma_prior=p,sigma_diag=variances,method='gcv')
```

Stochastic restriction model: y = X beta + u, q = R beta + v, where
Cov(u) = sigma2 * Sigma, Cov(v) = P (independent u and v). The prior mean q
can be external estimates, uncertain scientific restrictions, or a shrinkage
target. The penalty lambda is nonnegative (default 1). The default R is
identity with the row corresponding to an explicit nonzero constant design
column removed, and the default q is zero. The caller supplies the design
including any desired constant. A constant represented only by a linear
combination of columns is not automatically identified. An intercept-only
design has no default restrictions. Non-square, redundant, and zero-row
restriction matrices are supported. Require n>k>=1 and a full numerical
column rank design; no rank-deficient X identification through the prior in
this release. P and Sigma must be strictly positive definite. This is more
restrictive than the upstream use of a prior pseudoinverse.

* `r_matrix(m,k)` and `q_matrix(m)`: finite linear restrictions and targets.
* `sigma_prior(m,m)`: P; alternatively `prior_variances(m)` or
  `prior_variance` for diagonal or scalar P. Omit all for identity.
* `sigma(n,n)`: Sigma; alternatively `sigma_diag(n)` or `sigma_scalar`.
  Omit all for identity. These are variances/covariances, not precisions.
  Specify at most one form for each covariance. When m=0 omit prior covariance.
* `pen_weight`: lambda; default 1. Zero reproduces ordinary GLS.
* `cov_type`: `sandwich` (default) or `data-prior`.
* `use_t`: true by default, using the selected fractional residual df;
  false for asymptotic normal reference.
* `df_method`: `smoother` (default) or `statsmodels` (compatibility).

## Estimation and numerical algorithm

Whiten the observations and restrictions with lower Cholesky factors of
Sigma and P. For diagonal/scalar covariance use division by the standard
deviations instead, without forming a dense matrix. Let Xw and yw denote
whitened data and Rw and qw whitened restrictions. Estimate initial variance
s0^2 by GLS (weighted residual SS/(n-k)). Then

    A = Xw' Xw + lambda*s0^2*Rw' Rw
    beta = inv(A)*(Xw' yw + lambda*s0^2*Rw' qw).

The implementation avoids forming normal equations. With thin SVD
Xw=U D V', set B=V inv(D). SVD of Rw B (with zero row padding if necessary)
gives its right vectors Vp and singular values d. Set C=B Vp and Z=U Vp;
Z has orthonormal columns. In these coordinates the solution is a shrinkage
weighted combination of GLS coordinates and projected prior targets, with
shrinkage eigenvalues h_j=1/(1+lambda*s0^2*d_j^2). Null singular directions
retain the initial GLS coordinates. Numerically null restrictions use an
SVD relative tolerance max(m,k)*eps*d_max. The initial design rank check
uses max(n,k)*eps*D_max. This may discard extremely weak directions; inputs
with extreme conditioning should be rescaled. The weight calculation uses
logarithms to avoid overflowing lambda*s0^2*d_j^2. The same decomposition
is reused for all penalty candidates, avoiding repeated GLS and inverses.

Let H=Z diag(h) Z', the actual whitened-data smoother holding s0^2 and lambda
fixed. The normalized sampling covariance is C diag(h^2) C'; the data-prior
covariance is C diag(h) C'. Multiply each by the final variance estimate
s^2=SSR/(n-df). The covariance formulas follow upstream; the sampling
sandwich treats the prior target as fixed and is not a heteroskedasticity-
or autocorrelation-robust covariance. The data-prior interpretation uses
relative prior precision (lambda=1 corresponds to nominal P with initial
scale in the estimating equations); it is not an exact finite-sample
posterior distribution when variance and lambda are data-estimated. Bias,
uncertainty in the estimated initial variance, and penalty selection are not
accounted for in these plug-in standard errors. Neither variance estimator
is guaranteed unbiased with shrinkage or incompatible prior information.

Two effective-df conventions:

* `smoother`: df=tr(H)=sum(h), diagonal diag(H), df_model=df-k_constant;
  residual df=n-df. This is the effective parameter-count convention, not
  the exact noise-only residual degrees of freedom n-2*tr(H)+tr(H'H).
* `statsmodels`: df=tr(H^2)=sum(h^2), diagonal diag(H^2), df_model=df-1
  even without an explicit constant (upstream 0.14.6 behavior). AIC/BIC
  parameter count is df_model+k_constant in this mode. Upstream computes
  its hat matrix using the normalized sampling covariance; this is not the
  actual smoother. Both modes report the true smoother separately.

Prior compatibility statistic, independent of chosen lambda:

    delta = q-R beta_GLS
    T = delta' inv(P + s0^2 R inv(Xw'Xw) R') delta.

The chi-square(m) reference is approximate (plug-in s0^2). This tests an
independent unbiased external prior; not a test of deliberately chosen
shrinkage targets or data-dependent priors. No restrictions -> NaN
statistic and p-value, df=0. Upstream `test_compatibility` uses OLS even
for nonidentity Sigma; we use the appropriate GLS estimate in both modes.

## Penalty selection

`theil_gls_select_pen_weight` takes the same data and restriction inputs and
covariance/inference options, with `method='aicc'` by default. Select from
`aic`, `aicc`, `bic`, `cv`, `gcv`. The positive search interval defaults to
[1e-8, 1e8] (`min_positive`, `max_pen_weight`), in addition to the candidate
zero. `grid_size` defaults to 81; `tol` defaults to 1e-7 on the log-penalty
scale. Evaluate a log grid, then refine all detected local basins using a
bounded golden-section search. Retain the best finite criterion; no claim
of a global optimum between grid points or outside the finite interval.
An upper boundary result may indicate a stronger prior is favored; enlarge
the search interval if warranted. Criteria can be flat or nearly flat;
selected penalty may then be unstable even when the achieved score is stable.

With n observations, d=selected effective df, and concentrated Gaussian
log likelihood L based on whitened SSR and log determinant of Sigma:

* AIC = -2L+2d; BIC = -2L+log(n)*d (legacy uses df_model+k_constant).
* AICc-style score = log(v)+1+2*(1+d)/(n-d-2), with v=SSR/n (corrected)
  or SSR/(n-d) (legacy). This is the scale-normalized criterion in the
  spirit of TheilGLS, not the generic full likelihood AICc including all
  additional estimated parameters. Undefined when n-d-2<=0.
* GCV = v/(1-d/n)^2, same v.
* CV = mean((r_i/(1-h_ii))^2), using whitened residuals and diag(H) by
  default; raw residuals and diag(H^2) in legacy mode, as in upstream.
  This is a fixed-initial-scale smoother criterion, not an exact refit
  of every deleted observation (s0^2 is not re-estimated). For dense Sigma
  it is based on whitened coordinates, not deletion of raw observations.

Result arrays: `params`, `bse`, `tvalues`, `pvalues`, `cov_params`,
`normalized_cov_params`, `sampling_cov`, `data_prior_cov`, `fittedvalues`,
`resid`, `wresid`, `hatmatrix_diag`, `smoother_diag`. Scalar fit metadata:
`pen_weight`, `initial_scale`, `scale`, `ssr`, `df_model`, `df_resid`,
`hatmatrix_trace`, `smoother_trace`, `share_data`, `llf`, `aic`, `bic`,
`aicc`, `cv`, `gcv`, `compatibility_stat`, `compatibility_pvalue`,
`compatibility_df`, `nobs`, `rank`, `k_constant`, `n_restrictions`,
`restriction_rank`, `cov_type`, `df_method`, `use_t`. Selection adds
`selection_method`, `selection_value`, `selection_evaluations`, and
`selection_at_boundary`. Undefined statistics are quiet NaNs. Status 0
is success, 1 invalid inputs/options, 2 factorization, numerical or
selection failure. Always check status before using allocated arrays.

## Reference tests

* `tools/generate_theil_gls_reference.py`: 12 reproducible data sets, 240
  fixed-penalty references, including 120 direct statsmodels 0.14.6
  comparisons in legacy mode. Direct normal equations, SciPy distributions,
  covariance and penalty selection calculations are independent of Fortran
  spectral factorization. 80 penalty-selection references use a denser
  grid and SciPy bounded minimization.
* `test/fixtures/theil_gls_reference.dat`: reproducible reference data.
* `test/test_theil_gls.f90`: 240 fits and 80 selections; both covariance and
  effective-df conventions, four observation/prior covariance forms, default
  and general restrictions (including overdetermined restrictions), zero
  penalty GLS limit, nonzero targets, prior compatibility, coefficient
  tests, all five selection criteria, extreme penalty, redundant and zero
  restriction matrices, intercept-only model, and invalid-input cases.
* `example/theil_gls_example.f90`: weighted regression with two correlated
  stochastic restrictions, comparison to GLS, automatic GCV selection.
* `tools/verify_theil_gls_gfortran.py --all --regressions --jobs 4`: checks
  full library and test/example compilation and selected runtime suites.

Verification: GNU Fortran 14.2, `-std=f2018 -Werror=implicit-interface`
with `-fcheck=all -O0`. All 240 fits and 80 penalty selections passed;
maximum scaled fit discrepancy 1.9545e-12 (abs(actual-reference)/(1+abs(reference))).
All 198 library and 579 test/example source units compiled; the previous
build objects of unchanged units were reused after byte-for-byte source
comparison. Runtime regression suites GLS (220 cases), GLSAR (170),
feasible GLS (48), IV/GMM (21), general GMM (258 fits), and distribution-
quantile GMM (234 fits) passed. This is not a full runtime regression run.
FPM was unavailable; GNU ld emitted existing executable-stack warnings.

For FPM:

```sh
fpm test --target test_theil_gls
fpm run --example theil_gls_example
```

## Recommended next development

Implement `statsmodels.sandbox.regression.onewaygls.OneWayLS`: separate and
pooled regressions with arbitrary group labels, global and pairwise tests of
equality of regression coefficients, structural-break (Chow) F tests and
likelihood-ratio tests. Include group-specific variance estimation and
heteroskedasticity-aware inference, clearly distinguishing exact common-
variance F tests from plug-in weighted tests. Upstream's experimental
heterogeneous-variance weights require particular care.
