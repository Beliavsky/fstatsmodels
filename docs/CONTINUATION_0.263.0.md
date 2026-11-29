# v0.263.0: Unstructured working correlation for GEE

This checkpoint extends `statsmodels_gee` with `gee_unstructured_fit` and
`gee_unstructured_results`, corresponding to `statsmodels.genmod.cov_struct.Unstructured`.
All previous project files and interfaces are retained. The implementation is
independently written and adds no Fortran dependencies.

## Usage

```
use statsmodels, only: gee_unstructured_fit, gee_unstructured_results
! x contains the desired intercept column.
fit = gee_unstructured_fit(y,x,groups,time,family='gaussian')
if (fit%status/=0) error stop fit%message
print *, fit%params, fit%bse
print *, fit%occasions
print *, fit%correlation
```

`time` is an integer vector of occasion labels, not necessarily elapsed time.
Each cluster can have an arbitrary subset of the common occasions. Exactly one
observation is allowed per cluster/occasion pair. The sorted distinct labels
are returned in `occasions`; rows and columns of the correlation and count
matrices correspond to these labels. Negative and nonconsecutive labels are
allowed. The implementation sorts observations by group and occasion and uses
compact indices, not an allocation of length max(time)+1. At least one cluster
must contain repeated observations. Entirely unobserved occasions are omitted.

## Estimation

First fit the independence GLM. At each following step, form Pearson residuals
`z_i=(y_i-mu_i)/sqrt(V(mu_i))`. For each pair of occasions a,b, accumulate
`S_ab=sum_g z_ga*z_gb` over clusters observing both occasions, and its count
`N_ab`. Use moments `C_ab=S_ab/(N_ab-ddof)` where `N_ab>ddof`. The default
`ddof=p` matches statsmodels 0.14.6 in that domain. For `0<N_ab<=ddof` use
`S_ab/N_ab` instead, and for `N_ab=0` use zero. These sparse-pair conventions
are deliberate extensions, not estimates with adequate precision; inspect
`pair_counts` and `sparse_pairs` before interpreting correlations. Divide by
`sqrt(C_aa*C_bb)` to form `raw_correlation`, set diagonal entries to one and
set undefined off-diagonal correlations to zero for zero residual variances.
Numerical residual noise from an exact Gaussian fit is treated as no identifiable
correlation. `zero_variance_occasions` counts occasions lacking residual variation.
The raw correlation matrix can be indefinite or have entries exceeding one.

If the raw matrix has minimum eigenvalue below `min_eigen`, find the smallest
fraction of identity shrinkage such that

```
R = (1-shrinkage)*raw_correlation + shrinkage*I
```

has minimum eigenvalue at least `min_eigen`, to Cholesky/bisection precision.
This preserves unit diagonal and symmetry and avoids calling an external
symmetric eigensolver. It differs from statsmodels' working-submatrix projection.
The default floor is 1e-6; larger floors may be helpful in sparse schedules.
A floor of 1 forces independence. Each cluster uses its principal submatrix
of `R`. Cholesky whitening of residuals and weighted design gives the usual
GEE score and sensitivity. Fisher scoring alternates regression and correlation
updates. Both coefficient and correlation changes must be small to converge.
`relaxation` optionally damps the correlation updates; the final reported
matrix is the direct estimate from final residuals.

The model-based covariance is inverse sensitivity times family scale. The
robust covariance is the standard CR0 cluster sandwich, not a small-sample
adjusted covariance. The Gaussian scale is Pearson sum of squares/(n-p);
Bernoulli and Poisson use unit scale for model-based covariance. The Pearson
scale is also reported for the latter two. One independent cluster is permitted
but its robust inference is unavailable and represented by NaNs. Even with
more clusters, the robust covariance may be singular or poorly estimated.

## Arguments and results

Required `y(n),x(n,p),groups(n),time(n)`, with n>p>=1 and n>=3. There is no
automatic intercept. Optional arguments:

- `family`: `gaussian` (default), `binomial` (Bernoulli-logit), `poisson` (log).
- `offset(n)`: fixed linear predictor offset; use log exposure for Poisson.
- `max_iter`: 300 per phase, including independent initialization.
- `tol`: 1e-9, allowed [1e-14,0.01].
- `min_eigen`: 1e-6, allowed [1e-8,1].
- `ddof`: default p, allowed [0,n-1], controls association denominators only.
- `relaxation`: default 1, allowed (0,1], fraction of the new correlation
  used each iteration. May help when association iterates oscillate.

`gee_unstructured_results` extends `gee_results`, inheriting `params`,
`cov_naive`, `cov_robust`, `bse`, `zvalues`, `pvalues`, `fittedvalues`,
`scale`, `score_inf_norm`, `nobs`, `n_groups`, `iterations`, `status`,
`converged`, `family`, `cov_struct`, `message`, `predict(x,offset)`.
The inherited scalar `dep_params` is NaN for unstructured fits; use `correlation`
instead. Additional fields: `occasions`, `pair_counts`, `raw_correlation`,
`correlation`, `pearson_scale`, `shrinkage`, `ddof_association`, `sparse_pairs`
(number of unordered off-diagonal pairs with count<=ddof),
`zero_variance_occasions`, `initial_iterations`, `projected`, and
`robust_inference_available` (at least two independent clusters).
Status 0 indicates converged; 1 invalid input, invalid working moments, or
singular information; 2 iteration limit. A status 2 final estimate may be
available, but is not certified converged. Always check status before use.

Limitations: dense unstructured correlation supports 2 to 256 distinct
observed occasions, with dense within-cluster Cholesky costs. Large numbers
of occasions or small numbers of clusters are generally inappropriate for
unstructured GEE; use structured correlation in those cases. Sparse pairs
and shrinkage change the association estimate and are not claimed to recover
an identifiable population correlation from absent data. No observation weights,
noncanonical links, bias-reduced covariance, formal inference on correlation
parameters, or automatic shrinkage selection beyond the eigenvalue floor.
Iterative GEE need not converge for every dataset. The inherited mean engine
clamps extreme Bernoulli predictors to +/-30 and rejects Poisson predictors
above 30 (with lower bound -30 and variance floor); it does not separately
identify separation. Input magnitudes must not exceed 1e60; zero or very
small design columns and singular information are rejected. No new dependency.

## Build and references

```
fpm build
fpm test --target test_gee_unstructured
fpm run --example gee_unstructured_example
python tools/generate_gee_unstructured_reference.py
python tools/verify_gee_unstructured_gfortran.py --all --regressions --jobs 4
```

The Python reference code uses independently calculated dense GEE equations,
SciPy Cholesky solutions and NumPy eigenvalues to compute the shrinkage floor.
It cross-checks coefficients, correlations and both covariance matrices
against statsmodels 0.14.6 where the conventions coincide. See
`docs/BUILD_VERIFICATION_0.263.0.md` for verification details.
