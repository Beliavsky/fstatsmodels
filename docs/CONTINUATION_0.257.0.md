# v0.257.0: Canonical GLM score tests

Implemented joint score (Lagrange multiplier) tests corresponding to
`statsmodels.genmod.generalized_linear_model.GLM.score_test` and the
score-test interface on fitted GLM results. The two canonical GLM families
in `statsmodels_glm` are supported: Bernoulli-logit and Poisson-log with
unit dispersion. No unrestricted fit or new external dependency is needed.

## API

```fortran
use statsmodels, only: glm_score_test_result, glm_score_test, &
    glm_score_test_constrained, glm_score_test_from_null

type(glm_score_test_result) :: test

! x is the original design, z the proposed extra predictors.
test=glm_score_test(y,x,z,'poisson',add_intercept=.true.,cov_type='HC0')
if (test%status/=0) error stop test%message
print *, test%statistic,test%df,test%pvalue

! R*beta=q, with R columns in the full design's coefficient order.
test=glm_score_test_constrained(y,x,r,q,'binomial',add_intercept=.true.)
! Joint test of the equality restrictions and zero coefficients on z.
test=glm_score_test_constrained(y,x,r,q,'binomial',add_intercept=.true.,exog_extra=z)

! External null fit: supply the null's fitted means, the design spanning
! its freely estimated predictor directions, and additional directions.
test=glm_score_test_from_null(y,mu,nuisance,z,'poisson',cov_type='HC0')
```

`glm_score_test` refits the null using the original design; `x` can have
zero columns for a fully specified null. `glm_score_test_constrained` uses
`glm_fit_constrained` with `lr_test=.false.`. These two wrappers accept
`add_intercept`, `offset`, `max_iter` and `tol` as in the earlier GLMs.
`offset` is a fixed linear predictor common to the null and alternative,
for example log exposure. `exog_extra` always excludes any automatically
inserted intercept. `glm_score_test_from_null` accepts finite null means
in the response space and checks that the supplied nuisance directions
have approximately zero score. It cannot verify that the supplied means
actually correspond to the intended statistical null; that is the caller's
responsibility. For an externally fitted restricted model, pass `X*Z` as
nuisance and `X` (or X augmented with extra predictors) as `exog_extra`,
where Z spans the null space of R. Empty nuisance matrices are supported.

`cov_type='nonrobust'` (default) uses Fisher information; it equals observed
information for the two canonical links. `cov_type='HC0'` or `'hc0'` uses
uncentered observation-level efficient-score cross-products. With HC0,
`statsmodels_compat=.true.` instead uses n times the centered sample
covariance with denominator n-1, as in statsmodels 0.14.6. This is not
identical to ordinary HC0. The flag has no effect for conventional tests.
All tests use asymptotic chi-square p-values.

## Result fields

- `statistic`, `df`, `pvalue`: joint score statistic, effective tested rank,
  chi-square tail probability.
- `rank_null`, `rank_full`: numerical ranks in weighted predictor space.
- `null_score_norm`: Euclidean norm of the nuisance score in orthonormal
  Fisher coordinates; it must be small for a valid null fit.
- `efficient_score`, `score_covariance`: score vector and covariance in an
  orthonormal basis of the additional weighted predictor directions. The
  individual entries depend on the basis; the joint statistic is invariant.
- `null_params`: full null-model coefficients when a wrapper fitted the
  null; not allocated for externally supplied null means.
- `fittedvalues`: null means; `null_fit_status` is the wrapper's fitter
  status (-1 when no fit attempted).
- `cov_type`, `status`, `message`: covariance convention and diagnostics.
  Check status before accessing numerical results. Status 0 is success,
  1 invalid input, 2 failed or nonstationary null, 3 no additional
  identifiable directions or saturated full design, 4 singular or
  ill-conditioned robust covariance or numerical failure.

## Algorithm

Let W be diagonal with entries mu*(1-mu) for Bernoulli or mu for Poisson.
For a null design A and additional design B, construct an orthonormal basis
U for sqrt(W)*A. Project sqrt(W)*B into the orthogonal complement of U,
then compute an orthonormal basis V for this residual design. Each design
column is normalized before projection, and reorthogonalized pivoted
Gram-Schmidt uses a numerical rank threshold of 1e-12. Columns are not
renormalized between nuisance projection and the rank decision. The
standardized residual vector is e=(y-mu)/sqrt(W). The efficient score is
s=transpose(V)*e, whose model-based covariance is the identity. Thus the
nonrobust statistic is dot_product(s,s). The HC0 covariance is the sum of
outer products of row scores e(i)*V(i,:), and the statistic is s' C^-1 s.
The robust solve uses a diagonally scaled Cholesky factor, not an explicit
inverse, and rejects near-singular covariance (scaled Cholesky diagonal at
or below 1e-7). Direct incomplete-gamma survival probabilities produce
p-values. The degrees of freedom are the incremental design rank rather
than the number of supplied columns or restriction rows. This also handles
restrictions which only resolve nonidentification, not model predictions.

## Verification and limitations

`tools/generate_glm_score_reference.py` generates independent references
using SciPy SVD and root solving of null score equations. It also compares
conventional tests and the centered HC0 compatibility mode to statsmodels.
The 80 datasets cover both families, offsets, omitted and constrained
models, nonzero restrictions, redundant test columns, redundant restriction
rows, fully fixed nulls, and joint restriction/variable tests. An analytical
30,000-observation stress test verifies both covariance conventions and a
perfectly separating alternative (without fitting it). See
`docs/BUILD_VERIFICATION_0.257.0.md` for actual build/test results.

```text
fpm build
fpm test --target test_glm_score
fpm run --example glm_score_example
python tools/verify_glm_score_gfortran.py --all --jobs 4 --regressions
```

The wrapper fits inherit the existing canonical GLM numerical restrictions,
including the offset inverse-link bounds and requirements for an identifiable
null. The unrestricted model is not estimated, and its finite MLE is not
required to compute the score statistic. Asymptotic inference assumes a
regular null and independent observations; there are no small-sample or
boundary corrections. Other GLM families, nonunit dispersion, grouped
binomial counts, frequency/variance weights, clustered and HAC covariance,
separate per-restriction tests, and inequality restrictions are not
implemented. Singular robust covariance is reported rather than inverted
with a pseudoinverse. Near-collinear directions are subject to the stated
numerical rank tolerance. Native Windows FPM execution was not verified.
