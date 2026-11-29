# v0.256.0: Equality-constrained GLM estimation

Implemented `glm_fit_constrained`, following the null-space formulation of
`statsmodels.genmod.generalized_linear_model.GLM.fit_constrained`. This
checkpoint supports the two canonical families in `statsmodels_glm`: Bernoulli
responses with logit link (`family="binomial"`) and nonnegative integer
counts with log link (`family="poisson"`), with dispersion fixed at one.
No external linear-algebra dependency is introduced.

## Public interface

```fortran
use statsmodels, only: glm_fit_constrained, glm_constrained_results
! x has n rows, here with two slope predictors and no constant.
! y has n observations; R has one column for every coefficient in the full design.
real(dp) :: r(1,3), q(1)
type(glm_constrained_results) :: fit
r(1,:)=[0.0_dp,1.0_dp,-1.0_dp]
q=0.0_dp
fit=glm_fit_constrained(y,x,r,q,family="poisson",add_intercept=.true.)
if (fit%status/=0) error stop fit%message
print *, fit%params,fit%bse
if (fit%lr_available) print *, fit%lr_statistic,fit%lr_df,fit%lr_pvalue
```

Arguments `y`, `x`, `r`, `q`, and `family` are required. The restrictions are
`matmul(r,beta)=q`, where `beta` includes an inserted intercept if one is
requested and the original design has no nonzero constant column. R and q
may have zero rows (no restrictions), more rows than coefficients, or
redundant rows. All inputs are finite. Optional `add_intercept` defaults to
false; `offset(:)` defaults to zero and is on the linear predictor scale
(e.g., log exposure for a Poisson model). `max_iter` and `tol` retain the
IRLS defaults of 100 and 1e-10. `lr_test` defaults to true. The result extends
`glm_results`, so ordinary coefficients, prediction, residuals and model fit
summaries are available with the same names.

### New fields

- `constraint_rank`: numerical row rank of R.
- `particular_params`, `null_basis`: beta0 and Z, satisfying R*beta0=q and
  R*Z=0 to numerical precision. Z has orthonormal columns; coordinates
  have no special statistical meaning and may change under row permutations.
- `constraint_error`: maximum residual of the normalized restriction rows,
  divided by `1+abs(normalized_q)+sum(abs(normalized_row*beta))`.
- `fixed_params`: logical vector identifying individually fixed coordinates
  (at working precision). Their standard errors are zero, z- and p-values
  are NaN, and covariance rows/columns are zero. For other coefficients the
  tests compare the estimated coefficients with zero under the specified
  restrictions; these are not tests of the restrictions themselves.
- `lr_available`, `lr_statistic`, `lr_df`, `lr_pvalue`, `unrestricted_llf`,
  `unrestricted_status`: comparison with a separately fitted unrestricted
  model. When available, the test uses twice the log-likelihood difference
  and a chi-square distribution with `constraint_rank` degrees of freedom.
  If skipped, if there are no independent restrictions, or if the unrestricted
  fit fails (e.g., unidentified model), the restricted fit can still succeed.
  Unavailable LR statistics are NaN and `lr_available` is false; an
  unattempted unrestricted fit has `unrestricted_status=-1`.

`status=0` means a successful restricted fit, `1` invalid input, `2`
inconsistent or numerically ill-conditioned restrictions, `3` failure in
reduced estimation or reconstruction. `message` supplies additional context.
Residual degrees of freedom use n minus the number of free coefficients;
AIC and likelihood-based BIC also count only free coefficients. A fully
fixed model needs no IRLS iterations and has zero covariance. It is valid
with all-zero/all-one Bernoulli data or all-zero Poisson counts even when the
unrestricted fit does not exist.

## Algorithm

Each nonzero restriction is scaled to unit Euclidean norm. Pivoted,
twice-reorthogonalized Gram-Schmidt constructs a row-space basis and applies
the same transformations to q. The numerical rank threshold on normalized
rows is 1e-12. The minimum-norm particular solution is checked against all
original normalized rows, including those deemed redundant. Inconsistency is
judged at numerical tolerance, not exact symbolic equality. The orthogonal
complement Z is constructed by pivoting projected coordinate vectors. Then

```
beta = beta0 + Z*theta
eta  = offset + X*beta0 + (X*Z)*theta
Cov(beta) = Z*Cov(theta)*transpose(Z)
```

The reduced canonical model uses the existing damped IRLS fitter with a
fixed offset. This avoids a bordered information-matrix inverse and handles
singular covariance in the original parameter space naturally. A rank-deficient
original design can be fitted if the restrictions make the reduced design
full rank; the unrestricted comparison is then unavailable. The likelihood
ratio uses the existing SciFort incomplete gamma survival probability.

The existing `glm_binomial` and `glm_poisson` functions acquire a trailing
optional `offset` argument. `fit%predict(new_exog,offset=...)` uses an optional
new-data offset (zero by default; training offsets are not silently reused).
To reproduce the fitted means for offset models, supply the training offset.
`fit%get_margeff` remains available for constrained binomial fits without
nonzero external offsets; it explicitly rejects nonzero external offsets
rather than silently omitting them. The particular-solution offset is
internal and is not stored as a training offset in the reconstructed fit.

## Verification

`tools/generate_glm_constrained_reference.py` generates 64 independent
reference datasets using SciPy SVD/null space and root solving of the
reduced score, including 32 direct statsmodels 0.14.6 comparisons. The tests
cover zero, one, two, all-but-one and full-rank restrictions, redundant and
inconsistent restrictions, offsets, automatic intercept insertion, row
reordering, row rescaling over 160 orders of magnitude, full-rank and
rank-deficient designs, coefficient inference, covariance and likelihood
ratios. See `docs/BUILD_VERIFICATION_0.256.0.md` for observed verification.

```text
fpm build
fpm test --target test_glm_constrained
fpm run --example glm_constrained_example
python tools/verify_glm_constrained_gfortran.py --all --jobs 4 --regressions
```

## Limitations

The inherited IRLS requires n>=3 and fewer free parameters than observations;
the reduced design must have full column rank. Non-fixed fits retain the
existing all-equal-response rejection, even in some no-intercept designs
where a finite MLE may exist. Offset-model fits reject final predictors
outside the inherited inverse-link numerical range (absolute eta > 30 for
Poisson or > 27 for logit) to avoid reporting inference from clipped means.
A general separation diagnostic is not implemented. Other GLM families,
links, nonunit dispersion, observation weights, robust covariance,
inequality/nonlinear restrictions and offset-aware marginal effects are
not yet supported by this API. The LR test assumes a regular identifiable
likelihood; it does not supply boundary or small-sample corrections. Native
Windows FPM execution has not been verified.
