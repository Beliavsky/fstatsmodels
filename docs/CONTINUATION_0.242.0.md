# v0.242.0 — Count-probability and variance-function specification tests

Adds two diagnostics from `statsmodels.discrete._diagnostics_count`
(reference version 0.14.6) in `src/poisson_diagnostics.f90`. Both public
functions and result types are exported by the `statsmodels` umbrella.
There are no new Fortran dependencies.

## API and example

```fortran
use, intrinsic :: iso_fortran_env, only: dp=>real64
use statsmodels, only: glm_poisson, glm_results, test_chisquare_prob, &
    test_poisson_dispersion_generic, count_probability_test_result, &
    poisson_variance_test_result

type(glm_results) :: fit
type(count_probability_test_result) :: gof
type(poisson_variance_test_result) :: disp

fit=glm_poisson(y,x)
! For a fitted, unweighted Poisson model with log link:
! score(:,j)=x(:,j)*(y-fit%fittedvalues)
! probs(:,j)=P(Y=j-1 | fitted mean), j=1,...,6
! z(:,1)=1, z(:,2)=fit%fittedvalues (NB1 and NB2 variance alternatives)
gof=test_chisquare_prob(y,probs,score,bin_edges=[0,1,2,6],include_tail=.true.)
disp=test_poisson_dispersion_generic(y,fit%fittedvalues,z,score_obs=score,cov_type='HC3')
```

The example in `example/count_specification_example.f90` constructs all
arrays, estimates a Poisson regression and runs both tests. Always check
`status` before interpreting the returned statistics. A nonzero status
indicates invalid input or an undefined test. Outputs can be partially
populated in error cases; their default numeric values are not valid
inference.

## Count probability goodness-of-fit

`test_chisquare_prob(y,probs,score_obs,bin_edges,include_tail)` is the
Cameron–Trivedi conditional moment OPG (outer product of gradients) test.
It applies to any count model, not only Poisson. `probs` is a real(dp)
(n,m) matrix of model-implied probabilities for consecutive counts 0 to
m-1; y is a length-n vector of nonnegative integer-valued real(dp) counts.
Probabilities must lie in [0,1], with row totals at most 1 (tolerance
1e-10). `score_obs` contains each observation's model score at the fitted
parameters; it may be omitted when the probabilities are known and no
parameters are estimated. It must be supplied for ordinary fitted-model
inference. No model fitting is done internally.

The optional bin edges are **zero-based**, as in Python, and must be
strictly increasing in [0,m]. Each adjacent edge pair [a,b] forms a
half-open count bin a,...,b-1. By default each probability column forms a
separate bin. Unlike Python's permissive slicing, out-of-range edges are
rejected. A subset of the columns may be used.

The default `include_tail=.false.` reproduces statsmodels' convention of
using the supplied bins, omitting the final bin from the auxiliary
regression even if their probabilities sum to less than 1. With
`include_tail=.true.`, the final bin is instead the complement of all
represented bins: its probability is 1 minus the covered probabilities
and its observed indicator is one for observations outside the covered
range. For a truncated set starting at zero, this includes all larger
counts. Use this option when testing a probability distribution with
unrepresented tail mass; avoid a very large number of rare individual
bins. If all probabilities are already covered, use the default.

For each bin, compute D=observed indicator minus model probability.
Let S denote the observation score matrix, and A=[S,D(:,1:k-1)], with
k bins. The test statistic equals the squared norm of the projection
of a vector of ones onto col(A), i.e. n times the uncentered R-squared
from regressing ones on A without an intercept. This is not the ordinary
Pearson frequency statistic. The numerical implementation first constructs
an orthonormal basis for S, then an independent basis for the additional
probability contrasts after residualizing on S. This gives the same
statistic without forming A' A or solving normal equations. The degrees
of freedom are rank(A)-rank(S), using numerical ranks of both matrices
rather than the upstream subtraction of the nominal score column count.
Zero effective degrees of freedom are rejected.

The result `count_probability_test_result` includes `statistic`, `pvalue`,
`df`, `rank_score`, `rank_aux`, `score_statistic`, `diff1` (n,k), `observed`
and `expected` (k), `status` and `message`. `score_statistic` is the
projection contribution of S alone; it should be near zero for a converged
unpenalized maximum-likelihood fit, because the sum of the observation
scores then vanishes. The full statistic includes this contribution as in
statsmodels; a nonnegligible score contribution is a warning that the
usual null reference distribution may not apply. Known probabilities use
no score columns. The implementation does not validate the model or its
MLE convergence, and is not designed for penalized fits or weights.

## Generalized Poisson dispersion

`test_poisson_dispersion_generic(y,mu,exog_new_test,exog_new_control,score_obs, &`
`use_endog,cov_type,use_t,wald)` uses a no-intercept artificial regression
of g=( (y-mu)^2 - y )/mu on the variance-function test regressors. Set
`use_endog=.false.` to subtract mu instead of y. Test regressors are
required, controls and fitted-model score regressors are optional. All
regressor matrices have observations in rows. No intercept is inserted;
include a constant column explicitly when required. For NB1 and NB2
variance alternatives, test regressors are respectively a constant and mu.
Test covariates need not be the covariates in the original count model.

The Fortran interface takes `score_obs` directly in place of Python's
`include_score` flag. The supplied `exog_new_control` is actually used as
an auxiliary nuisance design; statsmodels 0.14.6 erroneously appends
`score_obs` instead (and can reference an undefined variable when scores
are not requested). This bug is not reproduced. With neither controls nor
scores, the default test is the overall n times uncentered R-squared with
chi-square reference, as in upstream; the covariance and F options do not
change this statistic. Set `wald=.true.` for a covariance-based Wald test
even with no controls. With control or score columns the test is always a
Wald test of the additional test-regressor subspace.

Covariance options are `nonrobust`, `HC0`, `HC1`, `HC2`, `HC3` (default).
The default Wald reference is chi-square; `use_t=.true.` uses an F
reference, dividing the Wald quadratic form by the effective numerator
degrees of freedom. The returned `poisson_variance_test_result` includes
`statistic`, `pvalue`, `df`, `df_denom` (auxiliary residual degrees of
freedom), `rank_control`, `rank_aux`, `ssr` (original response units),
`cov_type`, `use_wald`, `use_f`, `status` and `message`.

The controls and score columns are projected out first. A scaled,
twice-reorthogonalized pivoted QR basis of the residualized test regressors
represents all identifiable test directions. The degrees of freedom are
the rank of that subspace; redundant or entirely confounded directions do
not inflate df. In that orthonormal basis the conventional coefficient
covariance is scalar times identity; heteroskedasticity-robust covariance
is the Gram matrix of the weighted basis (HC0 residual squared, HC1
residual-df adjustment, HC2 inverse one-minus-leverage, HC3 its square).
The weighted QR operations also transform the tested score vector so the
Wald quadratic form is computed without explicit covariance inversion.
A singular covariance in the tested subspace, no residual df, zero
residual variance for a Wald test, and unit leverage for HC2/HC3 are
reported as failures. The response is rescaled internally to avoid
unnecessary overflow. The inherited input limits for the variance test
are y<=1e12, 1e-12<=mu<=1e12.

Both tests are asymptotic diagnostics for independent, unweighted
observations. They can reject for reasons other than the particular
variance or distribution alternative, especially if the mean model is
misspecified. Small samples, sparse count cells, and very poorly
conditioned regressors can make asymptotic p-values unreliable. No
cluster/HAC/weighted variants or exact small-sample inference are
implemented. Numerical rank uses a 1e-12 residual-norm threshold after
unit column scaling, as in the other Poisson diagnostics. Dense QR uses
O(n*p^2) operations and O(n*p) storage for p auxiliary columns.

## Verification and usage

The reference generator uses statsmodels 0.14.6, SciPy and NumPy only at
fixture-generation time. The 60 reference datasets include 48 fitted
Poisson models and 12 fitted NB2 models, heterogeneous means, offsets,
underdispersed, overdispersed and zero-inflated responses. Independent SVD
projection gives 240 probability-test references, including complementary
bins; 120 of these were also checked against `test_chisquare_prob`.
Independent auxiliary OLS/covariance calculations give 480 generalized
variance-test references, including 192 direct comparisons with
`_test_poisson_dispersion_generic` (without the upstream control bug).
The Fortran tests also cover score-column redundancy and extreme scaling,
confounded test columns, reverse row order, invalid binning, known
probabilities and a 30,000-observation stress test.

```sh
python tools/generate_count_specification_reference.py
python tools/verify_count_specification_gfortran.py --all --regressions --jobs 4
```

Use a fresh `--build` directory for a clean dependency-ordered build.
For standard FPM execution:

```sh
fpm build
fpm test --target test_count_specification
fpm run --example count_specification_example
```

## Recommended next development

Implement binomial equivalence test power and rejection regions in
`statsmodels.stats.proportion`: `binom_test_reject_interval`,
`binom_tost_reject_interval`, `power_binom_tost`, and `power_ztost_prop`.
These are new algorithms that complement the existing binomial tests and
proportion TOST procedures.
