# v0.267.0: GEE score tests for nested regression models

Implements `GEE.compare_score_test` in statsmodels 0.14.6 for the three
canonical families (Gaussian identity, Bernoulli logit, Poisson log) and
all six ordinary working correlation structures in this library.

## API

```fortran
use statsmodels, only: gee_fit, gee_results, gee_score_test_result, &
    gee_compare_score_test
! x must include any desired intercept.
fit = gee_fit(y,x,groups,family="poisson",cov_struct="exchangeable")
if (fit%status /= 0) error stop fit%message
test = gee_compare_score_test(fit,y,x,z,groups)
if (test%status /= 0) error stop test%message
print *, test%statistic, test%df, test%pvalue
```

`gee_score_test` is an alias for `gee_compare_score_test`. The null fit
must be converged and unpenalized. Only the null model is fitted. `z`
(`exog_extra` in the function interface) contains the additional columns
of the alternative. Supply the original response, null design and
cluster labels in the same observation order as the null fit. The
original offset is already incorporated in `fit%fittedvalues` and does
not need to be supplied again. The routine checks dimensions, group
count and approximate null stationarity, but cannot independently verify
that supplied inputs are the original data, order or cluster assignments.

For nested GEE, supply the original additional hierarchy labels in
`dep_data=...`. For unstructured and elapsed-time stationary GEE, supply
the original integer measurement occasions in `time=...`. Grid stationary
GEE and grid AR(1) use within-cluster input order. Pass the original
extended result type for nested, unstructured and stationary GEE, not a
copy sliced to `gee_results` (which would lose dependence parameters).
The null fit's working correlation, including any projection or shrinkage,
is retained. No alternative-model correlation update is performed.
The score covariance uses the ordinary uncentered cluster sandwich meat,
regardless of the null fit's selected inference covariance type.

### Linear equality restrictions

For a restriction on coefficients of a larger design X, e.g. equal
slopes for x1 and x2, construct the reduced design manually: `x(:,1)=1`,
`x(:,2)=x1+x2`, and `z(:,1)=x1-x2`. Fit the null GEE with `x` and call the
score test with `z`. More generally for R beta = q, let beta0 be a
particular solution and N a basis of the null space of R. Use X*N as the
null design and add X*beta0 to the original offset. Supply any additional
columns spanning the full model together with the null design. This
version does not solve R beta = q automatically or fit fully fixed null
models (the existing GEE fitter requires at least one free predictor).

## Formula

At the null estimate, let Dg be the derivative of the enlarged mean
with respect to coefficients and Vg the working covariance (omitting the
common scale, which cancels from the statistic). Define B = sum Dg' Vg^-1
Dg and sg = Dg' Vg^-1 (yg - mug). Partition into null (1) and added (2)
coordinates. The efficient cluster score is

```
ug = sg2 - B21 B11^-1 sg1
s = sum_g ug
C = sum_g ug ug'
T = s' C^-1 s
```

The reference distribution is chi-square with degrees of freedom equal
to the rank increment from the added predictors. This is the robust GEE
score test discussed by Guo and Pan (2002), and is equivalent to the
block formula in statsmodels at a stationary null fit. The Fortran
implementation explicitly removes the numerical residual null score.
It uses two-pass column orthogonalization and rescaling to unit RMS,
then directly recomputes efficient cluster scores with projected design
columns, avoiding subtraction of nearly equal sandwich blocks. Redundant
added columns are discarded using a relative 1e-12 rank tolerance.
Existing structured GEE matrix solvers are reused for nested,
unstructured and stationary GEE; direct whitening uses linear storage
for independence, exchangeable and AR(1). There is no dense
observation-level covariance allocation for these structures other than
the existing bounded-size unstructured covariance. The chi-square tail
is evaluated directly with the regularized upper incomplete gamma.

Result fields: `statistic`, `pvalue`, `df`, `rank_null`, `rank_full`,
`n_groups`, `null_score_norm`, `efficient_score`, `score_covariance`,
`status`, `message`. The score vector and covariance are returned in the
internally orthogonalized and rescaled added-design coordinates, not the
original predictor units; only the joint statistic is basis-invariant.
The null score norm is in the internal unit-RMS coordinates. Status:
0 success; 1 invalid input or incompatible result; 2 rank-deficient null,
invalid working covariance or nonstationary null fit; 3 no additional
independent directions; 4 insufficient clusters or singular/near-singular
robust covariance. Invalid statistics and p-values are quiet NaNs.
At least two independent clusters are required, and the tested dimension
must be strictly less than the number of clusters (a conservative
finite-sample safeguard). Rank-deficient score covariance is reported
rather than silently applying a generalized inverse and retaining the
nominal degrees of freedom. Asymptotic chi-square inference can be poor
with few independent clusters. Observation weights, regularized and
categorical GEE, bias-reduced score covariance and small-sample reference
distributions are not implemented. Input responses and fitted means are
limited to absolute magnitude 1e60. Intermediate arithmetic must be
representable.

## Reproduction

```
python tools/generate_gee_score_reference.py
python tools/verify_gee_score_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_gee_score
fpm run --example gee_score_example
```

The Python generator uses the independently established working matrices
from earlier GEE fixtures, compares the dense efficient-score calculation
with statsmodels `GEE.compare_score_test` at the same null fit and never
fits the alternative. The new fixture is paired with the existing
`gee_bias_reduced_reference.dat`. Tests cover all three families and six
structures, rank invariance, rescaling and a 60,000-observation analytical
case. See the build verification notes for actual test results.
