# v0.311.0 — Categorical contrasts and complete two-factor designs

Independent Fortran implementation of the mathematical procedures in
`statsmodels.sandbox.stats.contrast_tools` (statsmodels 0.14.6), extending
its experimental `TwoWay` and unfinished `dummy_nested` helpers. No Python
code or external numerical libraries are required to use the Fortran routines.
All public interfaces are available from `statsmodels` or directly from
`statsmodels_contrast_tools`.

## Contrast construction

* `contrast_allpairs(nm)` returns an `nm*(nm-1)/2` by `nm` matrix, each
  row comparing level i minus level j for i<j (lexicographic order).
* `contrast_all_one(nm,reference)` returns reference-minus-other contrasts
  in increasing order of the other level. `reference` defaults to 1.
* `contrast_diff_mean(nm)` returns `I - J/nm`, with nm rows and rank nm-1.
  Its rows compare each level with the equally weighted mean. It is
  redundant, so remove a row before using it as a joint full-rank F test.
* `contrast_labels(contrasts,names,reverse)` formats signed linear
  combinations of the supplied character names, with optional reversed
  term order. This fixes the upstream Python 3 zip-slicing error.
* `call contrast_product(n1,n2,c1,c2,pairs)` constructs conditional
  effects for factor 1 at every level of factor 2 and vice versa. In keeping
  with the upstream `contrast_product`, the sign is **other minus reference**
  (the negative of `contrast_all_one` or `contrast_allpairs`). By default
  the reference is the first level; `pairs=.true.` requests every pair.
* `call factorial_contrasts(n1,n2,main1,main2,interaction)` constructs
  independent equal-cell-weight marginal contrasts and difference-in-
  differences interaction contrasts. The latter are the Kronecker product
  of the two reference contrast matrices. All two-factor cell-mean columns
  follow the ordering `(A1,B1),(A1,B2),...,(A2,B1),...` (B varies fastest).
  Marginal contrasts give equal weight to levels of the other factor,
  even with unequal cell counts. These are not observation-weighted marginal
  means, nor are they generally the Type II ANOVA hypotheses.

## Dummy encodings and group means

`d=dummy_1d(labels,levels)` returns a real64 one-hot matrix for an integer
vector. Optional allocatable integer output `levels` contains the sorted
observed labels. Negative and nonconsecutive identifiers are supported;
unused integer labels do not create zero columns, unlike the upstream
unnamed integer interface. Group coding uses a stable merge sort.

`d=dummy_product(d1,d2,method)` accepts two full one-hot matrices with the
same number of rows. `method='full'` (default) returns cell indicators;
`'drop-first'` or `'drop-last'` returns the intercept, retained columns
of factor 1, retained columns of factor 2, and their interactions. The
column order matches upstream. The method works with singleton factors
and also constructs empty-cell columns (the resulting design may be
rank deficient, so fitting is a separate operation).

`d=dummy_nested(parent,child,method)` accepts full one-hot matrices where
each child column belongs to exactly one parent column, all levels are
observed, and the rows need not be sorted. Child labels must identify
subgroups globally, not merely within each parent. `'full'` returns the
child matrix; the reduced encodings drop one child indicator per parent
(first or last by column order) and one parent indicator globally, and
add an intercept. This produces a full-rank basis even if a parent has
only one child. Invalid nesting is rejected. Unlike upstream, no sorted
row assumption is made and the returned object is consistently a matrix.

`call dummy_limits(d,first,last,status)` verifies that the one-hot matrix
is sorted by column order with no unused levels. The two allocatable
integer arrays give 1-based **inclusive** row limits, unlike Python's
0-based half-open slices. Status zero denotes success.

`groupmean_d(x,d)` computes means along the observation dimension of a
rank-one, rank-two or rank-three array x. The group dimension is last in
the result. Nonnegative finite weights, not just binary indicators,
are allowed in d. Weights are normalized separately within each group
using their maximum before summation. Empty groups return NaN. Finite
observations are required; the routine does not silently drop missing data.

## Reparameterization and fitting

`tr=dummy_transform_fit(d1,d2)` solves for C such that d1*C=d2, and its
inverse, using the existing SVD pseudoinverse. Both designs must be finite,
full column rank, have the same shape, and span the same column space.
`tr%status=0` signifies success. `tr%transf_matrix` and
`tr%invtransf_matrix` store C and C^-1. `tr%dot_left(a)` transforms a
coefficient vector from the d2 basis to the d1 basis, and
`tr%dot_right(r)` converts a design or restriction matrix from the d1
basis to the d2 basis. The inverse methods are `inv_dot_left` and
`inv_dot_right`. For covariance, use `C V C^T` or the inverse transform.

`out=two_way_fit(y,factor1,factor2,cov_type,use_t)` fits the complete
intercept/main-effects/interaction model with drop-first coding via the
existing `ols` routine. Both factors are integer vectors. The model
requires every factor combination to be observed and positive residual
degrees of freedom. No balance assumption is imposed. Covariance methods
are `nonrobust` (default), `HC0`, `HC1`, `HC2`, and `HC3`; the underlying
OLS also supports `HAC` at its default bandwidth zero (use `ols` directly
for configurable HAC lags). HC2/HC3 cannot be estimated with singleton
cells (leverage one). `use_t` is optional; the default is t inference
for the conventional covariance and normal inference for robust covariance.

* `out%status`, `%message` give the fit diagnostics.
* `%levels1`, `%levels2`, `%counts`, `%params`, `%cov_params` contain
  sorted factor identifiers, cell counts, cell means and their covariance.
* `%fit` is the ordinary `regression_results` object in treatment coding,
  and `%cell_design` is the matrix mapping treatment coefficients to cell
  means. Thus existing prediction, ANOVA, t, F and Wald routines can be
  used without a second estimator. With two non-singleton factors the
  ANOVA term identifiers for `%fit%exog` are 0 for the intercept, 1 for
  n1-1 columns, 2 for n2-1 columns, and 3 for (n1-1)*(n2-1) columns.
  For example, Type III ANOVA on the treatment coding tests the interaction
  and reference-level main effects; to test equal-cell marginal means,
  use the dedicated marginal tests below.
* `%t_test(r,q)` and `%f_test(r,q)` take restrictions in the cell-mean
  parameterization and call the existing regression testing machinery.
  For a chi-square test, call `%fit%wald_test(matmul(r,%cell_design))`
  (with the actual object name in place of the leading `%`).
* `%ttest_conditional_effect(factorind,pairs)` returns a vector of
  `hypothesis_results` for the rows of the corresponding `contrast_product`.
  `%r_nointer()` gives the no-interaction restrictions in cell-mean
  coordinates, `%ttest_interaction()` returns their individual tests, and
  `%ftest_interaction()` gives the joint F test. `%ftest_marginal(1)` or
  `(2)` tests equality of the equally weighted marginal means.

Array constructors return empty arrays for invalid shapes/arguments or
infeasible dense sizes (20 million entries per checked matrix); valid
zero-contrast cases have zero rows and the expected column count. Fit
objects give a nonzero status and message for invalid inputs. The
underlying regression tests require independent restrictions for joint
F/Wald tests and strictly positive variances. Classical F inference
assumes independent Gaussian homoskedastic errors; robust F references
are approximate. Individual pairwise p-values are unadjusted for multiple
comparisons. The complete two-factor estimator rejects empty cells rather
than reporting nonestimable effects, and does not implement missing
observation handling, random effects, or generalized linear models.

## Verification

`tools/generate_contrast_tools_reference.py` constructs 80 balanced and
unbalanced factorial regression cases covering five covariance choices,
and 48 nested-design/weighted-mean cases. References use NumPy independent
Kronecker products, matrix ranks and weighted group sums, and statsmodels
OLS fits in both cell-mean and treatment parameterizations. The generator
performs 272 additional upstream checks (dummy encoding, basis transforms,
and OLS parameterizations); `contrast_product` and `groupmean_d` in the
original sandbox have Python/NumPy indexing defects, so their mathematical
formulas are used rather than running those broken helpers.

`test/test_contrast_tools.f90` checks contrasts, parameterizations,
conditional, interaction and marginal inference, cell means, covariance,
permutation invariance, and nested designs. It also tests singleton factors,
empty cells, invalid nesting, invalid transforms, empty group means,
extreme weights and the label formatter. The initial suite passed 558285
scalar numerical/integer comparisons, maximum scaled discrepancy
3.5224e-14. `example/contrast_tools_example.f90` demonstrates a two-factor
experiment with a significant interaction.

GNU Fortran 14.2 with `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=all -fbacktrace -O0` compiled or reused
all 232 library units and all 647 test/example sources. Six earlier runtime
suites passed: regression, anova_lm, anova_compare, oneway, oneway_ls, manova.
Eight omitted earlier fixtures were temporarily restored from v0.302.0 for
these checks and are excluded from the reduced archive. FPM was unavailable.
The linker emitted pre-existing executable-stack warnings.

Regenerate and verify with:

    python tools/generate_contrast_tools_reference.py
    python tools/verify_contrast_tools_gfortran.py --all --jobs 4

Use `--regressions` after restoring omitted earlier fixtures.

## Next development

Translate and extend `multicontrast_pvalues` from
`statsmodels.sandbox.stats.multicomp`, adding general maximum-t tests and
simultaneous confidence intervals, including correlated contrasts and
singular contrast covariance matrices. Reuse the multivariate normal and
Student-t probability infrastructure where appropriate.
