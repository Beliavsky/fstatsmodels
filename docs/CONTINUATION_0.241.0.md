# v0.241.0 — Poisson dispersion and zero-inflation diagnostics

Implements four functions from `statsmodels.discrete._diagnostics_count`
(reference version 0.14.6) in `src/poisson_diagnostics.f90`, independently
using the statistical formulas. All functions and their result types are
re-exported by `statsmodels`. No new Fortran or FPM dependencies.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp=>real64
use statsmodels, only: glm_poisson, glm_results, &
    test_poisson_dispersion, test_poisson_zeros, &
    test_poisson_zeroinflation_broek, test_poisson_zeroinflation_jh, &
    poisson_dispersion_results, poisson_zero_test_result, &
    poisson_inflation_test_result

type(glm_results) :: fit
type(poisson_dispersion_results) :: disp
type(poisson_zero_test_result) :: zeros, broek
type(poisson_inflation_test_result) :: jh

fit=glm_poisson(y,x)
if (fit%status/=0) error stop 'Poisson fit failed'
disp=test_poisson_dispersion(y,fit%fittedvalues)
zeros=test_poisson_zeros(y,fit%fittedvalues,x)
broek=test_poisson_zeroinflation_broek(y,fit%fittedvalues)
jh=test_poisson_zeroinflation_jh(y,fit%fittedvalues,x,exog_infl=z)
```

`y` is a real(dp) vector of nonnegative integer-valued observations; `mu`
contains positive response-scale fitted means, not the linear predictor.
These routines expect ordinary independent-observation Poisson maximum
likelihood fits (including correctly fitted known offsets/exposure). They
are not weighted, cluster-robust or survey-design diagnostics. The mean
model must be correctly specified for the dispersion test interpretation.
The raw-array interface also works with externally estimated Poisson
models. No fitting or model verification is performed internally, except
that the Broek test checks the balance of observed and fitted totals.

For design-dependent tests, `x` must be the actual fitted design including
an intercept when used (e.g. call `add_constant` first instead of relying on
an implicitly inserted intercept). `exog_infl` is an optional separate
design and defaults to a single intercept column. It may be the same as
`x`, but does not have to be. Both matrices use observations in rows.

## Dispersion tests

`test_poisson_dispersion(y,mu,statsmodels_compat)` returns seven signed
normal statistics, two-sided p-values, method and alternative descriptions
and seven `test_status` values. Positive statistics indicate evidence of
overdispersion. Let r=y-mu, g=(r^2-y)/mu. Dean A is
`sum(r^2-mu)/sqrt(2*sum(mu^2))`, Dean B is `sum(r^2-y)` over the same
normalizer, and Dean C is `sum(g)/sqrt(2*n)`. The four Cameron–Trivedi
statistics are the normal-reference t-statistics in the one-column
auxiliary regressions of g on mu (NB2) or ones (NB1), with conventional
or HC3 covariance. These correspond to variance alternatives
mu*(1+alpha*mu) or mu*(1+alpha), respectively.

In statsmodels 0.14.6 the nonrobust CT NB1 calculation duplicates the NB2
predictor. The default fixes that: the fifth statistic uses a constant
regressor, consistent with the NB1 variance specification. Set
`statsmodels_compat=.true.` to reproduce the upstream duplication. The
other six statistics use the upstream conventions. The returned arrays are
in upstream order: Dean A, Dean B, Dean C, CT nb2, CT nb1, CT nb2 HC3,
CT nb1 HC3. `status=0` means all tests were evaluated; `status=2` means the
three Dean tests are valid but at least one CT statistic is undefined
(zero residual variance or unit leverage); its statistic and p-value are
quiet NaNs, and its individual `test_status` is nonzero. `status=1` indicates
invalid input. The NB1 and NB2 regressions use scalar dot products and
norms rather than constructing auxiliary regression result objects.

## Zero modification tests

`test_poisson_zeros(y,mu,x)` is the He et al./Tang and Tang test of observed
minus expected zero counts, with the variance adjusted for estimated
Poisson regression coefficients. `test_poisson_zeroinflation_broek(y,mu)`
is the van den Broek score test for a constant zero-modification
probability, requiring an intercept in the fitted mean model (total
residuals within 1e-7 of total fitted counts, relatively). The sign of
both z-statistics distinguishes excess zeros (positive) and deficient
zeros (negative). The returned `poisson_zero_test_result` includes
`statistic`, `pvalue`, `pvalue_excess`, `pvalue_deficit`, `chi2`,
`pvalue_chi2`, `df_chi2`, `score`, `variance`, `status` and `message`.
For upstream naming compatibility, `pvalue_smaller` equals the upper
normal tail (`pvalue_excess`) and `pvalue_larger` the lower tail
(`pvalue_deficit`). `rank_design` is populated for the regression-adjusted
zero-count test. The Broek variance uses the fitted rather than observed
total, identical at an exact intercept score solution, and stable for
very small means.

`test_poisson_zeroinflation_jh(y,mu,x,exog_infl,statsmodels_compat)`
returns a chi-square score test statistic, p-value, degrees of freedom,
`rank_score`, `rank_design`, `status` and `message`. The default uses the
numerical rank of the efficient information factor, so exact redundant
inflation covariates do not increase the degrees of freedom. With
`statsmodels_compat=.true.` the degrees of freedom are the total number
of inflation columns, as in statsmodels 0.14.6; this flag does not change
the stable rank-revealing calculation of the statistic.

These are specification tests, not tests that uniquely identify a ZIP
model. They can reject under misspecified means, other types of count
distribution, overdispersion, zero deflation, or other departures from
Poisson. The p-values are asymptotic normal or chi-square approximations;
extreme sparsity, small samples and rare predicted events can invalidate
those approximations even if the calculations are numerically accurate.

## Stable information calculation

For p=exp(-mu), W=diag(mu), and P the orthogonal projector onto
sqrt(W)*X, the He/Tang variance is

    ||(I-P)*sqrt(mu)*p||^2 + sum(p*(1-p)-mu*p^2).

The second term is nonnegative and is evaluated as
`exp(-2*mu)*(expm1(mu)-mu)` for small mu. For the JH test let Z be the
inflation design. Its efficient information is the Gram matrix of the
stacked factor

    B = [(I-P)*sqrt(W)*Z ; diag(sqrt(expm1(mu)-mu))*Z].

This avoids subtracting a nearly equal cross-information matrix from the
inflation information. A series evaluates `expm1(mu)-mu` near zero.
The basis for X and B uses column scaling and twice-reorthogonalized,
pivoted modified Gram–Schmidt. The same column operations applied to the
inflation score express it in orthonormal coordinates, so the squared
norm of the independent coordinates gives the LM statistic without
explicitly inverting a covariance. Numerical rank uses a residual
column-norm threshold 1e-12 after unit-norm scaling. Rank-deficient X
is handled by its column space; a completely zero-rank design is rejected.
As with any numerical rank decision, nearly dependent predictors can
change the effective rank at the chosen tolerance.

All routines require n>=2, y<=1e12, and 1e-12<=mu<=1e12. The count
and inflation designs must be finite, with 1<=number of count columns<n
and 1<=number of inflation columns<=n. Broek and JH restrict mu<=600
to keep score exponentiation and squared statistics representable.
The zeros test reports failure if its variance underflows to zero;
a squared statistic exceeding the representable range is positive IEEE
infinity, with a zero p-value. Undefined diagnostics return nonzero status.
Large sparse problems with many columns can still be expensive (dense
QR, O(n*p^2) operations and O(n*p) storage); no sparse-design interface
is provided. Extremely small p-values may underflow to zero.

## Reference verification

`tools/generate_poisson_diagnostics_reference.py` creates 96 fitted
Poisson datasets using statsmodels 0.14.6: Poisson, negative binomial,
zero-inflated, underdispersed and heterogeneous count samples; with and
without intercepts, offsets and variable inflation designs. All 96
sets of dispersion and zero-count tests, both constant and variable JH
scores, and 84 applicable Broek tests were checked. The corrected NB1
reference uses statsmodels OLS on ones (84 of the 96 NB1 statistics differ
from the upstream duplicate). Independent Schur-complement formulas for
the zero diagnostics match upstream in the regular reference datasets.
The Fortran test checks 3,909 scalar comparisons, including redundant
columns, row reversals, predictor rescalings by 1e150 and 1e-150,
small means at 1e-12, large means at 600, partial failure and invalid
input, and a 30,000-row stress test. The small-mean arithmetic stress
uses artificial raw means, not a valid fitted model, and does not imply
calibrated inference at such means.

Reproduce:

```sh
python tools/generate_poisson_diagnostics_reference.py
python tools/verify_poisson_diagnostics_gfortran.py --all --regressions --jobs 4
```

Standard FPM commands:

```sh
fpm build
fpm test --target test_poisson_diagnostics
fpm run --example poisson_diagnostics_example
```

## Recommended next development

Implement the count-distribution goodness-of-fit test
`statsmodels.discrete._diagnostics_count.test_chisquare_prob`, including
probability-bin aggregation, an outer-product-of-gradients conditional
moment test adjusted for model score estimation, and rank-aware inference.
The generic variance-function score test `_test_poisson_dispersion_generic`
is another useful follow-up.
