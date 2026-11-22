# Statsmodels-to-Fortran v0.177.0 — Oaxaca–Blinder decomposition

## New algorithm family

Implemented `statsmodels.stats.oaxaca.OaxacaBlinder` point estimates from
Python statsmodels **0.14.6** in `src/oaxaca.f90` (both FPM variants):

- **`oaxaca_two_fold`** partitions the group-mean gap into `unexplained` and
  `explained` effects. The nondiscriminatory-reference coefficient vector may
  use `pooled`, `nuemark` (spelling matches statsmodels), `cotton`, `reimers`,
  or `self_submitted` (with weight for the first/higher-mean group).
- **`oaxaca_three_fold`** partitions the gap into `endowments` (group
  differences in predictors), `coefficients` (differences in regression
  coefficients), and `interaction` effects.

Both procedures are also exported from `use statsmodels`. The return type
`oaxaca_results` provides the gap and effects, the ordered group labels and
actual sample sizes, each group's mean predictors and fitted coefficients,
optional reference coefficients for the two-fold method, a model-type marker,
and a nonzero `status` plus `message` for invalid input.

## Fortran usage

```fortran
use statsmodels, only : oaxaca_two_fold, oaxaca_three_fold, oaxaca_results
real(real64) :: y(nobs), x(nobs,ncols)
type(oaxaca_results) :: two, three

! x(:,bifurcate) identifies the two groups. Column index is 1-based.
! If x already contains an intercept, the default hasconst=.true. is correct.
two = oaxaca_two_fold(y, x, bifurcate=1, hasconst=.false., &
                      method='pooled', swap=.true.)
three = oaxaca_three_fold(y, x, bifurcate=1, hasconst=.false.)
if (two%status /= 0) error stop 'Oaxaca two-fold failed'
if (three%status /= 0) error stop 'Oaxaca three-fold failed'
```

The `exog` matrix **contains** the group label column, just as with Python's
`OaxacaBlinder(endog, exog, bifurcate, ...)`. The grouping column is excluded
from the separate group regressions. With `hasconst=.false.`, a column of ones
is appended (rather than prepended) to match statsmodels' coefficient order.
The default `swap=.true.` makes the first group the higher-mean group; set
`swap=.false.` to retain ascending label order and a potentially negative gap.

For two-fold reference coefficients, `pooled` includes the indicator in the
full pooled OLS regression and then drops its coefficient; `nuemark` pools
without the indicator; `cotton` and `reimers` average the two group-specific
coefficient vectors using sample-size and half/half weights, respectively;
`self_submitted` uses `weight * beta_first + (1-weight) * beta_second`.
Weight must be in [0,1]. For reproducible compatibility with **statsmodels
0.14.6**, the Cotton choice uses the *original pre-swap sample-size weights*
even when `swap=.true.` reverses the two group fits. The result's `n_first`
and `n_second` fields instead correctly report the **actual** ordered group
sizes. This explicitly documents a subtle behavior of the Python reference.

For any full-rank group-specific design, the effect components add up to
the group mean gap, within floating-point error. All variables must be
finite; the grouping column must contain exactly two labels; each group must
have more observations than estimated regression coefficients. Rank-deficient
designs and invalid method/weight arguments return nonzero status and a
message rather than terminating the program. `hasconst=.true.` assumes an
existing intercept; the caller must supply one if the regression needs it.

## Validation

`tools/generate_oaxaca_reference.py` writes a deterministic reference fixture
using Python statsmodels 0.14.6 and NumPy. `test/test_oaxaca.f90` verifies
**256 datasets × six decompositions = 1,536 reference decompositions**:

- Two-fold decompositions with each of the five coefficient references;
- Three-fold endowment, coefficient, and interaction effects;
- Different group labels, group sizes, group ordering and signs, random row
  ordering, positive/negative mean gaps, arbitrary indicator/intercept-column
  placement, and fitted intercept added or supplied;
- Reference coefficient vectors, group means, group ordering/counts, and
  the decomposition identities, plus 13 invalid-input/status cases.

**Both** portable and BLAS/LAPACK variants passed **38,541 numerical and
validation checks**. Maximum scaled absolute discrepancy: **6.7235e-14**
(portable), **7.5694e-14** (BLAS/LAPACK).

Strict GNU Fortran 14.2.0 flags: `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=bounds -O0`. **132/132** portable library
sources and **133/133** BLAS/LAPACK library sources compiled or reused from
verified prior builds. **373/373** example and test source files compiled or
reused in each variant. New example, test, and retained panel/sandwich
covariance, moment conversion, OLS/ANOVA, recursive OLS, diagnostics,
goodness-of-fit, proportions, and Poisson-rate suites all ran successfully.
The BLAS/LAPACK variant linked with `-llapack -lblas`. Native Windows
`fpm build` was unavailable in this environment, so it has not been tested.

From either package root:

```sh
python tools/generate_oaxaca_reference.py
python tools/verify_oaxaca_gfortran.py --all
```

Pass an existing precompiled object directory as the first argument to the
verifier if you want to reuse unchanged library and test object files.

## Limitations and next work

The Fortran implementation currently provides **point decompositions only**.
Python's optional bootstrapped standard errors are not implemented. It
requires two groups, a linear specification, and full-rank group regressions.
It does not automatically assign causal or discrimination interpretations to
unexplained differences.

Further new-algorithm work might extend a separate statsmodels subpackage,
such as additional time-series model diagnostics or causal effect estimators,
rather than refining the Oaxaca implementation's existing features.
