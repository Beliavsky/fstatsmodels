# Continuation 0.302.0 — kernel functional-form specification tests

## Scope

New `src/functional_form.f90` implements the residual-product kernel test
in `statsmodels.sandbox.nonparametric.kernel_extras.TestFForm` (statsmodels
0.14.6), with a symmetric product kernel, independent Mammen wild-bootstrap
multipliers and null-model refitting. Existing estimators are unchanged.
All new public names are also exported by the `statsmodels` umbrella module.

## Usage

```fortran
use statsmodels, only : test_fform, fform_statistic, fform_results
! x(n,k) contains the original predictors, without an intercept column.
! y(n) contains the response.
type(fform_results) :: fit
fit = test_fform(y,x,bw_method='cv_ml',nboot=999,seed=42)
if (fit%status /= 0) error stop trim(fit%message)
print *, fit%statistic, fit%pvalue, fit%mc_se
```

`test_fform(y,x,bw,var_type,bw_method,cv_factors,nboot,seed,estimator,predict,
add_intercept,center_bootstrap,uniforms,max_pairs)` returns `fform_results`.
Arguments after x are optional. Without callbacks it fits OLS with an
intercept (set `add_intercept=.false.` for a no-intercept null). A non-OLS
null can be specified by supplying **both** callbacks:

- `fform_estimator_callback(y,x,params,status)`: a subroutine taking
  `real(dp), intent(in) :: y(:), x(:,:)` and returning
  `real(dp), allocatable, intent(out) :: params(:)` plus integer status.
- `fform_predict_callback(x,params,fitted,status)`: a subroutine accepting
  the original predictors and estimated parameters and filling the caller's
  allocated `fitted(:)` and integer status. Use status zero for success.

`example/functional_form_example.f90` illustrates a quadratic null through
callbacks; the kernel uses the original predictor, not its polynomial
expansion. The callback receives the same design for the observed and all
bootstrap samples. The built-in OLS model requires positive residual degrees
of freedom. The user is responsible for valid callback fits and for making
all tested variables available to the model.

`fform_statistic(resid,x,bw,var_type,bw_method,cv_factors,center,max_pairs)`
calculates the statistic without fitting or simulation. `center` defaults to
true. Both procedures require at least three observations and one predictor.
The statistic for symmetric kernel K uses pairs i>j:

    a_ij = u_i u_j K(x_i,x_j)
    T = sqrt(n/(n-1)) sum(a_ij) / sqrt(sum(a_ij**2)).

This is algebraically equivalent to the upstream ordered-pair statistic
when pair weights are symmetric. Continuous kernels are Gaussian density
kernels, unordered kernels are Aitchison–Aitken, and ordered kernels are
Wang–Ryzin. Full-sample level counts are used for unordered kernels: the
upstream leave-one-out counts can produce asymmetry for singleton levels.
Ordered columns require integer category codes; unordered labels may be any
finite numeric values. Remove constant categorical predictors. Continuous
bandwidths must be positive; nominal bandwidths range from 0 to (c-1)/c;
ordered bandwidths range from 0 (inclusive) to 1 (exclusive).

## Bandwidths and bootstrap

`bw` fixes all bandwidths. `var_type` defaults to all 'c'; use one 'c', 'u'
or 'o' character per column. `bw_method='normal_reference'` (default)
uses 1.06 times the population standard deviation times n^(-1/(4+k)) for
continuous and ordered columns. Nominal bandwidths use the category-count
cap in place of the standard deviation, to avoid dependence on arbitrary
category labels. Ordered automatic bandwidths are capped at 0.999. Remove
constant continuous predictors for automatic selection.

`bw_method='cv_ml'` minimizes negative mean leave-one-out log density over a
finite, common-multiplier grid, default [0.25,0.5,0.75,1,1.5,2,4]. Supply
positive `cv_factors(:)` to change this grid. The bandwidth is selected from
X alone and is held fixed in the bootstrap. The method is not the upstream
multidimensional continuous optimizer. The returned `bandwidth`,
`bandwidth_method`, `cv_factors`, `cv_scores` and `bandwidth_score` record
selection. CV scores are allocated only for CV selection.

Observed residuals are centered; bootstrap responses are fitted values plus
centered residuals multiplied independently by (1-sqrt(5))/2 or
(1+sqrt(5))/2, with probabilities (1+sqrt(5))/(2sqrt(5)) and its complement.
The model is refitted each time. Bootstrap residuals are also centered by
default; `center_bootstrap=.false.` reproduces the upstream uncentered
bootstrap convention. The finite-simulation p-value is
(1 + count(T_boot >= T_obs))/(B+1), not a percentile category. Default
`nboot=199`; `nboot=0` uses only the asymptotic one-sided standard-normal
reference. `asymptotic_pvalue` is always returned for a valid statistic,
but its accuracy can be poor for small samples, fixed bandwidths or
categorical-only models. Prefer bootstrap calibration. The reported `mc_se`
is a plug-in simulation standard error, not uncertainty in model parameters.
A user-supplied `uniforms(n,B)` array provides externally controlled draws;
if nboot is not given, B is inferred from the array. A local Park–Miller RNG
with a fixed default seed gives reproducible results without changing the
Fortran intrinsic random-number generator. Explicit seed overrides it.

## Results and limitations

Status codes: `fform_success=0`, `fform_invalid=1`, `fform_degenerate=2`,
`fform_fit_failed=3`, `fform_budget=4`. Check status before consuming output.
`failed_replication` identifies a failed bootstrap refit or undefined
bootstrap statistic. Replications are not silently discarded. On failure
the bootstrap p-value is unavailable. `nrep`, `exceedances`, `statistic`,
`pvalue`, `asymptotic_pvalue`, `pvalue_method`, `mc_se`,
`bootstrap_statistics`, `params`, `fittedvalues`, `resid` and `message`
provide diagnostic information. Raw fitted residuals are retained in `resid`.

Pair weights are cached as logs, and signed residual products are accumulated
with a common log shift and compensated sums. This avoids typical kernel
and residual-product underflow. Exactly zero centered residuals or no
nonzero weighted pairs yield an undefined statistic. Nearly perfect fits
can still be sensitive to numerical roundoff. Cache storage is O(n^2), with
one entry per unordered pair and a default `max_pairs=5000000` (about 40 MB
in double precision). Bootstrap computation is O(B*n^2) plus null fitting;
no parallel bootstrap or clustered/serial wild bootstrap is implemented.
The procedure assumes independent observations; the wild bootstrap allows
heteroskedasticity but not serial or cluster dependence. The bootstrap tests
the specified model against kernel-detectable conditional mean departures,
not every feature of the conditional response distribution. In finite samples
nonrejection is not proof of the null. The implementation is intended for
moderate datasets.

## Verification

```sh
python tools/generate_functional_form_reference.py
python tools/verify_functional_form_gfortran.py --all --regressions --jobs 4
```

References use NumPy least squares, SciPy logsumexp and normal probabilities,
and statsmodels 0.14.6 TestFForm._compute_test_stat for 96 direct comparisons.
Tests passed 144 statistic/bandwidth cases, 48 bootstrap cases, 1,245
independent bootstrap refits, and 4,026 scalar numerical comparisons, with
maximum scaled discrepancy 7.62168e-14 (statistic/bandwidth only 1.16573e-15).
The reference cases include continuous, ordered, unordered, mixed and
singleton categories, tiny bandwidths, fixed and selected bandwidths,
intercept/no-intercept models and quadratic callbacks. Additional tests
check scale and permutation invariance, nominal relabeling, local seed
reproducibility, unchanged global RNG, failed refits, invalid inputs and
cache budgets. The example returns p=0.005 for a misspecified linear null and
p=1 for a quadratic null using the same bandwidth and 199 draws. These are
illustrative results for the fixed example, not power or size guarantees.

The complete build compiled or reused all 223 library units and 629 test/example
source files; all 25 earlier runtime regression suites passed. Verification
used GNU Fortran 14.2 with runtime checks enabled; FPM was unavailable.
The linker emitted pre-existing executable-stack warnings for callbacks.
All 2,021 paths from v0.301.0 are preserved in the full 2,028-file source tree.
The reduced archive omits only unchanged earlier reference fixtures, listed
in OMITTED_PREVIOUS_FIXTURES.txt, and retains the new test fixture.

## Recommended next development

Implement kernel-regression variable significance tests corresponding to
`TestRegCoefC` and `TestRegCoefD` from statsmodels.nonparametric.kernel_regression:
continuous marginal-effect tests, ordered/unordered predictor relevance,
joint continuous-variable tests, and reproducible null bootstrap calibration.
This adds a distinct nonparametric inference capability.
