# v0.238.0 — Empirical likelihood accelerated failure-time regression

Implements the estimation and inference algorithms of
`statsmodels.emplike.aft_el.emplikeAFT` / `AFTResults` (checked against
statsmodels 0.14.6), in `src/emplike.f90`. No additional numerical library
or external dependency is required. The source is an independent Fortran
implementation of the Kaplan–Meier weighted fit and constrained EM method.

## Public API

```fortran
use, intrinsic :: iso_fortran_env, only: dp => real64
use statsmodels, only: el_aft_fit, el_aft_test, el_aft_ci, &
    empirical_likelihood_aft_result, empirical_likelihood_aft_test_result, &
    empirical_likelihood_ci_result

type(empirical_likelihood_aft_result) :: fit
type(empirical_likelihood_aft_test_result) :: test
type(empirical_likelihood_ci_result) :: ci

fit = el_aft_fit(y, x, event)
if (fit%status /= 0) error stop 'AFT fit failed'
test = el_aft_test(y, x, event, [0.0_dp], param_nums=[2])
if (test%status /= 0) error stop 'AFT test failed'
! Supply two resolved LR brackets straddling the fitted coefficient.
ci = el_aft_ci(y, x, event, 2, beta_low, beta_high, alpha=0.05_dp)
if (ci%status /= 0) error stop 'AFT confidence interval failed'
```

`y` is the observed response (often log failure time; no transformation
is applied automatically), `x` is the n-by-p design with any intercept
provided explicitly, and `event` is 1 for failure, 0 for right censoring.
Censoring is assumed random in the sense required by the underlying AFT
estimator. There must be more effective failures than columns and a
numerically full-rank failure design. No delayed entry, interval censoring,
frequency weights or left censoring are supported.

- `el_aft_fit(y,x,event[,force_last_event])` returns `params`, KM probability
  `weights`, `fittedvalues`, effective `event`, `nobs`, `n_events`,
  `forced_event` (original one-based row, or 0), and `loglike`.
- `el_aft_test(y,x,event,beta_null[,param_nums,force_last_event,max_iter,tol])`
  tests all coefficients if `param_nums` is absent; otherwise pass distinct
  one-based indices and corresponding null values. Returns the constrained
  `params`, `weights`, `unrestricted_params`, `statistic`, `df`, `pvalue`,
  `loglike`, `unrestricted_loglike`, final inner EM `iterations`, number of
  objective `evaluations`, and `forced_event`. The default is 1000 EM
  iterations per trial and a relative probability-change tolerance of 1e-9.
- `el_aft_ci(y,x,event,param_num,beta_low,beta_high[,alpha,force_last_event,`
  `max_iter,tol])` returns a one-parameter profile interval, using the
  existing `empirical_likelihood_ci_result` type. Both brackets must be
  strictly outside the fitted coefficient, with successfully evaluated
  likelihood ratios no smaller than the cutoff. It does not silently treat
  numerical failure as an infinite likelihood ratio. `lower_weights` and
  `upper_weights` are the constrained mass vectors at the limits.

All returned observation vectors use original input order. Censored rows
have zero failure mass. Probability weights sum to one, not n. Test df
is the number of fixed coefficients. Check `status` before reading the
allocatable output fields: fit 0 = success, 1 = invalid or degenerate;
test 0 = success, 1 = invalid, 2 = no resolved feasible profile, 3 = inner
EM limit on unresolved profile; CI 0 = success, 1 = invalid, 2 = unresolved
bracket/profile. A failed profile is not a proof of infeasibility.

## Algorithm

After stable sorting by response and placing failures before censorings
at equal response values, compute the Kaplan–Meier mass at each failure
row. Like statsmodels, by default convert the last ordered observation
into a failure if it is censored. The input indicator is not modified;
`forced_event` and `event` disclose the conversion. Set
`force_last_event=.false.` to reject data requiring this convention.
When multiple terminal censored rows tie, the selected forced row depends
on their input order; this assumption can affect the fitted model.

The unrestricted maximum of the censored empirical log likelihood is
attained by the KM masses. Regress failure responses on the corresponding
covariates, weighted by these masses. Column and response scaling and
reorthogonalized QR avoid the normal-equation solve for the fit.

For a fixed coefficient vector b, define g_j = x_j (y_j - x_j'b) for the
m effective failures, and let w_j be their probability masses. For each
censored row i, let T_i be the set of later failure rows in sorted order.
The constrained objective is

    ell(w) = sum_j log(w_j) + sum_i log(sum_{j in T_i} w_j)
    sum_j w_j = 1, w_j > 0, sum_j w_j g_j = 0.

For fixed b this is a concave maximization over linear constraints.
The EM E step redistributes censored mass over T_i proportionally to the
current w. The M step solves the weighted empirical-likelihood dual by
Newton iterations with a positivity-preserving line search and checks
normalization and the moment constraints. The E step uses suffix survival
sums and prefix accumulation instead of constructing a dense
failure-by-censoring matrix. Termination checks both relative probability
changes and the actual censored likelihood change; a numerically exact
regression does not amplify tiny roundoff residuals into moment restrictions.

The nuisance profile uses multistart Nelder–Mead in scaled coefficient
coordinates, initialized from restricted KM WLS, unrestricted KM WLS, and
restricted ordinary least squares if needed. Only converged feasible
solutions are accepted. The test statistic is twice the difference between
the unconstrained and constrained censored log likelihoods. A chi-square
reference is asymptotic and does not guarantee valid small-sample or
nonregular inference. Partial coefficient profiling and CI inversion are
not guaranteed to find every global extremum or disconnected component.

The implementation follows the same statistical likelihood as statsmodels,
but it has different optimization tolerances and convergence checks. It
returns the final probability vector and actual restricted coefficients.
Some statsmodels test results do not match independently refined primal
solutions at the chosen tolerance; the Fortran test suite uses the latter
as its reference. It does not reproduce upstream iteration caps, warnings
or failed nuisance optimization as successful results.

## Reproduction

```sh
python tools/generate_emplike_aft_reference.py
python tools/verify_emplike_aft_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_aft
fpm run --example emplike_aft_example
```

The checked-in fixture can be used without Python. The generator solves
in primal probability and nuisance-coefficient coordinates using SLSQP,
then refines the KKT equations; CI roots invert these independent profiles.
See `docs/BUILD_VERIFICATION_0.238.0.md` for test results.
