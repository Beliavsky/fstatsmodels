# Continuation 0.235.0 — empirical likelihood shape tests

November 25, 2026. Extends `statsmodels_emplike` with methods analogous to
`statsmodels.emplike.descriptive.DescStatUV.test_skew`, `test_kurt`, and
`test_joint_skew_kurt` (statsmodels 0.14.6).

## Public interface

```fortran
use statsmodels, only : empirical_likelihood_result, el_skew_test, &
    el_kurt_test, el_joint_skew_kurt_test
! x is a real(real64) rank-one array.
type(empirical_likelihood_result) :: fit
fit = el_skew_test(x, 0.0_dp)
fit = el_kurt_test(x, 0.0_dp)
fit = el_joint_skew_kurt_test(x, 0.0_dp, 0.0_dp)
if (fit%status /= 0) error stop 'Shape test failed'
print *, fit%statistic, fit%pvalue
print *, fit%nuisance, fit%weights
```

The kurtosis null is **excess kurtosis**, not Pearson kurtosis, so the
normal-distribution value is zero. The joint null tests two moment
restrictions; it is not a general test of normality. Each separate test uses
one chi-square degree of freedom and the joint test uses two. The p-values
use asymptotic empirical likelihood calibration rather than a finite-sample
or bootstrap calibration.

## Method

For positive masses `w_i` with sum one, the statistic is the minimum of
`-2 sum(log(n*w_i))` subject to the null shape restriction(s). For fixed
mean `mu` and variance `v`, the estimating equations are

- `x_i - mu`
- `(x_i - mu)**2 - v`
- `(x_i - mu)**3 / v**1.5 - skew0` (skewness, if specified)
- `(x_i - mu)**4 / v**2 - 3 - kurt0` (excess kurtosis, if specified).

For each nuisance pair the existing positive-denominator dual Newton solver
`el_moment_test` optimizes the linear moment constraints. The shape profile
rescales the sample using its midrange and maximum deviation, optimizes the
scaled mean and log variance (thus enforcing strictly positive variance),
and uses the existing Nelder–Mead implementation with an explicit convergence
flag. It searches a deterministic neighborhood of the empirical moments, with
a wider grid fallback if no feasible seed is found, then optimizes up to four
feasible seeds. Mean and variance are constrained by the observed support.
Probability normalization and standardized moment residuals are checked
before a candidate is accepted. Multipliers are converted back to the
original-coordinate estimating equations above.

On successful status, `nuisance=[mu,v]`, `weights` contains the fitted
probability masses in input order, `multipliers` corresponds to the above
estimating-equation order, and `iterations` describes the final inner Newton
solve. The variance uses population (not n-1) normalization. All previous
public EL methods and result fields are preserved.

Invalid inputs (nonfinite values, insufficient sample size or distinct
support, unusable floating-point variance scale) return status 1. Impossible
Pearson inequalities or failure to obtain a feasible converged profile
return status 2. The latter does not certify mathematical infeasibility: a
narrow or disconnected feasible region can escape a finite multistart search.
The solver rejects degenerate support and limits scaled log variance to
[-30,1] for numerical stability; extreme nearly-degenerate null hypotheses
may not be covered. Only inspect estimates after status 0.

## Comparison with Python

The Python 0.14.6 skew and joint routines optimize variance directly. At
unit sample variance they returned nonfinite results in all 64 skew/joint
cases in this reference suite. The Fortran implementation uses log variance
instead. Positive rescaling of the Python inputs to sample standard deviation
4 (which leaves standardized moments invariant) enabled 94 direct comparisons
out of 96, with maximum scaled discrepancy between Python and the independent
reference of 6.235e-7. The other two upstream results differ from the
independent primal optimum. Reference generation uses independent SLSQP
optimization of all positive weights with analytic moment gradients, two
starts, and stationarity and constraint checks; it does not use the Fortran
profile method. This is numerical evidence, not a guarantee of a global
optimum for every possible sample.

The new tests cover 32 datasets with 20–75 observations, six distribution
families, repeated observations, exact empirical moments, stronger feasible
null displacements, normal moment nulls, affine changes in location and
scale, original-unit multipliers, probability and objective consistency, and
input validation. Profile likelihood confidence intervals are deferred to
another checkpoint; the existing mean, variance, correlation and regression
hypothesis tests remain unchanged.

## Reproduction

```sh
python tools/generate_emplike_shape_reference.py
python tools/verify_emplike_shape_gfortran.py --all --regressions --jobs 4
fpm build
fpm test --target test_emplike_shape
fpm run --example emplike_shape_example
```

Python is only needed to regenerate fixtures; the Fortran tests and estimators
use the frozen reference data and require no Python runtime.
