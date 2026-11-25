# v0.221.0 — Robust location and scale estimation

## Newly translated algorithms

`src/robust_scale.f90` independently implements the principal algorithms in
`statsmodels.robust.scale` (reference: Python statsmodels 0.14.6), using only
Fortran intrinsic functions:

- `robust_mad(a, c=..., center=...)`: median absolute deviation, normalized
  by the normal 75th percentile (0.6744897501960817) unless overridden.
  The `center` keyword supplies a fixed location; absent it, the sample median
  is used.
- `robust_iqr(a, c=...)`: normalized interquartile range, using linear
  interpolation of sample quartiles as in NumPy's default `quantile` method.
  The default normalization is 1.3489795003921634.
- `qn_scale(a, c=...)`: Croux–Rousseeuw Qn scale using the
  `choose(floor(n/2)+1,2)`-th ordered pairwise absolute difference, normalized
  by 2.219144465985076 by default.
- `huber_proposal2(a, c=..., tol=..., max_iterations=..., location=...,
  initial_scale=...)`: simultaneous robust M-estimation of location and scale;
  if `location` is specified, it remains fixed. The update follows
  Huber's winsorized mean and Proposal 2 scale recursion, with default `c=1.5`.
- `huber_scale_fit(residuals, df_resid, d=..., tol=..., max_iterations=...)`:
  Huber's iterative *residual-scale* estimator for robust linear models,
  default `d=2.5`, separate from the joint Proposal 2 estimator.

The last two return `robust_scale_results` containing `location`, `scale`,
`iterations`, `status`, `converged` and `message`. They return a nonzero status
on invalid input or failure to converge. The three simple estimators return
quiet NaN for invalid input (including empty input); `qn_scale` requires at
least two observations.

The APIs are exported through `statsmodels_robust_scale`,
`statsmodels_robust`, and the main `statsmodels` umbrella module.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : dp => real64
use statsmodels, only : robust_mad, qn_scale, huber_proposal2, robust_scale_results
real(dp) :: observations(5)
type(robust_scale_results) :: fit
observations = [2.0_dp, 2.3_dp, 2.5_dp, 2.8_dp, 15.0_dp]
fit = huber_proposal2(observations)
if (fit%status /= 0) error stop trim(fit%message)
print *, 'MAD ', robust_mad(observations)
print *, 'Qn ', qn_scale(observations)
print *, 'Huber location, scale ', fit%location, fit%scale
```

## Reference testing

`tools/generate_robust_scale_reference.py` creates 80 deterministic
reference datasets with statsmodels 0.14.6. The Fortran test exercises
all five estimators, nondefault clipping constants, fixed-location fits,
normalization overrides, and invalid inputs. The focused test passes
**80/80 datasets and 641 scalar comparisons** with a maximum scaled error
of **2.7663e-16**.

```bash
python tools/generate_robust_scale_reference.py
python tools/verify_robust_scale_gfortran.py --all --jobs 8
python tools/verify_robust_scale_regressions.py
```

Or with the Fortran Package Manager:

```bash
fpm build
fpm test --target test_robust_scale
fpm run --example robust_scale_example
```

## Scope, implementation and limitations

- `qn_scale` uses explicit pair enumeration and sorting: **O(n²) memory** and
  **O(n² log n) time**. The fast selection algorithm in statsmodels' Cython
  `_qn` is not yet translated. An input of more than 4000 observations is
  rejected with NaN to limit memory usage. No finite-sample Qn correction
  beyond the upstream default consistency factor is applied.
- The APIs take one-dimensional real64 arrays. Matrix/axis overloads and
  user-defined Huber norms are not yet translated.
- Huber iteration may fail on degenerate or heavily contaminated samples;
  inspect `status` before using results. If MAD is zero, the default Huber
  starting scale is rejected; a positive `initial_scale` can be supplied.
- This is a new robust estimation family; it does not modify the existing
  `rlm_fit` optimizer or covariance code.
- No external dependencies or source-code copying from other packages.
  Mathematical method attribution: Huber (1981), *Robust Statistics*;
  Croux and Rousseeuw (1992), *Time-efficient algorithms for two highly
  robust estimators of scale*. Python API and reference: statsmodels 0.14.6
  (`statsmodels.robust.scale`, BSD-3-Clause upstream).

**Recommended next development:** Implement a separate missing statsmodels
algorithm family rather than refining these scale estimators.
