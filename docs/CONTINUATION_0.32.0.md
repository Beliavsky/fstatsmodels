# Statsmodels-to-Fortran v0.32.0: nonparametric smoothing and density estimation

## New module

`src/nonparametric.f90` adds a Fortran implementation of two
`statsmodels.nonparametric` families, available individually or via
`use statsmodels`.

### LOWESS

`fit = lowess_fit(y, x, frac=2.0_dp/3.0_dp, it=3, delta=0.0_dp)`

- Tricube-weighted **local linear** fits using the nearest `int(frac*n)` points
  (at least two), with Cleveland's bisquare residual-reweighting algorithm.
- Accepts unsorted observations and returns `sorted_x`, `fitted`, and
  `fitted_original`. `robust_weights` are supplied in sorted order.
- `lowess(y, x, ...)` returns the usual sorted two-column `(x, fitted)` array.
- Optional `xvals=positions` evaluates at arbitrary positions; its output is
  `fit%eval_y`, in the order of the supplied positions.
- Optional `delta` interpolates between local fits to reduce computation.
  As in statsmodels, `delta` cannot be combined with `xvals`.
- All input values must be finite; missing observations are **not** silently
  dropped. On invalid input the typed result contains a nonzero `status` and
  an explanatory `message`; the two-column shorthand returns an empty array.
- Uses a direct O(n^2) algorithm (and insertion sorting); not an optimized
  replacement for LOWESS on very large datasets.

### Univariate KDE

`fit = kde_univariate_fit(x, kernel='gau', bw_method='normal_reference', gridsize=100)`

- Implements **direct** fixed-bandwidth kernel density estimation, equivalent
  to `KDEUnivariate.fit(fft=False)` for the supported parameters.
- Kernel codes: `gau`, `epa`, `uni`, `tri`, `biw`, `triw`, `cos`.
- Bandwidth methods: `scott`, `silverman`, `normal_reference`, or provide a
  positive numeric `bw`. `adjust` multiplies the bandwidth. The bandwidth
  and a uniformly spaced support/density grid are returned.
- Optional nonnegative `weights`, a strict clipping interval `clip=[lo,hi]`,
  `cut` for grid extension, and `gridsize`.
- `fit%evaluate(positions)` evaluates the density off-grid.
- `fit%cdf_at(positions)` evaluates the **exact kernel-mixture CDF**, not the
  numerical integral of the truncated support grid; it may differ slightly
  from `KDEUnivariate.cdf` near grid endpoints.
- Grid KDE uses O(n * gridsize) direct summation, not the Gaussian-only FFT
  approximation. No leave-one-out bandwidth selection or multivariate KDE.

## Verification

- `tools/reference_nonparametric.py` computes reproducible LOWESS and
  KDE reference values using Python statsmodels 0.14.6 and SciPy.
- `test/test_nonparametric.f90` freezes four LOWESS configurations, seven KDE
  kernel/bandwidth/weight/clip configurations, and Gaussian-mixture CDF checks.
- Additional tests cover sorted/original order, robust weights, CDF
  monotonicity, and invalid input handling.
- `example/lowess_kde.f90` illustrates both models without plotting.

The source algorithms are independently implemented from published LOWESS and
kernel-density formulas, not copied from Python/Cython statsmodels source.
The previous OLS, GLM, ARIMA, SARIMAX, VAR, VECM, RLM, and QuantReg modules
and APIs remain unchanged.
