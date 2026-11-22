# Statsmodels-to-Fortran continuation — v0.141.0

**Date:** 2026-11-17. **Base:** v0.140.0. Both FPM variants retain their existing algorithms. This release adds the D'Agostino–Pearson omnibus normality test from `statsmodels.stats.stattools.omni_normtest`.

## New algorithm: `omni_normtest`

Python statsmodels 0.14.6 delegates `omni_normtest` to `scipy.stats.normaltest`. The Fortran implementation in `src/stattools.f90` directly computes the same D'Agostino skewness and Anscombe–Glynn kurtosis transforms without Python, SciPy, BLAS, or other new dependencies.

For a sample `y` with `n >= 8`, let `g1 = m3 / m2**(3/2)` and `b2 = m4/m2**2`, using uncorrected central moments `mk = sum((y-mean(y))**k)/n`.

The skewness statistic uses the D'Agostino transformation:

- `Y = g1 * sqrt((n+1)*(n+3)/(6*(n-2)))`.
- `beta2 = 3*(n*n+27*n-70)*(n+1)*(n+3)/((n-2)*(n+5)*(n+7)*(n+9))`.
- `W2 = sqrt(2*(beta2-1))-1`, `delta=1/sqrt(0.5*log(W2))`, `alpha=sqrt(2/(W2-1))`.
- `Z_skew=delta * log(Y/alpha+sqrt((Y/alpha)**2+1))`.

**Compatibility detail:** SciPy's `skewtest` changes `Y` from exactly zero to 1 before computing the logarithm. Though counterintuitive, this behavior is reproduced here so perfectly symmetric samples agree with Python statsmodels/SciPy 1.17.0.

The Anscombe–Glynn kurtosis transform uses:

- `E=3*(n-1)/(n+1)`, `var=24*n*(n-2)*(n-3)/((n+1)**2*(n+3)*(n+5))`, `X=(b2-E)/sqrt(var)`.
- `sqrtbeta1=6*(n*n-5*n+2)/((n+7)*(n+9)) * sqrt(6*(n+3)*(n+5)/(n*(n-2)*(n-3)))`.
- `A=6 + 8/sqrtbeta1 * (2/sqrtbeta1+sqrt(1+4/sqrtbeta1**2))`.
- `denominator=1+X*sqrt(2/(A-4))` and `term2=sign(denominator)*((1-2/A)/abs(denominator))**(1/3)`.
- `Z_kurt=(1-2/(9*A)-term2)/sqrt(2/(9*A))`.

The final omnibus statistic is `K2=Z_skew**2+Z_kurt**2`; its two-sided normality-test p-value is the upper chi-squared probability with 2 df, exactly `exp(-K2/2)`. The null hypothesis is that the sample is drawn from a normal distribution.

### Public Fortran interface

The generic `omni_normtest` and derived type `omni_normtest_results` are public in `statsmodels_stattools`, `statsmodels_nonparametric`, and `statsmodels`. All arguments have explicit `INTENT` and an optional integer status.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : omni_normtest, omni_normtest_results
real(real64) :: y(20)
type(omni_normtest_results) :: result
integer :: status, i

y = [(real(i,real64)**0.7_real64, i=1,20)]
result = omni_normtest(y, status)
if (status /= 0) error stop 'omni_normtest failed'
print *, result%statistic, result%pvalue
print *, result%skew_z, result%kurtosis_z
```

The rank-one function returns one `omni_normtest_results` value. The rank-two generic accepts `omni_normtest(y2d, axis=1, status=...)` for columns (default) or `axis=2` for rows and returns an allocatable one-dimensional **array of derived-type results**. Fortran axes start at 1, so Fortran axis 1 corresponds to Python axis 0.

Each result has `real(dp)` components `statistic`, `pvalue`, `skew_z`, `kurtosis_z`, and an integer `status`. The optional status argument on matrix input reports the first failure among slices, while each returned element retains its own diagnostic.

Status codes:

- `0`: successful calculation.
- `1`: fewer than 8 observations, or zero returned matrix slices.
- `2`: nonfinite input (no silent NaN omission).
- `3`: invalid matrix axis (returns an empty result array).
- `4`: sample has undefined variance, moments cannot be represented, or the kurtosis transformation has a zero denominator.

On failure the numerical results default to IEEE quiet NaN. An axis error produces an empty result array. For the sample size `8 <= n < 20`, the test returns the SciPy result, but the kurtosis normal approximation is less reliable (as noted in SciPy).

### Numerical details

For typical finite values, moments are computed directly to preserve SciPy's exact-zero third-moment behavior. For extremely small or large scales, central moments are computed after normalization to avoid overflow/underflow. Data are *not* filtered or sorted; each calculation is O(n) in time and memory.

The reproducible fixture is `test/fixtures/omni_normtest_reference.dat`, generated from Python `statsmodels.stats.stattools.omni_normtest` plus `scipy.stats.skewtest` and `kurtosistest`, using `tools/generate_omni_normtest_reference.py` (Python statsmodels 0.14.6, SciPy 1.17.0).

- **1,844** independent datasets and **7,400** numerical comparisons, including row/column reductions.
- Gaussian, skewed/heavy-tailed, uniform, discrete/tied, reflected/affine, and extreme-offset inputs; `n=8` to `n=4000`.
- Maximum scaled discrepancy **1.3469e-11** on ordinary-scale samples, tolerance **5e-11**.
- Maximum scaled discrepancy **3.5721e-7** for purposely ill-conditioned large-offset stress samples, tolerance **1e-6** when `max(abs(y))/(max(y)-min(y)) > 1e5`.
- Additional tests for constant, empty, short, nonfinite, and invalid-axis inputs and SciPy's zero-skew convention.

### Testing

Run from either package root:

```bash
python3 tools/generate_omni_normtest_reference.py          # optional: needs NumPy, SciPy, statsmodels
python3 tools/verify_omni_normtest_gfortran.py             # standalone, strict implicit interfaces
python3 tools/verify_full_omni_normtest_gfortran.py        # all modules; umbrella API and example
fpm build --flag "-Werror=implicit-interface"
```

The runnable example is `example/omni_normtest_example.f90`. A full-library compile uses `-std=f2018 -O0 -fcheck=all -ffree-line-length-none -Werror=implicit-interface`. Native Windows FPM compilation remains untested.

### Sources and suggested next algorithm

- Statsmodels public API: https://www.statsmodels.org/v0.14.6/generated/statsmodels.stats.stattools.omni_normtest.html
- Statsmodels source: https://www.statsmodels.org/v0.14.6/_modules/statsmodels/stats/stattools.html
- SciPy normaltest: https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.normaltest.html
- D'Agostino, R. B. (1971), *An omnibus test of normality for moderate and large sample size*, Biometrika 58, 341–348.
- D'Agostino, R., and Pearson, E. S. (1973), *Tests for departure from normality*, Biometrika 60, 613–622.
- Anscombe, F. J., and Glynn, W. J. (1983), *Distribution of the kurtosis statistic b2 for normal samples*, Biometrika 70, 227–234.

**Recommended next development:** Implement `statsmodels.stats.diagnostic.het_goldfeldquandt`, the Goldfeld–Quandt regression heteroskedasticity test with configurable split/dropped observations, ordering, and one-/two-sided F-test alternatives. Unlike `durbin_watson`, `het_goldfeldquandt` is not currently implemented in this package. Prioritize distinct new algorithms over refinements to existing estimators.
