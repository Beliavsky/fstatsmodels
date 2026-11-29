# Continuation 0.280.0 — orthogonal-series density estimation

Date: 2026-11-27. Base: complete v0.279.0 archive.

## Public interface

`statsmodels_density_orthopoly` is re-exported by `statsmodels`. It implements
univariate projection density estimation in the spirit of
`statsmodels.sandbox.nonparametric.densityorthopoly.DensityOrthoPoly`, and
extends the experimental upstream implementation with Legendre functions,
explicit change-of-variables Jacobians, least-squares cross-validation and
optional nonnegativity correction.

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : density_orthopoly_fit, density_orthopoly_select, &
    density_orthopoly_results, density_orthopoly_selection, orthopoly_vander
! dp=real64, x is a rank-one sample; q is a rank-one evaluation grid.
! pdf is an allocatable rank-one real, status is an integer.
fit = density_orthopoly_fit(x,order=12,basis='legendre', &
    limits=[-2.0_dp,2.0_dp],nonnegative=.true.)
call fit%evaluate(q,pdf,status)
sel = density_orthopoly_select(x,max_order=40,basis='fourier',nonnegative=.true.)
call sel%fit%evaluate(q,pdf,status)
```

`density_orthopoly_fit(x[,order,basis,limits,offsetfactor,nonnegative,normalize])`
returns a `density_orthopoly_results` value. `order` is the number of basis
terms, including term zero, and defaults to 5. Orders 1 through 256 are
supported. At least two finite observations are required. `basis` defaults to
`'fourier'`. `limits=[a,b]` specifies a finite, positive-width support in data
coordinates that must contain all observations. If omitted, limits are
`[min(x)-pad,max(x)+pad]` with `pad=offsetfactor*(max(x)-min(x))`; an
identical-observation sample then requires explicit limits. Padding must
be finite and nonnegative; default padding is basis-specific. An explicit
interval is used as supplied, including when it is not centered on the
sample range. This corrects the upstream explicit-limits initialization
and recentering problems. All evaluation outside the fitted support is zero.

| `basis` (aliases) | Native domain | Basis function of index k (k >= 0) | Default offsetfactor |
|---|---|---|---:|
| `fourier` (`fpoly`) | [0,1] | 1 for k=0, sqrt(2) cos(k pi t) otherwise | 0 |
| `fourier2` (`f2poly`) | [0,pi] | 1/sqrt(pi) for k=0, sqrt(2/pi) cos(k t) otherwise | 0 |
| `legendre` | [-1,1] | sqrt((2k+1)/2) P_k(t) | 0 |
| `chebyshev` (`chebyt`) | (-1,1) | T_k(t) / (sqrt(pi)*(1-t^2)^(1/4)), times sqrt(2) for k>0 | .01 |
| `hermite` (`hpoly`) | [-6,6] | exp(-t^2/2) H_k(t) / sqrt(2^k k! sqrt(pi)) | .5 |

H_k is the physicists' Hermite polynomial. The Hermite functions are
orthonormal on the real line, not on [-6,6]. We use the finite domain of
upstream HPoly, explicitly normalize on it when requested and calculate
its finite-interval squared norm for cross-validation. Chebyshev functions
are singular at the endpoints. Require sample points strictly inside the
transformed domain, using padding or explicit wider limits. At evaluation,
assign zero exactly at either endpoint (a choice at a measure-zero point);
one-sided limits need not be zero or finite. Points so close to an endpoint
that the affine map rounds to +/-1 have the same numerical convention.
Legendre and Hermite functions are calculated by recurrence to avoid forming
large factorials or raw high-degree Hermite polynomials. `orthopoly_vander`
accepts native coordinates, not data coordinates:

```fortran
call orthopoly_vander(t,order,'legendre',values,status)
! values(size(t),order), allocated by the routine; columns k=0,...,order-1.
```

Invalid native points are rejected, including Chebyshev endpoints. This
routine evaluates the same finite domains as the density estimator.

## Estimation and corrections

Map x to t = d0 + J*(x-a), where J=(d1-d0)/(b-a) and [d0,d1] is the native
basis domain. Estimate coefficients `c_k = mean(phi_k(t_i))`. The raw density
on original data units is `J*sum_k c_k phi_k(t)`. The Jacobian is essential
for density transformation, and unlike the upstream estimator it is included
even when normalization is disabled.

`nonnegative=.true.` replaces the native series by its positive part.
`normalize=.true.` (default) divides by the integral of the resulting
native series. By default clipping is disabled, so a signed estimate
is possible, just as upstream; use both options for a nonnegative normalized
PDF. Normalization is computed for each requested truncation, rather than
reusing the full expansion's normalization. With `normalize=.false.` the
integral need not be one. Raw Fourier and Legendre masses are obtained
analytically; otherwise use adaptive composite eight-point Gauss-Legendre
quadrature. For clipping, bracket sign changes on a mesh (at least 32
subintervals per term, with a minimum of 256), locate crossings by bisection,
and integrate the pieces. For Chebyshev use t=cos(theta), theta=pi*s^2*(3-2s),
which regularizes the integrable endpoint singularities in the mass integral.
Adaptive quadrature has numerical tolerances and finite subdivisions; this
is not a certified root isolation or integration algorithm, and very narrow
lobes or extreme cases can be missed. A reported normalization is based on
numerical mass estimates. As with any truncated series, high orders can cause
oscillation, boundary artifacts and overfitting.

The result contains `status` (0 success, 1 invalid input, 2 numerical
failure), `message`, `nobs`, `order`, `basis`, `limits`, `domain`, `jacobian`,
`coeffs`, `nonnegative`, `normalize`, `raw_mass`, `mass_before_normalization`,
`normalization_factor`, `integral`, and `lscv`. `raw_mass` is the signed
integral, before clipping and normalization. `mass_before_normalization` is
the raw or positive-part integral depending on `nonnegative`.
`normalization_factor` is its reciprocal if normalization is enabled (else 1).
A nonpositive normalization mass or failed quadrature returns status 2.
`fit%evaluate(q,pdf,status[,order])` returns allocatable `pdf(size(q))`;
`order` must not exceed the fitted order and defaults to the full expansion.
Check the status of the fit and evaluation. Nonfinite input is rejected,
empty evaluation vectors are supported. No external BLAS/LAPACK needed.

## Automatic order selection

`density_orthopoly_select(x[,max_order,min_order,basis,limits,offsetfactor,
nonnegative,normalize])` searches all integer orders from `min_order` to
`max_order` (defaults 1 and 30). It uses the least-squares cross-validation
score of the **raw, uncorrected** projection on the fixed support:

    CV(m) = integral f_m(x)^2 dx - (2/n) sum_i f_{m,-i}(x_i)

For orthonormal finite-domain bases the squared norm in native coordinates
is the sum of squared coefficients. For Hermite the finite-domain squared
norm is calculated by composite Gauss-Legendre quadrature for every prefix.
The deleted prediction term is computed directly from the sum and sum of
squares of each basis column; no repeated deletion fits are needed. In
native coordinates its average is sum_k [c_k^2 + (c_k^2 - mean(phi_k^2))/(n-1)].
Both terms are multiplied by J for original-coordinate scores. Coefficients
and all prefix scores are computed from one pass over observations, using
O(n*m) work and O(m) temporary coefficient storage, plus quadrature for
Hermite and the final normalization/correction. The selection object contains
`status`, `message`, candidate `orders`, `scores`, `best_order` (smallest
order wins exact ties) and `fit` containing the selected expansion.

When support is derived from the sample, the CV calculation holds those
boundaries fixed rather than recomputing them after each deletion. The score
is not CV of the corrected/normalized estimator, nor an unbiased estimate
of the performance of adaptive support selection. Specify known support
when available and assess out-of-sample performance with held-out data.
All bases are finite-support estimators in this implementation; there is no
unbounded-support tail extrapolation, multivariate density or density
inference. The implementation is not an exact reproduction of upstream
behavior at boundaries or when nondefault support is supplied.

## Verification

- `tools/generate_density_orthopoly_reference.py`: 720 fixed-order fits
  (five bases, six datasets, six orders, four correction settings), 180 order
  searches, 895 explicit deleted-observation coefficient refits, 32 direct
  comparisons with upstream statsmodels 0.14.6. Uses SciPy special functions,
  QUADPACK quadrature split at sign changes, high-order Gauss-Legendre
  integration and explicit NumPy row deletions. Upstream FPoly lacks its
  offsetfactor attribute; the generator initializes offsetfac explicitly.
- `test/fixtures/density_orthopoly_reference.dat` stores the fixtures.
- `test/test_density_orthopoly.f90`: reference coefficients, limits, scores,
  density and truncated density, and mass diagnostics; affine and observation
  permutation invariance, 64-term fits, 256-term basis evaluation, independent
  dense midpoint mass integration, endpoint behavior, validation, and default
  selection. All 97,323 scalar comparisons passed with maximum scaled error
  5.84081e-14 (abs(actual-reference)/(1+abs(reference))).
- `example/density_orthopoly_example.f90`: fixed and selected density fit.
- `tools/verify_density_orthopoly_gfortran.py --all --regressions --jobs 4`
  compiles the library, runs the new test/example and selected older tests.

GNU Fortran 14.2 verification with `-std=f2018 -Werror=implicit-interface`
and `-fcheck=all -O0` compiled all 201 library units and 585 test/example
sources. Five earlier runtime suites passed: kernel ridge, KernelReg,
kernel bandwidth CV, Bernstein and asymmetric kernels. Unchanged library
objects from the initial compile in this same development session were
reused when rerunning the verification script. This was not a full runtime
regression run. GNU ld emitted executable-stack warnings for pre-existing
callback code.

FPM commands (FPM itself was unavailable during development):

```sh
fpm test --target test_density_orthopoly
fpm run --example density_orthopoly_example
```

## Recommended next development

Implement maximum product-of-spacings estimation (`fit_mps`, `logmps` in
`statsmodels.sandbox.distributions.estimators`), with user-supplied continuous
CDFs and optional derivatives, stable tail spacing computations, handling
of tied samples (with explicitly documented alternatives), numerical
optimization and parameter inference. This is another distribution fitting
algorithm distinct from likelihood, ordinary moments and quantile GMM.
