# Statsmodels-to-Fortran v0.163.0 — Deconvolution and ARMA approximation

## New algorithms

`src/arma_approx.f90` adds two distinct algorithms from
`statsmodels.tsa.arima_process`:

- `deconvolve(num,den,n,status)` returns a lag-polynomial quotient as a rank-1
  array. `deconvolve_result(num,den,n)` returns the quotient **and remainder**,
  with status and message. `deconvolve_values(num,den,quot,rem,n,status)` is
  the two-array-output subroutine.
- `ar2arma(ar_des,p,q,n,start,maxiter,tol,mse)` performs nonlinear least
  squares on an approximating ARMA lag-polynomial representation. The result
  `ar2arma_results` contains `ar`, `ma`, `residuals`, squared objective,
  status, iterations and function evaluations. `ar2arma_values` returns
  arrays through `intent(out)` arguments.

All names are publicly re-exported by `statsmodels_arma_process`,
`statsmodels_tsa`, and umbrella `statsmodels`. The new module is MIT licensed
and uses only standard Fortran; no external optimization package is required.

## Method and conventions

`deconvolve` divides `num(L)` by `den(L)` using the causal recurrence

    quotient[k] = (num[k] - sum(den[j]*quotient[k-j],j=1..min(k,D-1))) / den[0]

and returns the polynomial remainder `num - convolve(den,quotient)`. The
zero-based lag-zero coefficient in Python is index 1 in Fortran. Without `n`,
the quotient has `max(0, len(num)-len(den)+1)` elements. When `len(den)` is
larger than `len(num)` and `n` is omitted, the quotient is empty and the
remainder is the unchanged numerator. When `n` is supplied, the remainder
is **not truncated** and has length `max(len(num),n+len(den)-1)` for `n>0`.
The Fortran API also permits `n=0` and returns the unchanged numerator as
remainder. Older Python statsmodels can raise on this edge case and can have
shape mismatches for explicitly truncated quotient requests; the Fortran
implementation returns the algebraically defined polynomial remainder.
Nonfinite inputs, an empty denominator, and a zero denominator constant are
invalid.

The public Python `ar2arma` algorithm minimizes the squared differences
between the supplied target AR lag polynomial `ar_des` and the first `n`
coefficients of `AR_app(L)/MA_app(L)` (note this **direction** of division).
The Fortran implementation uses an analytic-Jacobian Levenberg–Marquardt
solver. `p` and `q` are the **lengths** of the output AR and MA polynomials,
including their leading unit coefficients, so free parameter count is
`p+q-2`. The default start is `-0.9` for the remaining AR polynomial
coefficients and zero for MA coefficients, matching Python. The `mse`
keyword is accepted and ignored, as in Python statsmodels. By default
`n=20`, `maxiter=300`, and `tol=1e-10`; the supplied target must contain
exactly `n` coefficients, with the first coefficient equal to 1 to numerical
precision. The results are unconstrained: AR stationarity and MA
invertibility are **not** enforced, just as in the Python implementation.
The Fortran result returns a flat AR array; the Python implementation
currently wraps the AR array in a one-tuple.

`ar2arma_results%status` is 0 for converged least squares, 1 for invalid
inputs, 2 if convergence criteria were not met (best available result retained),
and 3 for a numerical failure. Different LM implementations can select
different local minima for ill-conditioned or nonidentifiable problems, even
when the approximation errors are comparable. The default reference suite
contains well-conditioned test cases.

## Usage

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : deconvolve_result, ar2arma, ar2arma_results, &
    deconvolution_results
implicit none
real(real64) :: target(20)
type(deconvolution_results) :: division
type(ar2arma_results) :: fit
! Target could be obtained using arma_impulse_response(ma,ar,leads=20).
division=deconvolve_result([1.0_real64,-0.6_real64], &
    [1.0_real64,-0.3_real64],n=5)
! Then use an independently supplied 20-term AR representation for fitting.
```

For a complete runnable example, see `example/arma_approx_example.f90`.

## Numerical verification

Reproduce deterministic fixtures and strict compilation from either package root:

```shell
python tools/generate_arma_approx_reference.py
python tools/verify_arma_approx_gfortran.py
```

The fixture generator compares `deconvolve` with Python statsmodels 0.14.6
for **620 cases** and `ar2arma` for **230 cases**. Each Fortran variant
passes **41,828 numerical and interface checks**, including degenerate and
invalid inputs, with maximum scaled discrepancy **8.94095e-8**. This
maximum is from nonlinear optimization parameter values; polynomial
quotient/remainder comparisons are much closer.

The complete full-library builds pass under GNU Fortran 14.2.0 with
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds
-O0`. **123 modules** compile in the portable tree, and **124 modules** in
the original BLAS/LAPACK-backed tree. Both link and run the example and
**18 retained time-series and regression diagnostic suites**, including
the earlier ARMA expansions, fractional lag polynomials, innovations,
cointegration and non-nested regression. The original tree links with
`-llapack -lblas`. Native Windows FPM builds remain untested.

See `docs/BUILD_VERIFICATION_0.163.0.md` for the build record.

## Suggested next algorithms

Implement further unported ARMA-process utilities, such as multivariate
ARMA filter helpers or theoretical spectral-analytic routines, then move
to a distinct statsmodels subpackage if the remaining functions are already
covered. Prioritize adding new statistical algorithms over modifying
existing estimator infrastructure.
