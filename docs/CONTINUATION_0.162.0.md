# Statsmodels-to-Fortran v0.162.0 — Fractional and seasonal lag polynomials

## New algorithms

A new MIT-licensed `src/lag_polynomials.f90` module implements the
following algorithms from `statsmodels.tsa.arima_process`:

- `lpol_fima(d, n=20, status=...)`: MA coefficients of `(1-L)**(-d)`.
- `lpol_fiar(d, n=20, status=...)`: AR coefficients of `(1-L)**d`.
- `lpol_sdiff(s, status=...)`: seasonal differencing `(1-L**s)`.
- `lpol2index(ar)`: sparse lag-polynomial coefficients and zero-based indices.
- `index2lpol(coeffs, index, status=...)`: convert a sparse lag polynomial back
  to a dense array. Multiple entries for the same lag use the last value.
- `lpol2index_values(ar, coefficients, indices, status)`: subroutine form of
  the sparse conversion, returning coefficients and lag indices directly.

Also available are the structured interfaces `lpol_fima_result`,
`lpol_fiar_result`, `lpol_sdiff_result`, `index2lpol_result`, and the types
`lag_polynomial_results` and `lag_polynomial_sparse`. Each result type carries
status information and human-readable diagnostics. Failed array-returning
functions return a zero-length array and nonzero `status` when requested.

All public symbols are available from `statsmodels_lag_polynomials`,
`statsmodels_arma_process`, `statsmodels_tsa`, and the umbrella `statsmodels`.
The new source has no new external dependencies.

## Numerical convention and behavior

With `c(0)=1`, the binomial recurrences are

    lpol_fima: c(j) = c(j-1) * (j-1+d)/j
    lpol_fiar: c(j) = c(j-1) * (j-1-d)/j

The coefficients for lag zero are returned at **Fortran array index 1**.
Sparse `index` values represent **zero-based lag numbers**, matching Python.
The fractional functions accept any finite `d`, including zero, negative
values, and integers. `n=0` returns an empty output. The default `n` is 20;
negative `n`, `n>1000000`, nonfinite `d`, and numerical overflows return
nonzero statuses. `lpol_sdiff` requires `1 <= s <= 999999`. Conversion
functions reject nonfinite coefficients and invalid sparse lag indices.

**Important version difference:** statsmodels 0.15.1 replaced the original
`scipy.special.gammaln` expressions for `lpol_fima` and `lpol_fiar` with the
binomial recurrences above. The earlier log-gamma implementation mishandles
d=0 and negative d because `gammaln` omits the gamma function's sign. This
Fortran release follows the corrected formulas in statsmodels 0.15.1 rather
than reproducing these defects from statsmodels 0.14.6. For positive
noninteger d in (0,1), the two formulas agree numerically.

The sparse conversion is exact: it preserves values at all nonzero lags.
Trailing zeros are removed when converting from a dense to a sparse
representation and reconstructing it. An entirely zero polynomial has an
empty sparse representation and reconstructs to an empty polynomial; its
original dense length remains available as `lag_polynomial_sparse%original_length`.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : lpol_fima, lpol_fiar, lpol_sdiff
real(real64), allocatable :: ma(:), ar(:), seasonal(:)
ma = lpol_fima(0.4_real64, n=6)
ar = lpol_fiar(0.4_real64, n=6)
seasonal = lpol_sdiff(12)  ! [1, 0, ..., 0, -1]
```

The runnable program is `example/lag_polynomials_example.f90`.

## Reproducible testing

From either FPM package root:

```shell
python tools/generate_lag_polynomials_reference.py
python tools/verify_lag_polynomials_gfortran.py
```

The generator creates deterministic fixtures: **1,508 fractional** cases,
**212 seasonal** cases, and **230 sparse** cases. It checks **454 positive-d
fractional cases directly** against installed Python statsmodels 0.14.6 and
uses the updated 0.15.1 recurrence for zero/negative/integer d and remaining
cases. Seasonal and sparse conversions are also checked against Python
statsmodels. The Fortran suite additionally checks convolutional inversion,
integer orders, input validation, duplicate lags, and numerical overflow.

The verifier builds each complete package using GNU Fortran 2018,
`-Werror=implicit-interface`, and runtime bounds checking, then runs the
new suite, example, and 17 retained time-series / regression suites.
See `docs/BUILD_VERIFICATION_0.162.0.md` for recorded verification results.

## Next algorithm suggestions

Implement `statsmodels.tsa.arima_process.deconvolve`, providing full
polynomial division and remainder calculation, followed by `ar2arma`,
which approximates an autoregressive filter by an ARMA model using
nonlinear least squares. These expand algorithm coverage beyond this
release's lag-polynomial utilities.
