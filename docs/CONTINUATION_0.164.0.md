# Statsmodels-to-Fortran v0.164.0 — Time-series linear filtering

## Algorithms added

`src/filtertools.f90` implements three routines from
`statsmodels.tsa.filters.filtertools`:

- `recursive_filter(x, ar_coeff, init, status)` computes a univariate
  AR recursion from externally supplied innovations. The AR coefficients
  are ordered by lag, starting at lag 1. Optional initial output history
  is newest first. Input matrices with observations in rows are also
  supported, with initial histories supplied as `(n_ar_lags, n_series)`.
- `convolution_filter(x, filt, nsides, status)` computes a reverse-time-order
  weighted sum. For `nsides=1`, coefficients are aligned with the present
  and past observations. For `nsides=2` (the default), they are centered.
  Invalid leading and trailing observations are represented by quiet NaNs,
  retaining the input length. Matrix inputs accept either a shared vector
  of weights or a weight matrix with one column per series.
- `miso_lfilter(ar, ma, x, inp, init, status)` solves the multiple-input,
  single-output equation `ar(L)*y_t = SUM_j ma_j(L)*x_{j,t}`. The AR polynomial
  includes its lag-zero coefficient; `ma` has shape `(n_lags,n_vars)` and
  `x` has shape `(n_obs,n_vars)`. `inp` optionally returns the sum of the
  causal input convolutions, while `init` specifies earlier output values
  newest first (length `size(ar)-1`). `miso_lfilter_result` returns the
  complete result in `miso_filter_results`, including status and message.

All procedures are exported by `statsmodels_filtertools`,
`statsmodels_filters`, `statsmodels_tsa`, and the umbrella `statsmodels` module.
They are implemented entirely in standard Fortran and add no dependencies.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : recursive_filter, convolution_filter, miso_lfilter
implicit none
real(real64) :: x(5), input(5,2), ma(2,2), ar(2)
real(real64), allocatable :: filtered(:), combined(:), y(:)
integer :: status
x = [1.0_real64,-0.5_real64,0.3_real64,1.2_real64,-0.7_real64]
y = recursive_filter(x,[0.5_real64,-0.1_real64],status=status)
filtered = convolution_filter(x,[0.3_real64,0.4_real64,0.3_real64], &
    nsides=2,status=status)
input(:,1) = x
input(:,2) = 2.0_real64*x
ma(:,1) = [0.4_real64,0.2_real64]
ma(:,2) = [0.3_real64,-0.1_real64]
ar = [1.0_real64,-0.2_real64]
filtered = miso_lfilter(ar,ma,input,inp=combined,status=status)
```

## Python compatibility notes

Reference calculations use Python statsmodels 0.14.6 and SciPy 1.17.0.
The installed statsmodels version has some input-shape problems in this area:

1. `convolution_filter` with column-specific filters and `nsides=1`
   can raise an array-broadcasting exception or, for a special short
   length, replicate an output rather than calculating it. The Fortran
   routine implements the intended independent convolution of each column.
2. `miso_lfilter` currently validates its documented 2D moving-average
   matrix as 1D. The Python fixture generator modifies only this validation
   at runtime for cases where the remaining Python calculation is correct.
   For four or more input columns, or for nonzero initial history, the
   fixtures instead use SciPy's `convolve`, `lfilter`, and `lfiltic` functions
   to implement the documented multiple-input filtering equation.
3. The Fortran `miso_lfilter` interface calls initial output history `init`,
   rather than Python's overloaded `useic`; it accepts a real history vector.
4. The Fortran implementation rejects a convolution kernel longer than the
   data, empty inputs, nonfinite data, incompatible matrix shapes, and an
   AR lag-zero coefficient of zero. These are returned as an empty output
   array with nonzero `status`. The returned NaN boundaries for an otherwise
   valid convolution are intentional, not error conditions.

## Verification

From either FPM project directory, run:

```bash
python tools/generate_filtertools_reference.py
python tools/verify_filtertools_gfortran.py
```

The reference generator creates deterministic fixtures for 640 recursive
filters, 1,050 convolution filters and 540 MISO filters. The focused Fortran
suite performs **227,264** numerical, shape, and status checks; the largest
scaled discrepancy `abs(actual-reference)/(1+abs(reference))` is
**6.58e-15**. Both FPM variants have cleanly compiled with GNU Fortran 14.2
(124 portable source modules and 125 original source modules). The
verification script also runs 20 retained regression suites after the new
example and focused reference tests. The original variant links LAPACK/BLAS.
Native Windows FPM compilation has not been tested.

## Recommended next development

Implement `statsmodels.tsa.filters.filtertools.fftconvolve3` and
`fftconvolveinv` for frequency-domain convolution/deconvolution, or add
new seasonal filtering algorithms from `statsmodels.tsa.filters`.
