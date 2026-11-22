# Statsmodels-to-Fortran v0.165.0 — FFT convolution and inverse filtering

## Algorithms added

Added `src/fft_filtertools.f90`, implementing the legacy
`statsmodels.tsa.filters.filtertools.fftconvolve3` and `fftconvolveinv` APIs.
The routines are available through `statsmodels_fft_filtertools`,
`statsmodels_filtertools`, `statsmodels_filters`, `statsmodels_tsa`, and
`statsmodels`.

- `fftconvolve3(in1, in2, in3, mode, status)`: the numerator `in2` and
  denominator `in3` are *both optional*, but at least one is required.
  The Fourier-domain result is `FFT(in1) * FFT(in2) / FFT(in3)`, with a
  missing numerator or denominator replaced by one. Returns a length- or
  shape-adjusted array based on `mode="full"` (default), `"same"`, or
  `"valid"`.
- `fftconvolveinv(in1, in2, mode, status)`: uses the transform
  `FFT(in1) / FFT(in2)` followed by an inverse FFT. The denominator is
  required. Both real and complex input types are supported.

All generic interfaces accept rank-one and rank-two arrays of `real(real64)`
or `complex(real64)`, with matching argument types and ranks. Optional
`integer status` is set to 0 for success, 1 for invalid inputs and
2 for an inverse filter whose FFT is zero or numerically singular. Failure
returns a zero-sized array of the correct rank. A filter with a spectral
zero cannot be inverted stably; the implementation rejects frequency
bins whose magnitudes are within 64 machine epsilons relative to the
largest spectral magnitude.

### Computing method

The implementation computes a genuine radix-two FFT (Cooley–Tukey)
with zero-padding to the next power of two. If there are two filters,
the effective filter length along each axis is the maximum of the two
filter dimensions (rather than the sum). The untrimmed output has shape
`shape(in1) + effective_filter_shape - 1`. The `"same"` mode centers
the output to the dimensions of the larger-volume input/filter;
`"valid"` centers to `abs(shape(in1)-effective_filter_shape)+1`.
The two-dimensional operation uses an FFT along each matrix dimension,
including along rows and columns. Its spectral division is *elementwise*:
it is not the correct matrix-valued transfer-function inverse for a VARMA
system, consistent with the caveat in the upstream statsmodels source.

## Verification

The deterministic NumPy/SciPy reference generator is
`tools/generate_fft_filtertools_reference.py`. It builds 1,500 cases:
520 real-vector, 320 complex-vector, 410 real-matrix and 250
complex-matrix tests. They cover numerator-only, denominator-only, and
both numerator and denominator, plus all output modes.

The new test `test/test_fft_filtertools.f90` passes **109,828 numerical,
shape, and status checks** with maximum scaled discrepancy
`abs(actual-reference)/(1+abs(reference)) = 5.55e-16`. The Python
reference generator additionally confirmed **520** working one-dimensional
comparisons by invoking the installed Python statsmodels 0.14.6 functions,
with compatibility shims for legacy NumPy/SciPy FFT argument handling.
The other reference cases use independent NumPy/SciPy Fourier formulas:
the legacy Python `fftconvolve3` mishandles some 2-D combinations of
filters, and modern SciPy rejects its float-valued FFT lengths.

With GNU Fortran 14.2.0, both FPM variants compile cleanly with
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=bounds -O0`. The portable package has 125 modules; the original
has 126, and links BLAS/LAPACK. Both passed the new test, runnable
example, previous 227,264-check filtertools suite, and **20 retained
time-series / diagnostics regression suites**. A preexisting GNU linker
warning about the executable stack in `statsmodels_count_restricted.o`
remains. Native Windows FPM compilation has **not** been verified.

From either project root:

```sh
python tools/generate_fft_filtertools_reference.py
python tools/verify_fft_filtertools_gfortran.py
```

The second command links all source objects, runs the new reference test,
the new example and previous filtering tests, then all 20 retained suites.

## Example

`example/fft_filtertools_example.f90` demonstrates real ARMA numerator/
denominator convolution, inverse filtering, and complex convolution.

## Suggested next addition

Implement the remaining `statsmodels.tsa.filters` algorithms with limited
current Fortran coverage, such as the Christiano–Fitzgerald / Baxter–King
filter variants where useful, or add `statsmodels.tsa.seasonal` tests.
Prefer another distinct statistical algorithm over refinements of the
completed FFT implementation.
