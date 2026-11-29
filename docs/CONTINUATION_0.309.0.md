# Continuation 0.309.0 — ARMA frequency-domain algorithms

`src/arma_fft.f90` independently implements the useful spectral and filtering
operations of `statsmodels.sandbox.tsa.fftarma.ArmaFft` (statsmodels 0.14.6)
and adds adaptive covariance calculations and explicitly causal filtering.
It reuses the radix-2 FFT in `statsmodels_fft_filtertools`; the shared
implementation now refreshes the complex twiddle factor every 64 steps to
limit accumulated phase error. No new external numerical dependencies.

## Model and interfaces

Use real lag polynomials `ar=[a0,a1,...]`, `ma=[b0,b1,...]`, including
lag zero, with nonzero `a0`. The usual ARMA signs are
`ar=[1,-phi1,...]`, `ma=[1,theta1,...]`. Define

    H(w) = B(exp(-i*w))/A(exp(-i*w))
    S(w) = sigma2 * abs(H(w))**2 / (2*pi)

The density is per radian/sample, two-sided; integration over a full
2*pi period gives the variance. This is the normalization of ArmaFft,
not the older `arma_periodogram` convention; that interface is unchanged.
`arma_fft_spectrum(ar,ma,nfft,sigma2)` evaluates the response and density
on the standard signed FFT grid (zero first, negative Nyquist frequency
for an even length), and returns `arma_spectrum_results` with fields
`frequencies`, `response`, `spectral_density`, `nfft`, `status`.
The default grid is the smallest power of two >= max(512,size(ar),size(ma)).
Explicit FFT sizes must be powers of two and must not truncate coefficients.
`arma_frequency_response(ar,ma,frequencies,sigma2)` evaluates the same
quantities by complex Horner recurrence at arbitrary supplied angles.
The default innovation variance is one; a zero variance is allowed.
Neither response function requires a stationary or invertible model;
a computed zero denominator or nonfinite calculation returns an error.

## Adaptive autocovariance and autocorrelation

`arma_fft_acovf(ar,ma,nlags,sigma2,nfft,max_fft,rtol,atol)` returns
`arma_fft_covariance_results`. `acovf` and `acf` have lag 0 at index 1.
`nlags` is the number of returned lags, including lag zero. The algorithm
inverse-transforms the two-sided spectrum and scales by 2*pi, taking
its first nlags entries. For zero process variance, the ACF contains NaN.
AR stationarity is tested by a Schur recursion, without an arbitrary
0.999999 cutoff. MA invertibility is not required.

For an automatic grid, start at max(256,nextpow2(max(2*nlags,size(ar),
size(ma)))) capped by `max_fft` if that still satisfies the minimum grid.
Double the grid until two successive changes meet

    max(abs(gamma_new-gamma_old)) <= atol+rtol*abs(gamma_new(1))

or the FFT budget is reached. `rtol=1e-9`, `atol=0`, and `max_fft=1048576`
are defaults. `estimated_error` is the last maximum absolute grid change,
not a rigorous aliasing bound; `evaluations` counts evaluated grids.
`converged` indicates the two-comparison criterion, and `status=4` indicates
budget exhaustion. In that case the last covariance estimate is returned
if any admissible grid was evaluated. Near-unit roots can need much larger
grids; use the existing time-domain ARMA autocovariance routine for a
cross-check. When `nfft` is supplied explicitly, a single calculation is
made, `estimated_error=-1`, `converged=.false.` (no error estimate), and
status zero indicates a successful transform, not verified accuracy.
A fixed grid must be >= max(2*nlags,size(ar),size(ma)).

## Filtering and simulation

`arma_fft_filter(x,ar,ma,circular,nfft)` returns
`arma_fft_filter_results` with `values`, `nfft`, `imaginary_error` (maximum
absolute imaginary residual after inverse FFT), and `status`.
The default causal mode computes the first n impulse coefficients by
lag recurrence, zero-pads both signal and impulse coefficients to at
least 2*n-1 (rounded up to a power of two), multiplies their transforms,
and returns the first n samples of the inverse transform. Thus the
convolution is linear, not circular; all presample values are zero.
An arbitrary input length is accepted in this mode. It is exact in
exact arithmetic for the specified finite horizon. Unlike unpadded
frequency division it does not wrap the impulse-response tail around
onto the start of the sample.

With `circular=.true.`, the signal length must itself be a power of two
and at least the maximum polynomial length. The output is the periodic
steady-state solution using H on that grid. There is no implicit padding.
`arma_fft_simulate(innovations,ar,ma,circular,nfft)` is the same filter
applied to user-supplied innovations; the caller controls the random
seed and innovation distribution. No built-in random generator is added.

Statuses: `arma_fft_success=0`, `arma_fft_invalid=1`,
`arma_fft_nonstationary=2`, `arma_fft_numerical=3`, `arma_fft_budget=4`.
The public interfaces are available through `use statsmodels`.

## Complexity and limitations

A spectrum or circular filter uses O(N log N) operations and O(N) storage.
Causal filtering also needs O(n*p) work to build the impulse coefficients.
It is not necessarily faster than direct filtering for low-order ARMA.
Adaptive covariance costs O(N log N) through the final grid length N.
FFT lengths are capped at 16777216, with an automatic default budget of
1048576. Very large grids may consume substantial memory. Nonfinite
inputs and unrepresentable intermediate values are rejected. Extremely
ill-conditioned denominators and severe scale cancellation can lose
accuracy. No missing-data support, state-space initialization, model
estimation, parameter uncertainty, or multivariate spectra in this module.
The grid-doubling diagnostic is not a proof of convergence for every model.

## Verification

`tools/generate_arma_fft_reference.py` generates deterministic cases using
NumPy FFT, SciPy frequency responses and filtering, and the independent
statsmodels time-domain autocovariance routine. It additionally cross-checks
432 upstream ArmaFft calculations. `test/test_arma_fft.f90` verifies 144
fixed-grid and 138 adaptive-grid cases (127700 scalar comparisons), with
maximum vector-scaled errors 1.86204e-13 and 1.28989e-12, respectively.
It also checks stationarity, budget exhaustion, zero variance, invalid
FFT sizes, poles, empty signals and correct zero-state convolution.
`example/arma_fft_example.f90` demonstrates all three main operations.

With GNU Fortran 14.2, `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=all -fbacktrace -O0`, all 230 library
units and 643 test/example sources compiled or were reused; the example
and seven earlier runtime regression suites passed (fft_filtertools,
arma_process, arma_simulation, lag_polynomials, varma_filter, movstat,
and var). The existing build was reused with dependency-aware rebuilds.
One omitted earlier fixture was restored for regression testing. FPM
was unavailable. The linker emitted pre-existing executable-stack warnings.

Run the verification script (restore omitted earlier fixtures for regressions):

    python tools/generate_arma_fft_reference.py
    python tools/verify_arma_fft_gfortran.py --all --jobs 4

Use `--regressions` to additionally run the earlier suites.

## Next development

Implement the histogram/empirical-distribution routines in
`statsmodels.sandbox.stats.stats_dhuard` and `stats_mstats_short`, including
histogram-defined distributions, empirical quantile/percentile ranks,
plotting-position methods, automatic Scott and Freedman-Diaconis binning,
piecewise CDF and quantile calculations, and normal-score transformations.
