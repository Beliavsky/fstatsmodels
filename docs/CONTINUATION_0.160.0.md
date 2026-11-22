# Statsmodels-to-Fortran v0.160.0 — theoretical ARMA PACF and lag-polynomial expansions

## Added algorithms

The existing `src/arma_process.f90` module now implements four
additional functions from `statsmodels.tsa.arima_process`, in both FPM variants:

- `arma_pacf(ar, ma, lags=10, status=...)` computes the **theoretical partial
  autocorrelation** function for stationary ARMA models. The requested `lags`
  is the *number of output terms*, including lag zero.
- `arma_impulse_response(ar, ma, leads=100, status=...)` computes the causal
  impulse response, i.e. the finite polynomial expansion of `MA(L)/AR(L)`.
- `arma2ma(ar, ma, lags=100, status=...)` gives the same finite MA expansion,
  with `lags` output coefficients including the lag-zero term.
- `arma2ar(ar, ma, lags=100, status=...)` computes the finite AR polynomial
  expansion `AR(L)/MA(L)`. For non-invertible MA polynomials the formal
  expansion is still returned for the requested finite horizon, possibly
  with growing magnitudes.

All functions accept lag polynomial coefficients **including lag zero**.
For example, `ar=[1,-0.8]`, `ma=[1,0.5,0.2]` represent ARMA(1,2)
with AR coefficient 0.8 and MA coefficients 0.5 and 0.2.
`result(1)` represents lag zero in all returned arrays.
Unlike `arma_pacf`, the formal polynomial-expansion functions do not require
stationarity or invertibility. Non-unit (but nonzero) lag-zero polynomial
coefficients are supported.

Each array-returning function has an optional `status` and a structured
counterpart, `arma_pacf_result`, `arma_impulse_response_result`,
`arma2ma_result`, `arma2ar_result`. The latter return the existing
`arma_theoretical_results` with `%values`, `%status`, `%message`, `%nobs`,
`%ar_order`, and `%ma_order`. `status=0` means success, `1` denotes invalid
input, `2` a nonstationary AR process (PACF only), and `3` a failed covariance
recursion or a nonfinite polynomial expansion.
On error array-returning functions return a zero-length array.

For consistency with the existing Fortran ARMA functions, `lags=0` or
`leads=0` deliberately returns a zero-length array with success status,
whereas Python's `arma_impulse_response` does not support an empty impulse.
The historical statsmodels white-noise special case of `ar=[1]`, `ma=[0]`
is preserved in `arma_pacf` through the existing `arma_acf` behavior.

The four algorithms and result interfaces are exported through
`statsmodels_arma_process`, `statsmodels_tsa`, and umbrella `statsmodels`.
No new external libraries or vendored code were introduced.

## Numerical method

For the impulse response let `a_j` and `b_j` be the AR and MA lag-polynomial
coefficients and `psi_k` denote the coefficient at lag `k`:

    psi_k = (b_k - sum_{j=1}^{min(k,p)} a_j * psi_{k-j}) / a_0

with unavailable polynomial coefficients treated as zero. `arma2ma` uses
this recursion directly. `arma2ar` swaps the numerator and denominator.
No spectral-root calculation is needed.

`arma_pacf` first computes the model's theoretical ACF through the existing
`arma_acf_result` (including the stationarity check), then applies the
existing `levinson_durbin_result` routine to this exact theoretical sequence.
This avoids independent Toeplitz solves for each order and runs in O(lags^2)
instead of repeatedly solving growing linear systems.
For poorly conditioned covariance sequences, PACF values can be sensitive to
roundoff; a failed covariance recursion is reported with nonzero status.

## Example

```fortran
use, intrinsic :: iso_fortran_env, only : real64
use statsmodels, only : arma_pacf, arma_impulse_response, arma2ma, arma2ar
real(real64), allocatable :: pacf(:), impulse(:), ma_exp(:), ar_exp(:)
integer :: status

pacf = arma_pacf([1.0_real64,-0.8_real64], &
                 [1.0_real64,0.5_real64,0.2_real64], lags=8, status=status)
if (status/=0) error stop 'PACF error'
impulse = arma_impulse_response([1.0_real64,-0.8_real64], &
                                [1.0_real64,0.5_real64,0.2_real64], leads=8)
ma_exp = arma2ma([1.0_real64,-0.8_real64], &
                  [1.0_real64,0.5_real64,0.2_real64], lags=8)
ar_exp = arma2ar([1.0_real64,-0.8_real64], &
                  [1.0_real64,0.5_real64,0.2_real64], lags=8)
print *, pacf(1:3), impulse(1:3), ar_exp(1:3)
```

The first three impulse-response coefficients are `[1,1.3,1.24]`, and
`arma2ar` begins `[1,-1.3,0.45]` for this example.
A runnable program is `example/arma_expansions_example.f90`.

## Reproducible verification

From the root of either FPM package run:

```shell
python tools/generate_arma_expansions_reference.py
python tools/verify_arma_expansions_gfortran.py
```

The first script generates **1,300** direct Python statsmodels **0.14.6**
reference cases, with randomized stationary AR and invertible/noninvertible
MA polynomials; some have non-unit lag-zero normalization. The test verifies
all four procedures, their status/result interfaces, analytic identities,
and input-validation paths. **119,190** numerical/interface checks pass per
variant, with maximum scaled error **4.97941e-10**. An additional 15 retained
regression suites (including the previous ARMA covariance tests) pass in
both variants. See `docs/BUILD_VERIFICATION_0.160.0.md`.

The full source builds used `-std=f2018 -ffree-line-length-none
-Werror=implicit-interface -fcheck=bounds -O0` on GNU Fortran 14.2.0.
The original variant also links against BLAS/LAPACK. Native Windows FPM
compilation was not performed.

## Recommended next distinct algorithms

Consider `statsmodels.tsa.arima_process.arma_generate_sample` and
`arma_periodogram`, allowing stochastic simulation and spectral properties
of ARMA models. These add distinct statistical algorithms beyond the
newly implemented autocorrelation and lag-polynomial recursions.
