# Continuation 0.308.0 — Conditional vector ARMA recursions

`src/varma_filter.f90` translates the experimental `VAR` and `VARMA`
functions of `statsmodels.sandbox.tsa.varma` (statsmodels 0.14.6) and
extends them with simulation, forecasts, impulse responses, forecast error
covariances and formal matrix lag-polynomial algebra. This is independent
of the existing VAR/VARMAX estimation machinery and uses no new dependencies.

## Model and conventions

    y_t = c + sum_{l=1..p} A_l y_{t-l}
            + sum_{l=1..q} M_l e_{t-l} + e_t

Observations and innovations are arrays `(time, variable)`. Both `ar` and
`ma` have shape `(response, predictor, lag)`, with lag 1 stored first.
Zero orders use arrays of shape `(k,k,0)`; a VAR(0) or VARMA(0,0) is valid.
The intercept `const` is a length-k vector, with zero default. Optional
`initial_y` and `initial_e` have shapes `(p,k)` and `(q,k)` respectively,
in chronological order, oldest first, immediately preceding the first
observation. Omitted histories are zero. Inputs must be finite.

`varma_filter(y,ar,ma,const,initial_y,initial_e,hold_back)` returns
`varma_recursion_results`. `fittedvalues` is the conditional one-step mean,
`innovations` contains observed minus fitted values, and `values` contains
the input observations. `last_y` and `last_e` contain the last p and q rows
of the augmented histories, including presample rows when necessary. They
can be used to filter another block without changing the conditional model.
The optional `hold_back` (default zero) forces the first specified number of
fitted values and innovations to zero, while retaining observed y in the
history. Do not interpret these skipped rows as actual predictions or errors.
`var_filter` is the AR-only equivalent.

`varma_legacy_filter(x,b,c,const)` and `var_legacy_filter(x,b,const)`
use the original Python coefficient layout `(lag,predictor,response)`,
with the oldest lag first, zero fitted values and innovations before
`max(p,q)` (or p for VAR), and no explicit presample history. Constants
are vectors; use a constant vector for an upstream scalar intercept.
The modern interface deliberately differs from the legacy initialization.

```fortran
use statsmodels, only : varma_recursion_results, varma_filter, &
    varma_simulate, varma_forecast, varma_irf, varma_forecast_cov
! y(time,k), ar(k,k,p), ma(k,k,q), c(k), sigma(k,k)
type(varma_recursion_results) :: fit, pred
fit = varma_filter(y,ar,ma,c)
if (fit%status /= 0) error stop 'Filtering failed'
pred = varma_forecast(10,ar,ma,c,fit%last_y,fit%last_e)
```

`varma_simulate(innovations,ar,ma,const,initial_y,initial_e)` generates
observations from the supplied, already-scaled innovations, returning
both means and simulated observations. The caller controls the innovation
law and seed (e.g. draw multivariate Gaussian innovations with `mvnormal`
and its `rvs` method). `varma_forecast` is equivalent to simulation with
zero future innovations. Its forecasts are conditional on known histories,
not on estimated or uncertain latent states. All result objects report
`varma_success=0`, `varma_invalid=1` or `varma_overflow=3`; unsuccessful
recursions leave arrays unallocated. Empty input blocks preserve histories.

## Impulse responses and forecast uncertainty

`varma_irf(ar,ma,periods,status)` returns `(k,k,periods+1)`;
`psi(:,:,1)` is the identity at horizon 0. It evaluates

    Psi_0 = I
    Psi_h = M_h + sum_{l=1..min(p,h)} A_l Psi_{h-l}, h >= 1,

where M_h is zero beyond q. Matrix multiplication order is essential.
Responses are reduced-form, not orthogonalized. Multiply each response
matrix on the right by a chosen shock loading matrix for structural or
Cholesky responses.

`varma_forecast_cov(ar,ma,sigma,steps,status)` returns `(k,k,steps)`:

    V_h = sum_{j=0..h-1} Psi_j sigma Psi_j^T.

Sigma must be symmetric positive semidefinite to numerical tolerance;
zero and singular covariance matrices are permitted. Validation uses the
existing SciFort symmetric eigensolver on a scaled covariance. It does not
silently replace the supplied covariance with a full-rank approximation.
This is fixed-parameter forecast error covariance, with independent future
innovations and known initial histories. It excludes parameter estimation
and initialization uncertainty. Only within-horizon covariance is returned.

## Matrix lag polynomials

`matrix_lag_product(a,b,status)` performs ordinary matrix convolution,
with lag zero stored at index 1. The inner matrix dimensions must conform;
rectangular matrices are allowed. If C=A*B, then

    C_h = sum_{i+j=h} A_i B_j.

`matrix_lag_left_divide(a,b,nterms,status)` computes nterms of the formal
series C satisfying A*C=B, with A_0 exactly the identity. B can have any
number of columns compatible with A. This normalized leading block covers
standard VARMA transfer and inverse-filter polynomials. General nonidentity
leading blocks must be normalized by the caller. Both functions return a
zero-size array on failure and optional integer status. IRFs and forecast
covariances use the same status convention.

## Limits and cost

The filter and simulator use O(n*k^2*(p+q)) lag computation (plus linear
input/output work), with contiguous internal lag vectors. They retain the
full input block and output arrays. Use bounded-size blocks for streaming.
IRF computation uses O(h*k^3*p) dense matrix work plus MA initialization;
forecast covariance adds O(h*k^3) work and one covariance validation.
Unstable or noninvertible models can be evaluated over finite horizons;
there is no stationarity/invertibility test, missing-value treatment, or
parameter estimation here. Nonfinite recurrences are reported, but extreme
scales can overflow intermediate binary64 operations. Exact stationary
initialization and likelihood estimation belong to the existing VARMAX
state-space interface.

## Verification

`tools/generate_varma_filter_reference.py` independently constructs block
triangular AR and MA operators, solves for conditional innovations and
simulated values, and uses the block transfer matrix for the impulse
responses and forecast covariance. It generates 128 VARMA and 36 matrix
polynomial fixtures (dimensions 1, 2, 3 and 5, AR/MA orders 0 through 4).
All 128 VARMA cases cross-check the upstream sandbox filter; 32 pure VAR
cases additionally compare the upstream VAR, ma_rep and forecast_cov.

The Fortran reference suite passed 61,106 scalar comparisons. Maximum
scaled discrepancy (absolute error divided by max(1,abs(reference))) was
8.881784e-16 under runtime checks and 1.498801e-15 with the new module
compiled using `-O3 -march=native`. Tests include arbitrary histories,
short samples, chunking, empty forecasts, zero-order systems, singular
positive-semidefinite covariance, nonidentity polynomial leading blocks,
nonfinite input and overflow. The example reconstructs innovations to
1.11e-16 maximum absolute error.

```sh
python tools/generate_varma_filter_reference.py
python tools/verify_varma_filter_gfortran.py --all --jobs 4
```

Add `--regressions` to run selected existing VAR, VARMAX, ARMA, lag
polynomial and moving-statistic suites. Older fixtures listed in
`OMITTED_PREVIOUS_FIXTURES.txt` may need to be restored or regenerated.

The integrated build compiled or reused all 229 library source units and
641 test/example source files. Seven earlier runtime suites passed (VAR,
VARMAX fixed-parameter and ML, ARMA process and simulation, lag polynomials,
and moving statistics). Three missing older fixtures were restored from the
full v0.302.0 archive for verification only. GNU Fortran 14.2 was used with
runtime checks enabled; FPM was unavailable. The linker emitted pre-existing
executable-stack warnings from callback-containing objects.

## Suggested next development

Translate `statsmodels.sandbox.tsa.fftarma.ArmaFft`, using the existing FFT
utilities for ARMA frequency responses, power spectra, FFT-based theoretical
autocovariances and circular filtering. Clearly distinguish exact finite
linear filtering from periodic filtering and diagnose aliasing in approximate
autocovariances. This adds a frequency-domain algorithm rather than refining
the conditional VARMA recursion.
