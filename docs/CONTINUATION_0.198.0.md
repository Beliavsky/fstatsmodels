# v0.198.0: Innovations-method non-MLE MA estimation

## Added

`src/innovations_estimator.f90` implements
`statsmodels.tsa.arima.estimators.innovations.innovations` from Python
statsmodels 0.14.6. It estimates all MA orders 0, 1, ..., q by applying the
existing finite-order innovations recursion to biased sample autocovariances.
Unlike v0.197.0 `innovations_mle`, it performs **no likelihood optimization**.

Exports (also from `use statsmodels`):

- `innovations(endog,ma_order,demean)`: estimates all consecutive MA orders.
- `innovations_ma_fit`: alias accepting the same arguments.
- `innovations_estimation_results`: fields `ma(q+1,q)`, `sigma2(q+1)`,
  `acov(q+1)`, `mean`, `nobs`, `ma_order`, `status`, and `message`.
- `result%coefficients(order)`: coefficient vector of length `order`.

Array conventions: `ma(order+1,1:order)` contains the estimates for MA(order).
`ma(1,:)` is empty/trailing zero, because MA(0) has no MA coefficients.
`sigma2(order+1)` is the innovation variance at that order.

The maximum supported order must satisfy `0 <= ma_order < size(endog)`.
Input must have at least two finite observations and positive sample variance.
The method is for stationary MA processes with consecutive lags, without
exogenous regressors. It does not enforce invertibility; this matches the
non-MLE Python estimation procedure.

## Demeaning convention

Statsmodels 0.14.6 computes `acovf(endog,fft=True)` without overriding
`acovf`'s default `demean=True`. Thus both `demean=True` and `demean=False`
produce centered sample autocovariances. The Fortran version reproduces this
upstream behavior. The reported `mean` is zero when `demean=False` and is the
sample mean when `demean=True`.

## Reference tests

The reproducible fixture `test/fixtures/innovations_estimator_reference.dat`
contains 320 Python statsmodels 0.14.6 cases spanning MA orders 0–12,
multiple sample lengths and sample types (including scaled or offset series).
`test/test_innovations_estimator.f90` makes 31,025 reference comparisons
with maximum scaled difference around 1.25e-11, including invalid inputs.
Recreate fixtures with `python tools/generate_innovations_estimator_reference.py`.

The executable `example/innovations_estimator_example.f90` demonstrates fitting
all MA orders 0–4. `tools/verify_innovations_estimator_gfortran.py` compiles
both the new code and the umbrella interface against verified unchanged modules.

## Next development

Consider a new statsmodels algorithm outside the already-covered ARIMA family,
for example time-series spectral estimation or model-specific prediction tests.
