# Build verification — fstatsmodels v0.224.0

Environment: Linux GNU Fortran (Fortran 2018 mode), Python statsmodels 0.14.6,
NumPy and SciPy for reproducible reference fixture generation. Native Windows
FPM execution has not been run.

## Focused numerical verification

- `test/test_gee_ar1.f90`: **60/60** reference model datasets passed.
- Gaussian identity, binomial logit, Poisson log models; 2 or 3 coefficients,
  varying group sizes, singleton groups, interleaved clusters, offsets,
  positive and negative latent within-cluster correlations.
- **15,396** scalar comparisons passed against Python statsmodels 0.14.6.
- Maximum scaled discrepancy `max(abs(got-ref)/max(1,abs(got),abs(ref)))`:
  **9.6274e-13**.
- Compared fitted parameters, AR1 dependence parameter, Pearson dispersion,
  robust sandwich and model-based covariance, fitted responses, and predictions.
- Invalid group lengths, invalid family and direct lag-one moment checks pass.
- `example/gee_ar1_example.f90` compiled, linked and executed, producing:
  coefficients approximately `(0.996934, 0.603784)`, estimated AR1
  correlation `0.514060`, and robust standard errors `(0.020570, 0.033991)`.
- New module also compiled with `-std=f2018 -O3 -march=native -Wall -Wextra
  -Werror=implicit-interface -Werror` without warnings.

## Complete source compilation and integration

- `python tools/verify_gee_ar1_gfortran.py --all --jobs 8`:
  **PASS: 180 library source units and 473 test/example sources compiled
  from scratch** with `-fcheck=all` and `-Werror=implicit-interface`.
- `python tools/verify_gee_ar1_regressions.py`:
  **PASS: 15 selected existing runtime test suites**, including the existing
  GEE estimator, AR moment estimators, Burg AR, PACF Burg, kernel regression,
  conditional KDE, negative-binomial and power-variance GLMs, SUR, MNLogit,
  Student-t regression, generalized Poisson, elastic net, GLM influence, and
  robust scale estimators.
- The public umbrella `statsmodels` module exports the new function and the
  new focused tests consume it without relying on private modules.
- There are no new external numerical Fortran dependencies. The whole-library
  link emits an existing executable-stack warning from `count_restricted.o`.

## Limitations

- The **full historical runtime test suite** was not executed; all its test and
  example source files were compiled.
- **Native Windows `fpm build` and `fpm test` are unverified** because FPM is not
  available here.
- The implemented working dependence corresponds to the equally spaced
  `Autoregressive(grid=True)` form of Python statsmodels, not irregular
  multidimensional distance-based covariance estimation.
