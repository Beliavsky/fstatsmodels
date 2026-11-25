# v0.200.0 — grouped Gaussian ProcessMLE and attributed exact-GP algorithms

Base: v0.199.0 (`fstatsmodels-main.zip`). This package remains an FPM project,
using portable numerical routines and **no new external runtime dependencies**.

## New statistical algorithm: statsmodels `ProcessMLE`

`src/process_regression.f90` introduces `statsmodels_process_regression`,
exported from the umbrella module `statsmodels`. It is an independently
implemented counterpart of Python statsmodels 0.14.6
`statsmodels.regression.process_regression.ProcessMLE` using the default
one-dimensional nonstationary Gaussian (Paciorek–Schervish) covariance.

- `process_gaussian_covariance(time, scale, smooth, status)` constructs the
  nonstationary latent-process covariance for positive per-observation scale
  and smoothness inputs.
- `process_mle_evaluate(...)`, `process_mle_loglike(...)`, and
  `process_mle_score(...)` compute grouped likelihood and the analytic score
  for packed mean, log-scale, log-smoothness and optional log-noise coefficients.
  The reported likelihood omits the constant `-n*log(2*pi)/2`, matching the
  Python implementation. Groups are independent and may be nonconsecutive,
  arbitrarily labeled integers in any ordering.
- `process_mle_fit(...)` uses BFGS with analytic gradients, a backtracking
  line search and default OLS initialization. Its returned
  `process_mle_results` includes `%params`, `%mean_params`, `%scale_params`,
  `%smooth_params`, `%noise_params`, `%llf`, `%score`, `%bse`, `%cov_params`,
  `%aic`, `%bic`, `%status`, `%iterations` and `%converged`, plus type-bound
  `%predict(mean_design)` and `%covariance(time,scale_design,smooth_design)`.
- **Important correction in development:** the scale score differentiates
  only the *latent* Gaussian-process covariance and not the added independent
  measurement-noise variance.

## Reusable Gaussian-process algorithm adapted from gpf

`src/gp_exact.f90` adds `statsmodels_gp_exact`, also exported by `statsmodels`:

- `gp_rbf_covariance(x,z,amplitude,length,status,obs_type_x,obs_type_z)`:
  anisotropic squared-exponential covariance on coordinates `(ndim,npoints)`;
  `amplitude` is standard deviation, and each length parameter is positive.
- Observation types `0` mean function values and `1..ndim` mean first partial
  derivatives. Covariance includes value/value, value/derivative and
  derivative/derivative cross-covariances; the coordinate-derivative formulas
  are adapted from `ots22/gpf/src/cov_sqexp.f90`.
- `gp_exact_fit(x,y,noise_cov,amplitude,length,obs_type)`:
  fixed-hyperparameter exact GP conditioning with full independent
  observation-noise covariance; returns `gp_exact_results` with `%llf`,
  `%status`, `%message` and cached covariance Cholesky factors.
- `gp_exact_results%predict(query,mean,latent_cov,status,query_obs_type,
  future_noise_cov,observation_cov)` returns posterior mean and full latent
  joint covariance. Optional independent future observation noise is added
  to the returned observation covariance.
- No external BLAS/LAPACK, NLopt, fortnum or fortinfer dependency is introduced.
  Runtime kernel evaluation and covariance conditioning are self-contained.
  The fit is cubic in the training size and intended for small-to-moderate
  dense exact GP problems.

This exact GP is **supplementary** to the statsmodels translation. The default
`ProcessMLE` covariance is covariate-dependent and grouped; the exact GP uses
an anisotropic, stationary squared-exponential kernel with fixed parameters.
Do not confuse the two likelihoods or input parameterizations.

### Licensing and provenance

`gpf`, https://github.com/ots22/gpf, is distributed under Apache-2.0. The
modified kernel formulas are attributed in `src/gp_exact.f90` and
`THIRD_PARTY_NOTICES.md`. Its full license is retained as
`licenses/gpf-Apache-2.0.txt`.

`fortgp`, https://github.com/lazy-fortran/fortgp, is MIT-licensed
(Copyright 2025 lazy-fortran). Its public exact GP behavior and scalar
known-answer example informed the implementation. No source code was copied
from fortgp, and the project does not depend on it. Its license is reproduced
in `licenses/fortgp-MIT.txt`.

## Tests and reproducibility

The following generators require NumPy and Python statsmodels 0.14.6 for
ProcessMLE and NumPy only for the exact-GP reference:

```
python tools/generate_process_regression_reference.py
python tools/generate_gp_exact_reference.py
```

The checked-in fixtures permit tests without Python installed:

```
python tools/verify_process_regression_gfortran.py
python tools/verify_process_regression_gfortran.py --all
```

`--all` compiles the full FPM source graph and tests/examples with GNU Fortran
and extra interface/bounds checking. The focused verifier compiles only the
required module closure plus the new tests; neither requires an fpm executable.

- `test/test_process_regression.f90`: 170 independently generated Python
  statsmodels likelihood/score/covariance cases with optional measurement noise,
  mixed designs, irregular group ordering and 40 cases of finite-difference
  analytic-score checks. **5,719** numerical comparisons pass, maximum scaled
  discrepancy **2.87e-8** (dominated by finite differencing).
- `test/test_process_regression_fit.f90`: **5/5** Python SciPy BFGS fitting
  reference cases pass, including with and without observation noise.
- `test/test_gp_exact.f90`: **65** NumPy reference scenarios, including
  derivative observations, full correlated observation noise, and multivariate
  inputs. **2,024** numerical comparisons pass; maximum scaled discrepancy
  **1.32e-14**. Includes the independently known exact-GP posterior example:
  one training observation `y=3`, prior standard deviation `2`, noise variance
  `1`, coincident query -> posterior mean `2.4`, latent variance `0.8`, and
  with future noise `0.5`, observation variance `1.3`.
- `example/process_gp_example.f90`: minimal demonstration of both models.

## Limitations and follow-up

- `ProcessMLE` accepts numerical arrays and integer group IDs (not a formula
  or DataFrame interface). Only its default nonstationary Gaussian covariance
  and BFGS optimization are implemented; arbitrary Python covariance classes,
  formula parsing and its optional Powell optimizer are not included.
- Exact-GP lengthscale and amplitude optimization and sparse/projected-process
  approximations are not implemented. A suitable future candidate is the
  Apache-2.0 `gpf` projected-process approximation, but its upstream full
  library relies on external LAPACK and NLopt; keep portability in mind.
- Neither method adds an automatic numerical jitter or clips covariance
  eigenvalues; a singular covariance returns a nonzero status.
- Native Windows `fpm build` should be checked locally; verification here uses
  GNU Fortran with strict interface and runtime checks.

Next distinct statsmodels algorithm families should take precedence over
extensive optimization of the GP utilities already added.
