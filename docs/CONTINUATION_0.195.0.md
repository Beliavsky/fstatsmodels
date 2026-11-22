# Statsmodels-to-Fortran continuation: v0.195.0

Date: 2026-11-20

## Added: Durbin–Koopman Gaussian simulation smoothing

This release implements conditional simulation of **latent state paths and state/
measurement disturbances** for linear Gaussian state-space models. The new
implementation follows the Durbin–Koopman (2002) auxiliary-simulation approach
used in `statsmodels.tsa.statespace.simulation_smoother`.

The code is `src/simulation_smoother.f90` in both FPM variants.
It is independent of BLAS/LAPACK and is exported by the top-level `statsmodels`
module along with the result type.

### Public interface

```fortran
simulation_smoother(observed,design,transition,state_cov,obs_cov, &
    initial_mean,initial_covariance, &
    state_intercept=,obs_intercept=,initial_variates=, &
    state_variates=,measurement_variates=)
```

Dimensions and conventions:

- `observed(nobs,k_endog)`; NaN marks a missing observation.
- `design(k_endog,k_states,1 or nobs)`; observation loading matrix.
- `transition(k_states,k_states,1 or nobs-1)`; from period `t` to `t+1`. An
  `nobs`-slice array is also accepted, with the final slice unused.
- `state_cov(k_states,k_states,1 or nobs-1)`; effective covariance of the state
  innovation, including any state-selection matrix (`R Q R^T`).
- `obs_cov(k_endog,k_endog,1 or nobs)`; may contain contemporaneous correlations.
- `initial_mean(k_states)` and `initial_covariance(k_states,k_states)`;
  **predicted state at the first observed period** (proper Gaussian).
- Optional state and observation intercepts use the matching vector dimensions
  and broadcast across time if their second dimension is 1.
- Optional standard-normal inputs: `initial_variates(k_states)`,
  `state_variates(k_states,nobs-1)`, and
  `measurement_variates(k_endog,nobs)`. These permit bit-for-bit repeatability
  for a fixed compiler and mathematical environment. Without variates,
  standard normals are generated from Fortran's intrinsic RANDOM_NUMBER
  (Box–Muller transform, controlled with RANDOM_SEED).

The function returns a `simulation_smoother_results` object with `status`,
`message`, and these allocatable fields:

| Field | Dimensions | Meaning |
|---|---|---|
| `simulated_state` | `(k_states,nobs)` | Draw from `p(alpha | observed)` |
| `simulated_state_disturbance` | `(k_states,nobs-1)` | Conditional state innovations |
| `simulated_measurement_disturbance` | `(k_endog,nobs)` | Conditional observation errors |
| `generated_state` | `(k_states,nobs)` | Unconditional auxiliary state draw |
| `generated_observations` | `(k_endog,nobs)` | Unconditional auxiliary observed-series draw |
| `smoothed_state` | `(k_states,nobs)` | Conditional mean `E(alpha | observed)` |

The final unused state innovation, which some statsmodels results return with
`nobs` columns, is intentionally omitted.

### Statistical algorithm

1. Independently draw initial state, state disturbances and observation noise
   from the model, creating an unconstrained auxiliary path `(alpha+, y+)`.
2. Form the observation differences `delta_y = observed - y+` at all available
   cells; missing cells remain unobserved.
3. Apply a Gaussian Kalman filter and Rauch–Tung–Striebel smoother to `delta_y`,
   using zero initial mean and zero intercepts. This yields
   `delta_alpha = E(alpha | delta_y)` for the zero-mean auxiliary system.
4. Return `alpha* = alpha+ + delta_alpha`, an **exact conditional Gaussian draw**
   in arithmetic with exact Gaussian solves. Reconstruct conditional state
   disturbances using consecutive state differences.
5. Return conditional measurement disturbances. At observed cells, they are
   exactly `observed - design*alpha* - observation_intercept`. At missing cells
   with correlated observation noise, add the Gaussian conditional correction
   `H_mis,obs * H_obs,obs^{-1} * (delta_y_obs - Z_obs*delta_alpha)`.
6. Separately smooth the actual observed values to provide a posterior mean.

Both smoothing passes use time-varying matrices and observed-subset multivariate
Kalman updates; no quadratic-in-history unconditional observation covariance is
constructed. Memory grows linearly with the number of periods at fixed state
and observation dimensions. SPD Cholesky solves are implemented in portable
Fortran, and PSD state/observation noise covariances are allowed for simulation.

### Verification

- `tools/generate_simulation_smoother_reference.py`: **180** independently
  generated conditional simulations using Python statsmodels **0.14.6**, with
  supplied Gaussian variates to compare individual paths exactly. Includes
  missing and ragged observations, time-varying parameters, state and
  measurement intercepts, correlated measurement errors, and 1–3 state and
  observation dimensions. Comparisons cover latent states, disturbances at
  observed cells, auxiliary paths, and smoothed state means.
- `tools/generate_simulation_smoother_dense_reference.py`: **80** additional
  independently computed joint-Gaussian conditional simulations, including
  nonzero initial means, missing channels with correlated measurement noise,
  and one-period samples. This oracle is independent of the statsmodels
  simulation-smoother implementation.
- `test/test_simulation_smoother.f90`: **19,342** comparisons and validation
  checks across both fixtures per variant, with maximum scaled discrepancy
  **2.89e-15**. Additional edge cases include all-missing observations, invalid
  covariances, RNG repeatability, and a long 1,800-period sample.
- `example/simulation_smoother_example.f90` demonstrates the public umbrella
  module and reproducible conditional simulations.
- Retained regression checks: prior fixed/time-varying news tests, SARIMAX,
  DynamicFactorMQ, VARMAX, regression, deterministic processes, factor rotation,
  and Poisson-rate examples. Both FPM variants pass these tests.
- Checked **149** portable and **150** standard library modules, and **411**
  example/test source files in each package using GNU Fortran **14.2.0**.
  New/modified modules were compiled; the existing verified v0.194.0 objects
  were reused for unchanged modules.

Reproduce from either FPM package directory:

```sh
python tools/verify_simulation_smoother_gfortran.py --all
```

An optional `--reuse /path/to/ABI-compatible-build` accelerates the check by
reusing verified unchanged objects. The standard package uses BLAS/LAPACK for
some existing modules; this new module has no dependency on those libraries.

### Scope and limitations

- Gaussian, linear models with **fixed** model parameters only. It does not
  estimate state-space parameters, handle nonlinear/non-Gaussian models,
  or support exact-diffuse initial conditions.
- A proper initial covariance and nonsingular predicted state covariances for
  the RTS smoother are required. Degenerate state transitions can violate this.
  The auxiliary simulator itself accepts positive-semidefinite noise covariances.
- For missing channels with **correlated** observation errors, Fortran uses the
  mathematically conditional Gaussian disturbance. Statsmodels **0.14.6** may
  instead leave a missing channel's simulated disturbance equal to its
  unconstrained auxiliary disturbance; its missing-channel noise values do
  not always match these Fortran values. Observed-channel disturbances and
  conditional state paths are compared directly with statsmodels.
- The state disturbance array contains `nobs-1` useful transition shocks,
  rather than including an additional final shock for an unobserved transition.
- No fitted SARIMAX / VARMAX result-type convenience adapters yet; callers
  supply the state-space matrices directly.
- Native Windows `fpm build` was not available in the verification environment.

Suggested next work: add result adapters for fitted state-space families when
useful, but prioritize another missing statsmodels algorithm family over
improvements to already-implemented infrastructure.
