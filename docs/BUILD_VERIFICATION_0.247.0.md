# Build verification for 0.247.0

## New generalized zero-inflated NB-P regression

- 32 fitted-model datasets (16 NB1 and 16 NB2), all cross-checked against direct fits in Python statsmodels 0.14.6 and refined using its likelihood and score equations.
- 16 additional high-precision likelihood, score and observed-information cases calculated with mpmath at 80 decimal digits, including counts up to 200 million.
- 417,774 numerical and validation checks passed. Maximum scaled deterministic reference error: 3.6080822659735103e-8 in both the focused optimized and integrated runtime-checked builds. Sampling-moment comparisons use separate Monte Carlo tolerances and are excluded from this maximum.
- References cover estimated coefficients, standard errors/covariance, log likelihood, observed information and individual scores away from the optimum, fitted means/variances, zero probabilities, PMF/CDF, Pearson residuals, offsets, exposure, HC0, cluster CR0, intercept insertion, default inflation, explicit starts, and the legacy default NB2 interface. Additional checks cover NB1/NB2 simulation (100,000 draws each), one NB1 parametric LR bootstrap for dispersion, and invalid-input rejection.
- The reference generator is `tools/generate_zinbp_reference.py`; it uses statsmodels, SciPy, NumPy and mpmath. These are verification dependencies only, not required by the Fortran library.

## Build and regressions

GNU Fortran 14.2.0 on Linux. All 187 library source units compiled from a new build directory, then all 519 test/example sources compiled. After final numerical and checkpoint-key changes, the modified source units and new test were rebuilt in the same directory and the test and example passed. Flags: `-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace -O0`. The modified numerical modules were also tested at `-O2` with runtime checks.

Nine existing runtime regression suites passed during integration and again after the final rebuild:

- `test_zero_inflated`
- `test_negative_binomial_p` (48 fits, 20 stress cases, 85,277 checks)
- `test_truncated_negbin` (36 datasets, 99,387 comparisons)
- `test_count_sandwich`
- `test_count_cluster`
- `test_count_joint_margins`
- `test_count_parametric`
- `test_hurdle`
- `test_hurdle_zero_nb`

Reproduce the build using:

```sh
python tools/verify_zinbp_gfortran.py --all --regressions --jobs 4
```

FPM was unavailable. Native Windows FPM execution, all historical runtime tests, all NB1 bootstrap variants, and cross-version checkpoint compatibility were not verified. The existing executable-stack linker warning from `count_restricted.o` remains.
