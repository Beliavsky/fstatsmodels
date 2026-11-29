# Build verification v0.272.0

Verified 2026-11-26 using GNU Fortran 14.2.0 on Linux, Python statsmodels
0.14.6, NumPy 2.3.5 and SciPy 1.17.0.

- Reference generation: all 64 fixed-mean statsmodels estimates agree with
  the independently evaluated log-sum-exp equation and Brent root solve.
  Eighteen alternating GLM references generated using statsmodels log-link
  Tweedie fits with Pearson dispersion. All 82 cases passed in Fortran.
- Focused runtime-checked build (`-std=f2018 -Wall -Wextra -Werror -O0
  -fcheck=all -ffpe-trap=invalid,zero,overflow`): 6,175 numerical and
  validation checks passed. Maximum scaled error 2.48346e-10 for fixed-mean
  estimation, 1.74927e-8 for alternating GLM estimation.
- Optimized new module (`-O3 -march=native -Wall -Wextra -Werror`, floating
  point exception traps): all 82 cases and 6,175 checks passed, same maximum
  errors. Existing dependent modules linked from the checked build.
- Stress and edge cases: 60,000 observations with means spanning about
  304 orders of magnitude, analytically known variance power of two;
  endpoint root, infeasible interval, zero residuals, constant means,
  invalid inputs, iteration caps and unrepresentable dispersion.
- Clean full-library compilation: 197 units, using `-std=f2018
  -ffree-line-length-none -Werror=implicit-interface -fcheck=all -fbacktrace
  -O0`.
- Integrated new test and example passed via the public statsmodels module.
  The example recovered coefficients 0.2 and 0.7, and power 1.4946116943.
- All 569 test/example sources compiled.
- Eight earlier runtime suites passed: power GLM, regularized power GLM,
  GLM, constrained GLM, GLM score, count-mean marginal effects, elastic-net
  and weighted structured GEE.

Reproduce:

```text
python tools/generate_tweedie_power_reference.py
python tools/verify_tweedie_power_gfortran.py --all --regressions --jobs 4
```

The existing executable-stack linker warning remains. Native Windows FPM
execution and the complete historical runtime suite were not verified.
